"""Future-method processing: NAME output -> column footprints on the nested grids, one file a month.

Where this sits (docs/future/scoping.md; the file layout: docs/future/file-format.md)
------------------------------------------------------------------------------------
    ``future.setup`` -> NAME on LOTUS2 -> **future.processing** -> the inversion

Per day (``process_day``), from the run folder written by ``future.setup``:

1. Inputs, matched by ID: the observation file (sounding IDs, weights), ``release_groups.csv``
   (sounding -> release group), ``release_plan.csv`` (releases, levels), ``grids.csv`` (each
   group's boxes and NAME grid names), the fields files (one per output grid) and the patched
   NAME's fate records (``Particles_C1.txt``; repeats removed, X20).
2. Per release (level j of group g): its footprint on the group's 0.1° box, 0.5° box and the
   global 2.5° grid, (mol/mol)/(mol m-2 s-1): field (ppm s) x 1e-6 x cell area / release
   duration (``footprints``); and where its particles ended: a histogram on 2.5° x 1 km bins
   (0-20 km agl) plus one bin for particles that left through the 20 km top, as **fractions of
   the particles released** (counted from the fate records), so each release's histogram sums
   to 1 (checked).
3. Per sounding s: every array = Σ_j w_sj × (its group's level-j array), w = pressure weight ×
   averaging kernel over the modelled levels, release level j = retrieval level j (as the main
   processing, D23/D26: one column footprint per sounding). The end-position histogram then sums
   to Σ_j w_sj (checked). In the "species" layout (``future.setup``, D28, the default) NAME has
   already made the footprint sums: each sounding's species field is converted directly
   (``species_footprint``); end positions are still weighted here from the per-release fate
   records.
4. The 0.1° and 0.5° boxes go into fixed-size blocks (``future.grids``: 125 x 125, 105 x 105),
   zero-padded, with their offset in the global grid of that level and their true shape.

Before any of this, ``future.run_checks`` checks that the run is sound: NAME's error file is empty
and every particle released has one valid end record. (Fractions of the records received would sum
to 1 even if particles were missing.)

``process_day`` also reads one part of a split day (``future.setup.split_plan``): the soundings
whose release groups that part ran.

``process_month`` assembles the days, sorted by time and sounding ID, after checking them against
the month's ``summary.csv`` and against each other (same settings, no sounding twice).
``write_file`` writes float32 arrays rounded to 10 significant bits (BitRound) and compressed
(zlib 4, shuffle), one sounding per chunk, as the main processing does, with the runs' settings and
code versions as global attributes. ``particle_ends`` writes every particle's end record beside it,
because the raw NAME output is deleted from scratch.

Files written to OUT_FOLDER, never over an existing one::

    <month folder>.nc, <month folder>_particle_ends.nc              every day of the month
    <month folder>_subset-<days>.nc, ..._particle_ends.nc           some days only

Command line::

    uv run python -m name_satellite.future.processing MONTH_FOLDER OUT_FOLDER [--days=YYYYMMDD,...]
        [--allow-test]
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from name_satellite.footprints import footprint_from_mixing_ratio, grid_cell_area_m2
from name_satellite.future.grids import (
    COARSE,
    COARSE_NX,
    COARSE_NY,
    FINE,
    MEDIUM,
    Box,
    box_offset,
    box_shape,
    global_centres,
    offset_from_centres,
)
from name_satellite.future.particle_ends import (
    combine_particle_ends,
    particle_ends_of_run,
    write_particle_ends,
)
from name_satellite.future.run_checks import (
    LEFT_DOMAIN,
    check_particles,
    check_runs_finished,
    check_same_settings,
    code_versions_of_run,
    month_days,
    run_max_age_hours,
    run_problems,
    run_settings_record,
)
from name_satellite.future.setup import SYNC_MINUTES, column_weights
from name_satellite.future.write_netcdf import write_new_file
from name_satellite.name_output import (
    drop_repeated_fate_records,
    output_file,
    read_fields,
    read_name_fate_file,
)
from name_satellite.processing import software_commit
from name_satellite.releases import MODELLED_LEVELS

END_DZ_M = 1000.0
END_TOP_M = 20000.0
N_END_HEIGHTS = int(END_TOP_M / END_DZ_M) + 1  # 20 bins of 1 km, then "left through the top"
# Changed whenever variables, their meaning or the global attributes change (docs/future/
# file-format.md, "Versions").
FILE_FORMAT_VERSION = "0.2"
# docs/decisions.md entries that shape these files (and D28 for runs with the "species" layout).
DECISIONS_APPLIED = "D19, D20, D21, D22, D24, D26, D27"
BITROUND_BITS = 10
ROUNDED = ("srr_fine", "srr_medium", "srr_coarse", "end_positions")


# ---------------------------------------------------------------------------------------------
# Reading a run
# ---------------------------------------------------------------------------------------------


def read_run(day_folder, allow_test=False, with_fields=True, across_dateline=False):
    """Everything ``process_day`` needs from one day's run folder (see the module docstring).

    ``with_fields=False`` skips the fields files (``future.trajectories`` needs only the rest).
    ``across_dateline=True`` accepts boxes that cross it (``future.training_footprints``); the
    month files and their readers (``footprint_file``) can't hold them.

    Raises:
        ValueError for a test run (unless ``allow_test``), a missing fields file, a run with NAME
        errors, or missing or impossible particle records (``run_checks``).
    """
    day_folder = Path(day_folder)
    info = json.loads((day_folder / "day.json").read_text())
    if info["options"]["test"] and not allow_test:
        raise ValueError(f"{day_folder} is a test run (1 h of travel); use --allow-test")
    problems = run_problems(day_folder)
    if problems:
        raise ValueError("; ".join(problems))
    day = pd.Timestamp(info["day"])
    # A part of a split day (future.setup.split_plan) has the day's observations and release
    # groups in the day folder, and its own release plan, grids and output.
    source_folder = Path(info["day_folders"][0]) if "part" in info else day_folder
    with xr.open_dataset(source_folder / f"obs_{info['site']}_{day:%Y%m%d}.nc") as f:
        obs = f.load()
    plan = pd.read_csv(day_folder / "release_plan.csv", dtype={"release_group": str},
                       parse_dates=["release_start", "release_end"])  # fmt: skip
    members = pd.read_csv(source_folder / "release_groups.csv", dtype=str)
    # Soundings dropped by future.setup (D27) have no releases: skip exactly those.
    dropped_file = source_folder / "dropped_soundings.csv"
    dropped = set()
    if dropped_file.exists():
        dropped = set(pd.read_csv(dropped_file, dtype={"sounding_id": str})["sounding_id"])
    ids = [str(s) for s in obs["sounding_id"].values]
    if set(ids) - dropped != set(members["sounding_id"]):
        raise ValueError(f"{day_folder}: release groups don't match the soundings not dropped")
    if "part" in info:  # only the soundings whose release groups are in this part
        members = members[members["release_group"].isin(set(plan["release_group"]))]
        dropped |= set(ids) - set(members["sounding_id"])
    obs = obs.isel(sounding_id=[i for i, s in enumerate(ids) if s not in dropped])
    boxes = pd.read_csv(day_folder / "grids.csv", dtype={"release_group": str})
    if not across_dateline and (boxes[["fine_east", "medium_east"]] > 180.0).any(axis=None):
        raise ValueError(f"{day_folder}: boxes across the dateline can't go in a month file")
    # Runs made before Options.layout existed used the "sources" layout.
    layout = info["options"].get("layout", "sources")
    species = None
    if layout == "species":
        species = pd.read_csv(day_folder / "species.csv", dtype=str)
        species = species.set_index("sounding_id")["species"]
    fields = {}
    for grid in [*boxes["fine_grid"], *boxes["medium_grid"], "HGridC"] if with_fields else []:
        files = list((day_folder / "output").glob(f"Fields_{grid}_C1_T1_*.txt*"))
        if len(files) != 1:
            raise ValueError(f"{day_folder}: expected one fields file for {grid}, found {files}")
        fields[grid] = read_fields(files[0], label="source" if layout == "sources" else "species")
    particles, z_units = read_name_fate_file(output_file(day_folder / "output", "Particles_C1.txt"))
    if z_units != "m agl":
        raise ValueError(f"Fate heights in {z_units}, expected m agl")
    # Repeated exit records lie at most one sync step apart (X20).
    particles = drop_repeated_fate_records(particles, max_gap_seconds=60.0 * SYNC_MINUTES)
    check_particles(particles, plan, run_max_age_hours(info["options"]), day_folder.name)
    return {"folder": day_folder, "info": info, "obs": obs, "plan": plan, "members": members,
            "boxes": boxes, "fields": fields, "particles": particles, "layout": layout,
            "species": species}  # fmt: skip


# ---------------------------------------------------------------------------------------------
# Per release
# ---------------------------------------------------------------------------------------------


def level_footprints(field, sources, release_seconds):
    """Footprints (level, lat, lon) of the given sources on one grid, (mol/mol)/(mol m-2 s-1)."""
    area = grid_cell_area_m2(field["lat"].values, field["lon"].values)
    return footprint_from_mixing_ratio(field.sel(source=sources).values, area, release_seconds)


def species_footprint(field, species, release_seconds):
    """Column footprint (lat, lon) of one sounding's species on one grid ("species" layout),
    (mol/mol)/(mol m-2 s-1). Its releases emitted the species at the sounding's weights (g/s),
    so the field is already Σ_j weight_j x level j's field at 1 g/s; the conversion is linear."""
    area = grid_cell_area_m2(field["lat"].values, field["lon"].values)
    return footprint_from_mixing_ratio(field.sel(species=species).values, area, release_seconds)


def end_position_fractions(particles):
    """Histogram of one release's end positions as fractions of its particles.

    Args:
        particles: fate records of one source (one per particle), with lon, lat, z (m agl),
            fate_code.

    Returns:
        Array (N_END_HEIGHTS, COARSE_NY, COARSE_NX) summing to 1: heights 0-20 km in 1 km bins,
        the last level = left through the top (fate code with bit 8); cells of the global 2.5°
        grid.
    """
    n = len(particles)
    if n == 0:
        raise ValueError("A release has no fate records")
    i = np.floor((particles["lon"].to_numpy() + 180.0) / COARSE.cell_deg).astype(int) % COARSE_NX
    j = np.clip(np.floor((particles["lat"].to_numpy() + 90.0) / COARSE.cell_deg).astype(int), 0,
                COARSE_NY - 1)  # fmt: skip
    k = np.clip(np.floor(particles["z"].to_numpy() / END_DZ_M).astype(int), 0, N_END_HEIGHTS - 2)
    left_top = (particles["fate_code"].to_numpy() & LEFT_DOMAIN) != 0
    k[left_top] = N_END_HEIGHTS - 1
    hist = np.zeros((N_END_HEIGHTS, COARSE_NY, COARSE_NX))
    np.add.at(hist, (k, j, i), 1.0 / n)
    return hist


def check_box(field, box, level):
    """The NAME grid of a box is the snapped box (shape and global offset)."""
    lat, lon = field["lat"].values, field["lon"].values
    if (len(lat), len(lon)) != box_shape(box, level.cell_deg):
        raise ValueError(f"{level.name} grid shape {(len(lat), len(lon))} differs from its box")
    if offset_from_centres(lat, lon, level.cell_deg) != box_offset(box, level.cell_deg):
        raise ValueError(f"{level.name} grid is not at its box's place in the global grid")


def in_block(values, level):
    """Values (..., ny, nx) zero-padded into the level's fixed block (..., n, n)."""
    n = level.block_cells
    out = np.zeros((*values.shape[:-2], n, n))
    out[..., : values.shape[-2], : values.shape[-1]] = values
    return out


# ---------------------------------------------------------------------------------------------
# One day
# ---------------------------------------------------------------------------------------------


def process_day(day_folder, allow_test=False):
    """Column footprints and end positions of every sounding of one day (xarray.Dataset).

    Raises:
        ValueError if IDs disagree, a group lacks levels 1..n, a grid is not at its box, or the
        particle accounting does not add up.
    """
    return process_run(read_run(day_folder, allow_test))


def process_run(run):
    """As ``process_day``, for a run already read (``read_run``)."""
    obs, plan, members, boxes = run["obs"], run["plan"], run["members"], run["boxes"]
    fields, particles = run["fields"], run["particles"]
    product = run["info"]["product"]
    n_levels = MODELLED_LEVELS[product]
    durations = (plan["release_start"] - plan["release_end"]).dt.total_seconds().unique()
    if len(durations) != 1:
        raise ValueError(f"Releases of different durations: {durations}")
    release_seconds = float(durations[0])
    max_age_hours = run_max_age_hours(run["info"]["options"])

    sounding_ids = [str(s) for s in obs["sounding_id"].values]
    group_of = members.set_index("sounding_id")["release_group"]
    if sorted(group_of.index) != sorted(sounding_ids):
        raise ValueError("release_groups.csv and the observation file have different soundings")
    if set(group_of) != set(boxes["release_group"]) or set(group_of) != set(plan["release_group"]):
        raise ValueError("Release groups differ between release_groups.csv, plan and grids.csv")
    weights = column_weights(obs, n_levels)
    by_species = run["layout"] == "species"
    if by_species and sorted(run["species"].index) != sorted(sounding_ids):
        raise ValueError("species.csv and the observation file have different soundings")
    particles["source_number"] = particles["source_number"].astype(int)
    by_source = dict(tuple(particles.groupby("source_number")))

    per_group = {}
    for row in boxes.to_dict("records"):
        releases = plan[plan["release_group"] == row["release_group"]].sort_values("level_number")
        if list(releases["level_number"]) != list(range(1, n_levels + 1)):
            raise ValueError(f"Group {row['release_group']} lacks levels 1..{n_levels}")
        sources = list(releases["source_name"])
        fine_box = Box(row["fine_west"], row["fine_east"], row["fine_south"], row["fine_north"])
        medium_box = Box(row["medium_west"], row["medium_east"], row["medium_south"],
                         row["medium_north"])  # fmt: skip
        check_box(fields[row["fine_grid"]], fine_box, FINE)
        check_box(fields[row["medium_grid"]], medium_box, MEDIUM)
        ends = []
        for source in sources:
            number = int(source.removeprefix("SourceID_"))
            if number not in by_source:
                raise ValueError(f"No fate records for {source}")
            ends.append(end_position_fractions(by_source[number]))
        ends = np.array(ends)
        if not np.allclose(ends.sum(axis=(1, 2, 3)), 1.0, rtol=0, atol=1e-9):
            raise ValueError(f"End positions of group {row['release_group']} do not sum to 1")
        first = releases.iloc[0]
        per_group[row["release_group"]] = {
            "grids": {"fine": row["fine_grid"], "medium": row["medium_grid"], "coarse": "HGridC"},
            "sources": sources,
            "ends": ends,
            "fine_box": fine_box,
            "medium_box": medium_box,
            "release": (
                float(first["lon"]),
                float(first["lat"]),
                first["release_start"],
                first["release_end"],
            ),
            "top_age": [by_source[int(s.removeprefix("SourceID_"))] for s in sources],
        }

    data = {name: [] for name in ("srr_fine", "srr_medium", "srr_coarse", "end_positions")}
    extra = {name: [] for name in ("fine_offset", "fine_shape", "medium_offset", "medium_shape",
                                   "release_lon", "release_lat", "release_time", "end_time",
                                   "top_exit_mean_age")}  # fmt: skip
    # "sources" layout: each group's level footprints, weighted per sounding below.
    if not by_species:
        for group in per_group.values():
            group["levels"] = {
                level: level_footprints(fields[grid], group["sources"], release_seconds)
                for level, grid in group["grids"].items()
            }

    for s, sounding in enumerate(sounding_ids):
        g = per_group[group_of[sounding]]
        w = weights[s]
        column = {}
        for level, grid in g["grids"].items():
            if by_species:  # NAME weighted the levels (the releases' strengths)
                column[level] = species_footprint(fields[grid], run["species"][sounding],
                                                  release_seconds)  # fmt: skip
            else:
                column[level] = np.tensordot(w, g["levels"][level], axes=1)
        data["srr_fine"].append(in_block(column["fine"], FINE))
        data["srr_medium"].append(in_block(column["medium"], MEDIUM))
        data["srr_coarse"].append(column["coarse"])
        ends = np.tensordot(w, g["ends"], axes=1)
        if not np.isclose(ends.sum(), w.sum(), rtol=1e-9, atol=0):
            raise ValueError(f"End positions of sounding {sounding} do not add up to its weight")
        data["end_positions"].append(ends)
        extra["fine_offset"].append(box_offset(g["fine_box"], FINE.cell_deg))
        extra["fine_shape"].append(box_shape(g["fine_box"], FINE.cell_deg))
        extra["medium_offset"].append(box_offset(g["medium_box"], MEDIUM.cell_deg))
        extra["medium_shape"].append(box_shape(g["medium_box"], MEDIUM.cell_deg))
        lon, lat, start, end = g["release"]
        extra["release_lon"].append(lon)
        extra["release_lat"].append(lat)
        extra["release_time"].append(start)
        extra["end_time"].append(end - pd.Timedelta(hours=max_age_hours))
        # Mean travel time of the particles that left through the top, weighted as the column.
        top_weight = top_age = 0.0
        for level, records in enumerate(g["top_age"]):
            top = records[(records["fate_code"].to_numpy() & LEFT_DOMAIN) != 0]
            top_weight += w[level] * len(top) / len(records)
            top_age += w[level] * top["age_hours"].sum() / len(records)
        extra["top_exit_mean_age"].append(top_age / top_weight if top_weight > 0 else np.nan)

    fine_lat, fine_lon = global_centres(FINE.cell_deg)
    medium_lat, medium_lon = global_centres(MEDIUM.cell_deg)
    coarse_lat, coarse_lon = global_centres(COARSE.cell_deg)
    heights = np.append(np.arange(END_DZ_M / 2, END_TOP_M, END_DZ_M), np.nan)
    s_dim = "sounding_id"
    return xr.Dataset(
        {
            "srr_fine": ((s_dim, "fine_y", "fine_x"), np.array(data["srr_fine"])),
            "fine_offset": ((s_dim, "yx"), np.array(extra["fine_offset"], dtype="int32")),
            "fine_shape": ((s_dim, "yx"), np.array(extra["fine_shape"], dtype="int32")),
            "srr_medium": ((s_dim, "medium_y", "medium_x"), np.array(data["srr_medium"])),
            "medium_offset": ((s_dim, "yx"), np.array(extra["medium_offset"], dtype="int32")),
            "medium_shape": ((s_dim, "yx"), np.array(extra["medium_shape"], dtype="int32")),
            "srr_coarse": ((s_dim, "coarse_lat", "coarse_lon"), np.array(data["srr_coarse"])),
            "end_positions": (
                (s_dim, "end_height", "coarse_lat", "coarse_lon"),
                np.array(data["end_positions"]),
            ),
            "column_weight": ((s_dim, "release_level"), weights),
            "release_group": (s_dim, np.array([group_of[s] for s in sounding_ids])),
            "time": (s_dim, obs["time"].values),
            "lat": (s_dim, obs["lat"].values.astype(float)),
            "lon": (s_dim, obs["lon"].values.astype(float)),
            "release_lon": (s_dim, np.array(extra["release_lon"])),
            "release_lat": (s_dim, np.array(extra["release_lat"])),
            "release_time": (s_dim, pd.to_datetime(extra["release_time"]).values),
            "end_time": (s_dim, pd.to_datetime(extra["end_time"]).values),
            "top_exit_mean_age": (s_dim, np.array(extra["top_exit_mean_age"])),
        },
        coords={
            s_dim: np.array(sounding_ids),
            "release_level": np.arange(1, n_levels + 1),
            "fine_lat_global": ("fine_lat_global", fine_lat),
            "fine_lon_global": ("fine_lon_global", fine_lon),
            "medium_lat_global": ("medium_lat_global", medium_lat),
            "medium_lon_global": ("medium_lon_global", medium_lon),
            "coarse_lat": coarse_lat,
            "coarse_lon": coarse_lon,
            "end_height": heights,
        },
        attrs={"max_age_hours": max_age_hours, "options": json.dumps(run["info"]["options"])},
    )


# ---------------------------------------------------------------------------------------------
# A month, the file
# ---------------------------------------------------------------------------------------------


def process_month(month_folder, days=None, allow_test=False):
    """Every day prepared in the month folder, or only ``days`` ("YYYYMMDD"): one Dataset of
    footprints, sorted by time and sounding ID, and one of particle ends (``particle_ends``).

    Raises:
        ValueError if a day's run is missing, unfinished or unsound, the days were run with
        different settings, or a sounding is in two days (``run_checks``).
    """
    month_folder = Path(month_folder)
    chosen, complete, not_run = month_days(month_folder, days)
    check_runs_finished(month_folder, chosen)

    footprints, ends, settings, versions = [], [], {}, {}
    for day in chosen:
        run = read_run(month_folder / day, allow_test)
        settings[day] = run_settings_record(run["folder"], run["info"], run["plan"])
        versions[day] = code_versions_of_run(run["folder"], run["info"])
        check_same_settings(settings)  # after every day, so that a mismatch shows early
        footprints.append(process_run(run))
        ends.append(particle_ends_of_run(run))

    ds = xr.concat(footprints, dim="sounding_id", data_vars="minimal", coords="minimal",
                   compat="override", combine_attrs="override")  # fmt: skip
    ids = pd.Index(ds["sounding_id"].values.astype(str))
    if ids.has_duplicates:
        raise ValueError(f"Soundings in two days: {list(ids[ids.duplicated()][:5])}")
    order = np.lexsort((ids.to_numpy(dtype=str), ds["time"].values))
    ds = ds.isel(sounding_id=order)
    ds.attrs = month_attributes(settings[chosen[0]], versions, chosen, complete, not_run) | {
        "max_age_hours": ds.attrs["max_age_hours"],
        "options": ds.attrs["options"],
    }
    return ds, combine_particle_ends(ends)


def month_attributes(settings, versions, days, complete, not_run):
    """Global attributes that say what the file holds and how its runs were made.

    settings: the days' common ``run_checks.run_settings_record``; versions: {day: (commit that
    prepared it, commit that wrote its NAME input)}; the rest from ``run_checks.month_days``.
    """
    prepared_with = sorted({v[0] for v in versions.values()})
    input_with = sorted({v[1] for v in versions.values()})
    # netCDF attributes cannot be True/False.
    settings = {k: str(v) if isinstance(v, bool) else v for k, v in settings.items()}
    return {
        **settings,
        "file_format_version": FILE_FORMAT_VERSION,
        "decisions_applied": DECISIONS_APPLIED
        + (", D28" if settings["release_layout"] == "species" else ""),
        "complete_month": "yes" if complete else "no",
        "days": ", ".join(days),
        "days_without_runs": ", ".join(f"{d} ({why})" for d, why in not_run.items()) or "none",
        "code_prepared_runs": ", ".join(prepared_with),
        "code_wrote_name_input": ", ".join(input_with),
        "software": "name-satellite",
        "software_commit": software_commit(),
    }


def output_paths(month_folder, out_folder, days=None):
    """(footprint file, particle-end file) for the days asked for; see the module docstring.

    Raises:
        FileExistsError if either exists.
    """
    chosen, complete, _ = month_days(month_folder, days)
    stem = Path(month_folder).name
    if not complete:
        # Up to three days by name; more by first, last and number.
        label = "-".join(chosen) if len(chosen) <= 3 else f"{chosen[0]}-to-{chosen[-1]}"
        stem += f"_subset-{label}" + (f"-{len(chosen)}days" if len(chosen) > 3 else "")
    paths = Path(out_folder) / f"{stem}.nc", Path(out_folder) / f"{stem}_particle_ends.nc"
    for path in paths:
        if path.exists():
            raise FileExistsError(f"{path} already exists; choose a new folder")
    return paths


ATTRIBUTES = {
    "srr_fine": ("Column footprint on the sounding's 0.1° box (fixed block, zero-padded; see "
                 "fine_offset, fine_shape)", "(mol/mol) / (mol m-2 s-1)"),
    "srr_medium": ("Column footprint on the sounding's 0.5° box (fixed block, zero-padded; see "
                   "medium_offset, medium_shape)", "(mol/mol) / (mol m-2 s-1)"),
    "srr_coarse": ("Column footprint on the global 2.5° grid", "(mol/mol) / (mol m-2 s-1)"),
    "fine_offset": ("Global 0.1° index (lat, lon) of the block's first cell", "1"),
    "fine_shape": ("Cells (lat, lon) of the block that belong to the box", "1"),
    "medium_offset": ("Global 0.5° index (lat, lon) of the block's first cell", "1"),
    "medium_shape": ("Cells (lat, lon) of the block that belong to the box", "1"),
    "end_positions": ("Column-weighted fraction of particles ending in each 2.5° x 1 km bin "
                      "(last height: left through the 20 km top); sums to the column weight",
                      "1"),
    "column_weight": ("Pressure weight x averaging kernel per modelled level", "1"),
    "end_time": ("Time at which particles reached the maximum travel time", ""),
    "top_exit_mean_age": ("Mean travel time of particles leaving through the top", "hours"),
}  # fmt: skip


def write_file(ds, path):
    """Write the footprint file (float32, BitRound 10 bits, zlib 4 + shuffle, one sounding a chunk).

    It is written under a temporary name, read back and compared, then renamed
    (``write_netcdf.write_new_file``); an existing file is never overwritten.
    """
    ds = ds.copy()
    for name, (long_name, units) in ATTRIBUTES.items():
        ds[name].attrs.update(long_name=long_name, **({"units": units} if units else {}))
    ds.attrs.update(
        title="NAME column footprints on nested grids (future method; draft)",
        layout="docs/future/file-format.md (name-satellite)",
        created=pd.Timestamp.now(tz="UTC").isoformat(timespec="seconds"),
    )
    encoding = {}
    for name in ROUNDED:
        encoding[name] = {"dtype": "float32", "zlib": True, "complevel": 4, "shuffle": True,
                          "chunksizes": (1, *ds[name].shape[1:]), "quantize_mode": "BitRound",
                          "significant_digits": BITROUND_BITS}  # fmt: skip
    for name in ds.data_vars:
        if name not in encoding and ds[name].dtype.kind == "f":
            encoding[name] = {"dtype": "float64", "zlib": True}
    # BitRound changes a value by at most 2**-(bits + 1) of itself; the margin is for float32.
    tolerance = dict.fromkeys(ROUNDED, 1.01 * 2.0 ** -(BITROUND_BITS + 1))
    return write_new_file(ds, path, encoding, tolerance)


if __name__ == "__main__":
    arguments = [a for a in sys.argv[1:] if not a.startswith("--")]
    chosen = [a.removeprefix("--days=") for a in sys.argv[1:] if a.startswith("--days=")]
    chosen = chosen[0].split(",") if chosen else None
    month_folder, out_folder = Path(arguments[0]), Path(arguments[1])
    footprint_path, ends_path = output_paths(month_folder, out_folder, chosen)
    footprints, ends = process_month(month_folder, chosen, "--allow-test" in sys.argv[1:])
    write_file(footprints, footprint_path)
    write_particle_ends(ends, ends_path, footprints.attrs)
    print(f"Wrote {footprint_path}: {footprints.sizes['sounding_id']} soundings")
    print(f"Wrote {ends_path}: {ends.sizes['particle']} particles")
