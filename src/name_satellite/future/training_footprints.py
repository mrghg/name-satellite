"""Footprints of every release level from a GATES training run, one file per date.

Where this sits
---------------
    ``future.training`` -> NAME on LOTUS2 -> **future.training_footprints** -> GATES training
    (layout of the files: docs/future/file-format.md, "Training footprints")

In: one date's run folder, layout "sources" (every level of every place released separately).
Out, in OUT_FOLDER, never over an existing file::

    <SITE>_<YYYYMMDD>_level_footprints.nc   footprints of each place and level, on three grids
    <SITE>_<YYYYMMDD>_particle_ends.nc      where every particle stopped (``particle_ends``)

How it differs from ``future.processing``, whose reading, checks and unit conversion it uses:

* **Levels are kept apart.** ``future.processing`` sums them to one column footprint per sounding
  with GOSAT's weights. Here the weights are stored beside the footprints, so that a column can be
  made later for any satellite: column = Σ_j weight_j x level j's footprint, where for GOSAT
  weight = ``pressure_weight`` x ``averaging_kernel``.
* **Boxes may cross the dateline.** Such a box starts west of 180° and continues past it: block
  column i is the global grid's column ``(offset + i) modulo (number of columns)``.
* **The places' descriptions are added** from ``places.csv``: training, validation or test; kind of
  place; region; and the weather classes' inputs.

Command line::

    uv run python -m name_satellite.future.training_footprints RUN_FOLDER OUT_FOLDER [--allow-test]
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from name_satellite.future.footprint_file import LEVELS as GRIDS
from name_satellite.future.grids import (
    COARSE,
    COARSE_NX,
    FINE,
    MEDIUM,
    ORIGIN_LAT,
    ORIGIN_LON,
    box_offset,
    box_shape,
    global_centres,
)
from name_satellite.future.particle_ends import particle_ends_of_run, write_particle_ends
from name_satellite.future.processing import (
    BITROUND_BITS,
    check_box,
    in_block,
    level_footprints,
    read_run,
)
from name_satellite.future.run_checks import (
    code_versions_of_run,
    run_max_age_hours,
    run_settings_record,
)
from name_satellite.future.setup import box_of
from name_satellite.future.write_netcdf import write_new_file
from name_satellite.processing import software_commit
from name_satellite.releases import MODELLED_LEVELS

# Changed whenever variables, their meaning or the global attributes change.
FILE_FORMAT_VERSION = "training-0.1"
FOOTPRINT_UNITS = "(mol/mol) / (mol m-2 s-1)"
FOOTPRINTS = ("srr_fine", "srr_medium", "srr_coarse")
# A date's boxes together agree with the global grid within about 0.1%; single boxes at mountain
# edges differ by up to 29% (docs/future/run-sizing.md). More than this over a whole date means
# that grids or places are mixed up.
MAX_TOTAL_DIFFERENCE = 0.05

ATTRIBUTES = {
    "srr_fine": ("Footprint of each release level on the place's 0.1° box (fixed block, "
                 "zero-padded; see fine_offset, fine_shape)", FOOTPRINT_UNITS),
    "srr_medium": ("Footprint of each release level on the place's 0.5° box (fixed block, "
                   "zero-padded; see medium_offset, medium_shape)", FOOTPRINT_UNITS),
    "srr_coarse": ("Footprint of each release level on the global 2.5° grid", FOOTPRINT_UNITS),
    "fine_offset": ("Global 0.1° index (lat, lon) of the block's first cell; longitude index "
                    "wraps at the dateline", "1"),
    "fine_shape": ("Cells (lat, lon) of the block that belong to the box", "1"),
    "medium_offset": ("Global 0.5° index (lat, lon) of the block's first cell; longitude index "
                      "wraps at the dateline", "1"),
    "medium_shape": ("Cells (lat, lon) of the block that belong to the box", "1"),
    "pressure_weight": ("GOSAT pressure weight of each release level (kind land: of the nearest "
                        "GOSAT sounding)", "1"),
    "averaging_kernel": ("GOSAT XCH4 averaging kernel at each release level (kind land: of the "
                         "nearest GOSAT sounding)", "1"),
    "release_pressure": ("Pressure at the middle of the release layer", "Pa"),
    "release_pressure_thickness": ("Thickness of the release layer", "Pa"),
    "surface_pressure": ("NAME's surface pressure at the place", "Pa"),
    "time": ("Time of the sounding (UTC)", None),
    "lat": ("Latitude of the place", "degrees_north"),
    "lon": ("Longitude of the place", "degrees_east"),
    "release_lat": ("Latitude of the releases", "degrees_north"),
    "release_lon": ("Longitude of the releases", "degrees_east"),
    "release_time": ("Start of the release, going backwards (the latest time)", None),
    "end_time": ("Time at which particles reached the maximum travel time", None),
    "role": ("Use in GATES: training, validation or test", None),
    "kind": ("gosat or glint: a GOSAT sounding; land: a place without one", None),
    "region": ("Region the place was chosen for", None),
    "wind_speed": ("ERA5 10 m wind speed, used to choose places", "m s-1"),
    "surface_heating": ("ERA5 surface minus 2 m air temperature, used to choose places", "K"),
    "terrain_roughness": ("ERA5 standard deviation of sub-grid terrain height, used to choose "
                          "places", "m"),
}  # fmt: skip


# ---------------------------------------------------------------------------------------------
# One run
# ---------------------------------------------------------------------------------------------


def read_places(run_folder, sounding_ids):
    """The run's ``places.csv`` in the order of ``sounding_ids``.

    Places without a run (dropped for their surface pressure, D27) are left out.

    Raises:
        ValueError if a sounding is not in the list, or is there twice.
    """
    places = pd.read_csv(Path(run_folder) / "places.csv", dtype={"sounding_id": str})
    if places["sounding_id"].duplicated().any():
        raise ValueError(f"{run_folder}: a sounding is twice in places.csv")
    places = places.set_index("sounding_id")
    missing = sorted(set(sounding_ids) - set(places.index))
    if missing:
        raise ValueError(f"{run_folder}: soundings not in places.csv: {missing[:5]}")
    return places.loc[sounding_ids]


def check_box_totals(boxes_total, coarse_total, name):
    """The boxes of all places together hold what the global grid has in the same area.

    Raises:
        ValueError if the totals differ by more than ``MAX_TOTAL_DIFFERENCE`` of the global grid's.
    """
    if not abs(boxes_total - coarse_total) <= MAX_TOTAL_DIFFERENCE * coarse_total:
        raise ValueError(f"The {name} boxes add up to {boxes_total:.4g}, but the global grid has "
                         f"{coarse_total:.4g} in the same area")  # fmt: skip


def coarse_inside_box(coarse, box):
    """Sum of global 2.5° footprints (..., lat, lon) over the cells a box covers (any dateline)."""
    (j0, i0), (ny, nx) = box_offset(box, COARSE.cell_deg), box_shape(box, COARSE.cell_deg)
    columns = np.arange(i0, i0 + nx) % COARSE_NX
    return coarse[..., j0 : j0 + ny, columns].sum()


def level_footprint_dataset(run, places):
    """Footprints of every place and level of one run.

    Args:
        run: ``processing.read_run(..., across_dateline=True)``, layout "sources".
        places: the soundings' rows of ``places.csv`` (``read_places``), in the same order.

    Returns:
        xarray.Dataset with dimensions sounding_id and release_level (ATTRIBUTES lists the
        variables and units), places in the observation file's order.

    Raises:
        ValueError for another layout, two soundings sharing releases, a place without all its
        levels, a grid that is not at its box, or boxes that don't add up to the global grid.
    """
    if run["layout"] != "sources":
        raise ValueError(f"Layout {run['layout']!r} has no footprints of single levels")
    obs, plan, fields = run["obs"], run["plan"], run["fields"]
    sounding_ids = [str(s) for s in obs["sounding_id"].values]
    group_of = run["members"].set_index("sounding_id")["release_group"]
    if sorted(group_of.index) != sorted(sounding_ids):
        raise ValueError("release_groups.csv and the observation file have different soundings")
    if group_of.duplicated().any():
        raise ValueError("Soundings share releases; training places must each have their own")
    boxes = run["boxes"].set_index("release_group")
    n_levels = MODELLED_LEVELS[run["info"]["product"]]
    durations = (plan["release_start"] - plan["release_end"]).dt.total_seconds().unique()
    if len(durations) != 1:
        raise ValueError(f"Releases of different durations: {durations}")
    release_seconds = float(durations[0])

    footprints = {name: [] for name in FOOTPRINTS}
    place_columns = {name: [] for name in ("fine_offset", "fine_shape", "medium_offset",
                                           "medium_shape", "release_lat", "release_lon",
                                           "release_time", "release_end")}  # fmt: skip
    level_columns = {"release_pressure": [], "release_pressure_thickness": []}
    boxes_total = {"fine": 0.0, "medium": 0.0}
    coarse_total = {"fine": 0.0, "medium": 0.0}
    for sounding in sounding_ids:
        group = group_of[sounding]
        releases = plan[plan["release_group"] == group].sort_values("level_number")
        if list(releases["level_number"]) != list(range(1, n_levels + 1)):
            raise ValueError(f"Place {sounding} lacks levels 1..{n_levels}")
        sources = list(releases["source_name"])
        coarse = level_footprints(fields["HGridC"], sources, release_seconds)
        footprints["srr_coarse"].append(coarse.astype("float32"))
        for grid in (FINE, MEDIUM):
            box = box_of(boxes.loc[group], grid.name)
            field = fields[boxes.loc[group, f"{grid.name}_grid"]]
            check_box(field, box, grid)
            values = level_footprints(field, sources, release_seconds)
            boxes_total[grid.name] += values.sum()
            coarse_total[grid.name] += coarse_inside_box(coarse, box)
            footprints[f"srr_{grid.name}"].append(in_block(values, grid).astype("float32"))
            place_columns[f"{grid.name}_offset"].append(box_offset(box, grid.cell_deg))
            place_columns[f"{grid.name}_shape"].append(box_shape(box, grid.cell_deg))
        first = releases.iloc[0]
        place_columns["release_lat"].append(float(first["lat"]))
        place_columns["release_lon"].append(float(first["lon"]))
        place_columns["release_time"].append(first["release_start"])
        place_columns["release_end"].append(first["release_end"])
        level_columns["release_pressure"].append(releases["z_pa"].to_numpy(dtype=float))
        level_columns["release_pressure_thickness"].append(releases["dz_pa"].to_numpy(dtype=float))
    for name in boxes_total:
        check_box_totals(boxes_total[name], coarse_total[name], name)

    max_age = pd.Timedelta(hours=run_max_age_hours(run["info"]["options"]))
    pressure = pd.read_csv(Path(run["folder"]) / "surface_pressure.csv", dtype={"sounding_id": str})
    pressure = pressure.set_index("sounding_id")["model_hpa"]
    place, level = "sounding_id", "release_level"
    by_level = (place, level)
    return xr.Dataset(
        {
            "srr_fine": ((*by_level, "fine_y", "fine_x"), np.array(footprints["srr_fine"])),
            "srr_medium": ((*by_level, "medium_y", "medium_x"), np.array(footprints["srr_medium"])),
            "srr_coarse": (
                (*by_level, "coarse_lat", "coarse_lon"),
                np.array(footprints["srr_coarse"]),
            ),
            **{
                name: ((place, "yx"), np.array(place_columns[name], dtype="int32"))
                for name in ("fine_offset", "fine_shape", "medium_offset", "medium_shape")
            },
            "pressure_weight": (by_level, obs["pressure_weights"].values[:, :n_levels]),
            "averaging_kernel": (by_level, obs["xch4_averaging_kernel"].values[:, :n_levels]),
            **{name: (by_level, np.array(values)) for name, values in level_columns.items()},
            "surface_pressure": (place, 100.0 * pressure.loc[sounding_ids].to_numpy(dtype=float)),
            "time": (place, obs["time"].values),
            "lat": (place, obs["lat"].values.astype(float)),
            "lon": (place, obs["lon"].values.astype(float)),
            "release_lat": (place, np.array(place_columns["release_lat"])),
            "release_lon": (place, np.array(place_columns["release_lon"])),
            "release_time": (place, pd.to_datetime(place_columns["release_time"]).values),
            "end_time": (place, (pd.to_datetime(place_columns["release_end"]) - max_age).values),
            "role": (place, places["role"].to_numpy(dtype=object)),
            "kind": (place, places["kind"].to_numpy(dtype=object)),
            "region": (place, places["region"].to_numpy(dtype=object)),
            "wind_speed": (place, places["wind"].to_numpy(dtype=float)),
            "surface_heating": (place, places["heat"].to_numpy(dtype=float)),
            "terrain_roughness": (place, places["sdor"].to_numpy(dtype=float)),
        },
        coords={
            place: np.array(sounding_ids, dtype=object),
            level: np.arange(1, n_levels + 1),
            "coarse_lat": global_centres(COARSE.cell_deg)[0],
            "coarse_lon": global_centres(COARSE.cell_deg)[1],
        },
    )


# ---------------------------------------------------------------------------------------------
# The files
# ---------------------------------------------------------------------------------------------


def run_attributes(run):
    """Global attributes: how the run was made and with which code."""
    settings = run_settings_record(run["folder"], run["info"], run["plan"])
    prepared_with, input_with = code_versions_of_run(run["folder"], run["info"])
    # netCDF attributes cannot be True/False.
    settings = {k: str(v) if isinstance(v, bool) else v for k, v in settings.items()}
    return {
        **settings,
        "file_format_version": FILE_FORMAT_VERSION,
        "day": run["info"]["day"],
        "options": json.dumps(run["info"]["options"]),
        "code_prepared_runs": prepared_with,
        "code_wrote_name_input": input_with,
        "software": "name-satellite",
        "software_commit": software_commit(),
    }


def write_level_footprints(ds, path, attributes):
    """Write the footprint file: float32 rounded to 10 significant bits, compressed, one place's
    levels per chunk. It is read back and compared (``write_netcdf.write_new_file``)."""
    ds = ds.copy()
    for name, (long_name, units) in ATTRIBUTES.items():
        ds[name].attrs = {"long_name": long_name, **({"units": units} if units else {})}
    ds.attrs = {
        "title": "NAME footprints of single release levels on nested grids (GATES training; draft)",
        "layout": "docs/future/file-format.md (name-satellite), Training footprints",
        "created": pd.Timestamp.now(tz="UTC").isoformat(timespec="seconds"),
        **attributes,
    }
    encoding = {}
    for name in FOOTPRINTS:
        encoding[name] = {"dtype": "float32", "zlib": True, "complevel": 4, "shuffle": True,
                          "chunksizes": (1, *ds[name].shape[1:]), "quantize_mode": "BitRound",
                          "significant_digits": BITROUND_BITS}  # fmt: skip
    # BitRound changes a value by at most 2**-(bits + 1) of itself; the margin is for float32.
    tolerance = dict.fromkeys(FOOTPRINTS, 1.01 * 2.0 ** -(BITROUND_BITS + 1))
    return write_new_file(ds, path, encoding, tolerance)


def process_date(run_folder, out_folder, allow_test=False):
    """Write one date's two files (module docstring); returns their paths.

    Raises:
        FileExistsError if either exists; ValueError as ``processing.read_run`` and
        ``level_footprint_dataset``.
    """
    run = read_run(run_folder, allow_test, across_dateline=True)
    day = pd.Timestamp(run["info"]["day"])
    stem = f"{run['info']['site']}_{day:%Y%m%d}"
    footprint_path = Path(out_folder) / f"{stem}_level_footprints.nc"
    ends_path = Path(out_folder) / f"{stem}_particle_ends.nc"
    for path in (footprint_path, ends_path):
        if path.exists():
            raise FileExistsError(f"{path} already exists; choose a new folder")
    sounding_ids = [str(s) for s in run["obs"]["sounding_id"].values]
    ds = level_footprint_dataset(run, read_places(run_folder, sounding_ids))
    attributes = run_attributes(run)
    write_level_footprints(ds, footprint_path, attributes)
    write_particle_ends(particle_ends_of_run(run), ends_path, attributes)
    return footprint_path, ends_path


# ---------------------------------------------------------------------------------------------
# Reading the files
# ---------------------------------------------------------------------------------------------


def place_footprint(ds, sounding_id, grid):
    """One place's footprints on one grid, cut to its box, with cell-centre coordinates.

    Args:
        ds: an open ``..._level_footprints.nc``.
        sounding_id: the place.
        grid: "fine" (0.1° box), "medium" (0.5° box) or "coarse" (global 2.5°).

    Returns:
        DataArray (release_level, lat, lon), (mol/mol) / (mol m-2 s-1). Longitudes increase
        steadily: in a box across the dateline they continue past 180°.
    """
    one = ds.sel(sounding_id=sounding_id)
    if grid == "coarse":
        return one["srr_coarse"].rename(coarse_lat="lat", coarse_lon="lon").load()
    cell = GRIDS[grid].cell_deg
    (j0, i0), (ny, nx) = one[f"{grid}_offset"].values, one[f"{grid}_shape"].values
    return xr.DataArray(
        one[f"srr_{grid}"].values[:, :ny, :nx],
        dims=("release_level", "lat", "lon"),
        coords={
            "release_level": ds["release_level"].values,
            "lat": ORIGIN_LAT + cell * (j0 + np.arange(ny) + 0.5),
            "lon": ORIGIN_LON + cell * (i0 + np.arange(nx) + 0.5),
        },
        attrs={"units": FOOTPRINT_UNITS},
    )


if __name__ == "__main__":
    arguments = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(arguments) != 2:
        raise SystemExit(__doc__.split("Command line::")[1])
    for path in process_date(arguments[0], arguments[1], "--allow-test" in sys.argv[1:]):
        print(f"Wrote {path} ({path.stat().st_size / 1e6:.0f} MB)")
