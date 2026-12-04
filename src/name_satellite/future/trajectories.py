"""Future-method trajectories: NAME's hourly particle positions -> one netCDF file a month.

Where this sits (docs/future/trajectories.md)
---------------------------------------------
    ``future.setup`` with ``Options.trajectory_particles_per_release`` = k -> NAME on LOTUS2
    (``Trajectories_C1.txt`` beside the fields and fate files) -> **future.trajectories** ->
    whoever looks at the tracks. The footprints come from the same runs (``future.processing``);
    this module only adds the tracks.

What a run gives: the position of the first k particles of every release (k per release, the
same on every level), every ``trajectory_interval_hours`` (counted back from the run's latest
release start), until the particle stops (maximum travel time, or left through the 20 km top).
NAME follows every particle; only the positions written are a subset.

Per run (``trajectories_of_run``):

1. Inputs, matched by ID: the run's release plan (source name -> release group and level),
   ``release_groups.csv`` and the observation file (soundings, their groups and column weights;
   ``future.processing.read_run``), the trajectory file (by source name and NAME's per-source
   particle index) and the patched NAME's fate records (by source number and particle index,
   repeats removed, X20).
2. One track per sampled particle: ``trajectory`` = (level - 1) x k + (particle index - 1), so
   a release group has n_levels x k tracks. ``step`` s is s intervals before the group's first
   output time (the first of the run's output times at or before its release end; the output
   times count back from the latest release start, NAME's sync times, so they are not whole UTC
   hours: ``step_time``), up to the maximum travel time.
   Positions are NaN where NAME wrote none (the particle had stopped).
3. NAME keeps a particle that reached the maximum travel time in its output, frozen at that age,
   until the end of that sync step (dev/notes/name-behaviour.md); such records (age >= the
   maximum) are dropped. The stopping point itself is ``end_*``, from the fate records.
4. Weights: a track of level j stands for column_weight[s, j] / k of sounding s's column (s in
   the track's release group); its share of the footprint or boundary term is that weight.

``trajectories_of_month`` assembles the days; ``write_file`` writes float32, zlib 4 + shuffle,
one release group a chunk.

Command line::

    uv run python -m name_satellite.future.trajectories MONTH_FOLDER OUT_FOLDER
        [--days=YYYYMMDD,...] [--allow-test]
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from name_satellite.future.processing import read_run
from name_satellite.future.setup import MAX_AGE_HOURS, column_weights, trajectory_time_grid
from name_satellite.processing import software_commit
from name_satellite.releases import MODELLED_LEVELS

TRAJECTORY_FILE = "Trajectories_C1.txt"
TIME_FORMAT = "%d/%m/%Y %H:%M:%S UTC"


# ---------------------------------------------------------------------------------------------
# Reading NAME's file
# ---------------------------------------------------------------------------------------------


def read_trajectory_file(path):
    """Read NAME's particle positions on a time grid (``Trajectories_C1.txt``).

    The file has a header, then a column-heading line starting ``Puff?``, then one line per
    particle and output time: ``Puff?, PP Index, Source Index, Source, Release Time, Time,
    Travel Time`` (seconds), ``X (Lat-Long), Y (Lat-Long), Z (m agl)``, then turbulent velocities
    and puff spreads (not kept) (dev/notes/name-behaviour.md).

    Args:
        path: the file.

    Returns:
        DataFrame: ``source_name``, ``particle_index`` (NAME's per-source number, from 1),
        ``release_time`` (when the particle was released, UTC), ``time`` (the output time NAME
        labels the line with, UTC), ``age_hours``, ``lon``, ``lat`` (degrees), ``height`` (m above
        the model ground).

    Raises:
        ValueError if the heading is missing, a needed column is missing, the height is not in
        m agl, or a line is a puff.
    """
    with open(path) as f:
        heading = next((i for i, line in enumerate(f) if line.lstrip().startswith("Puff?")), None)
    if heading is None:
        raise ValueError(f"{path}: no column-heading line (starting 'Puff?')")
    columns = {"Puff?": "puff", "PP Index": "particle_index", "Source": "source_name",
               "Release Time": "release_time", "Time": "time", "Travel Time": "age_seconds",
               "X (Lat-Long)": "lon", "Y (Lat-Long)": "lat", "Z (m agl)": "height"}  # fmt: skip
    # Text columns as categories: a day has ~14 million lines but only ~250 output times, ~1,000
    # sources and a few thousand release times, so each distinct string is parsed once.
    raw = pd.read_csv(
        path, skiprows=heading, skipinitialspace=True, usecols=lambda c: c.strip() in columns,
        dtype={"Puff?": "category", "Source": "category", "Time": "category",
               "Release Time": "category"},
    )  # fmt: skip
    raw.columns = [columns[c.strip()] for c in raw.columns]
    missing = set(columns.values()) - set(raw.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)} (height must be in m agl)")
    if set(raw["puff"].cat.categories.str.strip()) != {"N"}:
        raise ValueError(f"{path}: puff records found; expected particles only")
    raw["source_name"] = raw["source_name"].cat.rename_categories(
        raw["source_name"].cat.categories.str.strip()
    )
    times = pd.to_datetime(raw["time"].cat.categories.str.strip(), format=TIME_FORMAT)
    released = pd.to_datetime(raw["release_time"].cat.categories.str.strip(), format=TIME_FORMAT)
    return pd.DataFrame({
        "source_name": raw["source_name"].astype(str),
        "particle_index": raw["particle_index"].astype(int),
        "release_time": released[raw["release_time"].cat.codes.to_numpy()],
        "time": times[raw["time"].cat.codes.to_numpy()],
        "age_hours": raw["age_seconds"].astype(float) / 3600.0,
        "lon": raw["lon"].astype(float),
        "lat": raw["lat"].astype(float),
        "height": raw["height"].astype(float),
    })  # fmt: skip


# ---------------------------------------------------------------------------------------------
# One run
# ---------------------------------------------------------------------------------------------


def trajectories_of_run(run_folder, allow_test=False):
    """Tracks of the sampled particles of one run (a day, or a part of one): xarray.Dataset.

    See the module docstring for the layout. Dimensions: ``release_group``, ``trajectory``
    (n_levels x k), ``step`` (0 .. max travel time / interval), ``sounding_id``, ``level``.

    Raises:
        ValueError if the run wrote no trajectories, IDs disagree, a record falls off the group's
        time grid, is not at the time it is labelled with, or is repeated, or a sampled particle
        lacks its fate record.
    """
    run_folder = Path(run_folder)
    run = read_run(run_folder, allow_test, with_fields=False)
    info, obs, plan, members = run["info"], run["obs"], run["plan"], run["members"]
    options = info["options"]
    k = options.get("trajectory_particles_per_release")
    if k is None:
        raise ValueError(f"{run_folder}: the run wrote no trajectories")
    interval = pd.Timedelta(hours=options["trajectory_interval_hours"])
    max_age_hours = 1 if options["test"] else MAX_AGE_HOURS
    n_levels = MODELLED_LEVELS[info["product"]]
    n_steps = int(pd.Timedelta(hours=max_age_hours) / interval) + 1

    # Release groups in plan order; each must have levels 1..n_levels released together.
    groups = list(dict.fromkeys(plan["release_group"]))
    group_number = {g: i for i, g in enumerate(groups)}
    by_group = plan.groupby("release_group", sort=False)
    for group, releases in by_group:
        if sorted(releases["level_number"]) != list(range(1, n_levels + 1)):
            raise ValueError(f"{run_folder}: group {group} lacks levels 1..{n_levels}")
        if (releases["release_end"] != releases["release_end"].iloc[0]).any():
            raise ValueError(f"{run_folder}: group {group}'s releases are not simultaneous")
    first = by_group.first()
    # The run's output times (future.setup.trajectory_time_grid): every interval back from t0.
    # Step 0 of a group: the first of them at or before its release end (every particle released).
    t0, _ = trajectory_time_grid(plan, max_age_hours, options["trajectory_interval_hours"])
    intervals_back = np.ceil((t0 - first["release_end"].reindex(groups)) / interval)
    step0 = t0 - intervals_back.astype(int) * interval

    # Positions, keyed by source name -> (group, level).
    positions = read_trajectory_file(run_folder / "output" / TRAJECTORY_FILE)
    release_of = plan.set_index("source_name")[["release_group", "level_number"]]
    unknown = set(positions["source_name"]) - set(release_of.index)
    if unknown:
        raise ValueError(f"{run_folder}: trajectory sources not in the plan: {sorted(unknown)[:5]}")
    positions = positions.join(release_of, on="source_name")
    if not positions["particle_index"].between(1, k).all():
        raise ValueError(f"{run_folder}: particle indices outside 1..{k}")
    # Frozen at the maximum travel time until the end of the sync step: not a position.
    positions = positions[positions["age_hours"] < max_age_hours - 1e-6]
    # NAME writes positions at its sync times but labels them with the grid time (see
    # future.setup.trajectory_time_grid): each position must be at its label, i.e. release time
    # minus travel time = label (1.5 s allows for the printed precision of the travel time).
    at = positions["release_time"] - pd.to_timedelta(positions["age_hours"], unit="h")
    off = (at - positions["time"]).dt.total_seconds().abs()
    if (off > 1.5).any():
        raise ValueError(f"{run_folder}: positions up to {off.max():.0f} s from their output "
                         "time (grid times not on NAME's sync times?)")  # fmt: skip
    g = positions["release_group"].map(group_number).to_numpy()
    steps = (step0.to_numpy()[g] - positions["time"].to_numpy()) / interval
    # Output times between a group's release end and start (some particles not yet released)
    # are not on its grid: drop them.
    keep = steps >= 0
    positions, g, steps = positions[keep], g[keep], steps[keep]
    if not np.allclose(steps, np.round(steps)) or steps.max() >= n_steps:
        raise ValueError(f"{run_folder}: output times off the trajectory grid")
    steps = np.round(steps).astype(int)
    track = ((positions["level_number"] - 1) * k + positions["particle_index"] - 1).to_numpy()
    shape = (len(groups), n_levels * k, n_steps)
    flat = np.ravel_multi_index((g, track, steps), shape)
    if len(np.unique(flat)) != len(flat):
        raise ValueError(f"{run_folder}: a particle has two positions at one time")
    arrays = {}
    for name in ("lon", "lat", "height", "age_hours"):
        values = np.full(int(np.prod(shape)), np.nan)
        values[flat] = positions[name].to_numpy()
        arrays[name] = values.reshape(shape)

    # End points from the fate records (source number = n of SourceID_n in this run's plan).
    particles = run["particles"]
    particles = particles[particles["particle_index"] <= k].copy()
    particles["source_name"] = [f"SourceID_{int(n)}" for n in particles["source_number"]]
    particles = particles.join(release_of, on="source_name")
    if particles["release_group"].isna().any():
        raise ValueError(f"{run_folder}: fate records of sources not in the plan")
    end_g = particles["release_group"].map(group_number).to_numpy()
    end_track = ((particles["level_number"] - 1) * k + particles["particle_index"] - 1).to_numpy()
    end_flat = np.ravel_multi_index((end_g, end_track.astype(int)), shape[:2])
    if len(end_flat) != shape[0] * shape[1] or len(np.unique(end_flat)) != len(end_flat):
        raise ValueError(f"{run_folder}: expected one fate record per sampled particle, "
                         f"found {len(end_flat)} for {shape[0] * shape[1]}")  # fmt: skip
    ends = {}
    for name, column in (("end_lon", "lon"), ("end_lat", "lat"), ("end_height", "z"),
                         ("end_age_hours", "age_hours"), ("end_fate", "fate_code")):  # fmt: skip
        values = np.empty(shape[0] * shape[1], dtype=float if name != "end_fate" else int)
        values[end_flat] = particles[column].to_numpy()
        ends[name] = values.reshape(shape[:2])

    # Soundings: their release group and column weights (level j = release level j, D26).
    sounding_ids = [str(s) for s in obs["sounding_id"].values]
    group_of = members.set_index("sounding_id")["release_group"]
    weights = column_weights(obs, n_levels)
    step_hours = np.arange(n_steps) * interval / pd.Timedelta(hours=1)
    group_times = step0.to_numpy()[:, None] - np.arange(n_steps)[None, :] * interval
    pressure_pa = plan.set_index(["release_group", "level_number"])["z_pa"].unstack()  # noqa: PD010
    release_pressure = pressure_pa.reindex(groups).to_numpy() / 100.0

    track_dims = ("release_group", "trajectory", "step")
    return xr.Dataset(
        {
            "lon": (track_dims, arrays["lon"]),
            "lat": (track_dims, arrays["lat"]),
            "height": (track_dims, arrays["height"]),
            "age": (track_dims, arrays["age_hours"]),
            "step_time": (("release_group", "step"), group_times),
            "end_lon": (("release_group", "trajectory"), ends["end_lon"]),
            "end_lat": (("release_group", "trajectory"), ends["end_lat"]),
            "end_height": (("release_group", "trajectory"), ends["end_height"]),
            "end_age": (("release_group", "trajectory"), ends["end_age_hours"]),
            "end_fate": (("release_group", "trajectory"), ends["end_fate"]),
            "release_lon": ("release_group", first["lon"].reindex(groups).to_numpy()),
            "release_lat": ("release_group", first["lat"].reindex(groups).to_numpy()),
            "release_time": ("release_group", first["release_end"].reindex(groups).to_numpy()),
            "release_pressure": (("release_group", "level"), release_pressure),
            "sounding_release_group": ("sounding_id", group_of.reindex(sounding_ids).to_numpy()),
            "column_weight": (("sounding_id", "level"), weights),
            "sounding_time": ("sounding_id", obs["time"].values),
            "sounding_lat": ("sounding_id", obs["lat"].values),
            "sounding_lon": ("sounding_id", obs["lon"].values),
        },
        coords={
            "release_group": groups,
            "trajectory": np.arange(n_levels * k),
            "trajectory_level": ("trajectory", np.repeat(np.arange(1, n_levels + 1), k)),
            "trajectory_particle_index": ("trajectory", np.tile(np.arange(1, k + 1), n_levels)),
            "step": np.arange(n_steps),
            "hours_before_release": ("step", step_hours),
            "sounding_id": sounding_ids,
            "level": np.arange(1, n_levels + 1),
        },
        attrs={
            "particles_per_release": k,
            "max_travel_hours": max_age_hours,
            "interval_hours": options["trajectory_interval_hours"],
        },
    )


def trajectories_of_month(month_folder, days=None, allow_test=False):
    """Every day folder (YYYYMMDD) of the month, or only ``days``, joined along release groups
    and soundings."""
    folders = sorted(p for p in Path(month_folder).iterdir()
                     if p.is_dir() and p.name.isdigit() and len(p.name) == 8)  # fmt: skip
    if days is not None:
        folders = [p for p in folders if p.name in days]
    if not folders:
        raise ValueError(f"No day folders to process in {month_folder}")
    parts = [trajectories_of_run(f, allow_test) for f in folders]
    if len({json.dumps(p.attrs, sort_keys=True) for p in parts}) != 1:
        raise ValueError("Days with different trajectory settings")
    return xr.merge(parts, combine_attrs="override", join="outer")


# ---------------------------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------------------------

ATTRIBUTES = {
    "lon": ("Longitude of the particle", "degrees_east"),
    "lat": ("Latitude of the particle", "degrees_north"),
    "height": ("Height of the particle above the model ground", "m"),
    "age": ("Travel time of the particle (back in time from its release)", "hours"),
    "step_time": ("Time of each step (UTC), per release group", ""),
    "end_lon": ("Longitude where the particle stopped", "degrees_east"),
    "end_lat": ("Latitude where the particle stopped", "degrees_north"),
    "end_height": ("Height above the model ground where the particle stopped", "m"),
    "end_age": ("Travel time when the particle stopped", "hours"),
    "end_fate": ("Why it stopped: 8 = left through the 20 km top, 16 = maximum travel time, "
                 "24 = both", "1"),
    "release_pressure": ("Pressure at the centre of each level's release", "hPa"),
    "column_weight": ("Pressure weight x averaging kernel per modelled level; a track of level j "
                      "stands for column_weight / particles_per_release of the sounding's "
                      "column", "1"),
    "sounding_release_group": ("Release group whose tracks belong to the sounding", ""),
}  # fmt: skip
TRACK_VARIABLES = ("lon", "lat", "height", "age")


def write_file(ds, path):
    """Write the trajectories (float32, zlib 4 + shuffle, one release group a chunk)."""
    ds = ds.copy()
    for name, (long_name, units) in ATTRIBUTES.items():
        ds[name].attrs.update(long_name=long_name, **({"units": units} if units else {}))
    ds.attrs.update(
        title="NAME particle trajectories (future method; draft)",
        layout="docs/future/trajectories.md (name-satellite)",
        software="name-satellite",
        software_commit=software_commit(),
        created=pd.Timestamp.now(tz="UTC").isoformat(timespec="seconds"),
    )
    encoding = {}
    for name in TRACK_VARIABLES:
        encoding[name] = {"dtype": "float32", "zlib": True, "complevel": 4, "shuffle": True,
                          "chunksizes": (1, *ds[name].shape[1:])}  # fmt: skip
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    ds.to_netcdf(path, engine="netcdf4", format="NETCDF4", encoding=encoding)
    return path


if __name__ == "__main__":
    arguments = [a for a in sys.argv[1:] if not a.startswith("--")]
    chosen = [a.removeprefix("--days=") for a in sys.argv[1:] if a.startswith("--days=")]
    month_folder, out_folder = Path(arguments[0]), Path(arguments[1])
    dataset = trajectories_of_month(month_folder, chosen[0].split(",") if chosen else None,
                                    allow_test="--allow-test" in sys.argv[1:])  # fmt: skip
    path = write_file(dataset, out_folder / f"{month_folder.name}_trajectories.nc")
    print(f"Wrote {path}: {dataset.sizes['release_group']} release groups, "
          f"{dataset.sizes['trajectory']} tracks each")  # fmt: skip
