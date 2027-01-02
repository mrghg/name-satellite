"""Prepare future-method NAME runs for a list of places around the globe (GATES training samples).

Where this sits
---------------
    list of places (CSV: where and when)  ->  **future.training**: per date, observation file +
    surface-pressure run + main job  ->  on LOTUS2: met restore -> surface-pressure run -> main job
    (as ``future.setup``, which does everything after the table of soundings)
    ->  ``future.training_footprints``

GATES (Fillola et al., GMD 19, 1893, 2026) is a machine-learning emulator of NAME footprints. Its
training samples are 10-day back-runs from places spread around the globe, one NAME run a date, with
every level's footprint kept (layout "sources"), so that any satellite's column can be made from
them. The places on one date are at least 500 km apart, so each has its own releases.

Two kinds of place:

* **GOSAT soundings** (kind "gosat", "glint"): the real sounding at that position and time, from the
  Level-2 file.
* **Made-up soundings** (kind "land"), where GOSAT has none. They need pressure levels to release
  from: the levels, pressure weights and averaging kernel of the nearest good GOSAT sounding of
  the date, with the pressures scaled to the ERA5 surface pressure at the place. They have no XCH4.
  As for every sounding, the levels are then scaled to NAME's own surface pressure (D19).

Boxes may cross the dateline (``Options.across_dateline``). ``future.training_footprints`` turns the
finished runs into footprints of every level; ``future.processing`` (column footprints, month files)
refuses boxes across the dateline.

Command line
------------
::

    uv run python -m name_satellite.future.training PLACES.csv WORK YYYY-MM-DD[,...] [--test]
        [--threads=T]

PLACES.csv has the columns date, kind, lat, lon (degrees), time (UTC); others (role, region, ...)
are carried to ``places.csv``. Each date's run goes in ``WORK/YYYYMMDD/``, with ``places.csv``
(sounding ID of every place) beside the files of ``future.setup``; submit with ``WORK/submit.sh``.
``--test``: 1 hour of travel, debug queue. ``--threads``: default ``future.setup.THREADS``.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from name_satellite.domains import SITES
from name_satellite.future.setup import THREADS, Options, prepare_run
from name_satellite.l2_files import download_l2
from name_satellite.lotus import write_met_restore_job
from name_satellite.observations import (
    bad_pressure_mask,
    level_order_mask,
    quality_mask,
    read_l2,
    select,
)
from name_satellite.prepare import L2_CACHE, MET_ROOT

PRODUCT = "GOSAT-1 v10.0"
SITE = "GATES-TRAINING"
ERA5 = Path("/badc/ecmwf-era5/data")
GRAVITY = 9.80665  # m s-2
R_DRY = 287.05  # gas constant of dry air, J kg-1 K-1
LAPSE_RATE = 0.0065  # K m-1, standard atmosphere
MATCH_DEGREES = 0.002  # the list's positions are rounded to 0.001 degrees
EARTH_RADIUS_KM = 6371.0


def distance_km(lat, lon, lats, lons):
    """Great-circle distance (km) from one point to each of an array of points (degrees)."""
    a, b = np.radians(lat), np.radians(np.asarray(lats, dtype=float))
    dlon = np.radians(np.asarray(lons, dtype=float) - lon)
    cosine = np.sin(a) * np.sin(b) + np.cos(a) * np.cos(b) * np.cos(dlon)
    return EARTH_RADIUS_KM * np.arccos(np.clip(cosine, -1.0, 1.0))


def surface_pressure_from_sea_level(sea_level_pa, temperature_k, height_m):
    """Surface pressure (Pa) from sea-level pressure (Pa), 2 m temperature (K) and height (m).

    Hydrostatic, with the mean temperature of a standard-lapse-rate layer below the surface.
    """
    mean_temperature = temperature_k + LAPSE_RATE * height_m / 2.0
    return sea_level_pa * np.exp(-GRAVITY * height_m / (R_DRY * mean_temperature))


def era5_surface_pressure_hpa(lat, lon, time):
    """ERA5 surface pressure (hPa) at the nearest 0.25° point and hour.

    The CEDA archive has no surface-pressure field, so it comes from the sea-level pressure, 2 m
    temperature and ERA5's own terrain height. Only the first guess of a made-up sounding's levels.
    """
    hour = pd.Timestamp(time).round("h")
    folder = ERA5 / "oper" / "an_sfc" / f"{hour:%Y/%m/%d}"
    files = {
        "msl": folder / f"ecmwf-era5_oper_an_sfc_{hour:%Y%m%d%H}00.msl.nc",
        "2t": folder / f"ecmwf-era5_oper_an_sfc_{hour:%Y%m%d%H}00.2t.nc",
        "z": ERA5 / "invariants" / "ecmwf-era5_oper_an_sfc_200001010000.z.inv.nc",
    }
    value = {}
    for name, path in files.items():
        with xr.open_dataset(path) as f:
            field = next(f[v] for v in f.data_vars if {"latitude", "longitude"} <= set(f[v].dims))
            point = field.sel(latitude=lat, longitude=lon % 360.0, method="nearest")
            value[name] = float(point.values.squeeze())
    height = value["z"] / GRAVITY  # geopotential (m2 s-2) to height
    return surface_pressure_from_sea_level(value["msl"], value["2t"], height) / 100.0


def match_sounding(soundings, place):
    """Index of the good GOSAT sounding at a place of the list (within MATCH_DEGREES and 60 s).

    GOSAT sometimes measures the same spot twice within a minute: the lower sounding ID is taken.

    Raises:
        ValueError if there is none.
    """
    seconds = np.abs((pd.to_datetime(soundings["time"].values) - place.time).total_seconds())
    near = (
        (np.abs(soundings["latitude"].values - place.lat) <= MATCH_DEGREES)
        & (np.abs(soundings["longitude"].values - place.lon) <= MATCH_DEGREES)
        & (seconds <= 60)
    )
    found = np.flatnonzero(near)
    if len(found) == 0:
        raise ValueError(f"No good sounding at {place.lat}, {place.lon}, {place.time}")
    return int(min(found, key=lambda k: str(soundings["sounding_id"].values[k])))


def made_up_sounding(soundings, place, sounding_id, surface_hpa):
    """A one-entry sounding table for a place with no GOSAT sounding (module docstring).

    Args:
        soundings: the date's good GOSAT soundings (``observations.read_l2`` layout).
        place: a row of the list (``lat``, ``lon``, ``time``).
        surface_hpa: surface pressure at the place (hPa).
    """
    distance = distance_km(place.lat, place.lon, soundings["latitude"], soundings["longitude"])
    new = soundings.isel(sounding=[int(np.argmin(distance))]).copy(deep=True)
    levels = new["pressure_levels"].values
    new["pressure_levels"] = (("sounding", "level"), levels * (surface_hpa / levels[0, 0]))
    for name, value in {
        "sounding_id": sounding_id,
        "exposure_id": sounding_id,
        "time": np.datetime64(place.time.floor("s"), "ns"),
        "latitude": place.lat,
        "longitude": place.lon,
        "xch4": np.nan,
        "xch4_uncertainty": np.nan,
        "retr_flag": 0,
    }.items():
        new[name] = ("sounding", np.array([value]))
    return new


def training_table(places, soundings, surface_pressure=era5_surface_pressure_hpa):
    """The sounding table of one date's places, in time order.

    Args:
        places: one date's rows of the list (``kind``, ``lat``, ``lon``, ``time``).
        soundings: the date's good GOSAT soundings.
        surface_pressure: function (lat, lon, time) -> hPa, for the made-up soundings.

    Returns:
        (table, places): the table (``observations.read_l2`` layout) and the places in the same
        order with their ``sounding_id``.
    """
    entries, ids = [], []
    for number, place in enumerate(places.itertuples(), start=1):
        if place.kind in ("gosat", "glint"):
            entry = soundings.isel(sounding=[match_sounding(soundings, place)])
        elif place.kind == "land":
            sounding_id = f"MADEUP-{place.time:%Y%m%d}-{number:02d}"
            surface = surface_pressure(place.lat, place.lon, place.time)
            entry = made_up_sounding(soundings, place, sounding_id, surface)
        else:
            raise ValueError(f"Unknown kind of place {place.kind!r}")
        entries.append(entry)
        ids.append(str(entry["sounding_id"].values[0]))
    table = xr.concat(entries, dim="sounding")
    table.attrs = dict(soundings.attrs)
    table.attrs["made_up_soundings"] = "IDs MADEUP-*: levels of the nearest sounding, no XCH4"
    order = np.argsort(table["time"].values, kind="stable")
    return table.isel(sounding=order), places.assign(sounding_id=ids).iloc[order]


def prepare_date(places, day, work, options):
    """One date's run (``future.setup.prepare_run``); returns its row for ``summary.csv``."""
    soundings = read_l2(download_l2(PRODUCT, day, L2_CACHE))
    good = quality_mask(soundings) & bad_pressure_mask(soundings) & level_order_mask(soundings)
    table, places = training_table(places, select(soundings, good))
    row = {"day": f"{day:%Y-%m-%d}", "soundings": table.sizes["sounding"]}
    row.update(prepare_run(PRODUCT, SITES[SITE], day, table, work, options))
    places.to_csv(work / f"{day:%Y%m%d}" / "places.csv", index=False)
    return row


def main(places_file, work, dates, test=False, threads=THREADS):
    """Prepare the runs of ``dates``, one met-restore job per date, and ``submit.sh``."""
    work = Path(work)
    if work.exists():
        raise SystemExit(f"{work} already exists; choose a new folder")
    work.mkdir(parents=True)
    places = pd.read_csv(places_file, parse_dates=["time"], dtype={"date": str})
    options = Options(layout="sources", across_dateline=True, test=test, threads=threads)
    rows = []
    lines = ["#!/bin/bash", "# Per date: met restore, surface-pressure run, main run (afterok).",
             "set -e", f"cd {work}"]  # fmt: skip
    for date in dates:
        chosen = places[places["date"] == date]
        days = chosen["time"].dt.normalize().unique()
        if len(days) != 1:
            raise ValueError(f"{date}: places on {len(days)} days (expected one)")
        day = pd.Timestamp(days[0])
        row = prepare_date(chosen, day, work, options)
        rows.append(row)
        folder = f"{day:%Y%m%d}"
        write_met_restore_job(work / folder / "restore_met.sbatch", work / folder,
                              row["met_version"], row["met_start"], row["met_end"],
                              MET_ROOT / row["met_version"], time="12:00:00")  # fmt: skip
        lines += [
            f"restore=$(sbatch --parsable {folder}/restore_met.sbatch)",
            "ps=$(sbatch --parsable --dependency=afterok:$restore "
            f"{folder}/surface_pressure/job.sbatch)",
            f"main=$(sbatch --parsable --dependency=afterok:$ps {folder}/job.sbatch)",
            f'echo "{folder}: met restore $restore, surface pressure $ps, main $main"',
        ]
    (work / "submit.sh").write_text("\n".join(lines) + "\n")
    summary = pd.DataFrame(rows)
    summary.to_csv(work / "summary.csv", index=False)
    print(summary.to_string(index=False))
    print(f"Prepared in {work}; submit with: bash submit.sh")


if __name__ == "__main__":
    arguments = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(arguments) != 3:
        raise SystemExit(__doc__.split("::")[1].split("PLACES.csv has")[0])
    threads = [int(a.split("=")[1]) for a in sys.argv[1:] if a.startswith("--threads=")]
    main(arguments[0], arguments[1], arguments[2].split(","), test="--test" in sys.argv,
         threads=threads[0] if threads else THREADS)  # fmt: skip
