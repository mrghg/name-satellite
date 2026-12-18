"""Write improved-track column footprints in the LEGACY file layout (for now, EM27 sites; D31).

Where this sits (see docs/workflow.md)
--------------------------------------
    ``prepare`` -> NAME -> ``processing.process_day`` (one species' averaging kernel at a time)
    -> **this module** -> legacy-layout files read by the group's current inversion code

The group's inversion reads time-keyed legacy files: a footprint file per site and month (the
layout of ``legacy.legacy_pipeline.write_legacy_fp_file``, acrg 75793919) and daily
observation files (``acrg.satellite`` ``output``). The runs and footprints are the current
pipeline's (D13, D19-D24); only the layout is legacy. Differences from legacy files:

* footprints are stored without the legacy rounding (``rounding="none"``, X7 adopted);
* ``temperature`` is in kelvin as labelled (legacy wrote °C, X17);
* the release-point met is that of the sounding's release group (one per sounding here);
* particles leaving through the top, or still inside at the maximum travel time, are not in
  the legacy layout (it has the four side faces only), as in legacy files;
* one footprint file per species, because each species' averaging kernel weights the levels
  differently: ``<SITE>-<GAS>-column_<DOMAIN>_<YYYYMM>.nc``, e.g.
  ``EM27-WEY-XCH4-column_EUROPE_202505.nc``.

Command line::

    uv run python -m name_satellite.legacy_layout MONTH_FOLDER OUT_FOLDER [--species=ch4,co2,co]

MONTH_FOLDER is ``prepare``'s month folder; every day folder in it is processed (``processing``).
OUT_FOLDER gets ``footprints/`` (one file per species) and ``obs/<SITE>/`` (one file per day and
species, ``em27-sun_em27_<YYYYMMDD>_<gas>-column.nc``, with the data provider and the
sampling period as global attributes: see ``legacy_obs``). Files must not exist yet.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from name_satellite.em27 import DATA_CREATOR, SOUNDING_SECONDS, SPECIES, table_names
from name_satellite.legacy.legacy_pipeline import write_legacy_fp_file
from name_satellite.processing import process_day
from name_satellite.releases import RELEASE_SECONDS

FACE_DIMS = {"n": "lon", "s": "lon", "e": "lat", "w": "lat"}


def legacy_footprints(ds):
    """One day's ``processing.process_day`` output in the legacy footprint layout.

    Returns an xarray.Dataset with dims (time, lat, lon, height): ``fp``,
    ``particle_locations_n/e/s/w``, ``temperature`` (K), ``pressure`` (hPa), ``wind_speed``,
    ``wind_direction``, ``PBLH``, ``release_lon``, ``release_lat``; attribute ``max_level``.
    Soundings are keyed by time.

    Raises:
        ValueError if two soundings share a time (the legacy layout is keyed by time).
    """
    sounding = ds["footprint_sounding_id"].values
    if list(sounding) != [str(s) for s in ds["sounding_id"].values]:
        raise ValueError("Footprints are not in sounding order")
    times = pd.DatetimeIndex(ds["time"].values)
    if times.has_duplicates:
        raise ValueError("Two soundings share a time: the legacy layout is keyed by time")
    footprint = ("time", "lat", "lon")
    data = {"fp": (footprint, ds["srr"].values)}
    for face, dim in FACE_DIMS.items():
        data[f"particle_locations_{face}"] = (
            ("time", dim, "height"),
            ds[f"particle_locations_{face}"].transpose("footprint", ..., "height").values,
        )
    data.update({
        "temperature": ("time", ds["air_temperature"].values),
        "pressure": ("time", ds["air_pressure"].values),
        "wind_speed": ("time", ds["wind_speed"].values),
        "wind_direction": ("time", ds["wind_from_direction"].values),
        "PBLH": ("time", ds["atmosphere_boundary_layer_thickness"].values),
        "release_lon": ("time", ds["release_lon"].values),
        "release_lat": ("time", ds["release_lat"].values),
    })  # fmt: skip
    return xr.Dataset(
        data,
        coords={"time": times.values, "lat": ds["latitude"].values,
                "lon": ds["longitude"].values, "height": ds["height"].values},
        attrs={"max_level": int(ds.attrs["max_level"])},
    )  # fmt: skip


def legacy_obs(obs, species):
    """One day's observation file (``observations.to_obs`` layout) as a legacy observation file
    for one species: keyed by time, with ``x<gas>``, ``x<gas>_uncertainty``,
    ``x<gas>_averaging_kernel``, ``<gas>_profile_apriori``, ``pressure_levels``,
    ``pressure_weights``, ``lat``, ``lon``, ``exposure_id``, ``n_measurements`` and
    ``measurement_offset_s`` (mean measurement time after the start of the hour, s). Global
    attributes: those of the observation file, plus ``species``, the data provider
    (``creator_name``, ``creator_email``, ``institution``; ``em27.DATA_CREATOR``) and
    ``sampling_period`` (``"3600"``: seconds averaged into each time).

    Raises:
        ValueError if two soundings share a time.
    """
    x, sigma, kernel, prior = table_names(species)
    names = ["time", "lat", "lon", x, sigma, "pressure_levels", "pressure_weights", kernel, prior,
             "exposure_id", "n_measurements", "measurement_offset_s"]  # fmt: skip
    out = obs[names].swap_dims({"sounding_id": "time"}).set_coords("time")
    out = out.drop_vars("sounding_id")
    if pd.DatetimeIndex(out["time"].values).has_duplicates:
        raise ValueError("Two soundings share a time: the legacy layout is keyed by time")
    out.attrs = dict(obs.attrs)
    out.attrs["species"] = species
    # Who provides the data, and the period each time stands for (s): a reader cannot infer it
    # from the times, which have gaps (only hours with good measurements).
    out.attrs.update(DATA_CREATOR)
    out.attrs["sampling_period"] = str(SOUNDING_SECONDS)
    return out


def footprint_file_name(site, species, domain, month):
    """e.g. ``EM27-WEY-XCH4-column_EUROPE_202505.nc``."""
    return f"{site}-X{species.upper()}-column_{domain}_{pd.Period(month, 'M'):%Y%m}.nc"


def obs_file_name(day, species):
    """Legacy ``acrg.satellite`` naming, e.g. ``em27-sun_em27_20250512_ch4-column.nc``."""
    return f"em27-sun_em27_{pd.Timestamp(day):%Y%m%d}_{species}-column.nc"


def instrument_of(sounding_ids):
    """Instrument serial of each EM27 sounding ID (``<CODE>-SN<serial>-<YYYYMMDDHH>``)."""
    return np.array([str(s).split("-")[1] for s in sounding_ids])


def write_month(month_folder, out_folder, species=tuple(SPECIES)):
    """Process every day of a month folder per species and write the legacy-layout files.

    One footprint file per species, and daily observation files per species, for the site; when
    the month has soundings from more than one instrument at the site (Leicester), one set per
    instrument instead (``<SITE>-SN<serial>``): their hourly soundings share times, and the
    legacy layout is keyed by time. The time variable's ``period`` is the release length
    (``releases.RELEASE_SECONDS``: one hour for EM27).

    Returns the paths written. Raises FileExistsError if one exists already.
    """
    month_folder, out_folder = Path(month_folder), Path(out_folder)
    days = sorted(p for p in month_folder.iterdir() if p.is_dir() and p.name.isdigit())
    if not days:
        raise ValueError(f"No day folders in {month_folder}")
    info = json.loads((days[0] / "day.json").read_text())
    site = info["site"]
    release_hours = RELEASE_SECONDS.get(info["product"], 60) / 3600
    obs_days = {}
    for day_folder in days:
        with xr.open_dataset(day_folder / f"obs_{site}_{day_folder.name}.nc") as f:
            obs_days[day_folder.name] = f.load()
    serials = sorted({s for o in obs_days.values() for s in instrument_of(o["sounding_id"].values)})
    names = {s: site if len(serials) == 1 else f"{site}-{s}" for s in serials}

    written = []
    for gas in species:
        kernel = table_names(gas)[2]
        parts = {s: [] for s in serials}
        for day_folder in days:
            day_ds = process_day(day_folder, kernel_variable=kernel)
            day_serials = instrument_of(day_ds["sounding_id"].values)
            obs = obs_days[day_folder.name]
            obs_serials = instrument_of(obs["sounding_id"].values)
            for serial in sorted(set(day_serials)):
                chosen = day_serials == serial  # footprints are in sounding order
                one = day_ds.isel(sounding_id=chosen, footprint=chosen)
                parts[serial].append(legacy_footprints(one))
                legacy = legacy_obs(obs.isel(sounding_id=obs_serials == serial), gas)
                path = out_folder / "obs" / names[serial] / obs_file_name(day_folder.name, gas)
                path.parent.mkdir(parents=True, exist_ok=True)
                if path.exists():
                    raise FileExistsError(path)
                legacy.to_netcdf(path)
                written.append(path)
        for serial in serials:
            month = xr.concat(parts[serial], dim="time").sortby("time")
            month.attrs = dict(parts[serial][0].attrs)
            month.attrs.update({"site": site, "instrument": serial, "species": gas,
                                "averaging_kernel": kernel, "domain": day_ds.attrs["domain"],
                                "met": day_ds.attrs["met"],
                                "model_version": day_ds.attrs["model_version"]})  # fmt: skip
            stamp = pd.Timestamp(month["time"].values[0])
            name = footprint_file_name(names[serial], gas, day_ds.attrs["domain"], stamp)
            path = out_folder / "footprints" / name
            path.parent.mkdir(parents=True, exist_ok=True)
            if path.exists():
                raise FileExistsError(path)
            write_legacy_fp_file(month, path, release_duration_hours=release_hours,
                                 rounding="none")  # fmt: skip
            _add_attributes(path, month.attrs)
            written.append(path)
            print(path, month.sizes["time"], "soundings")
    return written


def _add_attributes(path, attrs):
    """Provenance as global attributes (the legacy writer sets only ``max_level``)."""
    import netCDF4

    with netCDF4.Dataset(path, "a") as nc:
        for key, value in attrs.items():
            if key != "max_level":
                nc.setncattr(key, str(value))


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    flags = dict(a.removeprefix("--").split("=", 1) for a in sys.argv[1:] if "=" in a)
    chosen = tuple(flags["species"].split(",")) if "species" in flags else tuple(SPECIES)
    if len(args) != 2 or not set(chosen) <= set(SPECIES):
        sys.exit(__doc__)
    write_month(args[0], args[1], chosen)
