"""Write new runs' column footprints in the LEGACY file layout (for now, for EM27 sites; D31).

Where this sits (see docs/workflow.md)
--------------------------------------
    ``prepare`` -> NAME -> ``processing.process_day`` (one species' averaging kernel at a time)
    -> **this module** -> legacy-layout files read by the group's current inversion code

The group's inversion reads time-keyed legacy files: a footprint file per site and month (the
layout of ``validation.legacy_pipeline.write_legacy_fp_file``, acrg 75793919) and daily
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

    uv run python -m name_satellite.legacy_output MONTH_FOLDER OUT_FOLDER [--species=ch4,co2,co]

MONTH_FOLDER is ``prepare``'s month folder; every day folder in it is processed (``processing``).
OUT_FOLDER gets ``footprints/`` (one file per species) and ``obs/<SITE>/`` (one file per day and
species, ``em27-sun_em27_<YYYYMMDD>_<gas>-column.nc``). Files must not exist yet.
"""

import json
import sys
from pathlib import Path

import pandas as pd
import xarray as xr

from name_satellite.em27 import SPECIES, table_names
from name_satellite.processing import process_day
from name_satellite.validation.legacy_pipeline import write_legacy_fp_file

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
    ``pressure_weights``, ``lat``, ``lon``, ``exposure_id`` and ``n_measurements``.

    Raises:
        ValueError if two soundings share a time.
    """
    x, sigma, kernel, prior = table_names(species)
    names = ["time", "lat", "lon", x, sigma, "pressure_levels", "pressure_weights", kernel, prior,
             "exposure_id", "n_measurements"]  # fmt: skip
    out = obs[names].swap_dims({"sounding_id": "time"}).set_coords("time")
    out = out.drop_vars("sounding_id")
    if pd.DatetimeIndex(out["time"].values).has_duplicates:
        raise ValueError("Two soundings share a time: the legacy layout is keyed by time")
    out.attrs = dict(obs.attrs)
    out.attrs["species"] = species
    return out


def footprint_file_name(site, species, domain, month):
    """e.g. ``EM27-WEY-XCH4-column_EUROPE_202505.nc``."""
    return f"{site}-X{species.upper()}-column_{domain}_{pd.Period(month, 'M'):%Y%m}.nc"


def obs_file_name(day, species):
    """Legacy ``acrg.satellite`` naming, e.g. ``em27-sun_em27_20250512_ch4-column.nc``."""
    return f"em27-sun_em27_{pd.Timestamp(day):%Y%m%d}_{species}-column.nc"


def write_month(month_folder, out_folder, species=tuple(SPECIES)):
    """Process every day of a month folder per species and write the legacy-layout files.

    Returns the paths written. Raises FileExistsError if one exists already.
    """
    month_folder, out_folder = Path(month_folder), Path(out_folder)
    days = sorted(p for p in month_folder.iterdir() if p.is_dir() and p.name.isdigit())
    if not days:
        raise ValueError(f"No day folders in {month_folder}")
    info = json.loads((days[0] / "day.json").read_text())
    site = info["site"]
    written = []
    for gas in species:
        kernel = table_names(gas)[2]
        parts = []
        for day_folder in days:
            day_ds = process_day(day_folder, kernel_variable=kernel)
            parts.append(legacy_footprints(day_ds))
            with xr.open_dataset(day_folder / f"obs_{site}_{day_folder.name}.nc") as f:
                obs = legacy_obs(f.load(), gas)
            path = out_folder / "obs" / site / obs_file_name(day_folder.name, gas)
            path.parent.mkdir(parents=True, exist_ok=True)
            if path.exists():
                raise FileExistsError(path)
            obs.to_netcdf(path)
            written.append(path)
        month = xr.concat(parts, dim="time").sortby("time")
        month.attrs = dict(parts[0].attrs)
        month.attrs.update({"site": site, "species": gas, "averaging_kernel": kernel,
                            "domain": day_ds.attrs["domain"], "met": day_ds.attrs["met"],
                            "model_version": day_ds.attrs["model_version"]})  # fmt: skip
        stamp = pd.Timestamp(month["time"].values[0])
        name = footprint_file_name(site, gas, day_ds.attrs["domain"], stamp)
        path = out_folder / "footprints" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.exists():
            raise FileExistsError(path)
        write_legacy_fp_file(month, path, release_duration_hours=1 / 60, rounding="none")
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
