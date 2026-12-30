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
* boundary weight (D34): the legacy layout has the four side faces only. Our processing also
  counts particles leaving through the top and those still inside at the maximum travel time
  (D13), so the sides alone add up to less than the column weight W. As in legacy files (X6),
  the side histograms are scaled up so they add up to W (every particle's air is then taken
  from the side faces). The scale factor and the top and inside fractions are stored
  (``boundary_scale_factor``, ``particle_fraction_top``, ``particle_fraction_inside``,
  ``column_weight``): dividing ``particle_locations_*`` by ``boundary_scale_factor`` gives back
  the unscaled side fractions;
* extra variables, beyond the legacy layout: those above and ``mean_age_particles_{n,e,s,w}``
  (hours; the mean age of each curtain cell's particles when they left, 0 where there are none);
  ``height`` has units (m above ground);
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
from name_satellite.prepare import column_gases
from name_satellite.processing import process_day
from name_satellite.releases import RELEASE_SECONDS

FACE_DIMS = {"n": "lon", "s": "lon", "e": "lat", "w": "lat"}


def legacy_footprints(ds):
    """One day's ``processing.process_day`` output in the legacy footprint layout.

    Returns an xarray.Dataset with dims (time, lat, lon, height): ``fp``,
    ``particle_locations_n/e/s/w`` (scaled to the column weight, D34; see ``boundary_shares``),
    ``mean_age_particles_n/e/s/w`` (hours), ``boundary_scale_factor``, ``particle_fraction_top``,
    ``particle_fraction_inside``, ``column_weight``, ``temperature`` (K), ``pressure`` (hPa),
    ``wind_speed``, ``wind_direction``, ``PBLH``, ``release_lon``, ``release_lat``; attribute
    ``max_level``. Soundings are keyed by time.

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
    shares = boundary_shares(ds)
    scale = shares["boundary_scale_factor"]
    for face, dim in FACE_DIMS.items():
        sides = ds[f"particle_locations_{face}"].transpose("footprint", ..., "height").values
        ages = ds[f"mean_age_particles_{face}"].transpose("footprint", ..., "height").values
        data[f"particle_locations_{face}"] = (("time", dim, "height"), sides * scale[:, None, None])
        data[f"mean_age_particles_{face}"] = (("time", dim, "height"), ages)
    for name, values in shares.items():
        data[name] = ("time", values)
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


def boundary_shares(ds):
    """Per sounding: the column weight, where its particles went, and the side-face scale factor.

    ds: one day's ``processing.process_day`` output (footprints in sounding order). All shares are
    column-weighted fractions, as ``particle_locations_*`` (each level's fates times its pressure
    weight x averaging kernel), so the four sides, the top and the inside add up to the column
    weight W = sum of ``column_weight`` over the modelled levels (processing checks this).

    Returns {name: array over soundings}: ``column_weight`` (W), ``particle_fraction_top``,
    ``particle_fraction_inside``, and ``boundary_scale_factor`` = W / (sum of the four sides), the
    factor that scales the side histograms up to W (D34; legacy did the same, X6).

    Raises:
        ValueError if a sounding has no particles on the sides, or the shares do not add up to W.
    """
    weight = ds["column_weight"].sum("release_level").values
    sides = sum(
        ds[f"particle_locations_{face}"].sum([d for d in ds[f"particle_locations_{face}"].dims
                                              if d != "footprint"]).values
        for face in FACE_DIMS
    )  # fmt: skip
    top = ds["particle_locations_top"].sum(["latitude", "longitude"]).values
    inside = ds["particle_fraction_inside"].values
    if not np.allclose(sides + top + inside, weight, rtol=1e-10, atol=0):
        raise ValueError("Boundary shares do not add up to the column weight")
    if (sides <= 0).any():
        raise ValueError("A sounding has no particles leaving through the side faces")
    return {
        "column_weight": weight,
        "particle_fraction_top": top,
        "particle_fraction_inside": inside,
        "boundary_scale_factor": weight / sides,
    }


# Variables written after the legacy layout (D34): name -> (dims in the file, units, long_name).
EXTRA_VARIABLES = {
    **{
        f"mean_age_particles_{face}": (
            ("height", dim, "time"), "hours",
            f"Mean age of particles leaving domain ({face.upper()} side); 0 where none",
        )
        for face, dim in FACE_DIMS.items()
    },
    "column_weight": (("time",), "1",
                      "Column weight W: sum over modelled levels of pressure weight x "
                      "averaging kernel"),
    "particle_fraction_top": (("time",), "1",
                              "Column-weighted fraction of particles leaving through the "
                              "domain top"),
    "particle_fraction_inside": (("time",), "1",
                                 "Column-weighted fraction of particles still inside the domain "
                                 "at the maximum travel time"),
    "boundary_scale_factor": (("time",), "1",
                              "Factor applied to particle_locations_*: W / (sum of the four "
                              "sides before scaling)"),
}  # fmt: skip

BOUNDARY_SCALING_NOTE = (
    "particle_locations_n/e/s/w are scaled so that the four sides add up to the column weight "
    "(column_weight): particles leaving through the top (particle_fraction_top) or still inside "
    "at the maximum travel time (particle_fraction_inside) are given the mean of the side faces, "
    "as legacy files did. Divide particle_locations_* by boundary_scale_factor for the unscaled "
    "fractions leaving through each side."
)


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


def write_month(month_folder, out_folder, species=None):
    """Process every day of a month folder per species and write the legacy-layout files.

    ``species``: the gases to write, e.g. ("ch4",); default the gases the days were run for
    (``prepare.column_gases``: all three, or those in ``day.json``, e.g. only CH4 for the network
    run, D37), which must be the same for every day.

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
    run_for = {column_gases(json.loads((d / "day.json").read_text())) for d in days}
    if len(run_for) != 1:
        raise ValueError(f"{month_folder}: days run for different gases {sorted(run_for)}")
    if species is None:
        species = run_for.pop()
    elif not set(species) <= set(run_for.pop()):
        raise ValueError(f"{month_folder}: not run for all of {species}")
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
            _add_extra_variables(path, month)
            written.append(path)
            print(path, month.sizes["time"], "soundings")
    return written


def _add_extra_variables(path, month):
    """Add the variables beyond the legacy layout (``EXTRA_VARIABLES``, D34), height units and
    the boundary-scaling note, to a footprint file written by ``write_legacy_fp_file``."""
    import netCDF4

    with netCDF4.Dataset(path, "a") as nc:
        for name, (dims, units, long_name) in EXTRA_VARIABLES.items():
            variable = nc.createVariable(name, "f", dims, zlib=True)
            variable[:] = month[name].transpose(*dims).values
            variable.units = units
            variable.long_name = long_name
        for face in FACE_DIMS:
            nc.variables[f"particle_locations_{face}"].comment = (
                "scaled to the column weight; divide by boundary_scale_factor for the unscaled "
                "fraction"
            )
        nc.variables["height"].units = "m"
        nc.variables["height"].long_name = "height above ground (middle of 1 km bins)"
        nc.setncattr("boundary_scaling", BOUNDARY_SCALING_NOTE)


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
    chosen = tuple(flags["species"].split(",")) if "species" in flags else None
    if len(args) != 2 or not set(chosen or ()) <= set(SPECIES):
        sys.exit(__doc__)
    write_month(args[0], args[1], chosen)
