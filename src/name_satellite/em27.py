"""Step 1 for ground-based EM27/SUN column instruments: daily COCCON files -> hourly soundings.

Where this sits (see docs/workflow.md, decision D31)
---------------------------------------------------
    EM27 daily files (PROFFAST, on the ACRG GWS)  ->  **this module: hourly sounding table**
    ->  ``prepare`` (as for a satellite product: observation file, release plan, NAME runs)
    ->  ``processing.process_day`` once per species  ->  ``legacy_layout`` (legacy-format files)

The instruments (EM27/SUN, PROFFAST v2.4 retrievals from the NCEO/University of Leicester UK
network, GEMINI-UK: Kurganskiy et al. 2025, AMT 18, 7525) stand at fixed sites and measure every
1-3 minutes in sunshine. Each daily file ``<site folder>/gemini_uk_SN<serial>_<code>_<YYMMDD>.nc``
holds, per measurement, the column-average dry mole fractions XCH4, XCO2, XCO (ppm) with their
uncertainties, surface pressure ``gndP`` (hPa), a quality flag (1 = good) and column averaging
kernels on 49 levels; per day, the pressure grid of those levels (hPa, surface first) and the
prior profiles. The files' time calendar is written "proleptic gregorian" (with a space), which
xarray rejects, so times are decoded here (seconds since 1970-01-01 UTC).

What this module makes (``day_table``)
--------------------------------------
One **sounding per instrument and hour** (as the legacy ``acrg.satellite.tccon`` code): the good
measurements (``qual_flag == 1``) of each clock hour are averaged. Per sounding:

* time: the start of the clock hour, as legacy TCCON; NAME releases its particles evenly over the
  whole hour (``releases.RELEASE_SECONDS``), whether or not the instrument measured all of it (a
  known approximation, D31). ``measurement_offset_s``: the mean measurement time, in seconds
  after the start of the hour;
* xch4 (ppb), xco2 (ppm), xco (ppb): means; uncertainties: the largest of the hour's
  (as legacy TCCON: errors of measurements minutes apart are not independent);
* the column on the satellite pipeline's 20-level layout, so ``prepare``, ``releases`` and
  ``processing`` work unchanged: levels 0-15 evenly spaced in pressure from the hour's mean
  surface pressure (measured at the instrument) to 100 hPa (released in NAME from the
  instrument up, ``releases.release_surface_hpa``; ``releases.MODELLED_LEVELS``), then 50, 10, 1
  and 0.1 hPa (above the 20 km domain top; left to the prior in the inversion, as for GOSAT).
  Layers are bounded halfway between levels (``releases.layer_boundaries_hpa``). For each layer:

  - pressure weight: its share of the column's dry air,
    ∫ dp / (g (1 + f_H2O M_H2O / M_air)) over the layer / the same over the column
    (as the legacy TCCON "pressure weight" method, with g from height, f_H2O the prior water
    dry mole fraction);
  - averaging kernel and prior: their dry-air-weighted means over the layer (the hour's mean
    kernel; the day's prior), interpolated in pressure from the 49 retrieval levels.

  So Σ_j weight_j × kernel_j × x_j reproduces the retrieval's column operator for a profile x
  that is uniform within each layer.

Sounding ID: ``<CODE>-SN<serial>-<YYYYMMDDHH>`` (e.g. ``WEY-SN196-2025051210``), also the exposure
ID. The table has the variables of ``observations.read_l2`` (XCH4 ones under their GOSAT names) plus
``xco2``, ``xco2_uncertainty``, ``xco2_averaging_kernel``, ``co2_profile_apriori``, the same for
``xco``, and ``n_measurements``.

Inputs are copied to a cache folder on scratch before reading (``prepare.EM27_CACHE``), never
read where another user may change them; ``source_file`` records the file names.
"""

import re
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from name_satellite.releases import layer_boundaries_hpa

EM27_ROOT = Path("/gws/ssde/j25b/acrg/ihayward/EM27")
PRODUCT = "EM27 PROFFAST v2.4"

# Site code (in the file names) -> folder under EM27_ROOT.
SITE_FOLDERS = {
    "BEL": "belfast",
    "BIR": "birmingham",
    "CAR": "cardiff",
    "GUE": "guernsey",
    "HAR": "harwell",
    "LEI": "leicester",
    "NEW": "newcastle",
    "UCL": "ucl",
    "WEY": "weybourne",
    "YOR": "york",
}

N_LEVELS = 20
MODELLED_TOP_HPA = 100.0  # level 15; its layer (about 130-75 hPa; top ~18 km) is inside the domain
UPPER_LEVELS_HPA = (50.0, 10.0, 1.0, 0.1)  # levels 16-19, as the GOSAT OCPR retrievals
SUBLAYERS = 200  # pressure steps per layer for the dry-air weighted means

M_H2O = 18.0153  # g/mol (legacy acrg tccon.py)
M_AIR = 28.9647  # g/mol, dry air
G0 = 9.80665  # m/s2
EARTH_RADIUS_M = 6_371_000.0

# File variable -> (table name, factor to the table's units). XCH4 and XCO to ppb as the GOSAT
# products; XCO2 stays in ppm.
SPECIES = {
    "ch4": {"x": "XCH4", "ak": "XCH4_AK", "prior": "ch4_apriori", "to_table": 1000.0,
            "prior_to_table": 1.0, "units": "1e-9"},
    "co2": {"x": "XCO2", "ak": "XCO2_AK", "prior": "co2_apriori", "to_table": 1.0,
            "prior_to_table": 1.0, "units": "1e-6"},
    "co": {"x": "XCO", "ak": "XCO_AK", "prior": "co_apriori", "to_table": 1000.0,
           "prior_to_table": 1.0, "units": "1e-9"},
}  # fmt: skip

# Who provides the data, written into our observation files as ACDD-style global attributes
# (creator_name, creator_email, institution) so that tools reading them can credit the data:
# the GEMINI-UK network manager, from the GEMINI-UK workspace's README.info.csv
# (/gws/ssde/j25b/geminiuk), and the institution from the PROFFAST files.
DATA_CREATOR = {
    "creator_name": "Neil Humpage",
    "creator_email": "nh58@le.ac.uk",
    "institution": "NCEO, University of Leicester",
}
SOUNDING_SECONDS = 3600  # each hourly sounding averages one clock hour of measurements

FILE_PATTERN = re.compile(r"gemini_uk_SN(\d+)_([a-z]+)_(\d{6})\.nc$")


def table_names(species):
    """Names of a species' variables in the sounding table: (column, uncertainty, kernel, prior).

    CH4 keeps the GOSAT names (``xch4``, ``xch4_averaging_kernel``, ``ch4_profile_apriori``), so
    the satellite code reads EM27 tables unchanged.
    """
    return (f"x{species}", f"x{species}_uncertainty", f"x{species}_averaging_kernel",
            f"{species}_profile_apriori")  # fmt: skip


def day_files(code, day, root=EM27_ROOT):
    """The daily files of site ``code`` (e.g. "WEY") for ``day``, one per instrument, sorted."""
    folder = Path(root) / SITE_FOLDERS[code]
    stamp = f"{pd.Timestamp(day):%y%m%d}"
    files = []
    for path in sorted(folder.glob(f"gemini_uk_SN*_{code.lower()}_{stamp}.nc")):
        if not FILE_PATTERN.search(path.name):
            raise ValueError(f"Unexpected EM27 file name {path.name}")
        files.append(path)
    return files


def read_file(path):
    """Read one daily EM27 file with its times decoded (UTC, numpy datetime64).

    Returns the xarray.Dataset (loaded), with ``time`` as datetime64 and the attribute
    ``serial`` (instrument serial number, from the file name).

    Raises:
        ValueError if the time units are not seconds since 1970-01-01 UTC, or the pressure grid
        is not surface first.
    """
    path = Path(path)
    with xr.open_dataset(path, decode_times=False) as raw:
        ds = raw.load()
    units = ds["time"].attrs.get("units", "")
    if not units.startswith("seconds since 1970-01-01 00:00:00"):
        raise ValueError(f"{path.name}: unexpected time units {units!r}")
    ds["time"] = pd.to_datetime(ds["time"].values.astype("int64"), unit="s").values
    if not ds["pressure_grid"].values[0] > ds["pressure_grid"].values[-1]:
        raise ValueError(f"{path.name}: pressure grid is not surface first")
    ds.attrs["serial"] = FILE_PATTERN.search(path.name).group(1)
    ds.attrs["file_name"] = path.name
    return ds


def em27_levels_hpa(surface_pressure_hpa):
    """The 20 levels (hPa, surface first) of an EM27 sounding: 16 evenly spaced from the surface
    to MODELLED_TOP_HPA, then UPPER_LEVELS_HPA."""
    if not surface_pressure_hpa > MODELLED_TOP_HPA * 2:
        raise ValueError(f"Surface pressure {surface_pressure_hpa} hPa is not plausible")
    lower = np.linspace(surface_pressure_hpa, MODELLED_TOP_HPA, 16)
    return np.concatenate([lower, UPPER_LEVELS_HPA])


def gravity(height_m):
    """Gravitational acceleration (m/s2) at a height above sea level (inverse-square law)."""
    return G0 * (EARTH_RADIUS_M / (EARTH_RADIUS_M + np.asarray(height_m))) ** 2


def layer_means(levels_hpa, grid_hpa, height_km, h2o, profiles):
    """Pressure weights and dry-air-weighted layer means of profiles, for one sounding.

    Args:
        levels_hpa: the sounding's 20 levels (``em27_levels_hpa``).
        grid_hpa: the retrieval's pressure grid (49 levels, surface first).
        height_km: heights of the grid levels (km above sea level).
        h2o: prior water vapour dry mole fraction on the grid.
        profiles: dict name -> values on the grid (kernels, priors).

    Returns:
        (pressure_weight (20,), dict name -> layer means (20,)). The pressure weights sum to 1.
        Values are interpolated linearly in pressure; below the grid's lowest level the lowest
        value is used.
    """
    boundaries = layer_boundaries_hpa(levels_hpa)  # 21 values, surface first, top 0 hPa
    # np.interp needs increasing x: work with the grid top first.
    xp = grid_hpa[::-1]

    def on(values, p):
        return np.interp(p, xp, np.asarray(values)[::-1])

    mass = np.empty(N_LEVELS)
    means = {name: np.empty(N_LEVELS) for name in profiles}
    for j in range(N_LEVELS):
        bottom, top = boundaries[j], boundaries[j + 1]
        edges = np.linspace(bottom, top, SUBLAYERS + 1)
        p = (edges[:-1] + edges[1:]) / 2.0
        dp = edges[:-1] - edges[1:]  # positive
        # Dry air per unit area in each step (the constant 1/M_air cancels in every ratio).
        dry_air = dp / (gravity(on(height_km, p) * 1000.0) * (1.0 + on(h2o, p) * M_H2O / M_AIR))
        mass[j] = dry_air.sum()
        for name, values in profiles.items():
            means[name][j] = (dry_air * on(values, p)).sum() / mass[j]
    return mass / mass.sum(), means


def _mean(values, axis=0):
    """Mean ignoring NaN; NaN (no warning) where nothing is finite."""
    values = np.asarray(values, dtype=float)
    count = np.isfinite(values).sum(axis=axis)
    total = np.nansum(values, axis=axis)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(count > 0, total / np.maximum(count, 1), np.nan)


def _max(values):
    """Maximum ignoring NaN; NaN where nothing is finite."""
    values = np.asarray(values, dtype=float)
    return float(np.nanmax(values)) if np.isfinite(values).any() else np.nan


def hourly_soundings(ds, code, gases=None):
    """One file's good measurements averaged by clock hour, as a sounding table.

    A measurement is good if its quality flag is 1 and its surface pressure and the column of
    every gas in ``gases`` are defined. Other gases are averaged over the same measurements where
    they are defined (NaN in an hour where none is): a CH4-only run keeps the hours whose XCO or
    XCO2 is missing (D37).

    Args:
        ds: ``read_file`` output (one instrument, one day).
        code: site code, e.g. "WEY".
        gases: the gases a measurement must have, e.g. ("ch4",) (default all of ``SPECIES``).

    Returns:
        xarray.Dataset (dims sounding, level) as described in the module docstring; empty
        (zero soundings) if the file has no good measurements.
    """
    required = tuple(SPECIES) if gases is None else tuple(gases)
    good = (ds["qual_flag"].values == 1) & np.isfinite(ds["gndP"].values)
    for species in required:
        good &= np.isfinite(ds[SPECIES[species]["x"]].values)
    times = pd.DatetimeIndex(ds["time"].values)
    hours = times.floor("h")
    grid = ds["pressure_grid"].values.astype(float)
    height = ds["height_grid"].values.astype(float)
    h2o = ds["h2o_apriori"].values.astype(float)

    rows = []
    for hour in sorted(set(hours[good])):
        chosen = np.flatnonzero(good & (hours == hour))
        surface = float(ds["gndP"].values[chosen].mean())
        levels = em27_levels_hpa(surface)
        profiles = {}
        for species, spec in SPECIES.items():
            profiles[f"ak_{species}"] = _mean(ds[spec["ak"]].values[chosen], axis=0)
            profiles[f"prior_{species}"] = ds[spec["prior"]].values * spec["prior_to_table"]
        weight, means = layer_means(levels, grid, height, h2o, profiles)
        nanoseconds = times[chosen].values.astype("datetime64[ns]").astype(np.int64)
        mean_seconds = nanoseconds.mean() / 1e9
        row = {
            "sounding_id": f"{code}-SN{ds.attrs['serial']}-{hour:%Y%m%d%H}",
            # The start of the clock hour: NAME releases over the whole hour (D31).
            "time": hour,
            "measurement_offset_s": mean_seconds - hour.value / 1e9,
            "pressure_levels": levels,
            "pressure_weight": weight,
            "n_measurements": len(chosen),
        }
        for species, spec in SPECIES.items():
            x, sigma, kernel, prior = table_names(species)
            row[x] = float(_mean(ds[spec["x"]].values[chosen])) * spec["to_table"]
            row[sigma] = _max(ds[f"sigma_{spec['x']}"].values[chosen]) * spec["to_table"]
            row[kernel] = means[f"ak_{species}"]
            row[prior] = means[f"prior_{species}"]
        rows.append(row)
    table = _table(rows, ds, code)
    table.attrs["good_measurements_need"] = ", ".join(required)
    return table


def usable_soundings(table, gases):
    """Soundings whose column can be modelled for every gas in ``gases``: pressure weights,
    averaging kernel and prior defined on every level (boolean array, one per sounding).

    Some files have no water-vapour or prior profiles (all NaN: 71 of 926 files on 19 Dec 2026),
    which leaves their soundings' weights and priors undefined."""
    ok = np.isfinite(table["pressure_weight"].values).all(axis=1)
    for species in gases:
        _, _, kernel, prior = table_names(species)
        ok &= np.isfinite(table[kernel].values).all(axis=1)
        ok &= np.isfinite(table[prior].values).all(axis=1)
    return ok


def _table(rows, ds, code):
    n = len(rows)
    sounding = "sounding"
    data = {
        "sounding_id": (sounding, np.array([r["sounding_id"] for r in rows], dtype=str)),
        "time": (sounding, np.array([r["time"] for r in rows], dtype="datetime64[ns]")),
        "latitude": (sounding, np.full(n, float(ds["latitude"]))),
        "longitude": (sounding, np.full(n, float(ds["longitude"]))),
        "xch4_quality_flag": (sounding, np.zeros(n, dtype=int)),  # only good hours are kept
        "retr_flag": (sounding, np.zeros(n, dtype=int)),  # land
        "n_measurements": (sounding, np.array([r["n_measurements"] for r in rows], dtype=int)),
        "measurement_offset_s": (
            sounding,
            np.array([r["measurement_offset_s"] for r in rows], dtype=float),
        ),
        "pressure_levels": ((sounding, "level"), _stack(rows, "pressure_levels")),
        "pressure_weight": ((sounding, "level"), _stack(rows, "pressure_weight")),
    }
    for species in SPECIES:
        x, sigma, kernel, prior = table_names(species)
        data[x] = (sounding, np.array([r[x] for r in rows], dtype=float))
        data[sigma] = (sounding, np.array([r[sigma] for r in rows], dtype=float))
        data[kernel] = ((sounding, "level"), _stack(rows, kernel))
        data[prior] = ((sounding, "level"), _stack(rows, prior))
    table = xr.Dataset(data)
    table["exposure_id"] = table["sounding_id"].copy()
    table.attrs = {
        "product": "EM27/SUN PROFFAST",
        "product_version": "2.4",
        "source_file": ds.attrs["file_name"],
        "bias_correction": "none stated",
        "time_resolution": "hourly means of good measurements (qual_flag 1); time = start of the "
        "clock hour (released over the whole hour); measurement_offset_s = mean time after it",
        "site_code": code,
        "instrument_serial": ds.attrs["serial"],
        "instrument_height_m_asl": float(ds["obs_height"]),
    }
    return table


def _stack(rows, name):
    if not rows:
        return np.empty((0, N_LEVELS))
    return np.stack([r[name] for r in rows])


def day_table(code, day, cache, root=EM27_ROOT, gases=None):
    """The hourly sounding table of site ``code`` for ``day``, from all its instruments' files.

    Files are copied to ``cache/<site folder>/`` first (and read from there). Returns None if
    the day has no file; a table with zero soundings if it has no good measurements.

    Raises:
        ValueError if a sounding ID repeats (two files of the same instrument and day).
    """
    paths = day_files(code, day, root)
    if not paths:
        return None
    tables = []
    for path in paths:
        local = Path(cache) / path.parent.name / path.name
        if not local.exists() or local.stat().st_size != path.stat().st_size:
            local.parent.mkdir(parents=True, exist_ok=True)
            partial = local.with_name(local.name + ".partial")
            shutil.copyfile(path, partial)
            partial.rename(local)
        tables.append(hourly_soundings(read_file(local), code, gases))
    table = xr.concat(tables, dim="sounding") if len(tables) > 1 else tables[0]
    table.attrs = dict(tables[0].attrs)
    table.attrs["source_file"] = ", ".join(p.name for p in paths)
    if len(tables) > 1:
        table.attrs["instrument_serial"] = ", ".join(t.attrs["instrument_serial"] for t in tables)
    ids = table["sounding_id"].values
    if len(set(ids)) != len(ids):
        raise ValueError(f"{code} {day}: repeated sounding IDs")
    return table.sortby("time")
