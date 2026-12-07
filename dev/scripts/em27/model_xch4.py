"""Modelled XCH4 for EM27 days, from footprints, fluxes and CAMS, against the measurements.

Where this sits
---------------
After the run and processing of EM27 days (``processing.process_day``); uses ``fluxes.py`` and
``background.py``. In:

* processed EM27 day folders (any sites and days; each folder's ``day.json`` gives its site, day
  and whether UKV met was nested, D32) and their obs files;
* CAMS CH4 (TM5-MP 4D-Var, surface observations, v25r1), daily means, one file per month, for the
  30-day back-run of every day;
* EDGAR 2024 total CH4 emissions; WetCHARTs wetlands and BB4CMIP6 fires as climatologies of the
  sounding's calendar month (``dev/scripts/fields/natural_flux_climatology.py``); all under
  ``fields/`` on the ACRG GWS.

Out (in OUT_FOLDER): ``model.csv``, one row per sounding and met, all in ppb except the weights:
the measurement, the terms of the model column and their sum; ``measurements.csv`` (every
measurement of the days, with site); ``footprints/<SITE>_<YYYYMMDD>_<met>.npy`` (column
footprints, sounding × lat × lon); ``flux_<source>_m<MM>.npy`` (mol m-2 s-1 on the footprint
grid); ``lat.npy``, ``lon.npy``. Next: ``dev/scripts/figures/make_em27_xch4_figures.py`` (one
day) or ``dev/scripts/em27/diurnal_cycle.py`` (many days).

The model column (per hourly sounding; h pressure weight, a averaging kernel, x_a prior)
-------------------------------------------------------------------------------------------
    X_model = Σ_above h x_a                              (prior_upper: levels 16-19, above
                                                         100 hPa, where x is taken as x_a)
            + Σ_modelled h (1 − a) x_a                   (prior_smoothing: the retrieval's
                                                         prior on the modelled levels)
            + W · background                            (W = Σ h a over the modelled levels)
            + Σ footprint × (EDGAR + wetlands + fires)  (the footprint already carries h a)

Background: CAMS on the day each boundary bin's particles left
---------------------------------------------------------------
The CAMS field is averaged over the 1 km height bins above ground (``background.py``) for each
day. Each bin of the boundary histograms takes the field on the day its particles left: the
sounding's time minus the bin's mean particle age (``mean_age_particles_*``), on the face cell
containing the exit point. A bin holds particles of different ages, so this uses their mean exit
day, not each particle's. Particles still inside the domain after 30 days (about 4%) take the
mean of the rest. For comparison, ``background_window_mean`` uses the field averaged over the
sounding's back-run window (its day and the 30 before).

Upper levels: the retrieval's prior, or CAMS
--------------------------------------------
Levels 16-19 (above 100 hPa) are not modelled; the column takes the retrieval's prior there
(``prior_upper``, as D21/D31). For comparison, ``upper_cams`` and ``model_upper_cams`` use the
CAMS column over the site on the sounding's day instead, seen through the retrieval's kernel,
so the change is Σ_above h a (x_CAMS − x_a).

Run (on the sci node; about 6 GB memory, a few minutes for a few weeks of days):
    uv run python dev/scripts/em27/model_xch4.py OUT_FOLDER DAY_FOLDER [DAY_FOLDER ...]
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from name_satellite import em27
from name_satellite.background import (
    background_mole_fraction,
    cell_containing,
    ch4_on_height_bins,
    curtain_values,
    read_cams_ch4,
)
from name_satellite.domains import EUROPE
from name_satellite.fluxes import (
    MOL_PER_MOL_TO_PPB,
    column_enhancement,
    domain_grid_edges,
    read_edgar_ch4,
    regrid_area_mean,
)
from name_satellite.processing import process_day
from name_satellite.releases import layer_boundaries_hpa

MAX_TRAVEL_DAYS = 30  # the runs' back-run length

FIELDS = Path("/gws/ssde/j25b/acrg/mattrigby/fields")
EDGAR_FILE = FIELDS / "edgar-ch4/EDGAR_2025_GHG_CH4_2024_TOTALS_flx.nc"
SHARE_NAMES = ("n", "e", "s", "w", "top")
FLUX_SOURCES = ("edgar", "wetlands", "fires")


def cams_file(month):
    """The CAMS daily-mean file of a month (Timestamp or Period)."""
    return FIELDS / f"cams-ch4/cams73_latest_ch4_conc_surface_dm_{pd.Timestamp(month):%Y%m}.nc"


def flux_files(month):
    """The flux files for soundings in a calendar month: EDGAR 2024 and that month's natural
    climatologies. Raises if a climatology has not been made for the month."""
    files = {
        "edgar": EDGAR_FILE,
        "wetlands": FIELDS / f"natural-ch4/ch4_wetcharts-v1.3.3-mean_clim2001-2022_m{month:02d}.nc",
        "fires": FIELDS / f"natural-ch4/ch4_bb4cmip6-gfed4s_clim1997-2015_m{month:02d}.nc",
    }
    for path in files.values():
        if not path.exists():
            raise FileNotFoundError(f"{path} is missing (natural_flux_climatology.py {month})")
    return files


def read_day_info(folder):
    """(site name, day, met label) of a prepared day folder, from its day.json."""
    info = json.loads((Path(folder) / "day.json").read_text())
    if info["product"] != em27.PRODUCT:
        raise ValueError(f"{folder} is not an EM27 day ({info['product']})")
    return info["site"], pd.Timestamp(info["day"]), "UKV" if info["ukv"] else "global"


def read_cams_days(first_day, last_day):
    """CAMS daily fields from first_day to last_day inclusive, from the monthly files.

    Returns a Dataset as ``background.read_cams_ch4`` gives (ppb, m above ground). Raises if a day
    in the range is missing.
    """
    months = pd.period_range(first_day, last_day, freq="M")
    cams = xr.concat([read_cams_ch4(cams_file(m.start_time)) for m in months], dim="time")
    cams = cams.sortby("time").sel(time=slice(first_day, last_day))
    wanted = pd.date_range(first_day, last_day, freq="D")
    if (
        len(cams["time"]) != len(wanted)
        or not (pd.DatetimeIndex(cams["time"].values) == wanted).all()
    ):
        raise ValueError(f"CAMS files do not hold every day from {first_day} to {last_day}")
    return cams


def daily_curtains(cams):
    """The binned CAMS field on the EUROPE domain's faces and top, for each day.

    cams: daily fields (``read_cams_days``). Returns {day: curtain}, where a curtain is
    ``background.curtain_values``'s dictionary (ppb).
    """
    by_day = {}
    for t in range(cams.sizes["time"]):
        bins, top = ch4_on_height_bins(cams.isel(time=[t]))
        day = pd.Timestamp(cams["time"].values[t]).normalize()
        by_day[day] = curtain_values(bins, top, EUROPE.grid, EUROPE.dispersion)
    return by_day


def window_mean_curtain(curtains_by_day, day):
    """The curtain averaged over a sounding day's back-run window (that day and the 30 before).

    The binning and the curtain are linear in the field, so averaging the daily curtains equals
    the curtain of the window-mean field.
    """
    window = pd.date_range(day - pd.Timedelta(days=MAX_TRAVEL_DAYS), day, freq="D")
    return {
        name: np.mean([curtains_by_day[d][name] for d in window], axis=0)
        for name in curtains_by_day[window[0]]
    }


def values_at_exit_day(curtains_by_day, sounding_time, mean_ages_hours):
    """The field in each boundary bin on the day its particles left.

    curtains_by_day: {day: curtain} from ``daily_curtains``. sounding_time: the sounding's time
    (the start of its clock hour). mean_ages_hours: {name: array} of the bins' mean particle
    ages (hours; 0 where the bin is empty), same keys and shapes as the curtains.
    Returns {name: array} in ppb. Raises if an exit day has no field.
    """
    values = {}
    for name, ages in mean_ages_hours.items():
        exit_times = sounding_time - pd.to_timedelta(ages.ravel(), unit="h")
        exit_days = pd.DatetimeIndex(exit_times).normalize()
        flat = np.full(ages.size, np.nan)
        for day in exit_days.unique():
            if day not in curtains_by_day:
                raise ValueError(f"No CAMS field for exit day {day:%Y-%m-%d}")
            chosen = exit_days == day
            flat[chosen] = curtains_by_day[day][name].ravel()[chosen]
        values[name] = flat.reshape(ages.shape)
    return values


def cams_site_column(path, day, lat, lon):
    """CAMS CH4 over the site on one day: its layer interfaces (hPa) and layer values (ppb).

    path: a CAMS daily-mean file (``CH4`` in 1e-9 on hybrid layers; ``hyai``, ``hybi``, ``ps``).
    day: the day (Timestamp); lat, lon: the site (degrees).
    Returns (interfaces_hpa, ch4_ppb): n + 1 interfaces from the surface up (falling pressure)
    and the n layer values between them, in the CAMS cell that contains the site.
    """
    ds = xr.open_dataset(path)
    if ds["CH4"].attrs.get("units") != "1e-9":
        raise ValueError(f"{path}: expected CH4 in 1e-9 (ppb)")
    i_lat = cell_containing(ds["latitude"].values, [lat])[0]
    i_lon = cell_containing(ds["longitude"].values, [lon])[0]
    column = ds.sel(time=day).isel(latitude=i_lat, longitude=i_lon)
    surface_pa = float(column["ps"])
    interfaces_hpa = (column["hyai"].values + column["hybi"].values * surface_pa) / 100.0
    ch4 = column["CH4"].values.astype(float)
    if not (np.diff(interfaces_hpa) < 0).all():
        raise ValueError(f"{path}: CAMS interfaces do not fall in pressure from the surface up")
    return interfaces_hpa, ch4


def mean_over_pressure_layer(bottom_hpa, top_hpa, interfaces_hpa, values):
    """Mean of layered values between two pressures, weighted by the pressure overlap.

    The weight is each source layer's overlap in pressure with the target layer, i.e. its mass
    of air (dp / g; g and water vapour vary negligibly within one layer above 100 hPa).
    interfaces_hpa: n + 1 falling pressures; values: n layer values. Raises if the source layers
    do not cover the target layer.
    """
    lower = np.minimum(interfaces_hpa[:-1], bottom_hpa)
    upper = np.maximum(interfaces_hpa[1:], top_hpa)
    overlap = np.clip(lower - upper, 0.0, None)
    if not np.isclose(overlap.sum(), bottom_hpa - top_hpa):
        raise ValueError(f"Source layers do not cover {bottom_hpa}-{top_hpa} hPa")
    return float((overlap * values).sum() / overlap.sum())


def boundary_shares_and_ages(day, s):
    """Sounding s's boundary shares and mean particle ages (hours), keyed as the curtains."""
    shares, ages = {}, {}
    for name in SHARE_NAMES:
        shares[name] = day[f"particle_locations_{name}"].values[s]
        ages[name] = day[f"mean_age_particles_{name}"].values[s]
    return shares, ages


def model_day(folder, fluxes, curtains_by_day):
    """Rows of model.csv for one processed day folder, and its column footprints.

    fluxes: {source: array on the footprint grid, mol m-2 s-1} for the day's month.
    Units: ppb unless named. Above the modelled levels the column uses the retrieval's prior
    (``prior_upper``); for comparison ``upper_cams`` uses CAMS over the site on the sounding's day
    instead, seen through the kernel: Σ h (a x_CAMS + (1 − a) x_a), with x_CAMS each retrieval
    layer's mean of the CAMS layers it overlaps.
    """
    site, day_date, met = read_day_info(folder)
    day = process_day(folder)
    obs = xr.open_dataset(Path(folder) / f"obs_{site}_{day_date:%Y%m%d}.nc")
    if list(map(str, obs["sounding_id"].values)) != list(map(str, day["sounding_id"].values)):
        raise ValueError(f"{folder}: soundings in the obs file and the footprints differ")
    h = obs["pressure_weights"].values
    a = obs["xch4_averaging_kernel"].values
    xa = obs["ch4_profile_apriori"].values
    n_modelled = day.sizes["release_level"]
    window_curtain = window_mean_curtain(curtains_by_day, day_date)
    rows = []
    for s, sounding_id in enumerate(map(str, day["sounding_id"].values)):
        time = pd.Timestamp(obs["time"].values[s])
        shares, ages = boundary_shares_and_ages(day, s)
        exit_values = values_at_exit_day(curtains_by_day, time, ages)
        background, _ = background_mole_fraction(shares, exit_values)
        background_window, _ = background_mole_fraction(shares, window_curtain)
        w_modelled = float(day["column_weight"].values[s].sum())
        footprint = day["srr"].values[s]
        enhancement = {
            source: column_enhancement(footprint, flux) * MOL_PER_MOL_TO_PPB
            for source, flux in fluxes.items()
        }
        # The retrieval's prior, in two parts. Above the modelled levels the true profile is
        # taken to be the prior, so those levels give h (a x_a + (1 - a) x_a) = h x_a in full.
        # On the modelled levels the prior enters through the retrieval's smoothing,
        # h (1 - a) x_a, which is negative where the kernel exceeds 1 (lower troposphere).
        prior_upper = float((h[s, n_modelled:] * xa[s, n_modelled:]).sum())
        prior_smoothing = float(
            (h[s, :n_modelled] * (1 - a[s, :n_modelled]) * xa[s, :n_modelled]).sum()
        )
        prior_part = prior_upper + prior_smoothing
        # For a split that keeps the kernel off the prior: model = prior column (Σ_all h x_a)
        # + Σ_modelled h a (background − x_a) + enhancement.
        prior_modelled = float((h[s, :n_modelled] * xa[s, :n_modelled]).sum())
        # The same upper levels with CAMS over the site as the true profile.
        boundaries = layer_boundaries_hpa(obs["pressure_levels"].values[s])
        interfaces_hpa, cams_ch4 = cams_site_column(
            cams_file(day_date),
            day_date,
            float(obs["lat"].values[s]),
            float(obs["lon"].values[s]),
        )
        upper_cams = 0.0
        for j in range(n_modelled, h.shape[1]):
            x_cams = mean_over_pressure_layer(
                boundaries[j], boundaries[j + 1], interfaces_hpa, cams_ch4
            )
            upper_cams += h[s, j] * (a[s, j] * x_cams + (1 - a[s, j]) * xa[s, j])
        mean_age_days = sum(np.sum(shares[k] * ages[k]) for k in shares) / sum(
            np.sum(shares[k]) for k in shares
        )
        total_enhancement = sum(enhancement.values())
        model = prior_part + w_modelled * background + total_enhancement
        rows.append(
            {
                "site": site,
                "met": met,
                "sounding_id": sounding_id,
                "time": time,
                "obs": float(obs["xch4"].values[s]),
                "obs_sigma": float(obs["xch4_uncertainty"].values[s]),
                "n_meas": int(obs["n_measurements"].values[s]),
                "w_mod": w_modelled,
                "prior_upper": prior_upper,
                "prior_smoothing": prior_smoothing,
                "prior_part": prior_part,
                "prior_column": prior_upper + prior_modelled,
                "kernel_background_minus_prior": w_modelled * background
                - (prior_modelled - prior_smoothing),
                "background": background,
                "background_window_mean": background_window,
                "mean_exit_age_days": float(mean_age_days) / 24,
                "enh_edgar": enhancement["edgar"],
                "enh_wetlands": enhancement["wetlands"],
                "enh_fires": enhancement["fires"],
                "model": model,
                "model_window_mean": model + w_modelled * (background_window - background),
                "upper_cams": upper_cams,
                "model_upper_cams": model + upper_cams - prior_upper,
                "inside": float(day["particle_fraction_inside"].values[s] / w_modelled),
                "blh": float(day["atmosphere_boundary_layer_thickness"].values[s]),
            }
        )
    return rows, day["srr"].values


def measurements(site, day):
    """Every measurement of a site's day (all instruments): time, xch4 (ppb), qual flag, solar
    zenith angle (degrees)."""
    tables = []
    for path in em27.day_files(site.removeprefix("EM27-"), day):
        raw = em27.read_file(path)
        tables.append(
            pd.DataFrame(
                {
                    "site": site,
                    "instrument": raw.attrs["serial"],
                    "time": raw["time"].values,
                    "xch4": raw["XCH4"].values * 1000,  # ppm -> ppb
                    "qual": raw["qual_flag"].values,
                    # Apparent solar zenith angle (degrees). The files' units attributes of
                    # appSZA and azimuth are swapped: appSZA holds 36-80 degrees through a May
                    # day, azimuth the degrees from south (checked 6 Dec 2026).
                    "sza": raw["appSZA"].values,
                }
            )
        )
    return pd.concat(tables)


def main(out, folders):
    out = Path(out)
    (out / "footprints").mkdir(parents=True, exist_ok=False)
    infos = [read_day_info(folder) for folder in folders]
    days = sorted({day for _, day, _ in infos})

    lat_edges, lon_edges = domain_grid_edges(EUROPE.grid)
    fluxes_by_month = {}
    for month in sorted({day.month for day in days}):
        fluxes_by_month[month] = {
            source: regrid_area_mean(read_edgar_ch4(path), lat_edges, lon_edges)
            for source, path in flux_files(month).items()
        }
        for source, flux in fluxes_by_month[month].items():
            np.save(out / f"flux_{source}_m{month:02d}.npy", flux.values)
    any_flux = next(iter(fluxes_by_month.values()))["edgar"]
    np.save(out / "lat.npy", any_flux["lat"].values)
    np.save(out / "lon.npy", any_flux["lon"].values)

    cams = read_cams_days(days[0] - pd.Timedelta(days=MAX_TRAVEL_DAYS), days[-1])
    curtains_by_day = daily_curtains(cams)
    del cams

    rows = []
    for folder, (site, day, met) in zip(folders, infos, strict=True):
        print(f"{site} {day:%Y-%m-%d} {met}: {folder}", flush=True)
        fluxes = {k: v.values for k, v in fluxes_by_month[day.month].items()}
        day_rows, footprints = model_day(folder, fluxes, curtains_by_day)
        rows += day_rows
        np.save(out / "footprints" / f"{site}_{day:%Y%m%d}_{met}.npy", footprints)
    table = pd.DataFrame(rows)
    table.to_csv(out / "model.csv", index=False)

    site_days = sorted({(site, day) for site, day, _ in infos})
    pd.concat([measurements(site, day) for site, day in site_days]).to_csv(
        out / "measurements.csv", index=False
    )
    summary = table.assign(model_minus_obs=table["model"] - table["obs"])
    print(summary.groupby(["site", "met"])["model_minus_obs"].describe().round(2).to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out", help="a new folder for the outputs")
    parser.add_argument("folders", nargs="+", help="processed EM27 day folders")
    args = parser.parse_args()
    main(args.out, args.folders)
