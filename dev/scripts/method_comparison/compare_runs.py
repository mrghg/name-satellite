"""Simulated CH4 for the five method-comparison runs (docs/method-comparison.md).

Where this sits
---------------
    ``prepare_runs.py`` -> NAME on LOTUS2 -> ``processing`` (A-C) / ``future.processing`` (D, E):
    one footprint file per run in the campaign's ``footprints/<run>/``  ->  **this script**:
    simulated mole fractions per sounding and run, the step-by-step differences between the
    runs, and the figures for the slides.

All five runs release the same 46 soundings (1 Jan 2013, GOSAT-1 v10.0, GOSAT-BRAZIL) and differ
one step at a time:

    A_legacy_setup  legacy release levels (17, X9/X10), no convection, 30 days, SOUTHAMERICA
    B_improved      D19/D21/D22 release levels and 20 km top
    C_convection    B + deep convection New
    D_future_30d    the future method (no side edges, end positions, NAME's recommended physics)
    E_future_10d    D travelling 10 days, as proposed

What is simulated (per sounding, ppb)
-------------------------------------
* **Enhancement**: Σ footprint x flux, the flux EDGAR 2025 for **2013** plus December 2012
  wetlands (WetCHARTs v1.3.3, ensemble mean) and fires (BB4CMIP6, i.e. GFED4s) (``NATURAL``, made
  by ``natural_fluxes.py``; EDGAR has neither), each regridded
  mass-conservatively onto each run's grid (``name_satellite.fluxes``). For like-for-like with A-C,
  D and E are also given the flux inside the SOUTHAMERICA output grid only ("domain"); their own
  value uses the flux everywhere ("global").
* **Background**: CAMS CH4 (TM5-MP 4D-Var v23r2, daily means) where the particles went, weighted
  by their shares (``name_satellite.background``): A-C on the faces and top of the SOUTHAMERICA
  dispersion domain where they left it, D and E where they were at the end of the run, each exit
  bin on the day its particles left (sounding time - mean age). The mean over the run's travel
  window (A-D: 2 Dec 2012 - 1 Jan 2013; E: 22 Dec 2012 - 1 Jan 2013) is kept as a check.
* **A's boundary rule**: legacy gave the top exits and level 17 to the faces, each level's face
  shares renormalised (X6, X10). A's file has its top exits separate (D13), so A is shown with the
  legacy rule, background over the faces only ("A, legacy rule"), and with the new rule, faces and
  top ("A, new rule"). The difference between the two is the boundary-rule step.
* **Loss to OH** (5 Dec 2026): CAMS includes methane's chemical loss and our tracer
  does not, so each background value is also given scaled by exp(-age / lifetime), the age being
  how long before the sounding its particles left the domain (A-C: the exit bin's mean age) or
  ended (D, E: the run's end; top exits: their mean age), with one lifetime everywhere or with
  CESM2-WACCM's OH where and in the month the air left (``LOSSES``). The enhancement is left as
  it is: over 30 days the loss would take < 1 % of a few ppb.
* **EDGAR alone** is also given (``natural.txt`` only), to show what wetlands and fires add.
* Particles still inside the SOUTHAMERICA domain after 30 days (A-C, a few %) have no position:
  the background leaves them out (they count as the mean of the rest).
* **Column mean** = background + enhancement / W, the mean over the modelled column (W = the
  modelled column weight: 0.96 for A's 17 levels, ~0.93 for the others' 16).
* **Simulated XCH4** (to set beside the retrieval): Σ_j h_j [a_j x_j + (1 - a_j) p_j], where h is
  the pressure weight, a the averaging kernel and p the prior, with x_j the model on the modelled
  levels (W x background + enhancement) and the prior above them (the part of Σ h a beyond W).
  The flux and the CAMS field are a first guess, not tuned to the retrieval: the comparison with
  the observations is illustrative.

Writes to OUTPUT_FOLDER (new; one per attempt):

    soundings.csv      one row per sounding and run: enhancement (domain, global), background,
                       W, column mean, simulated XCH4, share left inside, exit-height shares
    loss.txt           the steps and simulated - observed again with the losses to OH
    natural.txt        the wetland and fire enhancements, and the steps and simulated -
                       observed with EDGAR alone, for comparison
    steps.csv          per step between runs: median and 10-90% of the change in background,
                       enhancement / W and column mean
    summary.txt        the same in words
    c*_*.png, i*_*.png comparative (c) and illustrative (i) figures, sized for a 16:9 slide

matplotlib is not a project dependency, and the CAMS months take ~6 GB, so run on LOTUS2 with:

    uv run --with matplotlib python dev/scripts/method_comparison/compare_runs.py OUTPUT_FOLDER
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.colors import LogNorm

from name_satellite.background import (
    background_mole_fraction,
    ch4_on_height_bins,
    curtain_values,
    read_cams_ch4,
)
from name_satellite.domains import SOUTHAMERICA
from name_satellite.fluxes import (
    MOL_PER_MOL_TO_PPB,
    column_enhancement,
    domain_grid_edges,
    edges_match_centres,
    fraction_inside,
    read_edgar_ch4,
    regrid_area_mean,
    regular_grid_edges,
)
from name_satellite.future.footprint_file import finest_footprint, open_footprints
from name_satellite.future.mole_fractions import (
    backgrounds,
    enhancements,
    field_on_coarse_grid,
    fluxes_on_levels,
)

CAMPAIGN = Path(
    "/gws/ssde/j25b/acrg/mattrigby/name-satellite/"
    "GOSAT-BRAZIL_GOSAT-1_v10.0_20130101_method-comparison-2026-12-04"
)
FIELDS = Path("/gws/ssde/j25b/acrg/mattrigby/fields")
EDGAR = FIELDS / "edgar-ch4/EDGAR_2025_GHG_CH4_2013_TOTALS_flx.nc"
CAMS = [
    FIELDS / "cams-ch4/cams73_v23r2_ch4_conc_surface_dm_201212.nc",
    FIELDS / "cams-ch4/cams73_v23r2_ch4_conc_surface_dm_201301.nc",
]
OBS = CAMPAIGN / "records/obs_GOSAT-BRAZIL_20130101.nc"
# CAMS days read: from the start of the 30-day travel (2 Dec 14:58) to the soundings' day; the
# first of Dec too, in case a mean age reaches just past the run's start.
FIRST_DAY, LAST_DAY = "2012-12-01", "2013-01-01"

# Each run: its footprint file, the method that reads it, and its CAMS travel window (days).
RUNS = {
    "A_legacy_setup": {"kind": "improved", "window": ("2012-12-02", "2013-01-01")},
    "B_improved": {"kind": "improved", "window": ("2012-12-02", "2013-01-01")},
    "C_convection": {"kind": "improved", "window": ("2012-12-02", "2013-01-01")},
    "D_future_30d": {"kind": "future", "window": ("2012-12-02", "2013-01-01")},
    "E_future_10d": {"kind": "future", "window": ("2012-12-22", "2013-01-01")},
}
# The rows of the comparison: (label, run, background rule, flux) - "A, legacy rule" is run A
# with the legacy boundary rule; D and E appear with the domain flux and with the global flux.
CASES = {
    "A, legacy rule": ("A_legacy_setup", "faces", "domain"),
    "A, new rule": ("A_legacy_setup", "faces_top", "domain"),
    "B": ("B_improved", "faces_top", "domain"),
    "C": ("C_convection", "faces_top", "domain"),
    "D, domain flux": ("D_future_30d", "end", "domain"),
    "D": ("D_future_30d", "end", "global"),
    "E": ("E_future_10d", "end", "global"),
}
# Each step changes one thing (D: the method, so several physics settings at once).
STEPS = [
    ("A, legacy rule", "A, new rule", "Boundary rule: top exits kept apart (D13)"),
    ("A, new rule", "B", "Release levels and 20 km top (D19, D21, D22)"),
    ("B", "C", "Deep convection on"),
    ("C", "D, domain flux", "Future method (no side edges; end positions; NAME physics)"),
    ("D, domain flux", "D", "Fluxes outside SOUTHAMERICA"),
    ("D", "E", "30 days → 10 days"),
]
# The losses of CH4 to OH tried on the background (``loss_factor``):
# * 11.2: one lifetime everywhere, years: CH4's lifetime against tropospheric OH (Prather et al.
#   2012, GRL). The legacy ACRG code applied the same exp(-mean age / lifetime) to each boundary
#   face for short-lived species (acrg/name/name.py, its boundary-condition loss).
# * "oh": the loss frequency of CESM2-WACCM's monthly OH, scaled to the same 11.2 years, where
#   and in the month the air left the domain or ended (``oh_loss_field.py``, the file OH_FIELD).
LOSSES = (11.2, "oh")
LOSS_LABELS = {None: "no loss", 11.2: "τ 11.2 y everywhere", "oh": "CESM2-WACCM OH"}
OH_FIELD = FIELDS / "ch4-oh-loss/ch4_oh_loss_cesm2-waccm_201212-201301.nc"
# The natural sources EDGAR leaves out, December 2012, in EDGAR's file layout (natural_fluxes.py).
NATURAL = {
    "wetlands": FIELDS / "natural-ch4/ch4_wetcharts-v1.3.3-mean_201212.nc",
    "fires": FIELDS / "natural-ch4/ch4_bb4cmip6-gfed4s_201212.nc",
}
FLUX_LABELS = {False: "EDGAR", True: "EDGAR + wetlands + fires"}
HOURS_PER_YEAR = 365.25 * 24
HEIGHT_BANDS = ["0-5 km", "5-10 km", "10-15 km", "15-20 km", "top", "inside"]
FACES = ("n", "e", "s", "w")

# Style of dev/scripts/figures: one colour per run, recessive axes (dataviz skill: reference
# palette slots blue, aqua, orange, violet; grey for the legacy set-up; direct labels as well).
INK, MUTED, FAINT, SURFACE = "#1f2430", "#52514e", "#d8d5cc", "#fbfaf7"
COLOURS = {"A": "#8a877f", "B": "#257de0", "C": "#00b894", "D": "#f47230", "E": "#6a4ce2"}
NAMES = {
    "A": "A  legacy set-up",
    "B": "B  improved",
    "C": "C  + convection",
    "D": "D  future, 30 days",
    "E": "E  future, 10 days",
}
plt.rcParams.update(
    {
        "font.size": 18,
        "font.family": "DejaVu Sans",
        "axes.edgecolor": MUTED,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
    }
)


def footprint_file(run):
    """The single footprint file in the campaign's ``footprints/<run>/``."""
    files = sorted((CAMPAIGN / "footprints" / run).glob("*.nc"))
    if len(files) != 1:
        raise ValueError(f"{run}: expected one footprint file, found {files}")
    return files[0]


def daily_fields(first_day, last_day):
    """CAMS CH4 binned by height (``ch4_on_height_bins``), one field per day first..last.

    first_day, last_day: dates (inclusive, "YYYY-MM-DD"). Reads the CAMS months in ``CAMS``.
    Returns (days, bins, top, cams): ``days`` a DatetimeIndex; ``bins`` DataArray (day, height,
    lat, lon) and ``top`` (day, lat, lon) in ppb; ``cams`` the daily field (for the figures).
    Raises if a day is missing.
    """
    days = pd.date_range(first_day, last_day, freq="D")
    parts = []
    for path in CAMS:
        cams = read_cams_ch4(path)
        keep = cams["time"].dt.floor("D").isin(days)
        if keep.any():
            parts.append(cams.isel(time=np.flatnonzero(keep.values)))
    cams = xr.concat(parts, dim="time")
    if not (cams["time"].dt.floor("D").values == days.values).all():
        raise ValueError(f"CAMS does not have every day {first_day} - {last_day}")
    bins, top = [], []
    for t in range(len(days)):
        day_bins, day_top = ch4_on_height_bins(cams.isel(time=[t]))
        bins.append(day_bins)
        top.append(day_top)
    bins = xr.concat(bins, dim="day").assign_coords(day=days)
    top = xr.concat(top, dim="day").assign_coords(day=days)
    return days, bins, top, cams


def window_mean(bins, top, window):
    """The daily fields averaged over a run's travel window (start, end), both inclusive."""
    days = slice(pd.Timestamp(window[0]), pd.Timestamp(window[1]))
    return bins.sel(day=days).mean("day"), top.sel(day=days).mean("day")


def day_index(days, times):
    """Index into ``days`` of the day containing each time; raises if one is outside them."""
    index = (pd.DatetimeIndex(np.ravel(times)).floor("D") - days[0]).days.values
    if (index < 0).any() or (index >= len(days)).any():
        raise ValueError(f"A time lies outside the CAMS days {days[0]} - {days[-1]}")
    return index.reshape(np.shape(times))


def aged_values(values_by_day, days, release_time, ages_h, shares):
    """The field in each exit bin on the day the particles left (release time - mean age).

    values_by_day: array (day, *bin shape) in ppb; ages_h: mean age per bin (hours, NaN where
    no particles left); shares: shares per bin. Returns an array (*bin shape) in ppb. Bins with
    no particles take the release day (their share is zero, so it does not matter).
    """
    ages = np.where(shares > 0, ages_h, 0.0)
    if np.isnan(ages).any():
        raise ValueError("A bin with particles has no mean age")
    exit_times = np.datetime64(release_time) - (ages * 3600).astype("timedelta64[s]")
    index = day_index(days, exit_times)
    return np.take_along_axis(values_by_day, index[None], axis=0)[0]


def loss_factor(loss, ages_h, loss_frequency):
    """The share of CH4 left after the air's travel from where it left or ended to the sounding,
    first-order loss: exp(-age / lifetime) (``loss`` a lifetime in years) or exp(-L x age)
    (``loss`` "oh": L the loss frequency where and when the air left, s-1, same shape).
    ages_h: hours, no NaN (bins without particles carry 0; their share is zero)."""
    if loss == "oh":
        return np.exp(-loss_frequency * ages_h * 3600.0)
    return np.exp(-ages_h / (loss * HOURS_PER_YEAR))


def daily_oh_loss(days, grid_of):
    """The OH loss frequency (s-1) for each day, laid out by ``grid_of(bins, top)`` (e.g. the
    domain curtains or the 2.5° grid): the field of the day's month (OH_FIELD, monthly means)."""
    ds = xr.open_dataset(OH_FIELD)
    by_month = {}
    for month in ds["month"].values:
        by_month[str(month)] = grid_of(ds["loss_frequency"].sel(month=month),
                                       ds["loss_frequency_top"].sel(month=month))  # fmt: skip
    missing = {d.strftime("%Y-%m") for d in days} - set(by_month)
    if missing:
        raise ValueError(f"{OH_FIELD.name} has no field for {sorted(missing)}")
    return [by_month[d.strftime("%Y-%m")] for d in days]


def on_edgar_grid(field, edgar):
    """A flux map (mol m-2 s-1) regridded onto EDGAR's regular global grid, for the flux map."""
    lat, lon = edgar["lat"].values, edgar["lon"].values
    lat_edges = regular_grid_edges(lat[0], lat[1] - lat[0], len(lat))
    lon_edges = regular_grid_edges(lon[0], lon[1] - lon[0], len(lon))
    # EDGAR's own coordinates, so the maps add cell by cell (recomputed centres may differ in the
    # last digit, and xarray would then misalign them).
    return edgar.copy(data=regrid_area_mean(field, lat_edges, lon_edges).values)


def flux_inside_domain(flux, domain_edges):
    """The flux with everything outside the SOUTHAMERICA grid set to zero (edge cells in part)."""
    lat, lon = flux["lat"].values, flux["lon"].values
    lat_edges = np.append(lat - np.diff(lat).mean() / 2, lat[-1] + np.diff(lat).mean() / 2)
    lon_edges = np.append(lon - np.diff(lon).mean() / 2, lon[-1] + np.diff(lon).mean() / 2)
    box_lat, box_lon = domain_edges[0][[0, -1]], domain_edges[1][[0, -1]]
    return flux * fraction_inside(lat_edges, lon_edges, box_lat, box_lon)


def height_band_shares(by_height_m, top, inside, weight):
    """Shares of the column by exit (or end) height band, as fractions of W.

    by_height_m: Series of shares indexed by height-bin centre (m above ground); top, inside:
    shares; weight: the column weight W. Returns {band: fraction}.
    """
    shares = {}
    for k, band in enumerate(HEIGHT_BANDS[:4]):
        in_band = (by_height_m.index >= 5000 * k) & (by_height_m.index < 5000 * (k + 1))
        shares[band] = by_height_m[in_band].sum() / weight
    shares["top"] = top / weight
    shares["inside"] = inside / weight
    return shares


def improved_rows(run, flux_on_domain, domain_edges, daily, natural):
    """Rows per sounding for a SOUTHAMERICA run (A-C): enhancement, backgrounds, W, shares.

    daily: {"days", "curtains" (name -> array (day, *face shape)), "window" (name -> array)}.
    Faces + top + inside sum to W (D13), checked here. Backgrounds, each ppb:
    ``background_faces_top_ppb`` (new rule: faces and top) and ``background_faces_ppb`` (legacy
    rule: the faces only, renormalised), with each exit bin sampled on the day its particles left
    (sounding time - the bin's mean age); the ``..._window_ppb`` versions use the window mean.
    natural: {source: {"on_domain": flux on the SOUTHAMERICA grid, mol m-2 s-1, ...}}, giving
    ``enhancement_<source>_domain_ppb``.
    """
    ds = xr.open_dataset(footprint_file(run))
    edges_match_centres(domain_edges[0], ds["latitude"].values)
    edges_match_centres(domain_edges[1], ds["longitude"].values)
    if not np.allclose(ds["height"].values, np.arange(500.0, 20000.0, 1000.0)):
        raise ValueError(f"{run}: unexpected boundary heights")
    footprint_of = dict(zip(ds["footprint_sounding_id"].values, range(ds.sizes["footprint"]),
                            strict=True))  # fmt: skip
    srr = ds["srr"].transpose("footprint", "latitude", "longitude").values
    along = {"n": "longitude", "s": "longitude", "e": "latitude", "w": "latitude"}
    shares_all, ages_all = {}, {}
    for face in FACES:
        dims = ("footprint", "height", along[face])
        shares_all[face] = ds[f"particle_locations_{face}"].transpose(*dims).values
        ages_all[face] = ds[f"mean_age_particles_{face}"].transpose(*dims).values
    dims = ("footprint", "latitude", "longitude")
    shares_all["top"] = ds["particle_locations_top"].transpose(*dims).values
    ages_all["top"] = ds["mean_age_particles_top"].transpose(*dims).values
    inside = ds["particle_fraction_inside"].values
    weights = ds["column_weight"].sum("release_level")
    times = ds["time"].to_series()
    rows = []
    for sounding in ds["sounding_id"].values:
        k = footprint_of[sounding]
        weight = float(weights.sel(sounding_id=sounding))
        shares = {name: shares_all[name][k] for name in shares_all}
        aged = {name: aged_values(daily["curtains"][name], daily["days"], times[sounding],
                                  ages_all[name][k], shares[name])
                for name in shares}  # fmt: skip
        background, exited = background_mole_fraction(shares, aged)
        if not np.isclose(exited + inside[k], weight, rtol=1e-3):
            raise ValueError(f"{run} {sounding}: boundary shares do not add up to W")
        faces_only = {face: shares[face] for face in FACES}
        background_faces, _ = background_mole_fraction(faces_only,
                                                       {f: aged[f] for f in FACES})  # fmt: skip
        ages = {name: np.where(shares[name] > 0, ages_all[name][k], 0.0) for name in shares}
        frequency = {name: aged_values(daily["oh_loss"][name], daily["days"], times[sounding],
                                       ages_all[name][k], shares[name])
                     for name in shares}  # fmt: skip
        with_losses = {}
        for loss in LOSSES:
            lossy = {name: aged[name] * loss_factor(loss, ages[name], frequency[name])
                     for name in shares}  # fmt: skip
            with_losses[f"background_faces_top_loss{loss}_ppb"], _ = background_mole_fraction(
                shares, lossy
            )
            with_losses[f"background_faces_loss{loss}_ppb"], _ = background_mole_fraction(
                faces_only, {f: lossy[f] for f in FACES}
            )
        window_top, _ = background_mole_fraction(shares, daily["window"])
        window_faces, _ = background_mole_fraction(faces_only,
                                                   {f: daily["window"][f] for f in FACES})  # fmt: skip
        by_height = pd.Series(sum(shares[f].sum(axis=1) for f in FACES), index=ds["height"].values)
        row = {
            "sounding_id": sounding,
            "enhancement_domain_ppb": column_enhancement(srr[k], flux_on_domain.values)
            * MOL_PER_MOL_TO_PPB,
            "background_faces_top_ppb": background,
            "background_faces_ppb": background_faces,
            "background_faces_top_window_ppb": window_top,
            "background_faces_window_ppb": window_faces,
            **with_losses,
            "W": weight,
        }
        for source, fields in natural.items():
            enhancement = column_enhancement(srr[k], fields["on_domain"].values)
            row[f"enhancement_{source}_domain_ppb"] = enhancement * MOL_PER_MOL_TO_PPB
        bands = height_band_shares(by_height, shares["top"].sum(), inside[k], weight)
        row.update({f"share {band}": value for band, value in bands.items()})
        rows.append(row)
    return pd.DataFrame(rows).set_index("sounding_id")


def future_rows(run, flux, flux_domain, daily, natural):
    """Rows per sounding for a future run (D, E): enhancements (domain, global), background, W.

    daily: {"days", "coarse" (array (day, end_height, coarse_lat, coarse_lon)), "window"}.
    ``background_end_ppb``: the field at the particles' end positions on the day of the run's
    end (``end_time``), its top exits on the day of sounding time - ``top_exit_mean_age``;
    ``background_end_window_ppb``: the window mean instead; ``background_end_loss<loss>_ppb``:
    with the loss to OH (``loss_factor``, LOSSES), ages from the run's end (end positions) or the
    top exits' mean age. natural: {source: {"global", "domain_only": flux maps, mol m-2 s-1}},
    giving ``enhancement_<source>_domain_ppb`` and ``enhancement_<source>_global_ppb``.
    """
    ds = open_footprints(footprint_file(run))
    to_ppb = MOL_PER_MOL_TO_PPB
    rows = pd.DataFrame(index=pd.Index(ds["sounding_id"].values, name="sounding_id"))
    rows["enhancement_domain_ppb"] = (
        enhancements(ds, fluxes_on_levels(flux_domain))["total"] * to_ppb
    )
    rows["enhancement_global_ppb"] = enhancements(ds, fluxes_on_levels(flux))["total"] * to_ppb
    for source, fields in natural.items():
        for kind, field in (("domain", fields["domain_only"]), ("global", fields["global"])):
            rows[f"enhancement_{source}_{kind}_ppb"] = (
                enhancements(ds, fluxes_on_levels(field))["total"] * to_ppb
            )
    weights = ds["column_weight"].sum("release_level")
    rows["W"] = weights.to_series()
    window = backgrounds(ds, daily["window"])
    rows["background_end_window_ppb"] = window["background_ppb"]
    if not np.allclose(window["share_total"], rows["W"], rtol=1e-3):
        raise ValueError(f"{run}: end-position shares do not add up to W")
    end_day = day_index(daily["days"], ds["end_time"].values)
    top_times = ds["time"].values - (ds["top_exit_mean_age"].values * 3600).astype("timedelta64[s]")
    top_day = day_index(daily["days"], top_times)
    end_age_h = (ds["time"].values - ds["end_time"].values) / np.timedelta64(1, "h")
    top_age_h = ds["top_exit_mean_age"].values
    end = ds["end_positions"].transpose("sounding_id", "end_height", "coarse_lat", "coarse_lon")
    heights = ds["end_height"].values
    for k, sounding in enumerate(rows.index):
        shares = end.sel(sounding_id=sounding).values.astype(float)
        field = daily["coarse"][end_day[k]].copy()
        field[-1] = daily["coarse"][top_day[k]][-1]  # the top exits, on their own day
        rows.loc[sounding, "background_end_ppb"], _ = background_mole_fraction(
            {"end": shares}, {"end": field}
        )
        ages = np.full(shares.shape, end_age_h[k])
        ages[-1] = top_age_h[k] if shares[-1].sum() > 0 else 0.0
        if np.isnan(ages).any() or (ages < 0).any():
            raise ValueError(f"{run} {sounding}: bad end or top-exit age")
        frequency = daily["oh_loss"][end_day[k]].copy()
        frequency[-1] = daily["oh_loss"][top_day[k]][-1]  # the top exits, in their own month
        for loss in LOSSES:
            lossy = field * loss_factor(loss, ages, frequency)
            rows.loc[sounding, f"background_end_loss{loss}_ppb"], _ = background_mole_fraction(
                {"end": shares}, {"end": lossy}
            )
        # end_height: the 20 height bins, then the top exits last (future/file-format.md).
        by_height = pd.Series(shares[:-1].sum(axis=(1, 2)), index=heights[:-1])
        bands = height_band_shares(by_height, shares[-1].sum(), 0.0, rows.loc[sounding, "W"])
        for band, value in bands.items():
            rows.loc[sounding, f"share {band}"] = value
    return rows, ds


def simulated_xch4(obs, weight, background, enhancement):
    """Simulated XCH4 (ppb) per sounding: model on the modelled levels, prior elsewhere.

    obs: the sounding table (indexed by sounding_id); weight, background, enhancement: Series
    by sounding_id (W, ppb, ppb). Σ_j h_j a_j x_j over the modelled levels is W x background +
    enhancement. The rest of Σ h a (the levels above the release top) takes the prior's mean
    there, weighted by h a; every level adds h (1 - a) p.
    """
    h = obs["pressure_weights"].values
    a = obs["xch4_averaging_kernel"].values
    p = obs["ch4_profile_apriori"].values
    ha = pd.DataFrame(h * a, index=obs["sounding_id"].values)
    hap = pd.DataFrame(h * a * p, index=obs["sounding_id"].values)
    prior_part = pd.Series((h * (1 - a) * p).sum(axis=1), index=obs["sounding_id"].values)
    out = {}
    for sounding in weight.index:
        cumulative = ha.loc[sounding].cumsum().values  # levels surface first
        # the levels above the modelled ones: those whose cumulative h a exceeds W
        above = cumulative > weight[sounding] + 1e-6
        rest = ha.loc[sounding].sum() - weight[sounding]
        prior_above = hap.loc[sounding][above].sum() / ha.loc[sounding][above].sum()
        out[sounding] = (weight[sounding] * background[sounding] + enhancement[sounding]
                         + rest * prior_above + prior_part[sounding])  # fmt: skip
    return pd.Series(out)


def quantile_line(values):
    q10, q50, q90 = values.quantile([0.1, 0.5, 0.9])
    return q10, q50, q90


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    obs = xr.open_dataset(OBS).load()
    if (np.diff(obs["pressure_levels"].values, axis=1) > 0).any():
        raise ValueError("Expected retrieval levels surface first (pressure falling)")
    flux = read_edgar_ch4(EDGAR)
    lat_edges, lon_edges = domain_grid_edges(SOUTHAMERICA.grid)
    flux_on_domain = regrid_area_mean(flux, lat_edges, lon_edges)
    flux_domain_only = flux_inside_domain(flux, (lat_edges, lon_edges))
    # Each natural flux on the SOUTHAMERICA grid (A-C), everywhere and inside it only (D, E).
    natural = {}
    for source, path in NATURAL.items():
        field = read_edgar_ch4(path)  # the same layout and units as EDGAR's files
        natural[source] = {
            "on_domain": regrid_area_mean(field, lat_edges, lon_edges),
            "global": field,
            "domain_only": flux_inside_domain(field, (lat_edges, lon_edges)),
        }

    days, bins, top, cams = daily_fields(FIRST_DAY, LAST_DAY)
    curtains = [curtain_values(bins.isel(day=d), top.isel(day=d), SOUTHAMERICA.grid,
                               SOUTHAMERICA.dispersion) for d in range(len(days))]  # fmt: skip
    coarse = np.stack([field_on_coarse_grid(bins.isel(day=d), top.isel(day=d))
                       for d in range(len(days))])  # fmt: skip
    oh_curtains = daily_oh_loss(days, lambda b, t: curtain_values(b, t, SOUTHAMERICA.grid,
                                                                  SOUTHAMERICA.dispersion))  # fmt: skip
    oh_coarse = np.stack(daily_oh_loss(days, field_on_coarse_grid))
    per_run, future_files = {}, {}
    for run, spec in RUNS.items():
        window_bins, window_top = window_mean(bins, top, spec["window"])
        if spec["kind"] == "improved":
            daily = {
                "days": days,
                "curtains": {name: np.stack([c[name] for c in curtains]) for name in curtains[0]},
                "window": curtain_values(window_bins, window_top, SOUTHAMERICA.grid,
                                         SOUTHAMERICA.dispersion),
                "oh_loss": {name: np.stack([c[name] for c in oh_curtains])
                            for name in oh_curtains[0]},
            }  # fmt: skip
            per_run[run] = improved_rows(
                run, flux_on_domain, (lat_edges, lon_edges), daily, natural
            )
        else:
            daily = {"days": days, "coarse": coarse, "oh_loss": oh_coarse,
                     "window": field_on_coarse_grid(window_bins, window_top)}  # fmt: skip
            per_run[run], future_files[run] = future_rows(
                run, flux, flux_domain_only, daily, natural
            )
    fields = {"days": days, "bins": bins, "cams": cams}
    ids = set(per_run["B_improved"].index)
    for run, rows in per_run.items():
        if set(rows.index) != ids:
            raise ValueError(f"{run} has other soundings than B: {set(rows.index) ^ ids}")

    sounding_info = pd.DataFrame(
        {
            "time": obs["time"].values,
            "lat": obs["lat"].values,
            "lon": obs["lon"].values,
            "xch4_observed_ppb": obs["xch4"].values,
            "xch4_uncertainty_ppb": obs["xch4_uncertainty"].values,
        },
        index=pd.Index(obs["sounding_id"].values, name="sounding_id"),
    )
    missing = ids - set(sounding_info.index)
    if missing:
        raise ValueError(f"Soundings not in the obs file: {sorted(missing)}")

    # One table per loss (LOSSES) and flux set (EDGAR alone, or with wetlands and fires).
    all_tables = {}
    for with_natural in (False, True):
        for loss in (None, *LOSSES):
            all_tables[loss, with_natural] = case_table(per_run, obs, sounding_info, loss,
                                                        with_natural)  # fmt: skip
    pd.concat(
        [t.assign(loss=LOSS_LABELS[loss], fluxes=FLUX_LABELS[with_natural])
         for (loss, with_natural), t in all_tables.items()]
    ).to_csv(out / "soundings.csv", index=False)  # fmt: skip
    # EDGAR + wetlands + fires throughout; EDGAR alone only in natural.txt.
    tables = {loss: all_tables[loss, True] for loss in (None, *LOSSES)}
    table = tables[None]
    wide = table.pivot(index="sounding_id", columns="case")  # noqa: PD010 (one row each)
    main_summary(out, table, wide, sounding_info, ids, flux)
    loss_summary(out, tables, sounding_info)
    natural_summary(out, all_tables, sounding_info)

    total_flux = flux + sum(on_edgar_grid(natural[source]["global"], flux) for source in NATURAL)
    figures(out, tables, wide, sounding_info, total_flux, (lat_edges, lon_edges), fields,
            future_files, per_run)  # fmt: skip
    loss_figure(out, tables)


def case_table(per_run, obs, sounding_info, loss, with_natural=False):
    """One row per sounding and case (CASES): background, enhancement, W, column mean, simulated
    XCH4 (ppb), shares, and the sounding's time, place and retrieval. loss: None for no loss, or
    one of LOSSES (the backgrounds with loss to OH, ``loss_factor``). with_natural: add the
    wetland and fire enhancements (NATURAL) to EDGAR's; each source's own enhancement is
    always given (``enhancement_<source>_ppb``)."""
    table = []
    for case, (run, rule, flux_kind) in CASES.items():
        rows = per_run[run]
        column = {"faces": "background_faces", "faces_top": "background_faces_top",
                  "end": "background_end"}[rule]  # fmt: skip
        suffix = "" if loss is None else f"_loss{loss}"
        background = rows[f"{column}{suffix}_ppb"]
        natural = {source: rows[f"enhancement_{source}_{flux_kind}_ppb"] for source in NATURAL}
        enhancement = rows[f"enhancement_{flux_kind}_ppb"]
        if with_natural:
            enhancement = enhancement + sum(natural.values())
        part = pd.DataFrame(
            {
                "case": case,
                "run": run,
                "background_ppb": background,
                "background_window_ppb": rows[f"{column}_window_ppb"],
                "enhancement_ppb": enhancement,
                "W": rows["W"],
                "enhancement_over_W_ppb": enhancement / rows["W"],
                "column_mean_ppb": background + enhancement / rows["W"],
                "xch4_simulated_ppb": simulated_xch4(obs, rows["W"], background, enhancement),
            }
        )
        for source, values in natural.items():
            part[f"enhancement_{source}_ppb"] = values
        for band in HEIGHT_BANDS:
            part[f"share {band}"] = rows[f"share {band}"]
        table.append(part.join(sounding_info))
    return pd.concat(table).rename_axis("sounding_id").reset_index()


def main_summary(out, table, wide, sounding_info, ids, flux):
    """steps.csv and summary.txt (no loss), also printed."""
    steps, lines = [], []
    natural_files = ", ".join(path.name for path in NATURAL.values())
    lines.append(f"Flux: {flux.attrs['source_file']} + wetlands + fires ({natural_files})")
    lines.append(f"Background: CAMS {CAMS[0].name}, "
                 f"{CAMS[1].name}, each exit bin on the day its particles left")  # fmt: skip
    lines.append(f"{len(ids)} soundings, 1 Jan 2013. Changes: median (10-90%), ppb")
    for first, second, what in STEPS:
        row = {"from": first, "to": second, "step": what}
        text = f"{first} -> {second} ({what}):"
        for quantity in ("background_ppb", "enhancement_over_W_ppb", "column_mean_ppb",
                         "xch4_simulated_ppb"):  # fmt: skip
            change = wide[quantity][second] - wide[quantity][first]
            q10, q50, q90 = quantile_line(change)
            row.update({f"{quantity} q10": q10, f"{quantity} median": q50,
                        f"{quantity} q90": q90})  # fmt: skip
            text += f"\n    {quantity:24s} {q50:+6.2f} ({q10:+.2f} to {q90:+.2f})"
        steps.append(row)
        lines.append(text)
    lines.append("")
    lines.append("Per case, median over soundings:")
    medians = table.groupby("case", sort=False)[["background_ppb", "enhancement_ppb", "W",
                                                 "column_mean_ppb", "xch4_simulated_ppb",
                                                 "share top", "share inside"]].median()  # fmt: skip
    lines.append(medians.round(3).to_string())
    lines.append("")
    lines.append("Background sampled by exit day (mean age) minus the travel-window mean, ppb:")
    timing = wide["background_ppb"] - wide["background_window_ppb"]
    for case in CASES:
        q10, q50, q90 = quantile_line(timing[case])
        lines.append(f"    {case:16s} {q50:+6.2f} ({q10:+.2f} to {q90:+.2f})")
    residual = wide["xch4_simulated_ppb"].sub(sounding_info["xch4_observed_ppb"], axis=0)
    lines.append("")
    lines.append("Simulated - observed XCH4 (illustrative), median and SD over soundings:")
    for case in CASES:
        lines.append(
            f"    {case:16s} {residual[case].median():+6.1f}  SD {residual[case].std():.1f}"
        )
    pd.DataFrame(steps).to_csv(out / "steps.csv", index=False)
    (out / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def loss_summary(out, tables, sounding_info):
    """loss.txt: each step's change in simulated XCH4 and simulated - observed, without and with
    the loss to OH; and the single lifetime that would make D and E agree, per sounding.

    D - E shrinks linearly in 1/τ (the loss is ~ background × age / τ, ages 30 and 10 days), so
    from the change with lifetime τ (shrink = D - E without - D - E with τ): D - E is zero at
    lifetime τ × shrink / (D - E without)."""
    xch4 = {lifetime: t.pivot(index="sounding_id", columns="case")["xch4_simulated_ppb"]  # noqa: PD010
            for lifetime, t in tables.items()}  # fmt: skip
    label = LOSS_LABELS
    lines = ["Loss to OH on the background (LOSSES). Simulated XCH4, median (10-90%), ppb", ""]
    lines.append("Background removed by the loss (no loss - with loss), per case:")
    for lifetime in LOSSES:
        removed = xch4[None] - xch4[lifetime]
        text = "  ".join(f"{case} {removed[case].median():.1f}" for case in CASES)
        lines.append(f"    {label[lifetime]:20s} {text}")
    lines.append("")
    for first, second, what in STEPS:
        lines.append(f"{first} -> {second} ({what}):")
        for lifetime, values in xch4.items():
            q10, q50, q90 = quantile_line(values[second] - values[first])
            lines.append(f"    {label[lifetime]:20s} {q50:+6.2f} ({q10:+.2f} to {q90:+.2f})")
    lines.append("")
    lines.append("Simulated - observed XCH4, median (SD):")
    for lifetime, values in xch4.items():
        residual = values.sub(sounding_info["xch4_observed_ppb"], axis=0)
        text = "  ".join(f"{case} {residual[case].median():+.1f} ({residual[case].std():.1f})"
                         for case in CASES)  # fmt: skip
        lines.append(f"    {label[lifetime]:20s} {text}")
    lines.append("")
    tau = 11.2
    without = xch4[None]["D"] - xch4[None]["E"]
    shrink = without - (xch4[tau]["D"] - xch4[tau]["E"])
    closing = tau * shrink / without
    q10, q50, q90 = quantile_line(closing)
    lines.append(f"Lifetime that makes D = E: median {q50:.1f} years ({q10:.1f} to {q90:.1f})")
    for name, part in (("south of 25S", sounding_info["lat"] < -25),
                       ("25S and north", sounding_info["lat"] >= -25)):  # fmt: skip
        ids = part[part].index
        lines.append(f"    {name}: median {closing[ids].median():.1f} years ({len(ids)} soundings)")
    (out / "loss.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def natural_summary(out, all_tables, sounding_info):
    """natural.txt: the wetland and fire enhancements per case, and the steps, D - E and
    simulated - observed with EDGAR alone and with wetlands and fires, for each loss."""
    edgar = all_tables[None, False]
    lines = ["Wetlands (WetCHARTs v1.3.3 mean) and fires (BB4CMIP6/GFED4s), December 2012", ""]
    lines.append("Enhancement per case, median (10-90%), ppb (Σ footprint x flux, before W):")
    for case in CASES:
        part = edgar[edgar["case"] == case]
        text = f"    {case:16s}"
        for column in ("enhancement_ppb", "enhancement_wetlands_ppb", "enhancement_fires_ppb"):
            q10, q50, q90 = quantile_line(part[column])
            name = column.removeprefix("enhancement_").removesuffix("_ppb").replace("ppb", "")
            text += f"  {name or 'EDGAR'} {q50:5.1f} ({q10:.1f}-{q90:.1f})"
        lines.append(text)
    lines.append("")
    xch4 = {key: t.pivot(index="sounding_id", columns="case")["xch4_simulated_ppb"]  # noqa: PD010
            for key, t in all_tables.items()}  # fmt: skip
    lines.append("Simulated XCH4 added by wetlands + fires, median (10-90%), ppb:")
    for case in CASES:
        q10, q50, q90 = quantile_line(xch4[None, True][case] - xch4[None, False][case])
        lines.append(f"    {case:16s} {q50:+6.2f} ({q10:+.2f} to {q90:+.2f})")
    lines.append("")
    for first, second, what in STEPS:
        lines.append(f"{first} -> {second} ({what}):")
        for (loss, with_natural), values in xch4.items():
            q10, q50, q90 = quantile_line(values[second] - values[first])
            label = f"{LOSS_LABELS[loss]}, {FLUX_LABELS[with_natural]}"
            lines.append(f"    {label:46s} {q50:+6.2f} ({q10:+.2f} to {q90:+.2f})")
    lines.append("")
    lines.append("D - E by region, median, ppb:")
    regions = (("south of 25S", sounding_info["lat"] < -25),
               ("25S and north", sounding_info["lat"] >= -25))  # fmt: skip
    for (loss, with_natural), values in xch4.items():
        gap = values["D"] - values["E"]
        text = "  ".join(f"{name} {gap[part[part].index].median():+.1f}" for name, part in regions)
        label = f"{LOSS_LABELS[loss]}, {FLUX_LABELS[with_natural]}"
        lines.append(f"    {label:46s} {text}")
    lines.append("")
    lines.append("Simulated - observed XCH4, median (SD):")
    for (loss, with_natural), values in xch4.items():
        residual = values.sub(sounding_info["xch4_observed_ppb"], axis=0)
        text = "  ".join(f"{case} {residual[case].median():+.1f} ({residual[case].std():.1f})"
                         for case in CASES)  # fmt: skip
        lines.append(f"    {LOSS_LABELS[loss]}, {FLUX_LABELS[with_natural]}:")
        lines.append(f"        {text}")
    (out / "natural.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


# ------------------------------------------------------------------------------------ figures


def case_letter(case):
    return case[0]


def step_figure(out, wide):
    """c1: the change in background, enhancement / W and simulated XCH4 at each step."""
    fig, axes = plt.subplots(1, 3, figsize=(17, 7.6), sharey=True)
    y = np.arange(len(STEPS))[::-1]
    quantities = (("background_ppb", "Background"), ("enhancement_over_W_ppb", "Enhancement / W"),
                  ("xch4_simulated_ppb", "Simulated XCH₄"))  # fmt: skip
    for ax, (quantity, title) in zip(axes, quantities, strict=True):
        for yi, (first, second, _) in zip(y, STEPS, strict=True):
            change = wide[quantity][second] - wide[quantity][first]
            q10, q50, q90 = quantile_line(change)
            colour = COLOURS[case_letter(second)]
            ax.plot([q10, q90], [yi, yi], color=colour, linewidth=3, solid_capstyle="round")
            ax.scatter([q50], [yi], s=140, color=colour, edgecolors=SURFACE, linewidths=2, zorder=3)
            ax.text(q50, yi + 0.28, f"{q50:+.1f}".replace("-", "−"), ha="center", fontsize=15,
                    color=INK)  # fmt: skip
        ax.axvline(0, color=MUTED, linewidth=1)
        ax.set_title(title, loc="left", fontweight="bold", pad=18)
        ax.set_xlabel("Change, ppb")
        ax.set_ylim(-0.6, len(STEPS) - 0.3)
    labels = [f"{first} → {second}\n{what}" for first, second, what in STEPS]
    axes[0].set_yticks(y, labels, fontsize=14)
    axes[0].tick_params(axis="y", length=0)
    fig.text(0.99, 0.01, "Dot: median over the 46 soundings; bar: 10–90%", ha="right",
             fontsize=13, color=MUTED)  # fmt: skip
    fig.tight_layout()
    fig.savefig(out / "c1_steps.png", dpi=110)
    plt.close(fig)


def exit_height_figure(out, table):
    """c2: where the column's air left the domain (A-C) or was at the end (D, E), by height."""
    cases = ["A, new rule", "B", "C", "D", "E"]
    medians = table.groupby("case")[[f"share {b}" for b in HEIGHT_BANDS]].mean() * 100
    fig, ax = plt.subplots(figsize=(16, 7.2))
    x = np.arange(len(HEIGHT_BANDS))
    width = 0.16
    for k, case in enumerate(cases):
        values = medians.loc[case].values
        letter = case_letter(case)
        ax.bar(x + (k - 2) * width, values, width * 0.9, color=COLOURS[letter],
               label=NAMES[letter])  # fmt: skip
        for xi, value in zip(x + (k - 2) * width, values, strict=True):
            if value >= 0.5:
                ax.text(xi, value + 0.6, f"{value:.0f}", ha="center", fontsize=12, color=INK)
    names = ["0–5 km", "5–10 km", "10–15 km", "15–20 km", "through\nthe top", "still inside\n(A–C)"]
    ax.set_xticks(x, names)
    ax.set_ylabel("Share of the modelled column, %")
    ax.legend(loc="upper right", fontsize=15)
    fig.text(0.01, 0.01, "A–C: where particles left SOUTHAMERICA; D, E: where they were at the "
             "end of the run. Mean over the 46 soundings.", fontsize=13, color=MUTED)  # fmt: skip
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(out / "c2_exit_heights.png", dpi=110)
    plt.close(fig)


def scatter_pair(ax, x, y, colour, xlabel, ylabel):
    low = min(x.min(), y.min())
    high = max(x.max(), y.max())
    pad = (high - low) * 0.06
    low, high = low - pad, high + pad
    ax.plot([low, high], [low, high], color=FAINT, linewidth=2, zorder=1)
    ax.scatter(x, y, s=80, color=colour, edgecolors=SURFACE, linewidths=1.2, zorder=2)
    ax.set_xlim(low, high)
    ax.set_ylim(low, high)
    ax.set_aspect("equal")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)


def enhancement_scatter_figure(out, wide):
    """c3: enhancement, B vs C (convection) and C vs D with the same (domain) flux."""
    enhancement = wide["enhancement_ppb"]
    fig, axes = plt.subplots(1, 3, figsize=(17, 6.4))
    scatter_pair(axes[0], enhancement["A, new rule"], enhancement["B"], COLOURS["B"],
                 "A (legacy levels), ppb", "B (improved), ppb")  # fmt: skip
    scatter_pair(axes[1], enhancement["B"], enhancement["C"], COLOURS["C"],
                 "B (no convection), ppb", "C (convection), ppb")  # fmt: skip
    scatter_pair(axes[2], enhancement["C"], enhancement["D, domain flux"], COLOURS["D"],
                 "C, ppb", "D (future), same flux, ppb")  # fmt: skip
    pairs = (("A, new rule", "B"), ("B", "C"), ("C", "D, domain flux"))
    for ax, (first, second) in zip(axes, pairs, strict=True):
        ratio = (enhancement[second] / enhancement[first]).median()
        ax.text(0.04, 0.96, f"median ratio {ratio:.2f}", transform=ax.transAxes, va="top",
                color=MUTED, fontsize=15)  # fmt: skip
    fig.tight_layout(w_pad=3)
    fig.savefig(out / "c3_enhancement_scatter.png", dpi=110)
    plt.close(fig)


def domain_extent(domain_edges):
    lat_edges, lon_edges = domain_edges
    return lon_edges[0], lon_edges[-1], lat_edges[0], lat_edges[-1]


def outline(ax, domain_edges, **style):
    west, east, south, north = domain_extent(domain_edges)
    ax.plot([west, east, east, west, west], [south, south, north, north, south], **style)


def coastlines(ax):
    """Country outlines from the EDGAR land mask are not available; draw a light graticule."""
    ax.grid(color=FAINT, linewidth=0.6)


def flux_map_figure(out, flux, domain_edges, info):
    """i1: the CH4 flux (EDGAR 2013 + wetlands + fires, Dec 2012) over South America, the
    SOUTHAMERICA grid and the 46 soundings."""
    west, east, south, north = domain_extent(domain_edges)
    view = flux.sel(lat=slice(south - 5, north + 5), lon=slice(west - 5, east + 5))
    # mol m-2 s-1 -> g m-2 yr-1: x 16.04 g/mol x seconds per year
    emission = view * 16.04 * 3600 * 24 * 365
    fig, ax = plt.subplots(figsize=(10.5, 9.6))
    image = ax.pcolormesh(view["lon"], view["lat"], emission.where(emission > 0),
                          norm=LogNorm(1e-2, 1e2), cmap="YlOrBr", shading="nearest",
                          rasterized=True)  # fmt: skip
    outline(ax, domain_edges, color=INK, linewidth=1.5)
    ax.text(west + 1, north - 1, "SOUTHAMERICA output grid", va="top", fontsize=14, color=INK)
    ax.scatter(info["lon"], info["lat"], s=60, color=COLOURS["B"], edgecolors="white",
               linewidths=1.2, zorder=3, label="GOSAT soundings, 1 Jan 2013")  # fmt: skip
    ax.legend(loc="lower left", fontsize=14)
    ax.set_aspect("equal")
    ax.set_xlabel("Longitude, °E")
    ax.set_ylabel("Latitude, °N")
    bar = fig.colorbar(image, ax=ax, shrink=0.8, pad=0.02)
    bar.set_label("CH₄ emission (EDGAR + wetlands + fires), g m⁻² yr⁻¹")
    fig.tight_layout()
    fig.savefig(out / "i1_flux_and_soundings.png", dpi=110)
    plt.close(fig)


def cell_areas_m2(lat_edges, lon_edges):
    radius = 6.371e6
    band = np.diff(np.sin(np.radians(lat_edges)))
    width = np.radians(np.diff(lon_edges))
    return radius**2 * band[:, None] * width[None, :]


def example_sounding(wide):
    """The sounding with the median B enhancement (a typical one, not a showcase)."""
    enhancement = wide["enhancement_ppb"]["B"].sort_values()
    return enhancement.index[len(enhancement) // 2]


def footprint_maps_figure(out, sounding, per_run, future_files, domain_edges, info):
    """i2: one sounding's footprint in B, C and E, per unit area, on one colour scale."""
    lat_edges, lon_edges = domain_edges
    area = cell_areas_m2(lat_edges, lon_edges)
    maps = {}
    for run in ("B_improved", "C_convection"):
        ds = xr.open_dataset(footprint_file(run))
        k = list(ds["footprint_sounding_id"].values).index(sounding)
        srr = ds["srr"].isel(footprint=k).transpose("latitude", "longitude")
        maps[run] = (ds["longitude"].values, ds["latitude"].values, srr.values / area)
    future = future_files["E_future_10d"]
    medium = finest_footprint(future, level="medium", sounding_ids=[sounding])
    lat_m = medium["lat"].values
    lon_m = medium["lon"].values
    m_lat_edges = np.append(lat_m - 0.25, lat_m[-1] + 0.25)
    m_lon_edges = np.append(lon_m - 0.25, lon_m[-1] + 0.25)
    maps["E_future_10d"] = (lon_m, lat_m, medium.values / cell_areas_m2(m_lat_edges, m_lon_edges))

    west, east, south, north = domain_extent(domain_edges)
    fig, axes = plt.subplots(1, 3, figsize=(17, 7.6), sharey=True, layout="constrained")
    positive = np.concatenate([d[d > 0].ravel() for _, _, d in maps.values()])
    high = np.quantile(positive, 0.995)
    norm = LogNorm(high / 1e4, high)
    titles = {"B_improved": NAMES["B"], "C_convection": NAMES["C"], "E_future_10d": NAMES["E"]}
    for ax, (run, (lon, lat, density)) in zip(axes, maps.items(), strict=True):
        image = ax.pcolormesh(lon, lat, np.where(density > 0, density, np.nan), norm=norm,
                              cmap="Blues", shading="nearest", rasterized=True)  # fmt: skip
        outline(ax, domain_edges, color=MUTED, linewidth=1)
        ax.scatter([info.loc[sounding, "lon"]], [info.loc[sounding, "lat"]], marker="*", s=260,
                   color=COLOURS["D"], edgecolors="white", linewidths=1, zorder=3)  # fmt: skip
        ax.set_xlim(west - 25, east + 5)
        ax.set_ylim(south - 12, north + 4)
        ax.set_aspect("equal")
        ax.set_title(titles[run], loc="left", fontweight="bold", fontsize=17)
        ax.set_xlabel("Longitude, °E")
        coastlines(ax)
    axes[0].set_ylabel("Latitude, °N")
    bar = fig.colorbar(image, ax=axes, shrink=0.85, extend="both")
    bar.set_label("Footprint per area, (mol/mol) / (mol s⁻¹)")
    time = pd.Timestamp(info.loc[sounding, "time"]).strftime("%H:%M")
    fig.suptitle(f"One sounding ({info.loc[sounding, 'lat']:.1f}°N, "
                 f"{info.loc[sounding, 'lon']:.1f}°E, {time} UTC): the median B enhancement",
                 x=0.01, ha="left", fontsize=16, color=MUTED)  # fmt: skip
    fig.savefig(out / "i2_footprint_maps.png", dpi=110, bbox_inches="tight")
    plt.close(fig)


def xch4_by_latitude_figure(out, table, table_oh, info):
    """i3: observed XCH4 and the simulated XCH4 of A, C and E, by latitude along the tracks, and
    E again with the loss to OH (table_oh: the case table with CESM2-WACCM OH)."""
    fig, ax = plt.subplots(figsize=(16, 7.4))
    ordered = info.sort_values("lat")
    ax.errorbar(ordered["lat"], ordered["xch4_observed_ppb"], yerr=ordered["xch4_uncertainty_ppb"],
                fmt="o", color=INK, ecolor=FAINT, markersize=7, elinewidth=1.5, zorder=4,
                label="GOSAT (bias-corrected)")  # fmt: skip
    for case, letter in (("A, legacy rule", "A"), ("C", "C"), ("E", "E")):
        part = table[table["case"] == case].set_index("sounding_id").loc[ordered.index]
        ax.plot(ordered["lat"], part["xch4_simulated_ppb"], "-", color=COLOURS[letter],
                linewidth=2, marker="o", markersize=6, label=NAMES[letter])  # fmt: skip
        ax.text(ordered["lat"].iloc[-1] + 0.3, part["xch4_simulated_ppb"].iloc[-1], letter,
                color=COLOURS[letter], fontsize=16, fontweight="bold", va="center")  # fmt: skip
    part = table_oh[table_oh["case"] == "E"].set_index("sounding_id").loc[ordered.index]
    ax.plot(ordered["lat"], part["xch4_simulated_ppb"], "--", color=COLOURS["E"], linewidth=2,
            marker="o", markersize=5, markerfacecolor=SURFACE,
            label="E  with loss to OH")  # fmt: skip
    ax.text(ordered["lat"].iloc[-1] + 0.3, part["xch4_simulated_ppb"].iloc[-1], "E, OH",
            color=COLOURS["E"], fontsize=14, va="center")  # fmt: skip
    ax.set_xlabel("Latitude of the sounding, °N")
    ax.set_ylabel("XCH₄, ppb")
    ax.legend(loc="upper left", fontsize=14, ncol=2)
    fig.text(0.01, 0.01, "Simulated: EDGAR 2013 + wetlands + fires, CAMS v23r2 background (dashed: "
             "E with the loss to CESM2-WACCM OH), through each sounding's averaging kernel.", fontsize=13,
             color=MUTED)  # fmt: skip
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(out / "i3_xch4_by_latitude.png", dpi=110)
    plt.close(fig)


def enhancement_maps_figure(out, table, domain_edges):
    """i4: map of the soundings coloured by enhancement, A vs C vs E (same scale)."""
    fig, axes = plt.subplots(1, 3, figsize=(17, 7.8), sharey=True)
    cases = (("A, legacy rule", "A"), ("C", "C"), ("E", "E"))
    high = table[table["case"].isin([c for c, _ in cases])]["enhancement_ppb"].quantile(0.98)
    for ax, (case, letter) in zip(axes, cases, strict=True):
        part = table[table["case"] == case].sort_values("enhancement_ppb")
        image = ax.scatter(part["lon"], part["lat"], c=part["enhancement_ppb"], cmap="YlOrBr",
                           vmin=0, vmax=high, s=120, edgecolors=MUTED, linewidths=0.6)  # fmt: skip
        outline(ax, domain_edges, color=FAINT, linewidth=1)
        ax.set_xlim(-72, -31)
        ax.set_ylim(-38, 4)
        ax.set_aspect("equal")
        ax.set_title(NAMES[letter], loc="left", fontweight="bold", fontsize=17)
        ax.set_xlabel("Longitude, °E")
        coastlines(ax)
        median = part["enhancement_ppb"].median()
        ax.text(0.97, 0.97, f"median {median:.1f} ppb", transform=ax.transAxes, color=MUTED,
                ha="right", va="top",
                fontsize=14)  # fmt: skip
    axes[0].set_ylabel("Latitude, °N")
    bar = fig.colorbar(image, ax=axes, shrink=0.75, pad=0.015, extend="max")
    bar.set_label("Enhancement (EDGAR + wetlands + fires), ppb")
    fig.savefig(out / "i4_enhancement_maps.png", dpi=110, bbox_inches="tight")
    plt.close(fig)


def end_positions_figure(out, fields, future_files, per_run):
    """i5: CAMS 0-5 km over the 30-day window, and where D's and E's air was at the end."""
    window = RUNS["D_future_30d"]["window"]
    bins = fields["bins"].sel(day=slice(*window)).mean("day")
    low = bins.sel(height=slice(0, 5000)).mean("height")
    fig, axes = plt.subplots(1, 2, figsize=(17, 5.6), sharey=True, layout="constrained")
    for ax, run, letter in ((axes[0], "E_future_10d", "E"), (axes[1], "D_future_30d", "D")):
        image = ax.pcolormesh(low["lon"], low["lat"], low, cmap="Greys", vmin=1740, vmax=1880,
                              shading="nearest", rasterized=True)  # fmt: skip
        ds = future_files[run]
        end = (
            ds["end_positions"]
            .sum(["sounding_id", "end_height"])
            .transpose("coarse_lat", "coarse_lon")
        )
        end = end / end.sum() * 100
        lat, lon = ds["coarse_lat"].values, ds["coarse_lon"].values
        jj, ii = np.nonzero(end.values > 0.02)
        ax.scatter(lon[ii], lat[jj], s=end.values[jj, ii] * 150, color=COLOURS[letter],
                   alpha=0.85, edgecolors="none")  # fmt: skip
        ax.set_title(NAMES[letter], loc="left", fontweight="bold", fontsize=17)
        ax.set_aspect("equal")
        ax.set_xlim(-180, 180)
        ax.set_ylim(-80, 65)
        ax.set_xlabel("Longitude, °E")
        median = per_run[run]["background_end_ppb"].median()
        ax.text(0.02, 0.04, f"background, median {median:.0f} ppb", transform=ax.transAxes,
                fontsize=14, color=INK,
                bbox={"facecolor": SURFACE, "edgecolor": "none", "pad": 3})  # fmt: skip
    axes[0].set_ylabel("Latitude, °N")
    bar = fig.colorbar(image, ax=axes, shrink=0.9, extend="both")
    bar.set_label("CAMS CH₄ 0–5 km, ppb")
    fig.suptitle("Where the air was at the end of the run (dot area: share of the 46 columns per "
                 "2.5° cell); CAMS mean 2 Dec–1 Jan", x=0.01, ha="left", fontsize=15,
                 color=MUTED)  # fmt: skip
    fig.savefig(out / "i5_end_positions.png", dpi=110, bbox_inches="tight")
    plt.close(fig)


def cams_timeseries_figure(out, fields, info):
    """i6: CAMS mole fraction over the soundings' region through the 30-day window, by height."""
    cams = fields["cams"]
    lat = slice(info["lat"].min() - 2, info["lat"].max() + 2)
    lon = slice(info["lon"].min() - 2, info["lon"].max() + 2)
    region = cams.sel(lat=lat, lon=lon)
    fig, ax = plt.subplots(figsize=(16, 6.6))
    heights = (("0–1 km", 0, 1000), ("4–5 km", 4000, 5000), ("9–10 km", 9000, 10000))
    shades = ("#0b4f9c", "#257de0", "#8bbcf0")
    for (name, bottom, top), colour in zip(heights, shades, strict=True):
        series = []
        for t in range(region.sizes["time"]):
            ch4 = region["ch4"].isel(time=t).transpose("level", "lat", "lon").values
            z = region["height_agl"].isel(time=t).transpose("interface", "lat", "lon").values
            lower = np.clip(z[:-1], bottom, top)
            upper = np.clip(z[1:], bottom, top)
            metres = upper - lower
            series.append(float(((ch4 * metres).sum(axis=0) / metres.sum(axis=0)).mean()))
        times = region["time"].values
        ax.plot(times, series, color=colour, linewidth=2.4)
        ax.text(times[-1] + np.timedelta64(8, "h"), series[-1], name, color=colour, fontsize=15,
                va="center")  # fmt: skip
    ax.axvspan(np.datetime64("2012-12-22"), np.datetime64("2013-01-01T23:59"), color=FAINT,
               alpha=0.5, zorder=0)  # fmt: skip
    ax.text(np.datetime64("2012-12-22T06"), ax.get_ylim()[1], "E's 10 days", va="top",
            fontsize=14, color=MUTED)  # fmt: skip
    ax.set_ylabel("CAMS CH₄, ppb")
    ax.set_xlim(times[0], times[-1] + np.timedelta64(3, "D"))
    fig.text(0.01, 0.01, "Daily means over the soundings' region (±2° around them), "
             "CAMS v23r2.", fontsize=13, color=MUTED)  # fmt: skip
    fig.autofmt_xdate()
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(out / "i6_cams_timeseries.png", dpi=110)
    plt.close(fig)


def loss_figure(out, tables):
    """c4: each step's change in simulated XCH4 without and with the loss to OH (medians)."""
    # (marker, filled?, legend): open circle without loss, filled circle and diamond with it
    series = [
        (tables[None], "o", False, "no loss"),
        (tables[11.2], "o", True, "τ = 11.2 years everywhere"),
        (tables["oh"], "D", True, "CESM2-WACCM OH (scaled to 11.2 years)"),
    ]
    step_dots_figure(out / "c4_loss.png", series, legend_at="upper right")


def step_dots_figure(path, series, legend_at="lower left"):
    """Each step's change in simulated XCH4 (median dot, 10-90% bar), one row per step and a dot
    per entry of series: [(case table, marker, filled?, legend label)], at most three.
    legend_at: a matplotlib legend location clear of the dots."""
    fig, ax = plt.subplots(figsize=(14, 7.2))
    y = np.arange(len(STEPS))[::-1]
    offsets = (0.22, 0.0, -0.22)
    for (table, marker, filled, name), offset in zip(series, offsets, strict=False):
        xch4 = table.pivot(index="sounding_id", columns="case")["xch4_simulated_ppb"]  # noqa: PD010
        for k, (yi, (first, second, _)) in enumerate(zip(y, STEPS, strict=True)):
            q10, q50, q90 = quantile_line(xch4[second] - xch4[first])
            yy = yi + offset
            colour = COLOURS[case_letter(second)]
            ax.plot([q10, q90], [yy, yy], color=colour, linewidth=2.5, solid_capstyle="round")
            ax.scatter([q50], [yy], s=110, marker=marker, facecolors=colour if filled else SURFACE,
                       edgecolors=colour, linewidths=2, zorder=3,
                       label=name if k == 0 else None)  # fmt: skip
            ax.text(q90 + 0.4, yy, f"{q50:+.1f}".replace("-", "−"), va="center", fontsize=13,
                    color=INK)  # fmt: skip
    ax.axvline(0, color=MUTED, linewidth=1)
    labels = [f"{first} → {second}" for first, second, _ in STEPS]
    ax.set_yticks(y, labels, fontsize=15)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Change in simulated XCH₄, ppb (dot: median; bar: 10–90%)")
    legend = ax.legend(loc=legend_at, fontsize=14)
    for handle, (_, _, filled, _) in zip(legend.legend_handles, series, strict=True):
        handle.set_edgecolor(MUTED)  # the legend shows the marker, not a run's colour
        handle.set_facecolor(MUTED if filled else SURFACE)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def figures(out, tables, wide, info, flux, domain_edges, fields, future_files, per_run):
    """Every figure but c4, with EDGAR + wetlands + fires and no loss (i3 adds E with the loss).
    tables: the case tables by loss (LOSSES, None); flux: the total flux map, mol m-2 s-1."""
    table = tables[None]
    step_figure(out, wide)
    exit_height_figure(out, table)
    enhancement_scatter_figure(out, wide)
    flux_map_figure(out, flux, domain_edges, info)
    sounding = example_sounding(wide)
    footprint_maps_figure(out, sounding, per_run, future_files, domain_edges, info)
    xch4_by_latitude_figure(out, table, tables["oh"], info)
    enhancement_maps_figure(out, table, domain_edges)
    end_positions_figure(out, fields, future_files, per_run)
    cams_timeseries_figure(out, fields, info)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
