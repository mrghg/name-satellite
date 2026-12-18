"""Figures for the GEMMA status slides (Dec 2026): EM27 column footprints against in situ ones,
Weybourne time series, and the solar-zenith-angle (SZA) dependence of the EM27 XCH4.

Where this sits
---------------
After the dense-days EM27 campaign (``EM27-WEY-GUE_202505_dense-days-2026-12-06``: NAME runs,
``legacy_layout`` files and ``dev/scripts/em27/model_xch4.py`` -> ``mole_fractions/``) and the SZA
survey (``dev/scripts/em27/measured_diurnal_survey.py`` -> ``sza_investigation/``). In:

* the EM27 column footprints (legacy layout, XCH4, UKV nested in global met), Weybourne (EM27-WEY)
  and Guernsey (EM27-GUE), May 2025;
* the ACRG in situ footprints (``NAME_footprints/EUROPE/<site>/inert``, UKV met, May 2025):
  Weybourne (WAO, footprints for 20 m), Mace Head, Tacolneston, Ridge Hill;
* the ICOS Weybourne CH4 record (10 m inlet, hourly, ``obs_frozen/2026-07-29``);
* the EM27 daily files (hourly soundings for every May day, ``em27.day_table``);
* EDGAR 2024, WetCHARTs and GFED4s May climatologies (as ``model_xch4.py``).

Out (OUT folder): ``fig_footprints_stations.png``, ``fig_footprint_difference.png``,
``fig_weybourne_timeseries.png``, ``fig_weybourne_zoom.png``, ``fig_sza.png`` and ``numbers.json``
(values quoted on the slides).

Both footprints are in (mol/mol)/(mol m-2 s-1): an in situ footprint gives the change in the
surface mole fraction per unit flux, the column footprint the change in XCH4 (pressure weights and
the averaging kernel already applied, D33). So the same flux map gives each one's enhancement, and
the two can be subtracted directly.

matplotlib and cartopy are not project dependencies:
    uv run --with matplotlib --with cartopy python dev/scripts/figures/make_gemma_status_figures.py OUT
"""

import argparse
import json
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib
import numpy as np
import pandas as pd
import xarray as xr

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, SymLogNorm

from name_satellite import em27
from name_satellite.domains import EUROPE
from name_satellite.fluxes import domain_grid_edges, read_edgar_ch4, regrid_area_mean

CAMPAIGN = Path("/gws/ssde/j25b/acrg/mattrigby/name-em27/EM27-WEY-GUE_202505_dense-days-2026-12-06")
LEGACY = CAMPAIGN / "legacy_layout"
EM27_FP = {
    "EM27-WEY": LEGACY / "EM27-WEY_EM27_PROFFAST_v2.4_202505_UKV/footprints/EM27-WEY-XCH4-column_EUROPE_202505.nc",
    "EM27-GUE": LEGACY / "EM27-GUE_EM27_PROFFAST_v2.4_202505_UKV/footprints/EM27-GUE-XCH4-column_EUROPE_202505.nc",
}  # fmt: skip
INSITU_ROOT = Path("/gws/ssde/j25b/footprints/NAME_footprints/EUROPE")
INSITU = {  # station -> (folder, label)
    "WAO": ("WAO-20magl", "Weybourne, in situ (20 m)"),
    "MHD": ("MHD-10magl", "Mace Head, in situ (10 m)"),
    "TAC": ("TAC-185magl", "Tacolneston, in situ (185 m)"),
    "RGL": ("RGL-90magl", "Ridge Hill, in situ (90 m)"),
}
WAO_OBS = Path("/gws/ssde/j25b/acrg/obs_frozen/2026-07-29/ch4/icos_wao_ch4_10m_20260818.nc")
FIELDS = Path("/gws/ssde/j25b/acrg/mattrigby/fields")
FLUX_FILES = {
    "edgar": FIELDS / "edgar-ch4/EDGAR_2025_GHG_CH4_2024_TOTALS_flx.nc",
    "wetlands": FIELDS / "natural-ch4/ch4_wetcharts-v1.3.3-mean_clim2001-2022_m05.nc",
    "fires": FIELDS / "natural-ch4/ch4_bb4cmip6-gfed4s_clim1997-2015_m05.nc",
}
SCRATCH_CACHE = Path("/work/scratch-pw5/mattrigby/name-satellite/em27_cache")
SITES = {"EM27-WEY": (1.123, 52.951), "EM27-GUE": (-2.60, 49.43)}  # EM27 (lon, lat)
STATION_LONLAT = {"WAO": (1.121, 52.95), "MHD": (-9.904, 53.326), "TAC": (1.139, 52.518),
                  "RGL": (-2.540, 52.000)}  # fmt: skip
# TCCON Harwell (GGG2020) and EM27 SN197 - TCCON airmass slopes, ppb per degree SZA:
# dev/scripts/em27/tccon_harwell_comparison.py, docs/plan.md (Dec 2026).
TCCON_SLOPE = (0.086, 0.018)
EM27_MINUS_TCCON_SLOPE = (-0.152, 0.027)

INK, MUTED, GRID = "#1f2328", "#6b7280", "#e5e7eb"
BLUE, ORANGE, TEAL, RED = "#2563eb", "#d97706", "#0f9d76", "#dc2626"
plt.rcParams.update({
    "font.size": 15, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "font.family": "DejaVu Sans",
    "axes.titlesize": 15, "axes.titleweight": "bold", "axes.titlecolor": INK,
})  # fmt: skip
PPB = 1e9  # mol/mol -> ppb


# ---------------------------------------------------------------------------------- data


def em27_footprints(site):
    """A site's column footprints: DataArray (time, lat, lon), (mol/mol)/(mol m-2 s-1)."""
    with xr.open_dataset(EM27_FP[site]) as ds:
        fp = ds["fp"].load().transpose("time", "lat", "lon")
    return fp


def insitu_footprints(station, times=None):
    """An in situ station's May 2025 footprints (UKV), at the given hours (all if None):
    DataArray (time, lat, lon) renamed to lat/lon, (mol/mol)/(mol m-2 s-1)."""
    folder, _ = INSITU[station]
    path = INSITU_ROOT / folder / "inert" / f"{folder}_NAME_UKV_EUROPE_inert_202505.nc"
    with xr.open_dataset(path) as ds:
        srr = ds["srr"]
        if times is not None:
            srr = srr.sel(time=times)  # raises if an hour is missing
        srr = srr.load().rename(latitude="lat", longitude="lon")
    return srr


def total_flux():
    """EDGAR 2024 + WetCHARTs + GFED4s (May) on the EUROPE grid, mol m-2 s-1 (lat, lon)."""
    lat_edges, lon_edges = domain_grid_edges(EUROPE.grid)
    total = None
    for path in FLUX_FILES.values():
        flux = regrid_area_mean(read_edgar_ch4(path), lat_edges, lon_edges).values
        total = flux if total is None else total + flux
    return total


def em27_hourly_may(code):
    """Every hourly sounding of an EM27 site in May 2025 (time = start of hour, xch4 ppb)."""
    rows = []
    for day in pd.date_range("2025-05-01", "2025-05-31"):
        table = em27.day_table(code, day, SCRATCH_CACHE)
        if table is None or table.sizes["sounding"] == 0:
            continue
        rows.append(pd.DataFrame({"time": table["time"].values, "xch4": table["xch4"].values,
                                  "n": table["n_measurements"].values}))  # fmt: skip
    return pd.concat(rows, ignore_index=True)


def wao_observations():
    """ICOS Weybourne CH4 (10 m), May 2025, hourly (time = start of hour), ppb."""
    with xr.open_dataset(WAO_OBS) as ds:
        may = ds[["mf", "flag"]].sel(time=slice("2025-05-01", "2025-05-31T23:00")).load()
    good = may["flag"].values.astype(str) == "O"  # ICOS: correct after manual QC
    return pd.Series(may["mf"].values[good], index=pd.DatetimeIndex(may["time"].values[good]))


def compute(out):
    """Everything the figures need, saved in OUT/data.npz and OUT/*.csv (slow part: ~minutes)."""
    flux = total_flux()
    lat = lon = None
    saved = {}
    em27_times = {}
    for site in EM27_FP:
        fp = em27_footprints(site)
        lat, lon = fp["lat"].values, fp["lon"].values
        em27_times[site] = pd.DatetimeIndex(fp["time"].values)
        saved[f"mean_{site}"] = fp.mean("time").values
        pd.DataFrame({"time": em27_times[site],
                      "enh_column_ppb": (fp.values * flux).sum(axis=(1, 2)) * PPB}).to_csv(
            out / f"enhancement_{site}.csv", index=False)  # fmt: skip
    wey_times = em27_times["EM27-WEY"]
    for station in INSITU:
        srr = insitu_footprints(station, wey_times)
        saved[f"mean_{station}"] = srr.mean("time").values
        if not (np.allclose(srr["lat"], lat) and np.allclose(srr["lon"], lon, atol=1e-5)):
            raise ValueError(f"{station}: grid differs from the EM27 footprints")
    # WAO: every hour of May, for the surface enhancement time series.
    wao = insitu_footprints("WAO")
    pd.DataFrame({"time": wao["time"].values,
                  "enh_surface_ppb": (wao.values * flux).sum(axis=(1, 2)) * PPB}).to_csv(
        out / "enhancement_WAO.csv", index=False)  # fmt: skip
    np.savez_compressed(out / "data.npz", lat=lat, lon=lon, flux=flux, **saved)
    wao_observations().rename("ch4").to_csv(out / "obs_WAO.csv", index_label="time")
    for code in ("WEY", "GUE"):
        em27_hourly_may(code).to_csv(out / f"obs_EM27-{code}.csv", index=False)


# ------------------------------------------------------------------------------- figures


def map_axes(fig, spec, extent, sites=()):
    """A PlateCarree map with coasts, borders and the given (lon, lat) site markers."""
    ax = fig.add_subplot(spec, projection=ccrs.PlateCarree())
    ax.set_extent(extent, ccrs.PlateCarree())
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"), linewidth=0.6, edgecolor="#374151")
    ax.add_feature(cfeature.BORDERS.with_scale("50m"), linewidth=0.3, edgecolor="#9ca3af")
    for lonlat in sites:
        ax.plot(*lonlat, marker="*", color=RED, markersize=13, markeredgecolor="white",
                transform=ccrs.PlateCarree())  # fmt: skip
    return ax


def distance_km(lat, lon, site):
    """Great-circle distance (km) of every grid cell from a (lon, lat) site."""
    la, lo = np.meshgrid(np.radians(lat), np.radians(lon), indexing="ij")
    la0, lo0 = np.radians(site[1]), np.radians(site[0])
    c = np.sin(la) * np.sin(la0) + np.cos(la) * np.cos(la0) * np.cos(lo - lo0)
    return 6371.0 * np.arccos(np.clip(c, -1, 1))


def share_within(contribution, distance, km):
    """Share of a total enhancement map that comes from cells within km of the site."""
    return float(contribution[distance <= km].sum() / contribution.sum())


def fig_footprints_stations(out, data):
    """2 x 3 maps: EM27 column footprints and in situ footprints, same log colour scale."""
    lat, lon = data["lat"], data["lon"]
    panels = [
        ("mean_EM27-WEY", "Weybourne EM27, XCH4 column", SITES["EM27-WEY"]),
        ("mean_WAO", INSITU["WAO"][1], STATION_LONLAT["WAO"]),
        ("mean_MHD", INSITU["MHD"][1], STATION_LONLAT["MHD"]),
        ("mean_EM27-GUE", "Guernsey EM27, XCH4 column", SITES["EM27-GUE"]),
        ("mean_TAC", INSITU["TAC"][1], STATION_LONLAT["TAC"]),
        ("mean_RGL", INSITU["RGL"][1], STATION_LONLAT["RGL"]),
    ]
    norm = LogNorm(vmin=1e-4, vmax=1e-1)
    fig = plt.figure(figsize=(16.6, 8.4))
    grid = fig.add_gridspec(2, 3, wspace=0.04, hspace=0.12, left=0.01, right=0.91, top=0.95,
                            bottom=0.02)  # fmt: skip
    extent = [-14, 9, 46.5, 60.5]
    for k, (key, title, site) in enumerate(panels):
        ax = map_axes(fig, grid[k // 3, k % 3], extent, [site])
        mesh = ax.pcolormesh(lon, lat, np.where(data[key] > 0, data[key], np.nan), norm=norm,
                             cmap="Blues", shading="nearest", transform=ccrs.PlateCarree())  # fmt: skip
        ax.set_title(title, loc="left", fontsize=15)
    cax = fig.add_axes([0.925, 0.15, 0.015, 0.7])
    bar = fig.colorbar(mesh, cax=cax, extend="both")
    bar.set_label("mean footprint, (mol/mol) / (mol m$^{-2}$ s$^{-1}$)")
    fig.savefig(out / "fig_footprints_stations.png", dpi=150)
    plt.close(fig)


def fig_footprint_difference(out, data, numbers):
    """Weybourne: column footprint, surface footprint and column - surface, same hours."""
    lat, lon = data["lat"], data["lon"]
    column, surface = data["mean_EM27-WEY"], data["mean_WAO"]
    extent = [-12, 16, 46, 60]
    fig = plt.figure(figsize=(16.6, 5.0))
    grid = fig.add_gridspec(1, 6, width_ratios=[1, 1, 0.045, 0.22, 1, 0.045], wspace=0.06, left=0.01,
                            right=0.93, top=0.9, bottom=0.03)  # fmt: skip
    norm = LogNorm(vmin=1e-4, vmax=1e-1)
    for k, (field, title) in enumerate([(column, "EM27 XCH4 column"),
                                        (surface, "In situ (20 m)")]):  # fmt: skip
        ax = map_axes(fig, grid[0, k], extent, [SITES["EM27-WEY"]])
        mesh = ax.pcolormesh(lon, lat, np.where(field > 0, field, np.nan), norm=norm,
                             cmap="Blues", shading="nearest", transform=ccrs.PlateCarree())  # fmt: skip
        ax.set_title(title, loc="left")
    bar = fig.colorbar(mesh, cax=fig.add_subplot(grid[0, 2]), extend="both")
    bar.set_label("(mol/mol) / (mol m$^{-2}$ s$^{-1}$)", fontsize=12)
    ax = map_axes(fig, grid[0, 4], extent, [SITES["EM27-WEY"]])
    mesh = ax.pcolormesh(lon, lat, column - surface, cmap="RdBu_r", shading="nearest",
                         norm=SymLogNorm(linthresh=1e-4, vmin=-1e-1, vmax=1e-1),
                         transform=ccrs.PlateCarree())  # fmt: skip
    ax.set_title("Column − in situ", loc="left")
    bar = fig.colorbar(mesh, cax=fig.add_subplot(grid[0, 5]), extend="both")
    bar.set_label("(mol/mol) / (mol m$^{-2}$ s$^{-1}$)", fontsize=12)
    fig.savefig(out / "fig_footprint_difference.png", dpi=150)
    plt.close(fig)

    # Where each one's modelled enhancement comes from (same fluxes, same 107 hours).
    distance = distance_km(lat, lon, SITES["EM27-WEY"])
    for name, field in (("column", column), ("surface", surface)):
        contribution = field * data["flux"]
        numbers[f"wey_{name}_enh_ppb"] = float(contribution.sum() * PPB)
        for km in (25, 100, 300):
            numbers[f"wey_{name}_share_within_{km}km"] = share_within(contribution, distance, km)
    positive = (column - surface) > 0
    numbers["share_cells_column_gt_surface"] = float(positive.mean())


def fig_weybourne_timeseries(out, numbers, start, end, name, figsize):
    """Weybourne time series: surface CH4, EM27 XCH4 (measured and modelled), and the modelled
    enhancements of both from the same fluxes."""
    obs = pd.read_csv(out / "obs_WAO.csv", parse_dates=["time"]).set_index("time")["ch4"]
    xch4 = pd.read_csv(out / "obs_EM27-WEY.csv", parse_dates=["time"]).set_index("time")
    surface = pd.read_csv(out / "enhancement_WAO.csv", parse_dates=["time"]).set_index("time")
    column = pd.read_csv(out / "enhancement_EM27-WEY.csv", parse_dates=["time"]).set_index("time")
    model = pd.read_csv(CAMPAIGN / "mole_fractions/model.csv", parse_dates=["time"])
    model = model[(model["site"] == "EM27-WEY") & (model["met"] == "UKV")].set_index("time")
    half = pd.Timedelta("30min")  # plot hourly values at the middle of their hour
    window = slice(start, end)

    fig, axes = plt.subplots(3, 1, figsize=figsize, sharex=True,
                             gridspec_kw={"hspace": 0.32, "height_ratios": [1, 1, 1]})  # fmt: skip
    ax = axes[0]
    s = obs[window]
    ax.plot(s.index + half, s.values, color=INK, linewidth=1.4)
    ax.set_ylabel("CH$_4$ (ppb)")
    ax.set_title("Weybourne in situ CH$_4$, measured (ICOS, 10 m)", loc="left")

    ax = axes[1]
    s = xch4[window]
    ax.plot(s.index + half, s["xch4"], "o", color=INK, markersize=5, label="measured")
    m = model[window]
    ax.plot(m.index + half, m["model"], "o", color=BLUE, markersize=5, markerfacecolor="white",
            markeredgewidth=1.5, label="modelled (UKV in global met)")  # fmt: skip
    ax.set_ylabel("XCH$_4$ (ppb)")
    ax.set_title("Weybourne EM27/SUN XCH$_4$, hourly", loc="left")
    ax.legend(loc="lower right", bbox_to_anchor=(1, 0.98), frameon=False, ncol=2, fontsize=13)

    ax = axes[2]
    s = surface[window]
    ax.plot(s.index + half, s["enh_surface_ppb"], color=ORANGE, linewidth=1.6,
            label="in situ (20 m footprints)")  # fmt: skip
    c = column[window]
    ax.plot(c.index + half, c["enh_column_ppb"], "o", color=BLUE, markersize=5,
            label="EM27 XCH$_4$ column")  # fmt: skip
    ax.set_ylabel("enhancement (ppb)")
    ax.set_title("Modelled enhancement, same fluxes", loc="left")
    ax.legend(loc="lower right", bbox_to_anchor=(1, 0.98), frameon=False, ncol=2, fontsize=13)
    ax.set_ylim(bottom=0)
    ax.set_xlim(pd.Timestamp(start), pd.Timestamp(end) + pd.Timedelta("1D"))
    import matplotlib.dates as mdates

    ax.xaxis.set_major_locator(mdates.DayLocator(interval=1 if name.endswith("zoom") else 3))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d %b"))
    fig.align_ylabels(axes)
    fig.savefig(out / f"fig_{name}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    joined = pd.concat([surface["enh_surface_ppb"], column["enh_column_ppb"]], axis=1,
                       join="inner")  # fmt: skip
    numbers["wey_hours"] = len(joined)
    numbers["wey_surface_enh_mean_ppb"] = float(joined["enh_surface_ppb"].mean())
    numbers["wey_column_enh_mean_ppb"] = float(joined["enh_column_ppb"].mean())
    numbers["wey_model_enh_correlation"] = float(joined.corr().iloc[0, 1])
    both = pd.concat([obs, xch4["xch4"]], axis=1, join="inner")
    numbers["wey_obs_hours_matched"] = len(both)
    numbers["wey_obs_correlation"] = float(both.corr().iloc[0, 1])
    numbers["wey_obs_xch4_minus_surface_mean"] = float((both["xch4"] - both["ch4"]).mean())
    numbers["wey_obs_surface_sd"] = float(obs.std())
    numbers["wey_obs_xch4_sd"] = float(xch4["xch4"].std())


def fig_sza(out, numbers):
    """(a) Measured - modelled XCH4 (daily anomalies) against SZA, Weybourne and Guernsey;
    (b) the airmass slope of every EM27 in the network, with TCCON Harwell."""
    model = pd.read_csv(CAMPAIGN / "mole_fractions/model.csv", parse_dates=["time"])
    model = model[model["met"] == "UKV"].copy()
    meas = pd.read_csv(CAMPAIGN / "mole_fractions/measurements.csv", parse_dates=["time"])
    meas = meas[meas["qual"] == 1]
    meas["hour"] = meas["time"].dt.floor("h")
    sza = meas.groupby(["site", "hour"])["sza"].mean().rename("sza").reset_index()
    model = model.merge(sza, left_on=["site", "time"], right_on=["site", "hour"], how="left")
    if model["sza"].isna().any():
        raise ValueError("a sounding has no measurements for its SZA")
    model["day"] = model["time"].dt.normalize()
    model["resid"] = model["obs"] - model["model"]
    model["anom"] = model["resid"] - model.groupby(["site", "day"])["resid"].transform("mean")
    lon = model["site"].map(lambda s: SITES[s][0])
    noon = 12.0 - lon / 15.0  # UTC hours (equation of time ~ -4 min in May, ignored)
    mid = model["time"].dt.hour + 0.5
    model["morning"] = mid < noon

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(16.6, 6.6), gridspec_kw={"width_ratios": [1.25, 1],
                                                                       "wspace": 0.45})  # fmt: skip
    for morning, marker, label in ((True, "o", "morning"), (False, "s", "afternoon")):
        sel = model[model["morning"] == morning]
        ax.plot(sel["sza"], sel["anom"], marker, color=BLUE if morning else ORANGE, markersize=6,
                alpha=0.8, label=f"{label} ({len(sel)} hours)")  # fmt: skip
    slope, intercept = np.polyfit(model["sza"], model["anom"], 1)
    x = np.array([28, 78])
    ax.plot(x, slope * x + intercept, color=INK, linewidth=2, label=f"fit: {slope:+.2f} ppb/°")
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.set_xlabel("solar zenith angle (°)")
    ax.set_ylabel("measured − modelled XCH$_4$,\nanomaly from daily mean (ppb)")
    ax.set_title("Weybourne + Guernsey, May 2025 (18 days)", loc="left")
    ax.legend(frameon=False, fontsize=13, loc="lower left")
    numbers["sza_resid_slope_ppb_per_deg"] = float(slope)

    inst = pd.read_csv(CAMPAIGN / "sza_investigation/network_survey/summary_by_instrument.csv")
    inst["label"] = (
        inst["site"].str.capitalize().str.replace("Ucl", "UCL") + " " + inst["instrument"]
    )
    inst = inst.sort_values("xch4_ppb_a", ascending=False).reset_index(drop=True)
    y = np.arange(len(inst))
    bx.errorbar(inst["xch4_ppb_a"], y, xerr=2 * inst["xch4_ppb_a_se"], fmt="o", color=INK,
                ecolor=MUTED, capsize=0, markersize=6)  # fmt: skip
    extra = [("TCCON Harwell (GGG2020)", TCCON_SLOPE, TEAL),
             ("EM27 − TCCON, Harwell 2023", EM27_MINUS_TCCON_SLOPE, RED)]  # fmt: skip
    for k, (_label, (a, se), colour) in enumerate(extra):
        yy = len(inst) + 0.6 + k
        bx.errorbar(a, yy, xerr=2 * se, fmt="D", color=colour, ecolor=colour, markersize=7)
    bx.set_yticks([*y, len(inst) + 0.6, len(inst) + 1.6])
    bx.set_yticklabels(list(inst["label"] + " (" + inst["n_days"].astype(str) + " d)")
                       + [e[0] for e in extra], fontsize=12)  # fmt: skip
    bx.axvline(0, color=MUTED, linewidth=0.8)
    bx.set_xlabel("XCH$_4$ airmass slope (ppb per ° SZA, ±2 s.e.)")
    bx.set_title("Every EM27 in the network, Sep 2024 – Oct 2026", loc="left")
    bx.invert_yaxis()
    bx.grid(axis="y", visible=False)
    numbers["network_median_slope"] = float(inst["xch4_ppb_a"].median())
    fig.savefig(out / "fig_sza.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def figures(out):
    data = dict(np.load(out / "data.npz"))
    numbers = {}
    fig_footprints_stations(out, data)
    fig_footprint_difference(out, data, numbers)
    fig_weybourne_timeseries(out, numbers, "2025-05-01", "2025-05-31", "weybourne_timeseries",
                             (16.6, 8.2))  # fmt: skip
    fig_weybourne_timeseries(out, {}, "2025-05-09", "2025-05-14", "weybourne_zoom", (16.6, 8.2))
    fig_sza(out, numbers)
    (out / "numbers.json").write_text(json.dumps(numbers, indent=2) + "\n")
    print(json.dumps(numbers, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out", help="output folder (made if missing)")
    parser.add_argument("--figures-only", action="store_true", help="reuse OUT/data.npz etc.")
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if not args.figures_only:
        compute(out)
    figures(out)
