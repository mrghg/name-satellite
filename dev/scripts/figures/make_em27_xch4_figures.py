"""Figures for the slides on one EM27 day (first: Weybourne, 12 May 2025): modelled vs measured XCH4.

Where this sits
---------------
After ``dev/scripts/em27/model_xch4.py``, whose output folder this reads (``model.csv``,
``measurements.csv``, the footprint and flux arrays), for one site and day. Writes into the same
folder's subfolder ``<SITE>_<YYYYMMDD>/``, sized for a 16:9 slide:

* ``fig_timeseries.png``: hourly measured XCH4 and the model with UKV and with global met;
* ``fig_background.png``: the CAMS background by hour (exit day, and the 30-day window mean),
  and the mean exit age of the boundary particles;
* ``fig_enhancement.png``: enhancement by hour and source (EDGAR, wetlands, fires), and a map of
  where the UKV day-mean enhancement comes from.

The footprint maps (``fig_footprints_hours.png``, ``fig_ukv_vs_global.png``) do not depend on the
background or fluxes and are not redrawn.

matplotlib and cartopy are not project dependencies:
    uv run --with matplotlib --with cartopy python dev/scripts/figures/make_em27_xch4_figures.py \
        FOLDER --site EM27-WEY --day 2025-05-12
"""

import argparse
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

# The style of the first EM27 slides (4 Dec 2026).
INK, MUTED, GRID = "#1f2328", "#6b7280", "#e5e7eb"
UKV, GLOBAL, OBS = "#2563eb", "#d97706", "#111827"
SOURCE_COLOURS = {"enh_edgar": "#6b7280", "enh_wetlands": "#0f9d76", "enh_fires": "#dc2626"}
SOURCE_LABELS = {"enh_edgar": "EDGAR 2024", "enh_wetlands": "wetlands (WetCHARTs, May clim.)",
                 "enh_fires": "fires (GFED4s, May clim.; ~0.03)"}  # fmt: skip
SITE = (1.123, 52.951)  # Weybourne (lon, lat)
plt.rcParams.update({
    "font.size": 13, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "font.family": "DejaVu Sans",
})  # fmt: skip


def half_hour_later(times):
    """Plot hourly soundings at the middle of their clock hour."""
    return times + pd.Timedelta("30min")


def map_axes(fig, position, extent):
    """A PlateCarree map with coasts, borders and the site."""
    ax = fig.add_subplot(*position, projection=ccrs.PlateCarree())
    ax.set_extent(extent, ccrs.PlateCarree())
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"), linewidth=0.6, edgecolor="#374151")
    ax.add_feature(cfeature.BORDERS.with_scale("50m"), linewidth=0.3, edgecolor="#9ca3af")
    ax.plot(*SITE, marker="*", color="#dc2626", markersize=12, markeredgecolor="white",
            transform=ccrs.PlateCarree())  # fmt: skip
    return ax


def day_label(table):
    """The x-axis label: the soundings' day."""
    return f"{table['time'].iloc[0]:%-d %B %Y} (UTC)"


def timeseries(folder, table, measurements):
    fig, ax = plt.subplots(figsize=(13, 6.0))
    good = measurements[measurements["qual"] == 1]
    ax.scatter(good["time"], good["xch4"], s=10, color="#9ca3af",
               label="EM27 measurements (qual_flag 1)", zorder=2)  # fmt: skip
    ukv, glob = table[table["met"] == "UKV"], table[table["met"] == "global"]
    ax.errorbar(half_hour_later(ukv["time"]), ukv["obs"], yerr=ukv["obs_sigma"], fmt="o",
                color=OBS, markersize=7, capsize=3, label="Hourly mean (± largest σ)", zorder=4)  # fmt: skip
    ax.plot(half_hour_later(ukv["time"]), ukv["model"], "-", color=UKV, linewidth=2.2, marker="s",
            markersize=5, label="Model, UKV met", zorder=5)  # fmt: skip
    if not glob.empty:  # a global-met run of the same day, when there is one
        ax.plot(half_hour_later(glob["time"]), glob["model"], "-", color=GLOBAL, linewidth=2.2,
                marker="^", markersize=5, label="Model, global met", zorder=5)  # fmt: skip
    # The same model with CAMS instead of the retrieval's prior above 100 hPa.
    ax.plot(half_hour_later(ukv["time"]), ukv["model_upper_cams"], "--", color=UKV,
            linewidth=1.6, label="UKV, CAMS above 100 hPa", zorder=5)  # fmt: skip
    if not glob.empty:
        ax.plot(half_hour_later(glob["time"]), glob["model_upper_cams"], "--", color=GLOBAL,
                linewidth=1.6, label="global, CAMS above 100 hPa", zorder=5)  # fmt: skip
    ax.set_ylabel("XCH4 (ppb)")
    ax.set_xlabel(day_label(table))
    ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%H:%M"))
    ax.legend(frameon=False, loc="upper left", ncol=3, fontsize=11)
    low = (
        min(good["xch4"].quantile(0.01), table["model"].min(), table["model_upper_cams"].min()) - 3
    )
    high = max(good["xch4"].quantile(0.99), table["model"].max()) + 6
    ax.set_ylim(low, high)
    fig.savefig(folder / "fig_timeseries.png", dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def background(folder, table):
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13, 6.0), gridspec_kw={"width_ratios": [1.6, 1]})
    for met, colour, marker in (("UKV", UKV, "s"), ("global", GLOBAL, "^")):
        rows = table[table["met"] == met]
        if rows.empty:
            continue
        t = half_hour_later(rows["time"])
        ax.plot(t, rows["background"], "-", color=colour, marker=marker, linewidth=2.2,
                label=f"exit day, {met} met")  # fmt: skip
        ax.plot(t, rows["background_window_mean"], "--", color=colour, linewidth=1.4,
                label=f"30-day mean, {met} met")  # fmt: skip
        ax2.plot(t, rows["mean_exit_age_days"], "-", color=colour, marker=marker, linewidth=2.2,
                 label=f"{met} met")  # fmt: skip
    ax.set_ylabel("Background CH4 at the domain edge (ppb)")
    ax.set_title("CAMS v25r1 where and when the air left", fontsize=13, color=INK)
    ax.legend(frameon=False, fontsize=11)
    ax2.set_ylabel("Mean age at exit (days)")
    ax2.set_title("How long ago it left", fontsize=13, color=INK)
    ax2.set_ylim(0, None)
    ax2.legend(frameon=False, fontsize=11)
    for a in (ax, ax2):
        a.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%H:%M"))
        a.set_xlabel(day_label(table))
    fig.tight_layout()
    fig.savefig(folder / "fig_background.png", dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def enhancement(folder, table, lat, lon, footprint_ukv, total_flux):
    fig = plt.figure(figsize=(13, 6.0))
    ax = fig.add_subplot(1, 2, 1)
    ukv = table[table["met"] == "UKV"].reset_index(drop=True)
    glob = table[table["met"] == "global"].reset_index(drop=True)
    x = np.arange(len(ukv))
    # UKV stacked by source; the global-met total as markers on top.
    bottom = np.zeros(len(ukv))
    for source, colour in SOURCE_COLOURS.items():
        ax.bar(x, ukv[source], 0.7, bottom=bottom, color=colour, label=SOURCE_LABELS[source])
        bottom += ukv[source].values
    top = bottom.max()
    if not glob.empty:
        global_total = sum(glob[source] for source in SOURCE_COLOURS)
        ax.plot(x, global_total, "^", color=GLOBAL, markersize=9, markeredgecolor="white",
                label="total, global met")  # fmt: skip
        top = max(top, global_total.max())
    ax.set_xticks(x[::2])
    ax.set_xticklabels([f"{t:%H}:00" for t in ukv["time"]][::2])
    ax.set_ylabel("Enhancement in XCH4 (ppb)")
    ax.set_ylim(0, 1.35 * top)
    ax.set_axisbelow(True)
    ax.set_title("By hour and source (bars: UKV met)", fontsize=12, color=INK)
    ax.legend(frameon=False, fontsize=10.5, loc="upper left", ncol=2)
    ax2 = map_axes(fig, (1, 2, 2), [-12, 22, 44, 62])
    contribution = footprint_ukv.mean(0) * total_flux * 1e9
    mesh = ax2.pcolormesh(lon, lat, np.where(contribution > 0, contribution, np.nan),
                          norm=LogNorm(1e-3, 0.3), cmap="YlOrRd", shading="nearest",
                          transform=ccrs.PlateCarree())  # fmt: skip
    ax2.set_title("Where it comes from (UKV, day mean, all sources)", fontsize=12, color=INK)
    fig.colorbar(mesh, ax=ax2, orientation="horizontal", fraction=0.05, pad=0.06,
                 aspect=30).set_label("ppb per grid cell", color=INK)  # fmt: skip
    fig.savefig(folder / "fig_enhancement.png", dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main(folder, site, day):
    folder = Path(folder)
    day = pd.Timestamp(day)
    table = pd.read_csv(folder / "model.csv", parse_dates=["time"])
    table = table[(table["site"] == site) & (table["time"].dt.normalize() == day)]
    measurements = pd.read_csv(folder / "measurements.csv", parse_dates=["time"])
    measurements = measurements[
        (measurements["site"] == site) & (measurements["time"].dt.normalize() == day)
    ]
    if table.empty or measurements.empty:
        raise ValueError(f"No soundings or measurements for {site} on {day:%Y-%m-%d} in {folder}")
    lat, lon = np.load(folder / "lat.npy"), np.load(folder / "lon.npy")
    total_flux = sum(
        np.load(folder / f"flux_{s}_m{day.month:02d}.npy") for s in ("edgar", "wetlands", "fires")
    )
    footprint = np.load(folder / "footprints" / f"{site}_{day:%Y%m%d}_UKV.npy")
    out = folder / f"{site}_{day:%Y%m%d}"
    out.mkdir(exist_ok=True)
    timeseries(out, table, measurements)
    background(out, table)
    enhancement(out, table, lat, lon, footprint, total_flux)
    print(f"figures written to {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder", help="model_xch4.py's output folder")
    parser.add_argument("--site", required=True, help="e.g. EM27-WEY")
    parser.add_argument("--day", required=True, help="YYYY-MM-DD")
    args = parser.parse_args()
    main(args.folder, args.site, args.day)
