"""The diurnal cycle of measured and modelled XCH4 at EM27 sites, over many days.

Where this sits
---------------
After ``dev/scripts/em27/model_xch4.py``, whose output folder this reads (``model.csv``,
``measurements.csv``). It asks whether the model's daily shape differs from the measurements'
(on the 12 May 2025 test day the measurements fell through the day and the model rose), and
which term of the model column makes the model's shape.

Method
------
* Only the UKV-met rows (the default set-up, D32).
* **Daily anomalies.** Each day's mean is taken off the measured and the modelled XCH4 (and off
  every model term) separately, so offsets that change from day to day (background, fluxes not
  for the day) do not hide the shape. A day needs at least ``MIN_HOURS_PER_DAY`` soundings.
* **By hour of day** (UTC; the sounding's clock hour): mean anomaly over the days, with its
  standard error; hours with fewer than ``MIN_DAYS_PER_HOUR`` days are dropped.
* **Model terms.** model = prior column (Σ h x_a, all levels) + Σ_modelled h a (background −
  x_a) + enhancement. This split keeps the averaging kernel off the prior: written as W ·
  background + Σ h (1 − a) x_a + ..., two large terms (±15 ppb on 12 May 2025) follow the
  kernel's change with solar zenith angle and nearly cancel. The anomaly of the model is the sum
  of the terms' anomalies.
* **Solar zenith angle.** The hourly mean apparent solar zenith angle of the good measurements,
  to look for a retrieval dependence on airmass (measured − modelled anomaly against SZA).

Out (in the folder given): ``diurnal_<SITE>.csv`` (by hour: anomalies, standard errors, number
of days, SZA), ``fig_diurnal.png`` (measured vs modelled anomalies by hour, one panel per site),
``fig_diurnal_terms.png`` (the model terms' anomalies), ``fig_diurnal_sza.png`` (measured −
modelled anomaly against SZA), and a printed summary.

matplotlib is not a project dependency:
    uv run --with matplotlib python dev/scripts/em27/diurnal_cycle.py FOLDER
"""

import argparse
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

MIN_HOURS_PER_DAY = 4
MIN_DAYS_PER_HOUR = 3
TERMS = {
    "prior_column": "prior column, Σ h x_a",
    "kernel_background_minus_prior": "Σ h a (background − x_a)",
    "enhancement": "enhancement (EDGAR + wetlands + fires)",
}
INK, MUTED, GRID = "#1f2328", "#6b7280", "#e5e7eb"
OBS, MODEL = "#111827", "#2563eb"
TERM_COLOURS = {"prior_column": "#9ca3af", "kernel_background_minus_prior": "#2563eb",
                "enhancement": "#d97706"}  # fmt: skip
plt.rcParams.update({
    "font.size": 13, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "font.family": "DejaVu Sans",
})  # fmt: skip


def read_soundings(folder):
    """UKV-met soundings with the model terms, the day, the hour and the hourly mean SZA."""
    table = pd.read_csv(Path(folder) / "model.csv", parse_dates=["time"])
    table = table[table["met"] == "UKV"].copy()
    table["day"] = table["time"].dt.normalize()
    table["hour"] = table["time"].dt.hour
    table["enhancement"] = table[["enh_edgar", "enh_wetlands", "enh_fires"]].sum(axis=1)
    check = table[list(TERMS)].sum(axis=1) - table["model"]
    if check.abs().max() > 1e-6:
        raise ValueError("The model terms do not add up to the model")

    meas = pd.read_csv(Path(folder) / "measurements.csv", parse_dates=["time"])
    meas = meas[meas["qual"] == 1]
    meas["clock_hour"] = meas["time"].dt.floor("h")
    sza = meas.groupby(["site", "clock_hour"])["sza"].mean().rename("sza")
    table = table.join(sza, on=["site", "time"])
    if table["sza"].isna().any():
        raise ValueError("A sounding has no good measurements in its hour")
    return table


def daily_anomalies(table):
    """Each quantity minus its day's mean, per site; days with too few soundings dropped."""
    columns = ["obs", "model", *TERMS]
    counts = table.groupby(["site", "day"])["obs"].transform("size")
    kept = table[counts >= MIN_HOURS_PER_DAY].copy()
    means = kept.groupby(["site", "day"])[columns].transform("mean")
    for column in columns:
        kept[f"{column}_anom"] = kept[column] - means[column]
    kept["obs_minus_model_anom"] = kept["obs_anom"] - kept["model_anom"]
    return kept


def by_hour(anomalies):
    """Mean anomaly and standard error by site and hour; hours with too few days dropped."""
    columns = [c for c in anomalies.columns if c.endswith("_anom")] + ["sza"]
    grouped = anomalies.groupby(["site", "hour"])
    table = grouped[columns].mean()
    errors = grouped[columns].sem().add_suffix("_se")
    table = table.join(errors)
    table["n_days"] = grouped.size()
    return table[table["n_days"] >= MIN_DAYS_PER_HOUR].reset_index()


def plot_diurnal(hourly, anomalies, out):
    """Measured and modelled anomalies by hour; the title gives the days used at the site."""
    sites = sorted(hourly["site"].unique())
    fig, axes = plt.subplots(1, len(sites), figsize=(13, 5.6), sharey=True, squeeze=False)
    for ax, site in zip(axes[0], sites, strict=True):
        rows = hourly[hourly["site"] == site]
        x = rows["hour"] + 0.5
        ax.errorbar(x, rows["obs_anom"], yerr=rows["obs_anom_se"], fmt="o-", color=OBS,
                    capsize=3, linewidth=2, label="measured")  # fmt: skip
        ax.errorbar(x, rows["model_anom"], yerr=rows["model_anom_se"], fmt="s-", color=MODEL,
                    capsize=3, linewidth=2, label="model (UKV)")  # fmt: skip
        ax.axhline(0, color=MUTED, linewidth=0.8)
        n_days = anomalies.loc[anomalies["site"] == site, "day"].nunique()
        ax.set_title(f"{site}  ({n_days} days)", fontsize=13, color=INK)
        ax.set_xlabel("Hour of day (UTC)")
    axes[0][0].set_ylabel("XCH4 minus its daily mean (ppb)")
    axes[0][0].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out / "fig_diurnal.png", dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_terms(hourly, out):
    sites = sorted(hourly["site"].unique())
    fig, axes = plt.subplots(1, len(sites), figsize=(13, 5.6), sharey=True, squeeze=False)
    for ax, site in zip(axes[0], sites, strict=True):
        rows = hourly[hourly["site"] == site]
        x = rows["hour"] + 0.5
        for term, label in TERMS.items():
            ax.plot(x, rows[f"{term}_anom"], "-o", color=TERM_COLOURS[term], markersize=4,
                    linewidth=2, label=label)  # fmt: skip
        ax.plot(x, rows["model_anom"], "--", color=INK, linewidth=1.5, label="model (sum)")
        ax.axhline(0, color=MUTED, linewidth=0.8)
        ax.set_title(site, fontsize=13, color=INK)
        ax.set_xlabel("Hour of day (UTC)")
    axes[0][0].set_ylabel("Model term minus its daily mean (ppb)")
    axes[0][0].legend(frameon=False, fontsize=10.5)
    fig.tight_layout()
    fig.savefig(out / "fig_diurnal_terms.png", dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_sza(anomalies, out):
    fig, ax = plt.subplots(figsize=(9, 5.6))
    for site, marker in zip(sorted(anomalies["site"].unique()), "os^D", strict=False):
        rows = anomalies[anomalies["site"] == site]
        ax.scatter(rows["sza"], rows["obs_minus_model_anom"], marker=marker, s=22, alpha=0.7,
                   label=site)  # fmt: skip
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.set_xlabel("Hourly mean solar zenith angle (degrees)")
    ax.set_ylabel("Measured − modelled, daily anomalies (ppb)")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out / "fig_diurnal_sza.png", dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def summary(anomalies, hourly):
    """Printed numbers: the measured and modelled day-time trend, and the SZA slope."""
    for site, rows in anomalies.groupby("site"):
        hours = rows["hour"].to_numpy(float)
        obs_slope = np.polyfit(hours, rows["obs_anom"], 1)[0]
        model_slope = np.polyfit(hours, rows["model_anom"], 1)[0]
        term_slopes = {t: np.polyfit(hours, rows[f"{t}_anom"], 1)[0] for t in TERMS}
        sza_slope = np.polyfit(rows["sza"], rows["obs_minus_model_anom"], 1)[0]
        days = rows["day"].nunique()
        print(f"{site}: {days} days, {len(rows)} soundings")
        print(f"  trend through the day (ppb per hour): measured {obs_slope:+.2f}, "
              f"model {model_slope:+.2f}")  # fmt: skip
        print("  model terms: " + ", ".join(f"{t} {s:+.2f}" for t, s in term_slopes.items()))
        print(f"  measured - modelled anomaly vs SZA: {sza_slope:+.3f} ppb per degree")
        site_hours = hourly[hourly["site"] == site]
        print(f"  range of hourly means: measured {np.ptp(site_hours['obs_anom']):.1f} ppb, "
              f"model {np.ptp(site_hours['model_anom']):.1f} ppb")  # fmt: skip


def main(folder):
    folder = Path(folder)
    anomalies = daily_anomalies(read_soundings(folder))
    hourly = by_hour(anomalies)
    for site, rows in hourly.groupby("site"):
        rows.to_csv(folder / f"diurnal_{site}.csv", index=False)
    plot_diurnal(hourly, anomalies, folder)
    plot_terms(hourly, folder)
    plot_sza(anomalies, folder)
    summary(anomalies, hourly)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder", help="model_xch4.py's output folder")
    main(parser.parse_args().folder)
