"""Diurnal shape of the EM27 measurements alone, at every site, instrument and season.

Where this sits
---------------
A diagnostic beside ``dev/scripts/em27/diurnal_cycle.py`` (which compares the model with the
measurements on days we have run). This one needs no NAME runs: it reads the EM27 files only, so
it covers all sites and months. It asks what the measured XCH4 fall at high solar zenith angle
(SZA), and the extra fall through the afternoon at Guernsey (May 2025), are: an effect of the
retrieval or the instrument, or a real change in the air.

Method
------
* Every file under the EM27 folder; only measurements with ``qual_flag == 1``. The instrument is
  the serial number in the file name (e.g. SN203), so an instrument that moved between sites
  (SN203: Leicester, then Guernsey) can be compared with itself.
* Hourly means (clock hour, UTC) of each quantity in QUANTITIES, and the mean time of the hour's
  measurements. An hour needs ``MIN_MEASUREMENTS_PER_HOUR`` measurements; a day needs
  ``MIN_HOURS_PER_DAY`` hours with at least two on each side of local solar noon.
* **Two shapes in one fit, per day.** For each day and quantity, the anomalies (value minus the
  day's mean) are fitted by least squares as
      anomaly = a · (SZA − day mean SZA) + b · (t − day mean t)
  with t the time from local solar noon (hours; computed from the site longitude and the equation
  of time). Within a day SZA is symmetric about noon and t is antisymmetric, so the two barely
  overlap: ``a`` (per degree) is the part that follows airmass, the same morning and afternoon;
  ``b`` (per hour) is a steady change through the day (a drift, a clock error, or the air
  changing). Per-day fits, then means and standard errors over days, so hours within a day
  (not independent) are not counted as separate samples.
* **What each pattern points to.**
  - Airmass part (``a``) in XCH4 but not in XCO2 or XAIR: specific to the CH4 retrieval
    (spectroscopy, its airmass correction). Different in XCH4_S5P (another spectral window):
    spectroscopic. The same at every site for one instrument but different between instruments:
    the instrument (e.g. its enclosure dome).
  - Trend part (``b``): if days with a large XCH4 fall also show XCO (a tracer of polluted air)
    changing, the air is changing; if the fall is similar on most days whatever the weather,
    the instrument is suspect.
* Seasons: in winter the sun stays low, so SZA covers another range and comes at other times of
  day than in summer; a fit that holds in all seasons is less likely an accident of sampling.

Quantities: XCH4 and XCH4_S5P (ppb), XCO2 (ppm), XCO (ppb), XH2O (ppm), XAIR (dimensionless; 1
for a perfect retrieval), SZA (the ``appSZA`` variable, degrees; its units attribute is swapped
in the files), ground temperature (``gndT``, K; one value per day, so not fitted) and pressure
(``gndP``, hPa).

Out (in the folder given):
* ``hourly.csv``: one row per file and hour.
* ``day_fits.csv``: one row per day (file): a and b for every quantity, with the day's site,
  instrument, season, hours and SZA range.
* ``summary_by_site_season.csv`` and ``summary_by_instrument.csv``: mean a and b over days, their
  standard errors and the share of days with b < 0.
* ``day_correlations.csv``: per site, correlations over days between XCH4's b and that of XCO,
  XCO2, XAIR, XH2O and ground pressure.
* Figures: ``fig_xch4_by_sza.png`` (anomalies against SZA, morning and afternoon, per site),
  ``fig_airmass_slopes.png`` and ``fig_trend_slopes.png`` (a and b per site and season for each
  gas), ``fig_trend_xch4_vs_xco.png`` (b for XCH4 against b for XCO, one point per day).

Usage (sci node, a few minutes for ~1,000 files; matplotlib is not a project dependency):
    uv run --with matplotlib python dev/scripts/em27/measured_diurnal_survey.py OUT_FOLDER
"""

import argparse
import re
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

from name_satellite import em27

matplotlib.use("Agg")
import matplotlib.pyplot as plt

EM27_FOLDER = Path("/gws/ssde/j25b/acrg/ihayward/EM27")
MIN_MEASUREMENTS_PER_HOUR = 5
MIN_HOURS_PER_DAY = 5
MIN_DAYS_FOR_SUMMARY = 3
SZA_BINS = np.arange(25, 86, 5)  # degrees
QUANTITIES = {  # file variable: (column name, factor to the units used here)
    "XCH4": ("xch4_ppb", 1000.0),  # ppm -> ppb
    "XCH4_S5P": ("xch4_s5p_ppb", 1000.0),
    "XCO2": ("xco2_ppm", 1.0),
    "XCO": ("xco_ppb", 1000.0),
    "XH2O": ("xh2o_ppm", 1.0),
    "XAIR": ("xair", 1.0),
    "appSZA": ("sza_deg", 1.0),
    "gndT": ("ground_temperature_k", 1.0),
    "gndP": ("ground_pressure_hpa", 1.0),
}
# Not ground temperature: gndT holds one value per day in these files (checked: no change within
# any of the 270 days), so it says nothing about the instrument warming through the day.
FITTED = ["xch4_ppb", "xch4_s5p_ppb", "xco2_ppm", "xco_ppb", "xh2o_ppm", "xair",
          "ground_pressure_hpa"]  # fmt: skip
SEASONS = {12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM",
           6: "JJA", 7: "JJA", 8: "JJA", 9: "SON", 10: "SON", 11: "SON"}  # fmt: skip


def solar_noon_utc_hours(day, longitude_deg):
    """Time of local solar noon (hours UTC) on a day at a longitude (degrees east).

    Uses the NOAA approximation of the equation of time (accurate to well under a minute, far
    finer than the hourly means here).
    """
    day_of_year = pd.Timestamp(day).day_of_year
    gamma = 2 * np.pi / 365 * (day_of_year - 1)
    equation_of_time_min = 229.18 * (
        0.000075
        + 0.001868 * np.cos(gamma)
        - 0.032077 * np.sin(gamma)
        - 0.014615 * np.cos(2 * gamma)
        - 0.040849 * np.sin(2 * gamma)
    )
    return (720 - 4 * longitude_deg - equation_of_time_min) / 60


def hourly_means(path):
    """Hourly means of the good measurements in one EM27 file.

    In: path to a daily EM27 netCDF file. Out: DataFrame, one row per clock hour with at least
    MIN_MEASUREMENTS_PER_HOUR good measurements: site (folder name), file, instrument (serial),
    day, hour, n, hours from local solar noon of the measurements' mean time
    (``hours_from_noon``) and the QUANTITIES columns. Empty if no hour qualifies.
    """
    serial = re.search(r"_(SN\d+)_", path.name)
    if serial is None:
        raise ValueError(f"no serial number in the file name {path.name}")
    ds = em27.read_file(path)
    good = ds.qual_flag.values == 1
    times = pd.DatetimeIndex(ds.time.values)[good]
    table = pd.DataFrame({"time": times})
    for variable, (column, factor) in QUANTITIES.items():
        table[column] = ds[variable].values[good].astype(float) * factor
    table["clock_hour"] = table["time"].dt.floor("h")
    day_start = times.normalize()
    table["hours_utc"] = (times - day_start).total_seconds() / 3600
    grouped = table.groupby("clock_hour")
    columns = [c for c, _ in QUANTITIES.values()] + ["hours_utc"]
    out = grouped[columns].mean()
    out["n"] = grouped.size()
    out = out[out["n"] >= MIN_MEASUREMENTS_PER_HOUR].reset_index()
    if out.empty:
        return out
    day = out["clock_hour"].iloc[0].strftime("%Y-%m-%d")
    noon = solar_noon_utc_hours(day, float(ds.longitude))
    out["hours_from_noon"] = out["hours_utc"] - noon
    out.insert(0, "site", path.parent.name)
    out.insert(1, "file", path.name)
    out.insert(2, "instrument", serial.group(1))
    out.insert(3, "day", day)
    out["season"] = SEASONS[int(day[5:7])]
    return out


def usable_days(hourly):
    """Days (files) with MIN_HOURS_PER_DAY hours and at least two on each side of solar noon."""
    keep = []
    for _, day in hourly.groupby("file"):
        before = (day["hours_from_noon"] < 0).sum()
        after = (day["hours_from_noon"] > 0).sum()
        if len(day) >= MIN_HOURS_PER_DAY and before >= 2 and after >= 2:
            keep.append(day)
    if not keep:
        raise ValueError("no day has enough hours on both sides of solar noon")
    return pd.concat(keep, ignore_index=True)


def fit_day(day):
    """Least-squares a (per degree SZA) and b (per hour) for each FITTED quantity of one day.

    anomaly = a (SZA − mean) + b (t − mean); see the module docstring. Returns a dict.
    """
    sza = day["sza_deg"].to_numpy() - day["sza_deg"].mean()
    t = day["hours_from_noon"].to_numpy() - day["hours_from_noon"].mean()
    design = np.column_stack([sza, t])
    row = {
        "site": day["site"].iloc[0],
        "file": day["file"].iloc[0],
        "instrument": day["instrument"].iloc[0],
        "day": day["day"].iloc[0],
        "season": day["season"].iloc[0],
        "n_hours": len(day),
        "sza_min": day["sza_deg"].min(),
        "sza_max": day["sza_deg"].max(),
        # How independent the two terms are on this day (0: fully; 1: the same).
        "sza_t_correlation": float(np.corrcoef(sza, t)[0, 1]),
    }
    for column in FITTED:
        values = day[column].to_numpy() - day[column].mean()
        if not np.all(np.isfinite(values)):
            row[f"{column}_a"] = row[f"{column}_b"] = np.nan
            continue
        (a, b), *_ = np.linalg.lstsq(design, values, rcond=None)
        row[f"{column}_a"] = a
        row[f"{column}_b"] = b
    return row


def summarise(day_fits, group):
    """Mean a and b over days per ``group``, their standard errors, and the share of b < 0."""
    rows = []
    for keys, days in day_fits.groupby(group):
        if len(days) < MIN_DAYS_FOR_SUMMARY:
            continue
        row = dict(zip(group, keys if isinstance(keys, tuple) else (keys,), strict=True))
        row["n_days"] = len(days)
        for column in FITTED:
            for part in ("a", "b"):
                values = days[f"{column}_{part}"].dropna()
                row[f"{column}_{part}"] = values.mean()
                row[f"{column}_{part}_se"] = values.std(ddof=1) / np.sqrt(len(values))
            row[f"{column}_share_b_negative"] = (days[f"{column}_b"] < 0).mean()
        rows.append(row)
    return pd.DataFrame(rows)


def day_correlations(day_fits):
    """Per site: correlation over days of XCH4's b with the b of the other quantities."""
    rows = []
    others = ["xch4_s5p_ppb", "xco_ppb", "xco2_ppm", "xair", "xh2o_ppm", "ground_pressure_hpa"]
    for site, days in day_fits.groupby("site"):
        if len(days) < 10:
            continue
        row = {"site": site, "n_days": len(days)}
        for other in others:
            pair = days[["xch4_ppb_b", f"{other}_b"]].dropna()
            row[f"r_b_xch4_{other}"] = pair.corr().iloc[0, 1] if len(pair) >= 10 else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def plot_by_sza(hourly, out):
    """XCH4 anomalies against SZA, morning and afternoon, one panel per site."""
    table = hourly.copy()
    table["xch4_anom"] = table["xch4_ppb"] - table.groupby("file")["xch4_ppb"].transform("mean")
    table["half"] = np.where(table["hours_from_noon"] < 0, "morning", "afternoon")
    table["sza_bin"] = pd.cut(table["sza_deg"], SZA_BINS, right=False)
    table["sza_mid"] = table["sza_bin"].map(lambda b: b.mid).astype(float)
    sites = sorted(table["site"].unique())
    fig, axes = plt.subplots(2, 5, figsize=(20, 7), sharex=True, sharey=True, squeeze=False)
    for ax, site in zip(axes.flat, sites, strict=False):
        rows = table[table["site"] == site]
        for half, colour in (("morning", "#1d2bd8"), ("afternoon", "#d0402b")):
            part = rows[rows["half"] == half].groupby("sza_mid")["xch4_anom"]
            stats = pd.DataFrame({"mean": part.mean(), "se": part.sem(), "n": part.size()})
            stats = stats[stats["n"] >= 3]
            ax.errorbar(stats.index, stats["mean"], yerr=stats["se"], fmt="o-", color=colour,
                        capsize=2, label=half)  # fmt: skip
        ax.axhline(0, color="#888", linewidth=0.8)
        ax.set_title(f"{site} ({rows['file'].nunique()} days)")
    for ax in axes.flat[len(sites) :]:
        ax.set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel("apparent SZA (degrees)")
    for ax in axes[:, 0]:
        ax.set_ylabel("XCH4 minus daily mean (ppb)")
    axes[0][0].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    plt.close(fig)


def plot_slopes(summary, part, out):
    """Mean a (part='a') or b (part='b') ± standard error per site and season, for each gas."""
    panels = [("xch4_ppb", "XCH4 (ppb)"), ("xch4_s5p_ppb", "XCH4_S5P (ppb)"),
              ("xco_ppb", "XCO (ppb)"), ("xco2_ppm", "XCO2 (ppm)"),
              ("xair", "XAIR (x1000)")]  # fmt: skip
    unit = "per degree SZA" if part == "a" else "per hour"
    summary = summary.sort_values(["site", "season"]).reset_index(drop=True)
    labels = [f"{s} {season} ({n})" for s, season, n in
              zip(summary["site"], summary["season"], summary["n_days"], strict=True)]  # fmt: skip
    y = np.arange(len(summary))
    fig, axes = plt.subplots(1, len(panels), figsize=(4 * len(panels), 0.32 * len(y) + 1.5),
                             sharey=True)  # fmt: skip
    for ax, (column, title) in zip(axes, panels, strict=True):
        scale = 1000.0 if column == "xair" else 1.0
        ax.errorbar(scale * summary[f"{column}_{part}"], y,
                    xerr=scale * summary[f"{column}_{part}_se"], fmt="o", color="#1d2bd8",
                    capsize=2)  # fmt: skip
        ax.axvline(0, color="#888", linewidth=0.8)
        ax.set_title(f"{title}\n{unit}", fontsize=10)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(labels, fontsize=8)
    axes[0].invert_yaxis()
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    plt.close(fig)


def plot_trend_xch4_vs_xco(day_fits, out):
    """b for XCH4 against b for XCO, one point per day, one colour per site."""
    fig, ax = plt.subplots(figsize=(7, 6))
    for site, days in day_fits.groupby("site"):
        ax.scatter(days["xco_ppb_b"], days["xch4_ppb_b"], s=12, label=site)
    ax.axhline(0, color="#888", linewidth=0.8)
    ax.axvline(0, color="#888", linewidth=0.8)
    ax.set_xlabel("XCO change through the day (ppb per hour)")
    ax.set_ylabel("XCH4 change through the day (ppb per hour)")
    ax.legend(frameon=False, fontsize=8, ncol=2)
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    plt.close(fig)


def print_summary(by_site_season, by_instrument, correlations):
    pd.set_option("display.width", 250)
    columns = ["n_days", "xch4_ppb_a", "xch4_ppb_a_se", "xch4_s5p_ppb_a", "xco2_ppm_a", "xair_a",
               "xch4_ppb_b", "xch4_ppb_b_se", "xch4_ppb_share_b_negative", "xco_ppb_b",
               "ground_pressure_hpa_b"]  # fmt: skip
    print("By site and season (a per degree SZA, b per hour):")
    print(by_site_season.set_index(["site", "season"])[columns].round(3).to_string())
    print("\nBy instrument and site:")
    print(by_instrument.set_index(["instrument", "site"])[columns].round(3).to_string())
    print("\nCorrelation over days of XCH4's b with the others' b:")
    print(correlations.round(2).to_string(index=False))


def main(out_folder):
    out_folder = Path(out_folder)
    out_folder.mkdir(parents=True, exist_ok=False)
    files = sorted(EM27_FOLDER.glob("*/*.nc"))
    tables = []
    for path in files:
        try:
            tables.append(hourly_means(path))
        except (OSError, KeyError, ValueError) as error:  # report, don't hide
            print(f"skipped {path}: {error}")
    hourly = usable_days(pd.concat(tables, ignore_index=True))
    hourly.to_csv(out_folder / "hourly.csv", index=False)
    day_fits = pd.DataFrame([fit_day(day) for _, day in hourly.groupby("file")])
    day_fits.to_csv(out_folder / "day_fits.csv", index=False)
    by_site_season = summarise(day_fits, ["site", "season"])
    by_instrument = summarise(day_fits, ["instrument", "site"])
    correlations = day_correlations(day_fits)
    by_site_season.to_csv(out_folder / "summary_by_site_season.csv", index=False)
    by_instrument.to_csv(out_folder / "summary_by_instrument.csv", index=False)
    correlations.to_csv(out_folder / "day_correlations.csv", index=False)
    plot_by_sza(hourly, out_folder / "fig_xch4_by_sza.png")
    plot_slopes(by_site_season, "a", out_folder / "fig_airmass_slopes.png")
    plot_slopes(by_site_season, "b", out_folder / "fig_trend_slopes.png")
    plot_trend_xch4_vs_xco(day_fits, out_folder / "fig_trend_xch4_vs_xco.png")
    print(f"{len(files)} files, {len(day_fits)} days with morning and afternoon")
    print(
        "median |correlation| of the SZA and time terms within a day: "
        f"{day_fits['sza_t_correlation'].abs().median():.2f}"
    )
    print_summary(by_site_season, by_instrument, correlations)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out_folder", help="new folder for the outputs")
    main(parser.parse_args().out_folder)
