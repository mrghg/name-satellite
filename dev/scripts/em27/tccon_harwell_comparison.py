"""Does TCCON show the XCH4 solar-zenith-angle dependence the EM27s show? Harwell, side by side.

Where this sits
---------------
A follow-up to ``dev/scripts/em27/measured_diurnal_survey.py``, which found that EM27/SUN XCH4
(PROFFAST v2.4, GEMINI-UK) falls about 0.13 ppb per degree of solar zenith angle (SZA), the same
before and after noon, at almost every site. Here:

1. **TCCON alone.** The same per-day fit on the Harwell TCCON record (GGG2020, public, quality
   filtered; 2021-2024): is TCCON's XCH4 also lower at high SZA? TCCON removes an empirical
   airmass dependence in post-processing, assuming the true daily variation has no part that is
   symmetric about solar noon, so little should remain.
2. **Side by side.** In June 2023 the GEMINI-UK EM27 SN197 measured at Harwell, about 1 km from
   the TCCON instrument. On those days EM27 − TCCON (matched in ``MATCH_MINUTES`` bins) removes
   the real changes in the air both see; what is left against SZA is the difference between the
   two retrievals. Caveat: these EM27 results come from an older PROFFAST (2.0, invers rev
   220519; the GEMINI GWS run), not the v2.4 files used elsewhere.

The per-day fit (as in the survey): hourly means, then per day
    anomaly = a · (SZA − day mean) + b · (t − day mean)
with t the time from local solar noon (hours): ``a`` (per degree) is the part symmetric about
noon, ``b`` (per hour) a steady change through the day. Means and standard errors over days.

In (copied into the scratch folder's ``inputs/``, never read in place):
* the Harwell TCCON file ``hw20210530_20240917.public.qc.nc`` (from /neodc/tccon/tccon_mirror);
* ``comb_invparms_harwell_SN197_230602-230623.csv`` (from the GEMINI GWS proffastpylot run).
Out (in the folder given): ``tccon_day_fits.csv``, ``em27_day_fits.csv``,
``difference_day_fits.csv``, ``matched.csv``, ``fig_harwell_by_sza.png``, and a printed summary,
which also gives a pooled fit over all matched bins (``pooled_fit``): few June days have hours
on both sides of noon in both records, so the per-day fit keeps only a few of them.

Result (6 Dec 2026): EM27 − TCCON a = −0.152 ± 0.027 ppb per degree (12 days, 291 bins), the
size of the GEMINI-UK network's EM27 slope; TCCON alone +0.086 ± 0.018 (181 days, 2021-2024).

Usage (sci node, under a minute; matplotlib is not a project dependency):
    uv run --with matplotlib python dev/scripts/em27/tccon_harwell_comparison.py INPUTS OUT_FOLDER
"""

import argparse
import sys
from pathlib import Path

import matplotlib
import netCDF4
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# The solar-noon formula is shared with the survey script (same folder; dev scripts are not a
# package).
sys.path.insert(0, str(Path(__file__).parent))
from measured_diurnal_survey import solar_noon_utc_hours

TCCON_FILE = "hw20210530_20240917.public.qc.nc"
EM27_FILE = "comb_invparms_harwell_SN197_230602-230623.csv"
MIN_MEASUREMENTS_PER_HOUR = 5
MIN_HOURS_PER_DAY = 5
MATCH_MINUTES = 10
MIN_MATCHED_BINS_PER_HOUR = 3  # of the six 10-minute bins in an hour
SZA_BINS = np.arange(25, 86, 5)  # degrees
# Light screening of the EM27 results, which have no quality flag in this table: physically
# sensible XAIR (O2 column vs surface pressure; 1 for a perfect retrieval) and SZA.
EM27_XAIR_RANGE = (0.99, 1.01)
EM27_MAX_SZA = 80.0


def read_tccon(path):
    """TCCON measurements: time (UTC), sza_deg, xch4_ppb, xco2_ppm, xluft, lon (degrees east).

    The public files contain only data that passed TCCON's quality filter.
    """
    with netCDF4.Dataset(path) as ds:
        time = pd.to_datetime(ds.variables["time"][:], unit="s")
        table = pd.DataFrame(
            {
                "time": time,
                "sza_deg": np.asarray(ds.variables["solzen"][:], dtype=float),
                "xch4_ppb": np.asarray(ds.variables["xch4"][:], dtype=float) * 1000.0,
                "xco2_ppm": np.asarray(ds.variables["xco2"][:], dtype=float),
                "xluft": np.asarray(ds.variables["xluft"][:], dtype=float),
                "lon": np.asarray(ds.variables["long"][:], dtype=float),
            }
        )
    return table


def read_em27(path):
    """EM27 SN197 PROFFAST results: time (UTC), sza_deg, xch4_ppb, xco2_ppm, xair, lon.

    Screened with EM27_XAIR_RANGE and EM27_MAX_SZA (no quality flag in this table).
    """
    raw = pd.read_csv(path, skipinitialspace=True)
    raw.columns = raw.columns.str.strip()
    table = pd.DataFrame(
        {
            "time": pd.to_datetime(raw["UTC"]),
            "sza_deg": raw["appSZA"].astype(float),
            "xch4_ppb": raw["XCH4"].astype(float) * 1000.0,  # ppm -> ppb
            "xco2_ppm": raw["XCO2"].astype(float),
            "xair": raw["XAIR"].astype(float),
            "lon": raw["londeg"].astype(float),
        }
    )
    keep = table["xair"].between(*EM27_XAIR_RANGE) & (table["sza_deg"] < EM27_MAX_SZA)
    print(f"EM27: kept {keep.sum()} of {len(table)} spectra after screening")
    return table[keep].reset_index(drop=True)


def hourly_means(table, quantities, min_per_hour=MIN_MEASUREMENTS_PER_HOUR):
    """Hourly means (clock hour), with hours_from_noon from the mean time; hours need at least
    ``min_per_hour`` measurements (or matched bins)."""
    table = table.copy()
    table["day"] = table["time"].dt.strftime("%Y-%m-%d")
    table["clock_hour"] = table["time"].dt.floor("h")
    table["hours_utc"] = (table["time"] - table["time"].dt.normalize()).dt.total_seconds() / 3600
    grouped = table.groupby(["day", "clock_hour"])
    out = grouped[[*quantities, "sza_deg", "hours_utc", "lon"]].mean()
    out["n"] = grouped.size()
    out = out[out["n"] >= min_per_hour].reset_index()
    noon = [solar_noon_utc_hours(d, lon) for d, lon in zip(out["day"], out["lon"], strict=True)]
    out["hours_from_noon"] = out["hours_utc"] - np.array(noon)
    return out


def fit_days(hourly, quantities):
    """Per day: a (per degree SZA) and b (per hour) for each quantity; days with enough hours
    (MIN_HOURS_PER_DAY, at least two on each side of solar noon)."""
    rows = []
    for day, hours in hourly.groupby("day"):
        before = (hours["hours_from_noon"] < 0).sum()
        after = (hours["hours_from_noon"] > 0).sum()
        if len(hours) < MIN_HOURS_PER_DAY or before < 2 or after < 2:
            continue
        sza = hours["sza_deg"].to_numpy() - hours["sza_deg"].mean()
        t = hours["hours_from_noon"].to_numpy() - hours["hours_from_noon"].mean()
        design = np.column_stack([sza, t])
        row = {"day": day, "n_hours": len(hours), "sza_max": hours["sza_deg"].max()}
        for column in quantities:
            values = hours[column].to_numpy() - hours[column].mean()
            (a, b), *_ = np.linalg.lstsq(design, values, rcond=None)
            row[f"{column}_a"] = a
            row[f"{column}_b"] = b
        rows.append(row)
    return pd.DataFrame(rows)


def pooled_fit(matched, column, min_bins_per_day=8):
    """One fit over all matched bins, each day's mean removed: a (per degree SZA), b (per hour).

    Uses every matched bin, including days without hours on both sides of noon (which the
    per-day fit drops). Standard errors by leaving out one day at a time (jackknife), so bins
    within a day are not treated as independent. Days need ``min_bins_per_day`` bins.
    Returns (a, a_se, b, b_se, n_days, n_bins).
    """
    table = matched.copy()
    table["day"] = table["time"].dt.strftime("%Y-%m-%d")
    table = table[table.groupby("day")[column].transform("size") >= min_bins_per_day]
    noon = [solar_noon_utc_hours(d, lon) for d, lon in zip(table["day"], table["lon"], strict=True)]
    hours_utc = (table["time"] - table["time"].dt.normalize()).dt.total_seconds() / 3600
    table["t"] = hours_utc - np.array(noon)
    for name in (column, "sza_deg", "t"):
        table[f"{name}_anom"] = table[name] - table.groupby("day")[name].transform("mean")
    design = table[["sza_deg_anom", "t_anom"]].to_numpy()
    values = table[f"{column}_anom"].to_numpy()
    estimate = np.linalg.lstsq(design, values, rcond=None)[0]
    days = table["day"].unique()
    leave_one_out = []
    for day in days:
        keep = (table["day"] != day).to_numpy()
        leave_one_out.append(np.linalg.lstsq(design[keep], values[keep], rcond=None)[0])
    leave_one_out = np.array(leave_one_out)
    spread = ((leave_one_out - leave_one_out.mean(axis=0)) ** 2).sum(axis=0)
    se = np.sqrt((len(days) - 1) / len(days) * spread)
    return estimate[0], se[0], estimate[1], se[1], len(days), len(table)


def mean_and_se(values):
    values = values.dropna()
    return values.mean(), values.std(ddof=1) / np.sqrt(len(values)), len(values)


def match(em27, tccon):
    """EM27 and TCCON means in common MATCH_MINUTES bins (both must have data in the bin)."""
    frames = []
    for name, table in (("em27", em27), ("tccon", tccon)):
        binned = table.assign(bin=table["time"].dt.floor(f"{MATCH_MINUTES}min"))
        means = binned.groupby("bin")[["xch4_ppb", "xco2_ppm", "sza_deg", "lon"]].mean()
        frames.append(means.add_prefix(f"{name}_"))
    matched = frames[0].join(frames[1], how="inner").reset_index()
    matched["time"] = matched["bin"]
    matched["sza_deg"] = matched["tccon_sza_deg"]
    matched["lon"] = matched["tccon_lon"]
    matched["diff_xch4_ppb"] = matched["em27_xch4_ppb"] - matched["tccon_xch4_ppb"]
    matched["diff_xco2_ppm"] = matched["em27_xco2_ppm"] - matched["tccon_xco2_ppm"]
    return matched


def plot_by_sza(tccon_hourly, em27_hourly, matched, out):
    """Three panels: TCCON alone (all days), EM27 alone and EM27 − TCCON (June 2023)."""
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8), sharex=True)
    panels = [
        (axes[0], tccon_hourly, "xch4_ppb", "TCCON Harwell, 2021-2024: XCH4 − daily mean"),
        (axes[1], em27_hourly, "xch4_ppb", "EM27 SN197, June 2023: XCH4 − daily mean"),
        (axes[2], matched, "diff_xch4_ppb", "EM27 − TCCON, June 2023: minus daily mean"),
    ]
    for ax, table, column, title in panels:
        table = table.copy()
        table["day"] = table["time"].dt.strftime("%Y-%m-%d") if "time" in table else table["day"]
        table["anom"] = table[column] - table.groupby("day")[column].transform("mean")
        table["half"] = np.where(table["hours_from_noon"] < 0, "morning", "afternoon")
        table["sza_mid"] = pd.cut(table["sza_deg"], SZA_BINS, right=False).map(lambda b: b.mid)
        table["sza_mid"] = table["sza_mid"].astype(float)
        for half, colour in (("morning", "#1d2bd8"), ("afternoon", "#d0402b")):
            part = table[table["half"] == half].groupby("sza_mid")["anom"]
            stats = pd.DataFrame({"mean": part.mean(), "se": part.sem(), "n": part.size()})
            stats = stats[stats["n"] >= 3]
            ax.errorbar(stats.index, stats["mean"], yerr=stats["se"], fmt="o-", color=colour,
                        capsize=2, label=half)  # fmt: skip
        ax.axhline(0, color="#888", linewidth=0.8)
        ax.set_title(title, fontsize=11)
        ax.set_xlabel("SZA (degrees)")
    axes[0].set_ylabel("ppb")
    axes[0].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    plt.close(fig)


def main(inputs, out_folder):
    inputs = Path(inputs)
    out_folder = Path(out_folder)
    out_folder.mkdir(parents=True, exist_ok=False)
    tccon = read_tccon(inputs / TCCON_FILE)
    em27 = read_em27(inputs / EM27_FILE)

    tccon_hourly = hourly_means(tccon, ["xch4_ppb", "xco2_ppm", "xluft"])
    tccon_fits = fit_days(tccon_hourly, ["xch4_ppb", "xco2_ppm", "xluft"])
    tccon_fits.to_csv(out_folder / "tccon_day_fits.csv", index=False)

    em27_hourly = hourly_means(em27, ["xch4_ppb", "xco2_ppm", "xair"])
    em27_fits = fit_days(em27_hourly, ["xch4_ppb", "xco2_ppm", "xair"])
    em27_fits.to_csv(out_folder / "em27_day_fits.csv", index=False)

    matched = match(em27, tccon)
    matched_hourly = hourly_means(
        matched.rename(columns={"diff_xch4_ppb": "d_ch4", "diff_xco2_ppm": "d_co2"}),
        ["d_ch4", "d_co2"],
        min_per_hour=MIN_MATCHED_BINS_PER_HOUR,
    ).rename(columns={"d_ch4": "diff_xch4_ppb", "d_co2": "diff_xco2_ppm"})
    matched.to_csv(out_folder / "matched.csv", index=False)
    difference_fits = fit_days(matched_hourly, ["diff_xch4_ppb", "diff_xco2_ppm"])
    difference_fits.to_csv(out_folder / "difference_day_fits.csv", index=False)
    tccon_june = tccon_fits[tccon_fits["day"].isin(em27_fits["day"])]

    print("Per-day fits, mean ± standard error over days (a per degree SZA, b per hour):")
    for label, fits, column in (
        ("TCCON all days, XCH4 (ppb)", tccon_fits, "xch4_ppb"),
        ("TCCON all days, XCO2 (ppm)", tccon_fits, "xco2_ppm"),
        ("TCCON all days, xluft", tccon_fits, "xluft"),
        ("TCCON June 2023 days, XCH4", tccon_june, "xch4_ppb"),
        ("EM27 June 2023, XCH4 (ppb)", em27_fits, "xch4_ppb"),
        ("EM27 June 2023, XAIR", em27_fits, "xair"),
        ("EM27 − TCCON, XCH4 (ppb)", difference_fits, "diff_xch4_ppb"),
        ("EM27 − TCCON, XCO2 (ppm)", difference_fits, "diff_xco2_ppm"),
    ):
        a, a_se, n = mean_and_se(fits[f"{column}_a"])
        b, b_se, _ = mean_and_se(fits[f"{column}_b"])
        share = (fits[f"{column}_a"] < 0).mean()
        print(
            f"  {label:30s} {n:4d} days  a {a:+.4f} ± {a_se:.4f} (a<0 on {share:.0%})  "
            f"b {b:+.4f} ± {b_se:.4f}"
        )
    print("Pooled over all matched 10-minute bins (each day's mean removed; jackknife by day):")
    for label, column in (
        ("EM27 − TCCON, XCH4 (ppb)", "diff_xch4_ppb"),
        ("EM27 alone, XCH4 (ppb)", "em27_xch4_ppb"),
        ("TCCON alone, XCH4 (ppb)", "tccon_xch4_ppb"),
        ("EM27 − TCCON, XCO2 (ppm)", "diff_xco2_ppm"),
    ):
        a, a_se, b, b_se, n_days, n_bins = pooled_fit(matched, column)
        print(
            f"  {label:30s} {n_days:4d} days, {n_bins} bins  a {a:+.4f} ± {a_se:.4f}  "
            f"b {b:+.4f} ± {b_se:.4f}"
        )
    plot_by_sza(
        tccon_hourly.assign(time=tccon_hourly["clock_hour"]),
        em27_hourly.assign(time=em27_hourly["clock_hour"]),
        matched_hourly.assign(time=matched_hourly["clock_hour"]),
        out_folder / "fig_harwell_by_sza.png",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("inputs", help="folder with the copied TCCON and EM27 files")
    parser.add_argument("out_folder", help="new folder for the outputs")
    args = parser.parse_args()
    main(args.inputs, args.out_folder)
