"""Figures for the slides comparing simulated CH4 from the legacy, improved and future methods.

Reads the CSV outputs of ``dev/scripts/method_studies/compare_mole_fractions.py`` (COMPARISON
folder) and ``explain_mole_fraction_differences.py`` (BREAKDOWN folder) and writes PNGs sized for
a 16:9 slide:

    mf1_enhancement_scatter.png   1 Jan: improved vs legacy; future (SOUTHAMERICA flux) vs improved
    mf2_enhancement_by_distance.png  1 Jan: mean enhancement by distance band, three methods
    mf3_convection.png            13 Jan, future method: enhancement with vs without convection
    mf4_exit_heights.png          share of the column leaving (or ending) by height, three methods
    mf5_simulated_differences.png January: future - legacy, background and enhancement parts

One colour per method throughout: legacy grey, improved blue, future orange.

    uv run --with matplotlib python dev/scripts/figures/make_mole_fraction_figures.py \\
        COMPARISON_FOLDER BREAKDOWN_FOLDER OUTPUT_FOLDER
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK, MUTED, FAINT, SURFACE = "#1f2430", "#52514e", "#d8d5cc", "#fbfaf7"
COLOURS = {"legacy": "#8a877f", "improved": "#2a78d6", "future": "#eb6834"}
NAMES = {"legacy": "Legacy", "improved": "Improved legacy", "future": "Future"}
plt.rcParams.update(
    {
        "font.size": 20,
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


def one_to_one(ax, x, y, colour, xlabel, ylabel, log=False):
    """Scatter of y against x with a 1:1 line."""
    ok = x.notna() & y.notna() & (x > 0) & (y > 0)
    low = min(x[ok].min(), y[ok].min()) * (0.7 if log else 0)
    high = max(x[ok].max(), y[ok].max()) * (1.4 if log else 1.08)
    ax.plot([low, high], [low, high], color=FAINT, linewidth=2, zorder=1)
    ax.scatter(x[ok], y[ok], s=80, color=colour, edgecolors=SURFACE, linewidths=1.2, zorder=2)
    if log:
        ax.set_xscale("log")
        ax.set_yscale("log")
    ax.set_xlim(low, high)
    ax.set_ylim(low, high)
    ax.set_aspect("equal")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)


def enhancement_scatter(soundings, out):
    day = soundings[soundings["improved_ppb"].notna()]
    fig, axes = plt.subplots(1, 2, figsize=(16, 7.4))
    one_to_one(axes[0], day["legacy_ppb"], day["improved_ppb"], COLOURS["improved"],
               "Legacy, ppb (nearest entry)", "Improved legacy, ppb")  # fmt: skip
    one_to_one(axes[1], day["improved_ppb"], day["future_domain_ppb"], COLOURS["future"],
               "Improved legacy, ppb", "Future, ppb")  # fmt: skip
    ratios = (
        (day["improved_ppb"] / day["legacy_ppb"]).median(),
        (day["future_domain_ppb"] / day["improved_ppb"]).median(),
    )
    for ax, ratio in zip(axes, ratios, strict=True):
        ax.text(0.04, 0.95, f"median ratio {ratio:.2f}", transform=ax.transAxes, va="top",
                color=MUTED)  # fmt: skip
    fig.tight_layout(w_pad=4)
    fig.savefig(out / "mf1_enhancement_scatter.png", dpi=110)
    plt.close(fig)


def enhancement_by_distance(distance, out):
    columns = {"legacy": "legacy", "improved": "improved", "future": "future_domain"}
    means = distance.groupby("band", sort=False)[list(columns.values())].mean()
    fig, ax = plt.subplots(figsize=(16, 6.6))
    x = np.arange(len(means))
    width = 0.26
    for k, (method, column) in enumerate(columns.items()):
        values = means[column].values
        ax.bar(x + (k - 1) * width, values, width * 0.92, color=COLOURS[method],
               label=NAMES[method])  # fmt: skip
        for xi, value in zip(x + (k - 1) * width, values, strict=True):
            ax.text(xi, value + 0.015, f"{value:.2f}", ha="center", fontsize=16, color=INK)
    ax.set_xticks(x, means.index)
    ax.set_ylabel("Mean enhancement, ppb")
    ax.set_xlabel("Distance of the flux from the sounding")
    ax.legend(loc="upper right")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / "mf2_enhancement_by_distance.png", dpi=110)
    plt.close(fig)


def convection(test, out):
    on = test[test["run"] == "convection"].set_index("sounding_id")
    off = test[test["run"] == "no_convection"].set_index("sounding_id")
    fig, ax = plt.subplots(figsize=(8.4, 7.6))
    one_to_one(ax, off["domain_ppb"], on.loc[off.index, "domain_ppb"], COLOURS["future"],
               "Deep convection off, ppb", "Deep convection on (New), ppb", log=True)  # fmt: skip
    ax.text(0.04, 0.95, f"{len(off)} soundings, 13 Jan 2013", transform=ax.transAxes, va="top",
            color=MUTED)  # fmt: skip
    fig.tight_layout()
    fig.savefig(out / "mf3_convection.png", dpi=110)
    plt.close(fig)


def exit_heights(by_height, out):
    bands = ["0-5 km", "5-10 km", "10-15 km", "15-20 km", "top (20 km)"]
    fig, ax = plt.subplots(figsize=(16, 6.6))
    y = np.arange(len(bands))[::-1]
    height = 0.26
    for k, method in enumerate(("legacy", "improved", "future")):
        part = by_height[by_height["method"] == method].set_index("height").reindex(bands)
        shares = part["share"].fillna(0).values * 100
        ax.barh(y - (k - 1) * height, shares, height * 0.92, color=COLOURS[method],
                label=NAMES[method])  # fmt: skip
        for yi, share in zip(y - (k - 1) * height, shares, strict=True):
            label = f"{share:.1f}%" if share > 0 else "none (no top exits)"
            ax.text(share + 0.4, yi, label, va="center", fontsize=15, color=INK)
    means = by_height[by_height["method"] == "improved"].set_index("height").reindex(bands)
    ax.text(51, y[0] + 0.62, "Mean CAMS where the\nimproved run's air left", fontsize=15,
            color=MUTED, va="bottom")  # fmt: skip
    for yi, band in zip(y, bands, strict=True):
        ax.text(51, yi, f"{means.loc[band, 'mean_ch4_ppb']:.0f} ppb", va="center",
                fontsize=16, color=MUTED)  # fmt: skip
    ax.set_yticks(y, bands)
    ax.set_xlim(0, 62)
    ax.set_xlabel("Share of the modelled column, %")
    ax.legend(loc="lower right", bbox_to_anchor=(0.78, 0.0))
    fig.tight_layout()
    fig.savefig(out / "mf4_exit_heights.png", dpi=110)
    plt.close(fig)


def simulated_differences(soundings, out):
    matched = soundings[soundings["legacy_ppb"].notna()]
    background = matched["future_background_ppb"] - matched["legacy_background_ppb"]
    enhancement = (
        matched["future_global_ppb"] / matched["future_W"]
        - matched["legacy_ppb"] / matched["legacy_W"]
    )
    total = matched["future_simulated_ppb"] - matched["legacy_simulated_ppb"]
    fig, axes = plt.subplots(1, 3, figsize=(16, 5.6), sharey=True)
    bins = np.arange(-25, 25.5, 1.0)  # values beyond ±25 ppb are counted in the end bins
    for ax, values, title in (
        (axes[0], background, "Background"),
        (axes[1], enhancement, "Enhancement / W"),
        (axes[2], total, "Simulated total"),
    ):
        ax.hist(values.clip(-25, 25), bins=bins, color=COLOURS["future"], edgecolor=SURFACE)
        ax.axvline(0, color=INK, linewidth=1.2)
        ax.set_title(title, loc="left", fontweight="bold")
        ax.set_xlabel("Future − legacy, ppb")
        q10, q50, q90 = values.quantile([0.1, 0.5, 0.9])
        stats = f"median {q50:+.1f}\n10–90%: {q10:+.1f} to {q90:+.1f}".replace("-", "−")
        ax.text(0.02, 0.97, stats, transform=ax.transAxes, ha="left", va="top", fontsize=15,
                color=MUTED, zorder=5,
                bbox={"facecolor": SURFACE, "edgecolor": "none", "pad": 3})  # fmt: skip
    axes[0].set_ylabel("Soundings")
    axes[0].set_ylim(0, axes[0].get_ylim()[1] * 1.3)  # room above the bars for the numbers
    fig.tight_layout()
    fig.savefig(out / "mf5_simulated_differences.png", dpi=110)
    plt.close(fig)


def main(comparison, breakdown, out):
    out.mkdir(parents=True, exist_ok=False)
    soundings = pd.read_csv(comparison / "mole_fractions_soundings.csv")
    enhancement_scatter(soundings, out)
    enhancement_by_distance(pd.read_csv(breakdown / "enhancement_by_distance.csv"), out)
    convection(pd.read_csv(breakdown / "convection_by_distance.csv"), out)
    exit_heights(pd.read_csv(breakdown / "background_by_height.csv"), out)
    simulated_differences(soundings, out)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]))
