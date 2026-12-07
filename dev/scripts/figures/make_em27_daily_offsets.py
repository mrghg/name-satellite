"""Figure: model minus measured EM27 XCH4 for each day, one panel per site.

Where this sits
---------------
After ``dev/scripts/em27/model_xch4.py``, whose ``model.csv`` (one row per hourly sounding,
columns ``site``, ``time``, ``obs`` and ``model`` in ppb) this reads. Draws, for each site, the
daily mean of model - measured (dot) and its range over the day's hourly soundings (bar), with the
site's mean over all soundings as a dashed line. Sized for a 16:9 slide; made for the slides
"EM27/SUN XCH4 with NAME, May 2025" (campaign ``EM27-WEY-GUE_202505_dense-days-2026-12-06``).

matplotlib is not a project dependency:
    uv run --with matplotlib python dev/scripts/figures/make_em27_daily_offsets.py \
        MODEL_CSV OUT_PNG
"""

import argparse

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# The slides' palette: text, muted text, rules, background.
INK, BODY, RULE, PAPER = "#14213D", "#4A5568", "#D6DBE4", "#FBFBF8"
# (site code in model.csv, name shown, colour), in the order drawn.
SITES = [("EM27-WEY", "Weybourne", "#2563EB"), ("EM27-GUE", "Guernsey", "#B45309")]


def daily_offsets(model):
    """Daily mean, minimum and maximum of model - measured (ppb), and the number of soundings.

    ``model``: the table from model.csv. Returns one row per site and day.
    """
    model = model.assign(offset=model["model"] - model["obs"], day=model["time"].dt.normalize())
    return (
        model.groupby(["site", "day"])["offset"].agg(["mean", "min", "max", "size"]).reset_index()
    )


def plot(model, out):
    """Draw the figure from the model.csv table and write it to ``out`` (PNG)."""
    plt.rcParams.update(
        {
            "font.size": 15,
            "axes.edgecolor": RULE,
            "axes.labelcolor": BODY,
            "xtick.color": BODY,
            "ytick.color": BODY,
        }
    )
    days = daily_offsets(model)
    widths = [len(days[days["site"] == site]) for site, _, _ in SITES]
    fig, axes = plt.subplots(
        1, len(SITES), figsize=(16, 5.6), sharey=True,
        gridspec_kw={"width_ratios": widths, "wspace": 0.06},
    )  # fmt: skip
    for ax, (site, name, colour) in zip(axes, SITES, strict=True):
        site_days = days[days["site"] == site].reset_index(drop=True)
        x = range(len(site_days))
        ax.set_facecolor(PAPER)
        ax.axhline(0, color=BODY, lw=1)
        ax.vlines(x, site_days["min"], site_days["max"], color=colour, lw=2, alpha=0.45)
        ax.plot(x, site_days["mean"], "o", color=colour, ms=10, mec="white", mew=1.5)
        site_mean = (
            model.loc[model["site"] == site, "model"] - model.loc[model["site"] == site, "obs"]
        ).mean()
        ax.axhline(site_mean, color=colour, lw=1.5, ls="--")
        ax.text(0.98, 0.97, f"dashed: mean {site_mean:+.1f} ppb", transform=ax.transAxes,
                ha="right", va="top", color=INK)  # fmt: skip
        ax.set_xticks(list(x))
        ax.set_xticklabels([f"{day.day}" for day in site_days["day"]])
        ax.set_xlim(-0.6, len(site_days) - 0.4)
        ax.set_title(f"{name} ({len(site_days)} days)", color=INK, fontsize=17, loc="left")
        ax.set_xlabel("Day of the month")
        ax.grid(axis="y", color=RULE, lw=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_ylabel("Model − measured XCH4 (ppb)")
    fig.savefig(out, dpi=150, bbox_inches="tight", facecolor=PAPER)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("model_csv", help="model.csv written by dev/scripts/em27/model_xch4.py")
    parser.add_argument("out_png", help="the figure to write")
    args = parser.parse_args()
    plot(pd.read_csv(args.model_csv, parse_dates=["time"]), args.out_png)


if __name__ == "__main__":
    main()
