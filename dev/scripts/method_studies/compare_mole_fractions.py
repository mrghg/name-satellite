"""Simulated CH4 mole fractions: legacy, improved-legacy and future methods.

Part of the intercomparison of the three methods (docs/future/scoping.md: 1 reproduce, 2 improve,
3 future). A sounding's simulated mole fraction has two parts:

* **enhancement**: its footprint times a surface flux map, the map regridded mass-conservatively
  onto each method's grid (``name_satellite.fluxes``);
* **background**: a global 3D CH4 field (CAMS) where its particles went, weighted by their
  shares (``name_satellite.background``): on the faces and top of the SOUTHAMERICA domain where
  they left it (legacy, improved), or where they were at the end of the 10-day back-run (future).

Both are weighted over the modelled column by the retrieval's pressure weight x averaging kernel,
and their weights sum to the modelled column weight W (0.96 for legacy's 17 levels, about 0.93
for the 16 levels of the new runs). So the comparison uses the **mean over the modelled column**,
background + enhancement / W, in ppb. (A full XCH4 would add (1 - W) x the retrieval prior above;
W differs between the methods, so multiplying by W would move XCH4 by ~60 ppb for that reason
alone.)

Inputs (January 2013, GOSAT over Brazil):

* legacy: the production fp file (refdata ``production_201301``; ESA CCI v7.2 soundings, binned,
  30-day back-runs, SOUTHAMERICA domain), all of January;
* improved legacy: the new workflow's 1 Jan 2013 test day (GOSAT-1 v10.0, 30-day back-runs,
  SOUTHAMERICA domain; docs/plan.md phase 6), from the campaign
  ``name-satellite/GOSAT-BRAZIL_GOSAT-1_v10.0_20130101_testday-2026-11-12`` (docs/runs.md);
* future: the January 2013 month of 10-day unbounded runs (GOSAT-1 v10.0, nested grids, ACRG GWS).

The future method sees fluxes everywhere, so it is shown twice: **domain** (flux kept only inside
the SOUTHAMERICA grid, cells on its edge in proportion: like-for-like with the other two) and
**global**. Improved and future share sounding IDs; each is matched to the nearest legacy entry
(within 10 min and 1°: legacy soundings were binned, so several may share one entry).

The improved file also has particles still inside the domain after 30 days (2-3% of the
column): no position is known for them, so the background leaves them out (they count as the
mean of the rest). Legacy has no top exits: it gave level 17 and other top exits to the faces
(X6, X10).

Caveats: the flux and the CAMS field are for other years than the soundings (EDGAR 2024, CAMS
June 2025, for January 2013): fine for comparing methods, not for comparing with observations;
the CAMS field is averaged over its whole period (no sampling by exit time). Legacy and improved
runs are 30 days long, future runs 10 days: in the domain, the 30-day runs include particles that
leave and come back; the future background is sampled 10 days back, theirs at the exits.

Writes to OUTPUT_FOLDER (create a new one per attempt):

    mole_fractions_soundings.csv one row per future sounding (ppb): enhancement (future domain
                                 and global, by level), background, simulated mole fraction and
                                 column weight W for future, improved (1 Jan) and the nearest
                                 legacy entry
    mole_fractions_legacy.csv    one row per legacy entry
    summary.txt                  ratios and differences between methods
    m1_enhancement_scatter.png   1 Jan enhancements: improved vs legacy, future (domain) vs
                                 improved, future global vs domain
    m2_month_scatter.png         January enhancements: future (domain) vs nearest legacy entry
    m3_background_scatter.png    backgrounds: 1 Jan improved vs legacy and future vs improved;
                                 January future vs legacy
    m4_simulated_scatter.png     simulated mole fractions, the same three panels

matplotlib is not a project dependency, so run with:

    uv run --with matplotlib python dev/scripts/method_studies/compare_mole_fractions.py \
        ~/data/EDGAR_2025_GHG_CH4_2024_TOTALS_flx.nc \
        ~/data/cams73_latest_ch4_conc_surface_satellite_dm_202506.nc OUTPUT_FOLDER
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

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
)
from name_satellite.future.footprint_file import open_footprints
from name_satellite.future.mole_fractions import (
    backgrounds,
    enhancements,
    field_on_coarse_grid,
    fluxes_on_levels,
)
from name_satellite.validation.refdata import ref_path

IMPROVED_FILE = Path(
    "/gws/ssde/j25b/acrg/mattrigby/name-satellite/"
    "GOSAT-BRAZIL_GOSAT-1_v10.0_20130101_testday-2026-11-12/footprints/"
    "GOSAT1v10-BRAZIL-column_NAME_UMG_SOUTHAMERICA_inert_201301.nc"
)
FUTURE_FILE = Path(
    "/gws/ssde/j25b/acrg/mattrigby/name-satellite-future/"
    "GOSAT-BRAZIL_GOSAT-1_v10.0_201301_10day-2026-11-26/footprints/"
    "GOSAT-BRAZIL_GOSAT-1_v10.0_201301_future.nc"
)
MATCH_MINUTES = 10.0
MATCH_DEGREES = 1.0
FACES = ("n", "e", "s", "w")

# Style of dev/scripts/figures (one ink, one blue series, recessive axes).
INK, MUTED, FAINT, SURFACE, BLUE = "#1f2430", "#52514e", "#d8d5cc", "#fbfaf7", "#2a78d6"
plt.rcParams.update(
    {
        "font.size": 13,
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
    }
)


def domain_flux(flux):
    """The flux on the SOUTHAMERICA grid, mol m-2 s-1, and that grid's (lat, lon) edges."""
    lat_edges, lon_edges = domain_grid_edges(SOUTHAMERICA.grid)
    return regrid_area_mean(flux, lat_edges, lon_edges), (lat_edges, lon_edges)


def flux_inside_domain(flux, domain_edges):
    """The flux with everything outside the SOUTHAMERICA grid set to zero (edge cells in part)."""
    lat, lon = flux["lat"].values, flux["lon"].values
    lat_edges = np.append(lat - np.diff(lat).mean() / 2, lat[-1] + np.diff(lat).mean() / 2)
    lon_edges = np.append(lon - np.diff(lon).mean() / 2, lon[-1] + np.diff(lon).mean() / 2)
    box_lat, box_lon = domain_edges[0][[0, -1]], domain_edges[1][[0, -1]]
    return flux * fraction_inside(lat_edges, lon_edges, box_lat, box_lon)


def check_heights(ds):
    """Raise unless the file's boundary heights are the 1 km bins of the CAMS binning (D24)."""
    expected = np.arange(500.0, 20000.0, 1000.0)
    if not np.allclose(ds["height"].values, expected):
        raise ValueError(f"Unexpected boundary heights {ds['height'].values}")


def legacy_mole_fractions(flux_on_domain, domain_edges, curtains):
    """One row per legacy production entry: time, position, enhancement, background, W (ppb).

    Legacy has no top exits or particles inside: its four faces sum to W (each level's
    histograms were normalised to 1 over the faces, then weighted by the column weights).
    """
    legacy = xr.open_dataset(ref_path("production_201301"))
    edges_match_centres(domain_edges[0], legacy["lat"].values)
    edges_match_centres(domain_edges[1], legacy["lon"].values)
    check_heights(legacy)
    fp = legacy["fp"].transpose("time", "lat", "lon").values
    faces = {
        "n": legacy["particle_locations_n"].transpose("time", "height", "lon").values,
        "s": legacy["particle_locations_s"].transpose("time", "height", "lon").values,
        "e": legacy["particle_locations_e"].transpose("time", "height", "lat").values,
        "w": legacy["particle_locations_w"].transpose("time", "height", "lat").values,
    }
    rows = []
    for k in range(fp.shape[0]):
        shares = {face: faces[face][k] for face in FACES}
        values = {face: curtains[face] for face in FACES}
        background, weight = background_mole_fraction(shares, values)
        rows.append(
            {
                "time": legacy["time"].values[k],
                "release_lat": float(legacy["release_lat"].values[k]),
                "release_lon": float(legacy["release_lon"].values[k]),
                "legacy_ppb": column_enhancement(fp[k], flux_on_domain.values) * MOL_PER_MOL_TO_PPB,
                "legacy_background_ppb": background,
                "legacy_W": weight,
            }
        )
    return pd.DataFrame(rows)


def improved_mole_fractions(flux_on_domain, domain_edges, curtains):
    """Improved-legacy rows per sounding_id: enhancement, background (ppb), W, share inside.

    Faces + top + inside sum to W, the sounding's column weight (D13). The particles still inside
    have no position, so the background is the mean over the faces and the top.
    """
    improved = xr.open_dataset(IMPROVED_FILE)
    edges_match_centres(domain_edges[0], improved["latitude"].values)
    edges_match_centres(domain_edges[1], improved["longitude"].values)
    check_heights(improved)
    srr = improved["srr"].transpose("footprint", "latitude", "longitude").values
    faces = {
        "n": improved["particle_locations_n"].transpose("footprint", "height", "longitude"),
        "s": improved["particle_locations_s"].transpose("footprint", "height", "longitude"),
        "e": improved["particle_locations_e"].transpose("footprint", "height", "latitude"),
        "w": improved["particle_locations_w"].transpose("footprint", "height", "latitude"),
        "top": improved["particle_locations_top"].transpose("footprint", "latitude", "longitude"),
    }
    faces = {name: share.values for name, share in faces.items()}
    inside = improved["particle_fraction_inside"].values
    weights = improved["column_weight"].sum("release_level").values
    rows = []
    for k, (sounding, index) in enumerate(
        zip(improved["sounding_id"].values, improved["footprint_index"].values, strict=True)
    ):
        shares = {name: faces[name][index] for name in faces}
        background, exited = background_mole_fraction(shares, curtains)
        if not np.isclose(exited + inside[index], weights[k], rtol=1e-3):
            raise ValueError(f"{sounding}: boundary shares do not add up to the column weight")
        rows.append(
            {
                "sounding_id": sounding,
                "improved_ppb": column_enhancement(srr[index], flux_on_domain.values)
                * MOL_PER_MOL_TO_PPB,
                "improved_background_ppb": background,
                "improved_W": weights[k],
                "improved_share_inside": inside[index] / weights[k],
            }
        )
    return pd.DataFrame(rows).set_index("sounding_id")


def match_legacy(soundings, legacy):
    """Nearest legacy entry for each sounding (index of ``legacy``, or -1 if none is near enough).

    Nearest by |minutes| + 10 x distance in degrees (as make_newrun_figures.py), accepted if
    within MATCH_MINUTES and MATCH_DEGREES.
    """
    seconds = (soundings["time"].values[:, None] - legacy["time"].values[None, :]) / np.timedelta64(
        1, "s"
    )
    distance = np.hypot(
        soundings["release_lat"].values[:, None] - legacy["release_lat"].values[None, :],
        soundings["release_lon"].values[:, None] - legacy["release_lon"].values[None, :],
    )
    nearest = np.argmin(np.abs(seconds) / 60 + 10 * distance, axis=1)
    rows = np.arange(len(nearest))
    near_enough = (np.abs(seconds[rows, nearest]) <= MATCH_MINUTES * 60) & (
        distance[rows, nearest] <= MATCH_DEGREES
    )
    return np.where(near_enough, nearest, -1)


def difference_line(name, first, second):
    """A summary line: median and 10-90% range of first - second (ppb)."""
    difference = (first - second).dropna()
    q10, q50, q90 = difference.quantile([0.1, 0.5, 0.9])
    return (
        f"{name}: median {q50:+.2f} ppb (10-90%: {q10:+.2f} to {q90:+.2f}), n = {len(difference)}"
    )


def ratio_line(name, numerator, denominator):
    """A summary line: median and 10-90% range of numerator / denominator."""
    ratio = (numerator / denominator).dropna()
    q10, q50, q90 = ratio.quantile([0.1, 0.5, 0.9])
    return f"{name}: median {q50:.3f} (10-90%: {q10:.3f} to {q90:.3f}), n = {len(ratio)}"


def scatter(ax, x, y, xlabel, ylabel, from_zero=True):
    """One-to-one scatter of two series (ppb); axes from zero, or around the data."""
    ok = x.notna() & y.notna()
    top = max(x[ok].max(), y[ok].max())
    bottom = 0.0 if from_zero else min(x[ok].min(), y[ok].min())
    pad = 0.05 * (top - bottom)
    low, high = (0.0 if from_zero else bottom - pad), top + pad
    ax.plot([low, high], [low, high], color=FAINT, linewidth=1.5, zorder=1)
    ax.scatter(x[ok], y[ok], s=36, color=BLUE, edgecolors=SURFACE, linewidths=1, zorder=2)
    ax.set_xlim(low, high)
    ax.set_ylim(low, high)
    ax.set_aspect("equal")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.text(0.04, 0.96, f"n = {ok.sum()}", transform=ax.transAxes, va="top", color=MUTED)


def three_panels(out, name, title, columns, day, table, from_zero):
    """Figure: 1 Jan improved vs legacy, 1 Jan future vs improved, January future vs legacy."""
    legacy, improved, future = columns
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.8))
    scatter(axes[0], day[legacy], day[improved], "Legacy (nearest entry), ppb",
            "Improved legacy, ppb", from_zero)  # fmt: skip
    axes[0].set_title("1 Jan 2013", loc="left", fontweight="bold")
    scatter(axes[1], day[improved], day[future], "Improved legacy, ppb", "Future, ppb", from_zero)
    axes[1].set_title("1 Jan 2013", loc="left", fontweight="bold")
    scatter(axes[2], table[legacy], table[future], "Legacy (nearest entry), ppb", "Future, ppb",
            from_zero)  # fmt: skip
    axes[2].set_title("January 2013", loc="left", fontweight="bold")
    fig.suptitle(title, x=0.02, ha="left", fontweight="bold")
    fig.tight_layout()
    fig.savefig(out / name, dpi=130, bbox_inches="tight")
    plt.close(fig)


def main(edgar_path, cams_path, out):
    out.mkdir(parents=True, exist_ok=False)
    flux = read_edgar_ch4(edgar_path)
    flux_on_domain, domain_edges = domain_flux(flux)
    cams = read_cams_ch4(cams_path)
    bins, top = ch4_on_height_bins(cams)
    curtains = curtain_values(bins, top, SOUTHAMERICA.grid, SOUTHAMERICA.dispersion)

    legacy = legacy_mole_fractions(flux_on_domain, domain_edges, curtains)
    legacy["legacy_simulated_ppb"] = (
        legacy["legacy_background_ppb"] + legacy["legacy_ppb"] / legacy["legacy_W"]
    )
    improved = improved_mole_fractions(flux_on_domain, domain_edges, curtains)
    improved["improved_simulated_ppb"] = (
        improved["improved_background_ppb"] + improved["improved_ppb"] / improved["improved_W"]
    )

    future = open_footprints(FUTURE_FILE)
    to_ppb = MOL_PER_MOL_TO_PPB
    future_global = enhancements(future, fluxes_on_levels(flux)) * to_ppb
    future_domain = enhancements(future, fluxes_on_levels(flux_inside_domain(flux, domain_edges)))
    future_domain = future_domain * to_ppb
    future_background = backgrounds(future, field_on_coarse_grid(bins, top))

    table = future[["time", "release_lat", "release_lon"]].to_dataframe()
    table["future_domain_ppb"] = future_domain["total"]
    table["future_global_ppb"] = future_global["total"]
    for part in ("fine", "medium", "coarse"):
        table[f"future_global_{part}_ppb"] = future_global[part]
    table["future_background_ppb"] = future_background["background_ppb"]
    table["future_W"] = future_background["share_total"]
    # The future method's own simulated value: all fluxes on the globe, background 10 days back.
    table["future_simulated_ppb"] = (
        table["future_background_ppb"] + table["future_global_ppb"] / table["future_W"]
    )
    missing = set(improved.index) - set(table.index)
    if missing:
        raise ValueError(f"Improved soundings missing from the future file: {sorted(missing)}")
    table = table.join(improved)
    nearest = match_legacy(table, legacy)
    table["legacy_entry"] = nearest
    for column in ("legacy_ppb", "legacy_background_ppb", "legacy_W", "legacy_simulated_ppb"):
        table[column] = np.where(nearest >= 0, legacy[column].values[nearest], np.nan)

    table.to_csv(out / "mole_fractions_soundings.csv")
    legacy.to_csv(out / "mole_fractions_legacy.csv", index_label="legacy_entry")

    day = table[table["improved_ppb"].notna()]
    lines = [
        f"Flux: {flux.attrs['source_file']} (year {flux.attrs['year']})",
        f"Background: {cams.attrs['source_file']} ({cams.attrs['source']} {cams.attrs['release']}),"
        f" mean of {cams.sizes['time']} days",
        f"Legacy entries: {len(legacy)}; future soundings: {len(table)}, "
        f"of which {(nearest >= 0).sum()} matched to a legacy entry; improved (1 Jan): {len(day)}",
        f"Column weight W, median: legacy {legacy['legacy_W'].median():.3f}, improved"
        f" {day['improved_W'].median():.3f}, future {table['future_W'].median():.3f}",
        f"Improved: share of the column still inside the domain after 30 days, median"
        f" {day['improved_share_inside'].median():.1%} (max {day['improved_share_inside'].max():.1%})",
        "",
        "Enhancement (Σ footprint x flux, column-weighted), 1 Jan 2013:",
        ratio_line("  improved / legacy", day["improved_ppb"], day["legacy_ppb"]),
        ratio_line("  future domain / improved", day["future_domain_ppb"], day["improved_ppb"]),
        ratio_line(
            "  future global / future domain", day["future_global_ppb"], day["future_domain_ppb"]
        ),
        "Enhancement, January 2013, every future sounding with a legacy match:",
        ratio_line("  future domain / legacy", table["future_domain_ppb"], table["legacy_ppb"]),
        ratio_line("  future global / legacy", table["future_global_ppb"], table["legacy_ppb"]),
        "Future global enhancement by level (share of the total, median over soundings):",
    ]
    for part in ("fine", "medium", "coarse"):
        share = table[f"future_global_{part}_ppb"] / table["future_global_ppb"]
        lines.append(f"  {part}: {share.median():.1%}")
    lines += [
        "",
        "Background (CAMS where the particles went), 1 Jan 2013:",
        difference_line(
            "  improved - legacy", day["improved_background_ppb"], day["legacy_background_ppb"]
        ),
        difference_line(
            "  future - improved", day["future_background_ppb"], day["improved_background_ppb"]
        ),
        "Background, January 2013:",
        difference_line(
            "  future - legacy", table["future_background_ppb"], table["legacy_background_ppb"]
        ),
        "",
        "Simulated mole fraction (background + enhancement / W, mean over the modelled column;"
        " future with global fluxes), 1 Jan 2013:",
        difference_line(
            "  improved - legacy", day["improved_simulated_ppb"], day["legacy_simulated_ppb"]
        ),
        difference_line(
            "  future - improved", day["future_simulated_ppb"], day["improved_simulated_ppb"]
        ),
        "Simulated mole fraction, January 2013:",
        difference_line(
            "  future - legacy", table["future_simulated_ppb"], table["legacy_simulated_ppb"]
        ),
    ]
    (out / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    fig, axes = plt.subplots(1, 3, figsize=(17, 5.8))
    scatter(axes[0], day["legacy_ppb"], day["improved_ppb"], "Legacy (nearest entry), ppb",
            "Improved legacy, ppb")  # fmt: skip
    scatter(axes[1], day["improved_ppb"], day["future_domain_ppb"], "Improved legacy, ppb",
            "Future, SOUTHAMERICA flux only, ppb")  # fmt: skip
    scatter(axes[2], day["future_domain_ppb"], day["future_global_ppb"],
            "Future, SOUTHAMERICA flux only, ppb", "Future, global flux, ppb")  # fmt: skip
    fig.suptitle("CH4 enhancement from surface fluxes, 1 Jan 2013 (EDGAR flux)", x=0.02,
                 ha="left", fontweight="bold")  # fmt: skip
    fig.tight_layout()
    fig.savefig(out / "m1_enhancement_scatter.png", dpi=130, bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.5, 6.2))
    scatter(ax, table["legacy_ppb"], table["future_domain_ppb"], "Legacy (nearest entry), ppb",
            "Future, SOUTHAMERICA flux only, ppb")  # fmt: skip
    ax.set_title("January 2013", loc="left", fontweight="bold")
    fig.tight_layout()
    fig.savefig(out / "m2_month_scatter.png", dpi=130, bbox_inches="tight")
    plt.close(fig)

    three_panels(out, "m3_background_scatter.png", "Background CH4 (CAMS June 2025, mean)",
                 ("legacy_background_ppb", "improved_background_ppb", "future_background_ppb"),
                 day, table, from_zero=False)  # fmt: skip
    three_panels(out, "m4_simulated_scatter.png",
                 "Simulated CH4, mean over the modelled column (background + enhancement / W)",
                 ("legacy_simulated_ppb", "improved_simulated_ppb", "future_simulated_ppb"),
                 day, table, from_zero=False)  # fmt: skip


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(Path(sys.argv[1]).expanduser(), Path(sys.argv[2]).expanduser(), Path(sys.argv[3]))
