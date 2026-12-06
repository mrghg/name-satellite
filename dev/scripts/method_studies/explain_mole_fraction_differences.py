"""Why the three methods' simulated CH4 differ: breakdowns for 1 Jan 2013 (46 soundings).

Follows ``compare_mole_fractions.py`` (same inputs, same functions) and splits its differences:

* enhancement by distance from the sounding (< 300, 300-1,000, 1,000-3,000, > 3,000 km), on each
  method's own cells: run length shows in the far field, physics settings and particle noise in
  the near field;
* background by face (legacy, improved) and by height band, plus a test of the level-17 effect
  (X10): the background with exits above 15 km left out;
* future background by where the particles were after 10 days (latitude band and height band);
* the effect of deep convection, which the future runs use ("New") and the legacy and improved
  runs do not ("No"): the future method's 13 Jan 2013 run against its profiling twin with
  convection off (same releases, seed and met; ``future.setup`` PROFILING_VARIANTS
  "noconvection"), both processed by ``future.processing.process_day`` into CONVECTION_TEST.

Writes to OUTPUT_FOLDER (new):

    enhancement_by_distance.csv   per sounding and band: legacy, improved, future-domain (ppb)
    background_by_face.csv        per method and face: share of the column and mean CAMS (ppb)
    background_by_height.csv      per method and height band: share and mean CAMS (ppb)
    future_end_by_latitude.csv    future: share and mean CAMS by latitude band of end position
    convection_by_distance.csv    13 Jan: future with / without convection, per sounding and band
    summary.txt                   the numbers quoted on the slides
    e1_*.png ... e4_*.png         figures for the slides

    uv run --with matplotlib python dev/scripts/method_studies/explain_mole_fraction_differences.py \\
        ~/data/EDGAR_2025_GHG_CH4_2024_TOTALS_flx.nc \\
        ~/data/cams73_latest_ch4_conc_surface_satellite_dm_202506.nc OUTPUT_FOLDER
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from compare_mole_fractions import (
    FUTURE_FILE,
    IMPROVED_FILE,
    domain_flux,
    flux_inside_domain,
    match_legacy,
)

from name_satellite.background import ch4_on_height_bins, curtain_values, read_cams_ch4
from name_satellite.domains import SOUTHAMERICA
from name_satellite.fluxes import MOL_PER_MOL_TO_PPB, read_edgar_ch4
from name_satellite.future.footprint_file import finest_footprint, open_footprints
from name_satellite.future.mole_fractions import (
    backgrounds,
    enhancements,
    field_on_coarse_grid,
    fluxes_on_levels,
)
from name_satellite.validation.refdata import ref_path

EARTH_RADIUS_KM = 6371.0
DISTANCE_BANDS_KM = [0, 300, 1000, 3000, 1e9]
BAND_NAMES = ["< 300 km", "300-1,000 km", "1,000-3,000 km", "> 3,000 km"]
HEIGHT_BANDS_M = [0, 5000, 10000, 15000, 20000]
HEIGHT_NAMES = ["0-5 km", "5-10 km", "10-15 km", "15-20 km"]
LATITUDE_BANDS = [-90, -30, 0, 30, 90]
LATITUDE_NAMES = ["90-30°S", "30-0°S", "0-30°N", "30-90°N"]
FACES = ("n", "e", "s", "w")
CONVECTION_TEST = Path("/work/scratch-pw5/mattrigby/name-satellite/convection_test_20261204")


def distance_km(lat0, lon0, lat, lon):
    """Great-circle distance (km) from one point to arrays of points (degrees)."""
    lat0, lon0, lat, lon = map(np.deg2rad, (lat0, lon0, lat, lon))
    cos_angle = np.sin(lat0) * np.sin(lat) + np.cos(lat0) * np.cos(lat) * np.cos(lon - lon0)
    return EARTH_RADIUS_KM * np.arccos(np.clip(cos_angle, -1, 1))


def by_band(product, lat, lon, lat0, lon0):
    """Sum of a (lat, lon) product field (ppb per cell) in each distance band from (lat0, lon0)."""
    grid_lat, grid_lon = np.meshgrid(lat, lon, indexing="ij")
    distance = distance_km(lat0, lon0, grid_lat, grid_lon)
    band = np.digitize(distance, DISTANCE_BANDS_KM) - 1
    return [float(product[band == b].sum()) for b in range(len(BAND_NAMES))]


def main(edgar_path, cams_path, out):
    out.mkdir(parents=True, exist_ok=False)
    flux = read_edgar_ch4(edgar_path)
    flux_on_domain, domain_edges = domain_flux(flux)
    cams = read_cams_ch4(cams_path)
    bins, top = ch4_on_height_bins(cams)
    curtains = curtain_values(bins, top, SOUTHAMERICA.grid, SOUTHAMERICA.dispersion)

    legacy = xr.open_dataset(ref_path("production_201301"))
    improved = xr.open_dataset(IMPROVED_FILE)
    future = open_footprints(FUTURE_FILE)
    soundings = improved["sounding_id"].values
    order = improved["footprint_index"].values

    # Nearest legacy entry for each improved sounding (as compare_mole_fractions.py).
    legacy_table = pd.DataFrame(
        {
            "time": legacy["time"].values,
            "release_lat": legacy["release_lat"].values,
            "release_lon": legacy["release_lon"].values,
        }
    )
    improved_table = pd.DataFrame(
        {
            "time": improved["time"].values,
            "release_lat": improved["release_lat"].values,
            "release_lon": improved["release_lon"].values,
        },
        index=soundings,
    )
    nearest = match_legacy(improved_table, legacy_table)
    if (nearest < 0).any():
        raise ValueError("An improved sounding has no legacy entry within 10 min and 1°")

    # 1. Enhancement by distance band.
    medium_flux = fluxes_on_levels(flux_inside_domain(flux, domain_edges))["medium"].values
    domain_lat = flux_on_domain["lat"].values
    domain_lon = flux_on_domain["lon"].values
    legacy_fp = legacy["fp"].transpose("time", "lat", "lon").values
    improved_fp = improved["srr"].transpose("footprint", "latitude", "longitude").values
    rows = []
    for k, sounding in enumerate(soundings):
        lat0 = float(improved["release_lat"].values[k])
        lon0 = float(improved["release_lon"].values[k])
        on_domain = flux_on_domain.values * MOL_PER_MOL_TO_PPB
        legacy_bands = by_band(
            legacy_fp[nearest[k]] * on_domain, domain_lat, domain_lon, lat0, lon0
        )
        improved_bands = by_band(improved_fp[order[k]] * on_domain, domain_lat, domain_lon, lat0,
                                 lon0)  # fmt: skip
        # Future on the global 0.5° grid, finest level available (0.1° box summed into 0.5°).
        future_fp = finest_footprint(future, "medium", sounding).values
        future_bands = by_band(future_fp * medium_flux * MOL_PER_MOL_TO_PPB,
                               future["medium_lat_global"].values,
                               future["medium_lon_global"].values, lat0, lon0)  # fmt: skip
        for b, name in enumerate(BAND_NAMES):
            rows.append({"sounding_id": sounding, "band": name, "legacy": legacy_bands[b],
                         "improved": improved_bands[b], "future_domain": future_bands[b]})  # fmt: skip
    distance = pd.DataFrame(rows)
    distance.to_csv(out / "enhancement_by_distance.csv", index=False)

    # 2. Background by face and height (legacy, improved).
    def face_shares(ds, index, dims):
        return {f: ds[f"particle_locations_{f}"].transpose(*dims[f]).values[index] for f in FACES}

    legacy_dims = {f: ("time", "height", "lon" if f in "ns" else "lat") for f in FACES}
    improved_dims = {f: ("footprint", "height", "longitude" if f in "ns" else "latitude")
                     for f in FACES}  # fmt: skip
    face_rows, height_rows, no_high = [], [], {"legacy": [], "improved": []}
    heights = improved["height"].values
    for method, ds, indices, dims in (
        ("legacy", legacy, nearest, legacy_dims),
        ("improved", improved, order, improved_dims),
    ):
        share_face = {f: 0.0 for f in (*FACES, "top")}
        value_face = {f: 0.0 for f in (*FACES, "top")}
        share_height = np.zeros(len(HEIGHT_NAMES))
        value_height = np.zeros(len(HEIGHT_NAMES))
        for index in indices:
            shares = face_shares(ds, index, dims)
            if method == "improved":
                top_share = ds["particle_locations_top"].values[index]
            total = sum(s.sum() for s in shares.values()) + (
                top_share.sum() if method == "improved" else 0.0
            )
            low_share, low_value = 0.0, 0.0
            for f in FACES:
                share = shares[f] / total
                share_face[f] += share.sum() / len(indices)
                value_face[f] += (share * curtains[f]).sum() / len(indices)
                band = np.digitize(heights, HEIGHT_BANDS_M) - 1
                for b in range(len(HEIGHT_NAMES)):
                    share_height[b] += share[band == b].sum() / len(indices)
                    value_height[b] += (share[band == b] * curtains[f][band == b]).sum() / len(
                        indices
                    )
                below = heights < 15000
                low_share += share[below].sum()
                low_value += (share[below] * curtains[f][below]).sum()
            if method == "improved":
                share = top_share / total
                share_face["top"] += share.sum() / len(indices)
                value_face["top"] += (share * curtains["top"]).sum() / len(indices)
            no_high[method].append(low_value / low_share)
        for f in (*FACES, "top"):
            if share_face[f] > 0:
                face_rows.append({"method": method, "face": f, "share": share_face[f],
                                  "mean_ch4_ppb": value_face[f] / share_face[f]})  # fmt: skip
        for b, name in enumerate(HEIGHT_NAMES):
            height_rows.append({"method": method, "height": name, "share": share_height[b],
                                "mean_ch4_ppb": value_height[b] / share_height[b]})  # fmt: skip
    faces = pd.DataFrame(face_rows)
    faces.to_csv(out / "background_by_face.csv", index=False)
    by_height = pd.DataFrame(height_rows)

    # 3. Future: where the particles were after 10 days.
    field = field_on_coarse_grid(bins, top)  # (end_height, lat, lon), the top last
    end = future["end_positions"].sel(sounding_id=soundings).values.astype(float)
    end = end / end.sum(axis=(1, 2, 3), keepdims=True)  # each sounding's shares sum to 1
    mean_end = end.mean(axis=0)
    coarse_lat = future["coarse_lat"].values
    lat_band = np.digitize(coarse_lat, LATITUDE_BANDS[1:-1])
    lat_rows = []
    for b, name in enumerate(LATITUDE_NAMES):
        share = mean_end[:, lat_band == b, :]
        lat_rows.append({"latitude": name, "share": share.sum(),
                         "mean_ch4_ppb": (share * field[:, lat_band == b, :]).sum() / share.sum()})  # fmt: skip
    end_heights = future["end_height"].values
    for b, name in enumerate(HEIGHT_NAMES):
        rows_b = (end_heights >= HEIGHT_BANDS_M[b]) & (end_heights < HEIGHT_BANDS_M[b + 1])
        share = mean_end[rows_b]
        height_rows.append({"method": "future", "height": name, "share": share.sum(),
                            "mean_ch4_ppb": (share * field[rows_b]).sum() / share.sum()})  # fmt: skip
    share = mean_end[-1]
    height_rows.append({"method": "future", "height": "top (20 km)", "share": share.sum(),
                        "mean_ch4_ppb": (share * field[-1]).sum() / share.sum()})  # fmt: skip
    improved_top = faces[(faces["method"] == "improved") & (faces["face"] == "top")].iloc[0]
    height_rows.append({"method": "improved", "height": "top (20 km)",
                        "share": improved_top["share"],
                        "mean_ch4_ppb": improved_top["mean_ch4_ppb"]})  # fmt: skip
    by_height = pd.DataFrame(height_rows)
    by_height.to_csv(out / "background_by_height.csv", index=False)
    latitudes = pd.DataFrame(lat_rows)
    latitudes.to_csv(out / "future_end_by_latitude.csv", index=False)

    # 4. Deep convection: future 13 Jan with and without it.
    with_convection = open_footprints(CONVECTION_TEST / "convection_20130113.nc")
    without = open_footprints(CONVECTION_TEST / "noconvection_20130113.nc")
    if list(with_convection["sounding_id"].values) != list(without["sounding_id"].values):
        raise ValueError("The two 13 Jan runs have different soundings")
    domain_levels = fluxes_on_levels(flux_inside_domain(flux, domain_edges))
    global_levels = fluxes_on_levels(flux)
    convection_rows = []
    for label, ds in (("convection", with_convection), ("no_convection", without)):
        total = enhancements(ds, domain_levels)["total"] * MOL_PER_MOL_TO_PPB
        total_global = enhancements(ds, global_levels)["total"] * MOL_PER_MOL_TO_PPB
        background = backgrounds(ds, field)["background_ppb"]
        for sounding in ds["sounding_id"].values:
            one = ds.sel(sounding_id=sounding)
            lat0, lon0 = float(one["release_lat"]), float(one["release_lon"])
            fp = finest_footprint(ds, "medium", sounding).values
            bands = by_band(fp * medium_flux * MOL_PER_MOL_TO_PPB,
                            ds["medium_lat_global"].values, ds["medium_lon_global"].values,
                            lat0, lon0)  # fmt: skip
            row = {"run": label, "sounding_id": sounding, "domain_ppb": total[sounding],
                   "global_ppb": total_global[sounding], "background_ppb": background[sounding]}  # fmt: skip
            row.update({name: bands[b] for b, name in enumerate(BAND_NAMES)})
            convection_rows.append(row)
    convection = pd.DataFrame(convection_rows)
    convection.to_csv(out / "convection_by_distance.csv", index=False)
    on = convection[convection["run"] == "convection"].set_index("sounding_id")
    off = convection[convection["run"] == "no_convection"].set_index("sounding_id")

    # Summary.
    totals = distance.groupby("band", sort=False)[["legacy", "improved", "future_domain"]].mean()
    lines = ["Enhancement by distance from the sounding, mean over 46 soundings (ppb):",
             totals.round(3).to_string(), "",
             "Median per-sounding ratio by band:"]  # fmt: skip
    for name in BAND_NAMES:
        part = distance[distance["band"] == name]
        lines.append(f"  {name}: improved/legacy {(part.improved / part.legacy).median():.3f}, "
                     f"future/improved {(part.future_domain / part.improved).median():.3f}")  # fmt: skip
    lines += ["", "Background by face (mean share of the column, mean CAMS there):",
              faces.round(3).to_string(index=False), "",
              "Background by height band:", by_height.round(3).to_string(index=False), "",
              "Background with exits above 15 km left out, median (ppb): legacy "
              f"{np.median(no_high['legacy']):.2f}, improved {np.median(no_high['improved']):.2f},"
              f" difference {np.median(np.array(no_high['improved']) - np.array(no_high['legacy'])):+.2f}",
              "", "Future end positions by latitude band:",
              latitudes.round(3).to_string(index=False)]  # fmt: skip
    lines += [
        "",
        f"Deep convection, 13 Jan 2013 ({len(on)} soundings), future method:",
        "  mean enhancement by band (ppb), with / without convection:",
    ]
    for name in BAND_NAMES:
        ratio = (on[name] / off[name]).replace([np.inf], np.nan)
        lines.append(f"  {name}: {on[name].mean():.3f} / {off[name].mean():.3f}; per-sounding ratio "
                     f"median {ratio.median():.2f} (10-90%: {ratio.quantile(0.1):.2f} to "
                     f"{ratio.quantile(0.9):.2f})")  # fmt: skip
    for column, what in (("domain_ppb", "enhancement, SOUTHAMERICA flux"),
                         ("global_ppb", "enhancement, global flux")):  # fmt: skip
        ratio = on[column] / off[column]
        lines.append(
            f"  {what}: with / without median {ratio.median():.3f} "
            f"(10-90%: {ratio.quantile(0.1):.3f} to {ratio.quantile(0.9):.3f})"
        )
    difference = on["background_ppb"] - off["background_ppb"]
    lines.append(
        f"  background: with - without median {difference.median():+.2f} ppb "
        f"(10-90%: {difference.quantile(0.1):+.2f} to {difference.quantile(0.9):+.2f})"
    )
    (out / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(Path(sys.argv[1]).expanduser(), Path(sys.argv[2]).expanduser(), Path(sys.argv[3]))
