"""Rough size of the slant-path effect for EM27 columns: should releases follow the sun?

Where this sits
---------------
A one-off test, run after a per-release EM27 back-run (one NAME source per sounding and level,
so each level's footprint is separate) and after ``dev/scripts/em27/model_xch4.py`` (which saved
the flux maps on the footprint grid). It does not change the pipeline.

The question
------------
An EM27/SUN looks at the sun, so the air it sees at height z above the instrument lies
z · tan(SZA) away toward the sun, not straight overhead. Our releases are vertical columns over
the site (D31). Does following the line of sight change the modelled enhancement?

Method (an approximation)
-------------------------
For each hourly sounding:

* Layer mid-heights: the log-pressure middle of each modelled layer (geometric mean of its
  boundary pressures), turned into a height on the retrieval's own pressure/height grid, minus the
  instrument height.
* Offset of each layer: mid-height × tan(SZA), toward the sun. In the EM27 files the ``units``
  attributes of ``appSZA`` and ``azimuth`` are swapped: ``appSZA`` is the apparent solar zenith
  angle and ``azimuth`` is degrees from south (negative = east), so the bearing toward the sun is
  180 + azimuth, clockwise from north. Means over the hour's good measurements.
* Each level's weighted footprint (column weight × that level's footprint) is **shifted** by its
  offset (linear interpolation between grid cells) instead of re-running NAME with moved
  releases. This is least reliable close to the site, where the footprint is sharpest.
* Enhancement = Σ footprint × flux (EDGAR + wetlands + fires, the flux maps for the month written by
  ``model_xch4.py``), vertical vs shifted.

The background is not assessed: particles leave the domain about 13 days before the sounding, so
moving the release by tens of km changes little where they leave.

Result (12 May 2025, Weybourne, UKV met, run 2026-12-06)
---------------------------------------------------------
Offsets: lowest layer 0.1-0.4 km, layer 4 1.2-5.2 km, layer 8 3-14 km, layer 16 11-50 km (the
largest at 06 and 17 UTC, SZA 69-72°). The change in enhancement is at most +0.13 ppb (17 UTC,
of about 10 ppb), and under 0.03 ppb in the other hours: the lowest 4 layers give 65-75% of the
enhancement and move less than one EUROPE grid cell (about 24 × 26 km); the high layers move
far but their footprints are broad. Not worth changing the releases at this resolution. A real
test (releases at the line-of-sight points, vs vertical, vs a second-seed vertical run for
particle noise) would matter for much finer near-site grids or a large source within 10-20 km
toward a low sun.

Usage (on the sci node; a few minutes; scipy is not a project dependency):
    uv run --with scipy python dev/scripts/em27/slant_path_estimate.py DAY_FOLDER EM27_FILE FLUX_FOLDER
e.g. DAY_FOLDER = /gws/ssde/j25b/acrg/mattrigby/name-em27/
    EM27-WEY_20250512_ukv-global-per-release-2026-12-02/EM27-WEY_EM27_PROFFAST_v2.4_202505_UKV/20250512
    (the only EM27 run with per-level footprints),
EM27_FILE = /gws/ssde/j25b/acrg/ihayward/EM27/weybourne/gemini_uk_SN196_wey_250512.nc,
FLUX_FOLDER = the output folder of model_xch4.py for that month. Prints one row per hour.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import shift as shift_array

from name_satellite import em27
from name_satellite.processing import (
    footprint_from_mixing_ratio,
    grid_cell_area_m2,
    process_day,
    read_day,
)
from name_satellite.releases import MODELLED_LEVELS, layer_boundaries_hpa

FLUX_SOURCES = ("edgar", "wetlands", "fires")
KM_PER_DEGREE_LATITUDE = 111.2


def layer_mid_heights_km(pressure_levels_hpa, n_modelled, pressure_grid_hpa, height_grid_km):
    """Height of each modelled layer's log-pressure middle, from the retrieval's own grid.

    In: the sounding's pressure levels (hPa), the number of modelled layers, and the retrieval's
    pressure grid (hPa, decreasing upward) and height grid (km) for the same levels.
    Out: mid-heights (km above sea level), one per modelled layer.
    """
    bounds = layer_boundaries_hpa(pressure_levels_hpa)
    # Geometric mean of the boundary pressures = middle of the layer in log-pressure.
    mid_pressure = np.sqrt(bounds[:n_modelled] * bounds[1 : n_modelled + 1])
    # np.interp needs increasing x: reverse the grid so log-pressure increases.
    return np.interp(np.log(mid_pressure), np.log(pressure_grid_hpa[::-1]), height_grid_km[::-1])


def shift_in_cells(distance_km, bearing_rad, cell_dx_km, cell_dy_km):
    """Grid-cell offsets (rows north, columns east) for a distance toward a bearing.

    In: distance (km), bearing clockwise from north (radians), cell sizes east-west and
    north-south (km). Out: (rows, columns), fractional, as scipy.ndimage.shift takes them.
    Assumes latitude increases with row index (true for the NAME output grid).
    """
    east_km = distance_km * np.sin(bearing_rad)
    north_km = distance_km * np.cos(bearing_rad)
    return north_km / cell_dy_km, east_km / cell_dx_km


def main(day_folder, em27_file, flux_folder):
    day = read_day(day_folder)
    obs, plan, members, fields = day["obs"], day["plan"], day["members"], day["fields"]
    n_modelled = MODELLED_LEVELS[day["info"]["product"]]
    plan = plan.set_index("source_name", drop=False)
    release_seconds = (plan["release_start"] - plan["release_end"]).dt.total_seconds().unique()
    if len(release_seconds) != 1:
        raise ValueError(f"expected one release duration, found {release_seconds}")
    release_seconds = float(release_seconds[0])

    lat, lon = fields["lat"].values, fields["lon"].values
    area = grid_cell_area_m2(lat, lon)
    cell_dy_km = abs(lat[1] - lat[0]) * KM_PER_DEGREE_LATITUDE
    cell_dx_km = (
        abs(lon[1] - lon[0]) * KM_PER_DEGREE_LATITUDE * np.cos(np.deg2rad(float(obs.lat.values[0])))
    )
    column_weights = process_day(day_folder).column_weight  # per sounding and level

    # Raw measurements: sun position, retrieval grids, instrument height.
    raw = em27.read_file(em27_file)
    good = raw.qual_flag.values == 1
    measurement_hours = pd.DatetimeIndex(raw.time.values).floor("h")
    height_grid_km = raw.height_grid.values.astype(float)
    pressure_grid_hpa = raw.pressure_grid.values.astype(float)
    instrument_height_km = float(raw.obs_height) / 1000.0

    month = pd.Timestamp(obs.time.values[0]).month
    flux = sum(
        np.load(Path(flux_folder) / f"flux_{source}_m{month:02d}.npy") for source in FLUX_SOURCES
    )
    release_group_of = members.set_index("sounding_id")["release_group"]

    rows = []
    for index, sounding_id in enumerate(map(str, obs.sounding_id.values)):
        time = pd.Timestamp(obs.time.values[index])
        in_hour = good & (measurement_hours == time)
        if not in_hour.any():
            raise ValueError(f"no good measurements in the hour of sounding {sounding_id}")
        sza = np.deg2rad(raw.appSZA.values[in_hour].mean())
        bearing = np.deg2rad(180.0 + raw.azimuth.values[in_hour].mean())  # see docstring

        mid_heights = layer_mid_heights_km(
            obs.pressure_levels.values[index], n_modelled, pressure_grid_hpa, height_grid_km
        )
        offsets_km = (mid_heights - instrument_height_km) * np.tan(sza)

        releases = plan[plan.release_group == release_group_of[sounding_id]]
        releases = releases.sort_values("level_number")
        if len(releases) != n_modelled:
            raise ValueError(f"{sounding_id}: {len(releases)} releases, expected {n_modelled}")
        level_footprints = footprint_from_mixing_ratio(
            fields.sel(source=releases.index.to_numpy()).values, area, release_seconds
        )
        weights = column_weights.sel(sounding_id=sounding_id).values

        enhancement_by_level_vertical = []
        enhancement_by_level_slant = []
        for level in range(n_modelled):
            weighted = weights[level] * level_footprints[level]
            cells = shift_in_cells(offsets_km[level], bearing, cell_dx_km, cell_dy_km)
            shifted = shift_array(weighted, cells, order=1, mode="constant")
            enhancement_by_level_vertical.append((weighted * flux).sum() * 1e9)  # ppb
            enhancement_by_level_slant.append((shifted * flux).sum() * 1e9)
        vertical = sum(enhancement_by_level_vertical)
        slant = sum(enhancement_by_level_slant)

        rows.append(
            {
                "hour_utc": time.hour,
                "sza_deg": np.rad2deg(sza),
                "bearing_deg": np.rad2deg(bearing) % 360,
                "offset_layer1_km": offsets_km[0],
                "offset_layer4_km": offsets_km[3],
                "offset_layer8_km": offsets_km[7],
                "offset_layer16_km": offsets_km[n_modelled - 1],
                "enh_vertical_ppb": vertical,
                "enh_slant_ppb": slant,
                "slant_minus_vertical_ppb": slant - vertical,
                "share_lowest4": sum(enhancement_by_level_vertical[:4]) / vertical,
                "share_lowest8": sum(enhancement_by_level_vertical[:8]) / vertical,
            }
        )

    table = pd.DataFrame(rows)
    pd.set_option("display.width", 220)
    print(table.round(2).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("day_folder", help="per-release EM27 day folder (one source per level)")
    parser.add_argument("em27_file", help="the raw EM27 netCDF file for that day")
    parser.add_argument(
        "flux_folder", help="model_xch4.py output folder with flux_<source>_m<MM>.npy"
    )
    args = parser.parse_args()
    main(args.day_folder, args.em27_file, args.flux_folder)
