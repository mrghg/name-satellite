"""Check: does averaging the EM27 kernels onto our 20 layers change a modelled column?

Where this sits
---------------
A one-off check of a choice in D31; it does not change the pipeline. It reads one daily
PROFFAST v2.4 file and uses ``em27.hourly_soundings``, the same step that ``prepare`` uses to
write ``obs_<site>_<day>.nc``. It needs no NAME run.

The question
------------
The PROFFAST files give each measurement's averaging kernel on 49 native levels (starting at
1011 hPa whatever the surface pressure). D31 does not release on those levels: it averages
the hour's kernel onto our own 20 layers (16 evenly spaced in pressure from the instrument to
100 hPa, then 50, 10, 1 and 0.1 hPa), as dry-air-weighted layer means, so that the satellite
code runs unchanged. How much does that averaging change a column?

Method
------
For each hourly sounding:

* Reference ("fine"): the column on a 400,000-layer grid from the instrument's surface pressure
  to 0 hPa. Each fine layer's weight is its dry-air mass (dp / g / (1 + q · M_H2O / M_AIR), with
  g from height and water vapour q from the prior, as in ``em27.layer_means``), normalised to
  sum to 1. The kernel is the hour's mean kernel, interpolated linearly in pressure.
  Column = sum over fine layers of weight × kernel × profile.
* Ours ("layered"): the pressure weights and layer-mean kernels in the hourly soundings, times
  the dry-air-weighted mean of the profile in each of our 20 layers.
* The profile is a test enhancement shape (dimensionless): uniform; 1 from the surface to
  900 hPa; 1 in the lowest 50 hPa; exp(-(p_surface - p) / 50 hPa).

The difference (layered - fine) / fine is the error that the layer averaging adds to a modelled
column enhancement of that shape.

Result (Weybourne, 12 May 2025, 12 hourly soundings, run 2026-12-09)
---------------------------------------------------------------------
    uniform              diff -0.00% to +0.01%
    surface-900 hPa      diff -0.12% to +0.01%
    lowest 50 hPa        diff -0.20% to -0.02%
    exp, 50 hPa scale    diff -0.14% to -0.01%
Native levels between the surface (1007.1 hPa, first hour) and 100 hPa: 28 of 49, against our 16.
The kernels vary smoothly in pressure, so our layers lose almost nothing.

Usage (on the sci node; about a minute):
    uv run python dev/scripts/em27/kernel_layer_check.py EM27_FILE
e.g. EM27_FILE = /gws/ssde/j25b/acrg/ihayward/EM27/weybourne/gemini_uk_SN196_wey_250512.nc
"""

import argparse
from pathlib import Path

import numpy as np

from name_satellite import em27
from name_satellite.releases import layer_boundaries_hpa

FINE_LAYERS = 400_000

# Test enhancement shapes: functions of pressure p and surface pressure ps (hPa), dimensionless.
SHAPES = {
    "uniform": lambda p, ps: np.ones_like(p),
    "surface-900 hPa": lambda p, ps: (p >= 900).astype(float),
    "lowest 50 hPa": lambda p, ps: (p >= ps - 50).astype(float),
    "exp, 50 hPa scale": lambda p, ps: np.exp(-(ps - p) / 50),
}


def on_native_grid(values, native_hpa, p_hpa):
    """Interpolate a profile given on the native PROFFAST levels to pressures p_hpa (linear in p).

    native_hpa runs from the surface upwards (decreasing), so both arrays are reversed for
    np.interp, which needs increasing x.
    """
    return np.interp(p_hpa, native_hpa[::-1], np.asarray(values, float)[::-1])


def fine_dry_air_weights(ds, surface_hpa):
    """Mid-pressures (hPa) and normalised dry-air weights of a fine grid from surface_hpa to 0 hPa."""
    native_hpa = ds.pressure_grid.values.astype(float)
    edges = np.linspace(surface_hpa, 0, FINE_LAYERS + 1)
    p_mid = (edges[:-1] + edges[1:]) / 2
    dp = edges[:-1] - edges[1:]
    height_m = on_native_grid(ds.height_grid.values, native_hpa, p_mid) * 1000  # km -> m
    h2o = on_native_grid(ds.h2o_apriori.values, native_hpa, p_mid)
    dry_air = dp / (em27.gravity(height_m) * (1 + h2o * em27.M_H2O / em27.M_AIR))
    return p_mid, dry_air / dry_air.sum()


def check(em27_file, site_code):
    """Print, per test shape, the range over hours of the layered-vs-fine column difference (%).

    Also prints how many native levels lie between the first hour's surface pressure and 100 hPa.
    """
    ds = em27.read_file(em27_file)
    soundings = em27.hourly_soundings(ds, site_code)
    native_hpa = ds.pressure_grid.values.astype(float)
    good = ds.qual_flag.values == 1
    measurement_hour = np.array(ds.time.values, dtype="datetime64[h]")

    differences = {name: [] for name in SHAPES}
    for i in range(soundings.sizes["sounding"]):
        hour = np.datetime64(soundings.time.values[i], "h")
        mean_kernel = ds.XCH4_AK.values[good & (measurement_hour == hour)].mean(axis=0)
        levels_hpa = soundings.pressure_levels.values[i]
        surface_hpa = levels_hpa[0]

        p_fine, weight_fine = fine_dry_air_weights(ds, surface_hpa)
        kernel_fine = on_native_grid(mean_kernel, native_hpa, p_fine)

        pressure_weight = soundings.pressure_weight.values[i]
        layer_kernel = soundings.xch4_averaging_kernel.values[i]
        boundaries = layer_boundaries_hpa(levels_hpa)  # 21 values, surface first, top 0 hPa

        for name, shape in SHAPES.items():
            profile_fine = shape(p_fine, surface_hpa)
            fine = (weight_fine * kernel_fine * profile_fine).sum()
            layer_profile = []
            for j in range(len(levels_hpa)):
                inside = (p_fine <= boundaries[j]) & (p_fine > boundaries[j + 1])
                layer_profile.append(
                    (weight_fine * profile_fine)[inside].sum() / weight_fine[inside].sum()
                )
            layered = (pressure_weight * layer_kernel * np.array(layer_profile)).sum()
            differences[name].append((layered - fine) / fine * 100)

    print(f"{soundings.sizes['sounding']} hourly soundings, {Path(em27_file).name}")
    for name, values in differences.items():
        print(f"{name:20s} diff {min(values):+.2f}% to {max(values):+.2f}%")
    surface_hpa = soundings.pressure_levels.values[0][0]
    native_modelled = ((native_hpa <= surface_hpa) & (native_hpa >= 100)).sum()
    print(
        f"native levels between the surface ({surface_hpa:.1f} hPa) and 100 hPa: "
        f"{native_modelled} of {len(native_hpa)}"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("em27_file", type=Path, help="daily PROFFAST v2.4 netCDF file")
    parser.add_argument(
        "--site", default="WEY", help="site code for hourly_soundings (default WEY)"
    )
    args = parser.parse_args()
    check(args.em27_file, args.site)


if __name__ == "__main__":
    main()
