"""Check a ``..._level_footprints.nc`` file against the run it came from, by other routes.

1. GOSAT's column, rebuilt from the stored levels (pressure weight x averaging kernel), against
   ``future.processing.process_run``, which weights NAME's fields itself.
2. Each stored box, summed to 2.5° cells placed by its longitudes (wrapped at the dateline), against
   the stored global grid: the same cells must hold the footprint (correlation), and the totals
   agree. Boxes across the dateline are listed apart.

    .venv/bin/python dev/future/check_training_footprints.py RUN_FOLDER LEVEL_FOOTPRINTS.nc
"""

import sys

import numpy as np
import xarray as xr

from name_satellite.future.processing import process_run, read_run
from name_satellite.future.training_footprints import place_footprint


def on_coarse_cells(footprint):
    """A box's footprint (level, lat, lon) summed to the global 2.5° grid, level by level."""
    j = np.floor((footprint["lat"].values + 90.0) / 2.5).astype(int)
    i = np.floor(((footprint["lon"].values + 180.0) % 360.0) / 2.5).astype(int)
    out = np.zeros((footprint.shape[0], 72, 144))
    for level in range(len(out)):
        np.add.at(out[level], (j[:, None], i[None, :]), footprint.values[level])
    covered = np.zeros((72, 144), bool)
    covered[np.ix_(np.unique(j), np.unique(i))] = True
    return out, covered


if __name__ == "__main__":
    run = read_run(sys.argv[1], across_dateline=True)
    column = process_run(run)
    with xr.open_dataset(sys.argv[2]) as ds:
        ds = ds.load()
    assert list(ds["sounding_id"].values) == list(column["sounding_id"].values)
    weight = ds["pressure_weight"] * ds["averaging_kernel"]
    for name in ("srr_fine", "srr_medium", "srr_coarse"):
        mine = (weight * ds[name]).sum("release_level").values
        theirs = column[name].values
        print(f"{name}: column from stored levels against process_run, largest difference "
              f"{np.abs(mine - theirs).max() / theirs.max():.1e} of the maximum; total ratio "
              f"{mine.sum() / theirs.sum():.6f}")  # fmt: skip
    for name in ("fine_offset", "fine_shape", "medium_offset", "medium_shape"):
        assert (ds[name].values == column[name].values).all(), name

    for grid in ("fine", "medium"):
        results = []
        for place in ds["sounding_id"].values:
            footprint = place_footprint(ds, place, grid)
            box, covered = on_coarse_cells(footprint)
            coarse = ds["srr_coarse"].sel(sounding_id=place).values
            a, b = box.sum(axis=0)[covered], coarse.sum(axis=0)[covered]
            across = float(footprint["lon"].max()) > 180.0
            results.append((across, a.sum() / b.sum(), np.corrcoef(a, b)[0, 1]))
        results = np.array(results)
        for across in (0, 1):
            r = results[results[:, 0] == across]
            if len(r):
                print(f"{grid}, {'across the dateline' if across else 'other boxes'} ({len(r)}): "
                      f"box/global {r[:, 1].min():.3f}-{r[:, 1].max():.3f}, lowest correlation "
                      f"over the 2.5° cells {r[:, 2].min():.5f}")  # fmt: skip
