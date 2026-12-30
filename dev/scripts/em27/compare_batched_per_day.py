"""Batched runs (D37) against per-day runs of the same site-days: XCH4 column footprints.

Batched and per-day runs release other random particles, so they agree within particle noise,
not exactly. Criteria (set before the first comparison, 19 Dec 2026), per sounding:
  - soundings matched by ID (those in one run only are listed, not compared);
  - total footprint (srr summed over the grid), batched / per-day: median 0.98-1.02, every
    sounding 0.85-1.15;
  - spatial correlation of the two footprint maps > 0.9;
  - boundary shares (each side, top, inside, as fractions of the column weight) within 0.02.

Revised 20 Dec 2026, after the first comparison: the fine-grid correlation is limited by particle
noise, and diffuse footprints fell below 0.9 (WEY 20 May 2025: 0.83-0.90) although the same
sounding in a batch and alone, given the same random particles, was identical (GUE 19 May 2025:
correlation 1.0000; also WEY 14 May 2025). The correlation test is now (fine-grid correlation
is still reported):
  - correlation on a grid coarsened 4 x 4 cells > 0.9; and
  - each batched footprint correlates with the per-day footprint of the same sounding within 0.02
    of its best match among that day's per-day footprints (catches soundings matched to the wrong
    footprint; adjacent hours of diffuse afternoons are as alike as particle noise allows, e.g. GUE
    16 May 2025 12 and 13 UTC correlate 0.837 within the per-day run itself).
These thresholds were set after seeing validation runs 1 and 2 (lowest 4 x 4 correlation 0.916,
GUE 16 May 2025 14 UTC, the most diffuse footprint); D37 records this.

Usage: uv run python dev/scripts/em27/compare_batched_per_day.py BATCH_WORK PER_DAY_ROOT OUT.csv
  BATCH_WORK: the ``batch_runs prepare`` folder; PER_DAY_ROOT: folder with per-day month folders
  (e.g. the dense-days campaign). Every site-day in both is compared.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from name_satellite.processing import FACES, process_day


def coarsen(field, k=4):
    """Sum a 2-D field over k x k blocks of cells (edge cells that do not fill a block dropped)."""
    ny, nx = (field.shape[0] // k) * k, (field.shape[1] // k) * k
    return field[:ny, :nx].reshape(ny // k, k, nx // k, k).sum(axis=(1, 3))


batch_work, per_day_root, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
rows = []
for month in sorted(per_day_root.glob("EM27-*_UKV")):
    for per_day in sorted(p for p in month.iterdir() if p.name.isdigit()):
        batched = batch_work / month.name / per_day.name
        if not (batched / "batch.json").exists():
            continue
        if not (batched / "release_plan.csv").exists():
            print(f"{batched}: its batch never ran (no release_plan.csv); skipped")
            continue
        a, b = process_day(batched), process_day(per_day)
        # A CH4-only batch (D37) can hold hours the per-day run dropped (no XCO or XCO2), and a
        # per-day run hours without usable profiles: compare the soundings both have.
        common = [s for s in a["sounding_id"].values if s in set(b["sounding_id"].values)]
        only = sorted(set(a["sounding_id"].values) ^ set(b["sounding_id"].values))
        if only:
            print(f"{batched}: {len(only)} soundings in one run only: {only}")
        if not common:
            continue
        a = a.sel(sounding_id=common).isel(
            footprint=[list(a["footprint_sounding_id"].values).index(s) for s in common]
        )
        b = b.sel(sounding_id=common).isel(
            footprint=[list(b["footprint_sounding_id"].values).index(s) for s in common]
        )
        for i, sid in enumerate(a["sounding_id"].values):
            sa, sb = a["srr"].values[i], b["srr"].values[i]
            others = [np.corrcoef(sa.ravel(), b["srr"].values[j].ravel())[0, 1]
                      for j in range(len(common))]  # fmt: skip
            w = float(a["column_weight"].values[i].sum())
            row = {"site_day": f"{month.name[:8]}/{per_day.name}", "sounding_id": sid,
                   "srr_ratio": sa.sum() / sb.sum(),
                   "srr_correlation": np.corrcoef(sa.ravel(), sb.ravel())[0, 1],
                   "srr_correlation_4x4": np.corrcoef(coarsen(sa).ravel(),
                                                      coarsen(sb).ravel())[0, 1],
                   "best_match_is_same": others[i] >= max(others) - 0.02}  # fmt: skip
            for face in FACES:
                key = f"particle_locations_{face}"
                row[f"d_{face}"] = (a[key].values[i].sum() - b[key].values[i].sum()) / w
            row["d_top"] = (a["particle_locations_top"].values[i].sum()
                            - b["particle_locations_top"].values[i].sum()) / w  # fmt: skip
            row["d_inside"] = (float(a["particle_fraction_inside"].values[i])
                               - float(b["particle_fraction_inside"].values[i])) / w  # fmt: skip
            rows.append(row)
table = pd.DataFrame(rows)
table.to_csv(out, index=False)
shares = [c for c in table if c.startswith("d_")]
print(table.groupby("site_day")[["srr_ratio", "srr_correlation"]].agg(["median", "min", "max"]))
print(f"{len(table)} soundings in {table['site_day'].nunique()} site-days")
ratio = table["srr_ratio"]
print(f"srr ratio: median {ratio.median():.4f}, range {ratio.min():.3f}-{ratio.max():.3f}")
print(
    f"correlation: min {table['srr_correlation'].min():.3f} (fine grid, reported only), "
    f"min {table['srr_correlation_4x4'].min():.3f} (4 x 4 cells)"
)
print(
    f"soundings matched better (by > 0.02) by another hour: {(~table['best_match_is_same']).sum()}"
)
print(f"largest boundary-share difference: {table[shares].abs().max().max():.4f}")
ok = (0.98 <= table["srr_ratio"].median() <= 1.02
      and table["srr_ratio"].between(0.85, 1.15).all()
      and (table["srr_correlation_4x4"] > 0.9).all()
      and table["best_match_is_same"].all()
      and (table[shares].abs() <= 0.02).all().all())  # fmt: skip
print("PASS" if ok else "FAIL")
