# Method comparison: legacy, improved and future set-ups on one day

Why: the first comparison of simulated mole fractions (`docs/plan.md`, "Simulated mole fractions")
compared runs that had not been made systematically: the legacy production file (CCI v7.2 binned
soundings, matched to GOSAT-1 v10 soundings by nearest time and position), a 1 Jan improved test
day and a January future month, from different code versions, plus a convection test on another
day. This comparison repeats it cleanly: **one day, the same soundings, one code version, one
change at a time.**

## The runs

1 Jan 2013, GOSAT-1 v10.0 over GOSAT-BRAZIL (46 soundings), met UMG_Mk6PT, fixed random seed.
Prepared together by `dev/scripts/method_comparison/prepare_runs.py`.

| Run | Set-up | Changed from the run above |
|---|---|---|
| A_legacy_setup | 17 levels, only level 0 moved to the model surface (X9), 19 km top (X10), legacy particle rates; deep convection off; minimum boundary layer 40 m; 30 days; SOUTHAMERICA domain | (start) |
| B_improved | 16 levels scaled to the model surface (D19), 20 km top (D21), D22 rates | release levels and domain top |
| C_convection | B with deep convection New | convection only |
| D_future_30d | future method: no side boundaries, end positions, nested grids, deep convection New, near-source turbulence 1 h, minimum boundary layer 100 m; 30 days | where the background is sampled (end positions vs faces), boundary-layer minimum and near-source turbulence |
| E_future_10d | the future method as proposed (10 days) | run length only |

A is processed by `processing` like B and C (D13: every particle once, faces + top + inside). The
legacy boundary rule (side faces only, renormalised over them, X10/X14) is applied in the
comparison to A's boundary shares, so A shows both the legacy levels and the legacy rule.

## What is deliberately not reproduced

* Legacy binning of soundings and the old CCI v7.2 product: they change the soundings, not the
  method.
* Fixed legacy bugs: the integration window (X18), lossy footprint storage (X7), the random seed.

## Known small differences

* **Release groups.** The future method groups soundings in 0.1° cells of its global grid, the
  main workflow in the SOUTHAMERICA grid's cells (D20). On 1 Jan this splits one group: three
  repeat exposures of one spot (0.197-0.205°N, 56.36°W, 16:34 UTC; under 1 km apart) straddle a
  0.1° cell edge, so the future runs have 23 groups and the others 22. D20's synthetic test found
  that releasing soundings with their group rather than on their own changes footprints by about
  1% of the particle noise, so this is left as it is.
* **Threads.** A-C run with 4 threads, D and E with 4 (the future default is 2). The thread count
  does not change the particles; summation order changes fields in the 7th significant figure.

## Background and fluxes

Enhancements use EDGAR (regridded mass-conservatively, `fluxes.py`); the background needs a CAMS
CH4 field covering December 2012-January 2013 (to come), sampled where and, once available, when
the particles left or ended (`background.py`).

## Status

* 4 Dec 2026: code and smoke test (1-hour travel, all five set-ups; every set-up processes) on
  branch `method-comparison`. Full runs submitted (campaign
  `GOSAT-BRAZIL_GOSAT-1_v10.0_20130101_method-comparison-2026-12-04`, raw runs in
  `/work/scratch-pw5/$USER/name-satellite/method_comparison_20261204/`).
* Next: process A-C (`processing`) and D-E (`future.processing`) into the campaign folder; the
  comparison script, once the CAMS field for Dec 2012 - Jan 2013 is in.
