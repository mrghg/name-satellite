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
| A_legacy_setup | 17 levels, level 0 replaced by the model surface pressure before the layer edges are built, so the bottom two layers change (X9), 19 km top (X10), legacy particle rates; deep convection off; minimum boundary layer 40 m; 30 days; SOUTHAMERICA domain | (start) |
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

`dev/scripts/method_comparison/compare_runs.py` (run on LOTUS2: the CAMS months take ~6 GB).

* **Enhancement:** EDGAR 2025 CH4 totals for **2013** plus December 2012 wetlands (WetCHARTs
  v1.3.3) and fires (BB4CMIP6/GFED4s), each regridded mass-conservatively onto each run's grid
  (`fluxes.py`; see below). For like-for-like with A-C, D is also given the flux inside the
  SOUTHAMERICA output grid only; D and E's own values use the flux everywhere.
* **Background:** CAMS CH4 (TM5-MP 4D-Var v23r2, daily 3D means, Dec 2012 and Jan 2013), binned
  in the 1 km height bins above ground (D24), taken where the particles left the domain (A-C) or
  ended (D, E), weighted by their shares (`background.py`). **Each exit bin is sampled on the day
  its particles left**: sounding time minus the bin's mean age (`mean_age_particles_*`, A-C); for
  D and E the end positions on the day of `end_time` and the top exits on the day given by
  `top_exit_mean_age`. The travel-window mean (A-D: 2 Dec-1 Jan; E: 22 Dec-1 Jan) is kept as a
  check. A mean age is the mean over the particles in a bin, so a bin whose particles left on
  different days is sampled on one day.
* **Legacy rule for A:** the background over A's side faces only (shares renormalised), as legacy
  gave the top exits and level 17 to the faces (X6, X10); "A, new rule" adds the top exits.
* **Simulated XCH4** (to set beside the retrieval): each sounding's kernel applied to the model
  on the modelled levels and to the prior above them. EDGAR and CAMS are not tuned to the
  retrieval, so this comparison with the observations is only illustrative.

The fields are on the ACRG GWS in `/gws/ssde/j25b/acrg/mattrigby/fields/` (README with sha256).

## Loss to OH and natural sources (5 Dec 2026)

With EDGAR and no chemistry, the 30-day run D sat 6.1 ppb **above** the 10-day run E (median
simulated XCH4), although the extra flux D picks up should be offset by a lower background. Two
things the comparison left out push in opposite directions, so both were added as tests, each case
given with and without them (`compare_runs.py`: `loss.txt`, `natural.txt`, figure c4). Since
then the **wetlands and fires are included throughout** (every figure and summary); EDGAR alone
appears only in `natural.txt`. The loss to OH is shown in c4 and as a line for E in i3.

* **Loss to OH on the background.** NAME's back-runs carry an inert tracer (chemistry and decay
  are ignored backwards; NAME user guide, running backwards), while CAMS includes methane's loss.
  Each background value is scaled by exp(-age × L), the age from when its particles left the
  domain (A-C: the exit bin's mean age) or the run's start (D, E; top exits: their mean age). L is
  either 1 / 11.2 years everywhere (CH4's lifetime against tropospheric OH, Prather et al. 2012)
  or k(T)[OH] from CESM2-WACCM's monthly OH (CMIP6 historical r1i1p1f1, near the middle of the
  AerChemMIP lifetimes in Stevenson et al. 2020), scaled to the same 11.2 years, taken where and
  in the month the air left or ended (`oh_loss_field.py`). The legacy ACRG code applied the same
  exp(-mean age / lifetime) per boundary face for short-lived species. The enhancement is left
  alone (< 1 % of a few ppb). Background removed, median: A-C 2-3 ppb, D 12-15, E 4.
* **Wetlands and fires**, which EDGAR does not have: December 2012 WetCHARTs v1.3.3 (mean of the
  18 members) and BB4CMIP6 v1.2 fires (GFED4s), added to EDGAR's flux (`natural_fluxes.py`).
  Wetland enhancement, median: A-C 3-4 ppb, D 8 (10-90%: 1-23), E 2; fires 0.1 ppb or less
  (the Amazon's fire season is over by December).

D - E, median simulated XCH4 (ppb):

| | All | South of 25°S | 25°S and north |
|---|---|---|---|
| EDGAR, no loss | +6.1 | +6.5 | +3.0 |
| EDGAR, CESM2-WACCM OH loss | -4.6 | -3.2 | -6.5 |
| EDGAR + wetlands + fires, no loss | +9.2 | +8.2 | +13.3 |
| EDGAR + wetlands + fires, CESM2-WACCM OH loss | -1.0 | -1.5 | +1.7 |

With both, D and E agree to within 1-2 ppb, so the gap is explained by what the tracer and the
fluxes left out rather than by NAME vs CAMS transport. Simulated - observed tightens from an SD of
11-13 ppb to 8.7-10. The other steps hardly change, except that convection (B -> C) now moves
single soundings by up to 8 ppb (wetland air near the surface), its median still 0.

Caveats: the loss is taken at the end point, not integrated along the path; CAMS's own OH may
differ from CESM2-WACCM's; WetCHARTs' members differ by a factor of 1.7 in their global total.
Neither change is part of the pipeline yet (no `docs/deviations.md` entry): adopting the loss
would be a decision for the future method's background step.

## Status

* 4 Dec 2026: code and smoke test (1-hour travel, all five set-ups; every set-up processes) on
  branch `method-comparison`. Full runs submitted (campaign
  `GOSAT-BRAZIL_GOSAT-1_v10.0_20130101_method-comparison-2026-12-04`, raw runs in
  `/work/scratch-pw5/$USER/name-satellite/method_comparison_20261204/`).
* 5 Dec 2026: all five runs complete (inputError empty; D took 6 h 19 min on 4 threads) and
  processed into the campaign folder; comparison and figures by `compare_runs.py`.
* 5 Dec 2026: backgrounds sampled on each exit bin's day; loss to OH (one lifetime and
  CESM2-WACCM OH) and wetlands and fires added as tests (comparison
  job 11840371); slides updated. Then wetlands and fires made the default throughout, E with the
  loss to OH added to the XCH4-by-latitude figure (job 11844591, kept in the campaign's
  `comparison/`); slides redone.
