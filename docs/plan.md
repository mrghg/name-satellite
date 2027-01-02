# Implementation plan

Guiding principle: **first reproduce the legacy workflow and test against it; then fix bugs one
at a time as logged deviations; then add new features.** Agreed with Matt Rigby, 2026-11-06.

- **Deterministic steps** (release geometry, NAME input generation, reading output, processing)
  must reproduce legacy results exactly, or within floating-point rounding, from the same inputs.
- **NAME runs themselves** are stochastic. A re-run can only be compared statistically, using the
  spread between independent legacy runs of the same day as the noise yardstick (see
  [reference-data.md](reference-data.md)).

Code is written for **clarity rather than perfection** (readable by scientists; workflow described
in docstrings and [workflow.md](workflow.md)).

Status key: ☐ not started, ◐ in progress, ☑ done.

## Phase 0: Ground truth and repo ☑
- ☑ Repo, uv, ruff, gitleaks, pytest, docs.
- ☑ Reference data for 2013-01-01 GOSAT-BRAZIL registered with checksums.
- ☑ Showed the legacy NAME sources can be regenerated exactly from the obs file plus the NAME surface
  pressure (`dev/scripts/legacy_validation/reproduce_legacy_sources.py`).
- ☑ January 2013 raw output of both legacy runs (2018 conc, 2019 MR). The legacy processing port
  reproduces the production file for all 31 days: 26 bit-identical, 5 with one footprint cell one
  rounding step off ([reference-data.md](reference-data.md#new-code-vs-legacy-2026-11-07)).
- Open questions: see [decisions.md](decisions.md#open-questions).

## Phase 1: Satellite input (L2 → canonical sounding table) ☑
- ☑ `observations.py` (2026-11-09): reader for UoL OCPR GOSAT-1 v10.0, GOSAT-2 v2.0 and ESA CCI
  v7.x; sounding table with explicit IDs, product and version; filters (quality, undefined
  pressure, level order, land/glint, lat/lon); legacy binning; legacy observation-file writer.
  Identical to `acrg.satellite.gosat` on v7.0 files for 1 and 7 Jan 2013 (reference data
  `gosat_cci_v7.0_201301_legacy_obs`, `tests/test_observations.py`; the legacy code cannot read
  v10/GOSAT-2). Findings: X22 (minute times), X23 (binning quirks), X24 (bad-pressure filter).
- ☑ Soundings keyed by sounding ID (D18): `observations.to_obs` / `write_obs_file`, `sounding_id`
  in release plans.
- ☑ L2 files downloaded from CEDA on demand (`l2_files.py`).

## Phase 2: Release planning ◐
- ☑ Release layers from retrieval levels (legacy `midpoint_bounds`, `set_as_edges=False`):
  `releases.release_layers_pa`. Golden tests reproduce all legacy sources (1 Jan MR run, and all 31
  days / 678 soundings / 11,526 sources of the conc run): levels 3–17 from the obs file alone;
  levels 1–2 also once the legacy NAME surface pressure (inferred) is supplied.
- ☑ Legacy particle-rate rule (30/s up to `LevelSplit` = 12, 3/s above, 60 s):
  `releases.particles_per_second`.
- ☑ Release plan table (`releases.build_release_plan`): one row per release with sounding ID,
  level, position and box, pressure centre and thickness, times and particle rate. ☐ Optional
  per-release weight (deferred option (a)).
- ☑ Bottom layer (D19): new runs scale every level to the model surface pressure, from a met-only
  NAME run before the main run (`surface_pressure.py`, chained by `prepare.py`); legacy-track runs
  use the legacy NAME surface pressure (D16). ☑ Effect against the retrieval's own levels on
  1 Jan 2013 (30-day runs, same seed, jobs 66679485/6/8, `dev/scripts/method_studies/prepare_d19_comparison.py`,
  `compare_d19.py`; 46 soundings): column footprint total median +2.6% (5-95% −2.9 to +10.5%),
  within 2° of the sounding +6.7% (−1.7 to +32%); shape differences at the particle-noise level
  (16x coarsened: median 5%). 1-h test (jobs 66678616/8): the
  main run's surface pressure equals the pre-run's exactly; no level-1 centre below ground.
- ☑ Release groups (D20, `release_groups.py`): soundings in the same output-grid cell and within
  60 s share one set of releases; each sounding keeps its own values (`release_groups.csv`).
  ☐ Processing: column footprint per sounding from its group's per-level footprints, retrieval
  level j ↔ release level j+1 by number (not legacy nearest pressure).
- ☑ Modelled levels (D21, X10): levels wholly inside a 20 km agl domain (16 for the GOSAT
  products), prior above; per-sounding checks of the domain top (from the met-only run) and the
  modelled column weight (≥ 0.85). ☑ Effect against 17 levels / 19 km: method comparison, runs A
  and B ([method-comparison.md](method-comparison.md)).
- ☑ Particle rates (D22, `releases.PARTICLE_RATES`): 30/s for levels 1–13, 10/s for level 14,
  3/s for 15–16; from the stage 1 seed pair (`dev/scripts/method_studies/analyse_level_noise.py`).

## Phase 3: NAME input generation and validation ☑ (open items below)
- ☑ Python writer for NAME 8.7.1 input files (`name_input.py`); sources round-trip exactly and
  match the legacy sources; legacy timing reproducible (`integration="legacy_2019"`).
- ☑ NAME 8.7.1 runs our input file (LOTUS2 debug job 66266117).
- ☑ Stage 1 validation (1 Jan 2013, all 425 releases, 30 days, Mk6; LOTUS2 jobs 66271462/3, 86 min
  each on 4 threads). Noise test: run B2 is run B with a different random seed (job 66320292).
  Run B (legacy window) differs from production by no more than B differs from B2, on every
  measure: column totals (scatter 4.1% vs 4.3%), footprint shapes at every coarsening, edge
  histograms, and per-release totals at every level. Column totals: B/production +0.5 ± 0.8%,
  B2/production −0.4 ± 0.8%. Open, minor: the upper (3 particles/s) releases total 10–14% more
  than production in both B and B2; these releases make up a median 4% of a column's footprint, so
  ≤0.5% on columns, within noise, and one production run can't separate this from its own noise.
  Run A confirms X18. Script: `dev/scripts/legacy_validation/process_stage1.py`; see [deviations.md](deviations.md)
  X18, X20.
- ☑ Stage 2 validation (2–7 Jan 2013, one run per day, legacy window and boxes;
  `dev/scripts/legacy_validation/prepare_stage2.py`, `process_stage2.py`): column totals within noise every day
  (median ratio 0.99–1.01; 160 soundings with stage 1: scatter 3.4% vs the 4.3% seed yardstick);
  7 Jan shapes differ a little more than the 1 Jan yardstick, judged minor (no second seed run).
- ☑ Batching (`batching.py`): several days in one run, split afterwards. The first 7-day run failed
  at the end on NAME's output line limit (fixed: field requests in groups of ≤ 2,000); the fix was
  checked with a 1-hour-travel run of all 2,720 releases. The full 8-h rerun was skipped: batching
  saves little compute (particle work dominates), so daily runs are the default.
- ☑ Met registry (`met.py`): official 8.7.1 version dates, file names from NAME's met
  definitions, archive check. ☐ Runs spanning a met changeover (currently refused; X2).
- ☑ Domains as configuration (`domains.py`: SOUTHAMERICA, GOSAT-BRAZIL). Domains are being
  re-evaluated (open question 11).
- ☑ Release-point met from the main run (`release_met.py`; one location set and pressure array
  per ≤86 soundings, one time grid and output file per sounding; up to 199 soundings per run).
  Checked against the legacy met run on 1–2 Jan 2013: footprints and histograms bit-identical,
  met within NAME's print precision (X21).
- ☑ Fate output with met columns (`RunSettings.fate_met`): height in m agl plus pressure. Dropped
  for new runs on 2026-11-13: since D24 nothing uses the pressure.
- ☐ Hourly (HiTRes) output mode (D1). Not in the EM27 CH4 runs (D36): CO2 would get its own runs;
  a tested starting point is on the branch `co2-hourly-output`.

## Phase 4: Running on LOTUS2 ◐
- ☑ `prepare.py` (2026-11-10): a month of runs from current L2 data (download, select, observation
  file, release plan, NAME input, jobs, met restore, `submit.sh`). Tested: January 2013 GOSAT-1 v10
  prepared (30 days with data, 1,285 soundings, 21,845 releases: 1.9 times legacy, because of no
  binning and more good v10 soundings); 1 Jan run with 1-h travel read back and combined into 46
  column footprints. No full month run yet: domains first (open question 11).
- ☑ Job scripts: one per day, met restore as its own job, `afterok` dependencies; a job fails if
  NAME exits non-zero or writes to its error file.
- ☑ Smoke test of the full new flow (D19–D22; patched NAME; fate records with pressure): 1 Jan 2013
  GOSAT-1 v10, 1-h travel, jobs 67020914–6 (`prepare --test --days=2013-01-01`): 46 soundings
  in 22 groups, 352 releases of 16 levels, no NAME errors, every particle exactly once.
- ☐ Array jobs, run manifests, restartable (idempotent) months, collected logs.
- ☑ Patched NAME 8.7.1 build with the particle index and fate code in the fate output (X20;
  `met.PATCHED_NAME_DIR`, outside the repository). X20 reported to the NAME team (2026-11-11).

## Phase 5: Reading NAME output ☑ (hourly to do)
- ☑ Time-integrated fields text files (`name_output.read_fields`; several output groups:
  `read_fields_folder`), keyed by source name, with grid checks.
- ☑ Legacy ACRG particle files (`read_acrg_particle_file`) and legacy release-point met
  (`legacy_files.read_legacy_met_folder`), checked against the source list for all 31 days of Jan 2013.
- ☑ Stock NAME 8.7.1 fate files (`read_name_fate_file`), with or without met columns.
- ☑ Release-point met from the main run (`release_met.read_release_met`).
- ☐ Hourly fields.

## Phase 6: Processing ◐ (legacy reproduction ☑)
- ☑ Satellite path of `NAME_processing.process()` ported as small functions (`footprints.py`,
  `legacy/boundary_histograms.py`, `legacy/column.py`, `legacy/legacy_pipeline.py`): reproduces the production `fp` file
  for all of January 2013 (26 days bit-identical, 5 with one cell one rounding step off).
- ☑ Lossless storage option (X7).
- ◐ New footprint file format keyed by `sounding_id`, following the group's site footprint files
  (D23): draft in [footprint-file-spec.md](footprint-file-spec.md), under review by the group (supersedes D4 once
  agreed). Then: processing of new runs into it, and the inversion's reading switched to
  `sounding_id` (with the group).
- ☑ Processing of new runs into the new format (`processing.py`): written and unit-tested; run on
  the 1-hour smoke test and on a full 30-day test day (1 Jan 2013, GOSAT-1 v10, 46 soundings,
  patched NAME, 2026-11-12): fates sum to the column weight within 3e-5 for every sounding; 2.7 MB
  file, 17 s on LOTUS2. Against the legacy production file for that day (v7.2 soundings, nearest
  match within 10 min and 1°): shares of the side exits by face agree to 0.003 (correlation
  1.00), footprint totals 2% higher (median; 0.4–6.8%, 10–90%). Two fate-file behaviours found
  and handled (X20 entry): repeats 180 s apart, and exits exactly on the edge as printed.
- ☑ Error of storing one column footprint per release group (storage only; D20's shared releases
  are unaffected), measured on that day (`dev/scripts/method_studies/measure_grouping_error.py`; results in the
  spec): median 0.2%, max 0.9% in totals. Decided: one footprint per sounding (D26).
- D20's own assumption (a group's release stands in for each member's): in January 2013 every
  multi-sounding group is repeat exposures of one spot; members lie within 2.1 km of the group's
  release centre (median 0.4 km, 99% within 1.9 km), inside a release box ~11 km across.
  Synthetic test on 1 Jan 2013 (`dev/scripts/method_studies/synthetic_grouping_test.py`, no new NAME runs): each
  member's own release imitated by shifting the group footprint by the member's offset and
  narrowing it by the box difference (locally uniform flow). Shape changes are ~1% of the seed
  pair's particle noise at 1x1, 2x2 and 4x4 cells (median L1 8.3e-3 vs 0.65 at 1x1); totals change
  by at most 1e-4 (noise: median 2%). D20's approximation is negligible for GOSAT. Not tested:
  flow that stretches a ~1 km offset by much more than 10x before the footprint is set.
- ☑ Improved boundary sensitivities (D13, D24: heights above ground in the site files' 1 km bins),
  in `processing.py`. Normalise by the particles released
  as counted in the fate records (a 10/s release gives 600, not 601: dev/notes/name-behaviour.md).
- ☐ `srr` output (D4).

## Phase 7: Fix legacy bugs (each a logged deviation) ☑ (the improved track)
- Every fix is a deviation in [deviations.md](deviations.md), with the test or run that measured
  it; the adopted ones are the improved track's defaults and are listed in each footprint file
  (`processing.DEVIATIONS_APPLIED`). The legacy values are kept in `LEGACY`
  (`legacy/settings.py`, 7 Dec 2026), so legacy runs can still be set up
  ([tracks.md](tracks.md)). Remaining candidates: X8, X16.

## Phase 8: New capability
- NAME 8.7.1 with Mk11/Mk12 met; end-to-end run of one recent day on LOTUS2.
- Hourly mode validated against time-integrated (sum over hours = integrated).
- Other instruments via the canonical table: ☑ GOSAT-2 reader; ☐ TROPOMI, OCO-2.

## Phase 9: Architecture evaluation (after the baseline is validated)
- (a) Release particles weighted by pressure weight × averaging kernel, using Source Groups so
  there is one column field per sounding. Validate against Σ wᵢ·fpᵢ from per-level runs.
- (b) NAME NetCDF field output (Output Route `N`, NetCDF executable) instead of text. Measure
  size and speed on a real day.

## Experimental: the future method (`name_satellite.future`)
Developed alongside the phases above, on short branches off main; see
[future/scoping.md](future/scoping.md). Rules: the legacy-reproducing workflow does not change for
it (no switches in shared code; its choices are `future.Options` fields), shared modules never
import `future`, and the legacy tests keep passing.
- ☑ January 2013 month (10-day runs, nested grids, end positions); reader and notebook.
- ☑ One species per sounding (D28): same footprints, 6–11× fewer field requests.
- ☑ Safeguards before a large set of runs (31 Dec 2026, after an outside review of this track):
  every particle and every prepared day accounted for, settings compared between days and written in
  the file, particle ends kept beside the footprints ([future/file-format.md](future/file-format.md);
  `future/run_checks.py`, `particle_ends.py`, `write_netcdf.py`). Met restores of two campaigns can
  share a folder (`met.restore_met_files`).
- ◐ Optional particle trajectories ([future/trajectories.md](future/trajectories.md)): hourly
  positions of the first *k* particles of every release, one netCDF file per month beside the
  footprints (`future.trajectories`). First whole day done (7 Jan 2013, *k* = 63, campaign
  `GOSAT-BRAZIL_GOSAT-1_v10.0_20130107_trajectories-2026-12-04`): no extra run cost, footprints
  unchanged, sample as good as random; 117 MB of netCDF per day (~1.3 GB per month). Open: met
  along the tracks; output on whole UTC hours instead of hours before the latest release.
- ◐ Run-cost model and run sizing ([future/run-sizing.md](future/run-sizing.md), D29): threads,
  read contention and multi-day runs measured on Mk6; redone for the faster build
  (D38): 2 threads, 100-200 soundings per run.
- ☐ **Outstanding: memory and met-reading time on the finer met (Mk8–Mk12).** Not yet measured;
  jobs on these versions request 48 GB meanwhile. A 1-hour debug run on Mk10–12 (and Mk8/9) for
  peak memory, and one full run for the read time; then set `JOB_MEMORY` and the thread count per
  version (run-sizing.md, "Memory and met version").
- ☐ A planner that groups releases into jobs for the fewest core-hours.
- ☑ Jobs gzip NAME's output when it has finished (543 to 47 MB for a run of 944 releases);
  `future.processing` and `future.trajectories` read plain or gzipped files.
- ◐ GATES training runs (`future.training`, D39): runs for a list of places around the globe,
  every level kept. ☑ Pilot of two dates (13 Mar 2015, 25 Jun 2024) run 1 Jan 2027: no NAME errors,
  4.2 h and 4.7 h, 20 GB and 49 GB ([future/run-sizing.md](future/run-sizing.md)).
  ☑ Every fourth date (113 dates) run 1-2 Jan 2027, no NAME errors. ☑ Processing: each level's footprint,
  with boxes across the dateline (`future.training_footprints`). ☐ The other 352 dates.
- ☐ Output options to scope: footprints for upper layers (mass conservation), time-resolved
  footprints.
- ◐ Simulated mole fractions, legacy vs improved vs future (2026-12-04):
  `fluxes.py` (area-weighted regridding onto any regular grid, after GLIDE's
  `regrid_conservative`), `background.py` (a global 3D CH4 field averaged over the 1 km height
  bins above ground, sampled on the domain faces), `future/mole_fractions.py` (finest-level rule;
  background at the end positions), `dev/scripts/method_studies/compare_mole_fractions.py`.
  EDGAR 2024 and CAMS (TM5-MP v25r1, June 2025 mean) on January 2013, output in
  `/work/scratch-pw5/$USER/name-satellite/mole_fractions_20261204b`. Compared as the mean over
  the modelled column, background + enhancement / W. 1 Jan: enhancement improved / legacy 1.045,
  future (SOUTHAMERICA flux) / improved 0.97 (10–90%: 0.77–1.68); background improved − legacy
  +3.5 ppb (8.9% of the legacy column leaves at 15–20 km, where CH4 is low, against 5.1%:
  X10; leaving out exits above 15 km, −0.07 ppb),
  future − improved +2.1 ppb (−1.9 to +6.2). January, future − legacy simulated: +0.1 ppb
  (−7.0 to +6.9). The future / improved scatter is deep convection: 13 Jan, future set-up with
  it on / off, enhancement ratio median 1.01 (10–90%: 0.86–2.57), 0.99 within 300 km
  (`explain_mole_fraction_differences.py`). ◐ Being redone cleanly: five set-ups on one day,
  one change at a time ([method-comparison.md](method-comparison.md); runs submitted
  2026-12-04). ◐ Sample the field at the exit / end times: done for the EM27 analysis (each
  bin on its exit day, `dev/scripts/em27/model_xch4.py`); not yet for the GOSAT comparisons.

## Ground-based EM27/SUN columns (D31)
- ☑ Reader (`em27.py`): hourly soundings for XCH4, XCO2, XCO on the 20-level layout; EM27 sites
  in the EUROPE domain (`domains.py`); `prepare` reads EM27 days; per-species processing; legacy
  layout files (`legacy_layout.py`).
- ☑ First test: Weybourne, May 2025 (Mk11 met; 22 days, 138 hourly soundings; 1-minute releases,
  global met, one field per release): every run completed (2.3-5.4 h on 4 threads, at most
  16.1 GB). Superseded by D31 (hourly releases), D32 and D33; its files were deleted on
  4 Dec 2026. The 12 May UKV column-species run (campaign
  `EM27-WEY_20250512_ukv-species-test-2026-12-02`) was deleted on 7 Dec 2026 (record kept): the
  same day is in the dense-days campaign.
- ☑ Releases over the whole clock hour (D31, amended 2 Dec 2026): written and tested.
- ☑ Weybourne May 2025 again with hourly releases, UKV and column species: done as the dense days
  (below; 11 Weybourne and 7 Guernsey days).
- ☑ UKV nested in global met (D32, `prepare --ukv`): written and tested (stock NAME, global
  partitions 2, 5, 6, 9). First attempt (12 May 2025) stopped at NAME's limit of 20 met
  definitions, which led to D32. Compared with global met on 12 May 2025 (next item) and used for
  the dense days; with Mk12 global met from the network pilot (below).
- ☑ Column species (D33): one species per sounding and gas, written, tested and used for every EM27 run since; 12 May 2025 at
  Weybourne matches the per-release runs to text precision with global and UKV met; particle
  loop 14% (global) and 52% (UKV) shorter; the time outside the loop dominates EM27 runs.
- ◐ UKV (D32) on 12 May 2025 (per-release global and UKV runs: campaign
  `EM27-WEY_20250512_ukv-global-per-release-2026-12-02`): runs cleanly on stock NAME; 2 h 54 min and 20.6 GB (species), about
  the global run's cost on the same node. Totals within -6 to +14% of global met, near-site
  footprints 0.6-1.3x. Open: UKV boundary layer 46-109 m at Weybourne (global 154-269 m) and
  model ground ~30 m below the instrument (global 6-7 m): check UKV land/sea mask and orography.
- ☑ Legacy-layout files read by other inversion toolkits (18 Dec 2026): the observation files carry
  the data provider and `sampling_period` (3600 s) as global attributes; the footprint files scale
  the four sides to the column weight and record the scale factor, the top and inside fractions and
  the mean ages (D34). The dense-days files on the GWS were updated in place (old footprints kept
  in the campaign's `superseded/`).
- ◐ All EM27 days on the GEMINI GWS (`/gws/ssde/j25b/geminiuk/netcdf_data_v4`: byte-identical to
  `em27.EM27_ROOT` on 18 Dec 2026): 926 files, 10 sites, Sep 2024 - Nov 2026; 868 days with a good
  hour, 4,564 hourly soundings. No TCCON data there (source to decide).
  - ☑ Re-preparing WEY 12 May 2025 with today's code gives NAME inputs identical to the dense days,
    so those 18 days could be reused; they are run again with the rest instead (D37: one uniform,
    batched XCH4 set) and serve as the validation reference.
  - ◐ Pilot (campaign `EM27-network-pilot-2026-12-18`, five days: UKV in Mk12, just after the
    Mk11/Mk12 changeover, two instruments at Leicester, Belfast, a one-sounding day): four ran
    cleanly (5.5-9.7 h on 4 threads; peak memory 19.5-19.8 GB with Mk11 and Mk12; particle loop
    15-48 min, the rest outside it, ~330 GB of met read per run, so cost hardly depends on the number of
    soundings). UCL 30 Jan 2026 stopped on a truncated UKV archive file (D35); archive scan under way.
  - ◐ Skip days whose back-run needs missing or damaged met (D35): `batch_runs prepare
    --bad-met`; the list comes from the archive scan (`met_archive_check_20261219` on scratch).
  - ◐ Batched runs (D37, `batch_runs.py`): all sites, up to 7 days and 50 soundings per run, XCH4
    only, 40 GB. Test-mode batch (3 site-days, 2 sites) ran and processed, every particle in
    exactly one day. Validation week 14-20 May 2025 (campaign
    `EM27-network-batch-validation-2026-12-19`, 2 batches) against the dense days:
    `dev/scripts/em27/compare_batched_per_day.py`.
  - ☐ The full run, in batches, then `legacy_layout` per site and month.
- ◐ Modelled XCH4 on 12 May 2025 (2026-12-06, `dev/scripts/em27/model_xch4.py`): CAMS v25r1
  daily background (surface inversion, 2025, now in `fields/cams-ch4` on the ACRG GWS), each
  boundary bin taking the field on the day its particles left (time − mean age; mean exit age
  12.6-14.2 days; 88% of each column leaves through the west face); EDGAR 2024; WetCHARTs and GFED4s **May
  climatologies** (`dev/scripts/fields/natural_flux_climatology.py`; neither covers 2025).
  Model − measured +5.4 ppb (UKV; +2.0 to +9.8 by hour), +5.7 ppb (global), up from +4.2 / +4.6
  with the June CAMS field and EDGAR alone: the background is 1.1 ppb lower, wetlands add 2.2 ppb,
  fires 0.03 ppb. The daily shape is still wrong (measured −3.6 ppb through the day; model +1.5,
  driven by a +6 ppb rise in W · background). Exit day vs 30-day mean background: −3.5 to +0.6 ppb.
  Above 100 hPa (levels 16-19, not modelled; 88 ppb of the column from the prior): CAMS over the
  site seen through the kernel instead of the PROFFAST prior gives 2.4 ppb less (−1.9 to −2.6;
  mostly 30-5.5 hPa, CAMS 949 vs prior 1041 ppb), so model − measured +3.0 ppb (UKV). Prior kept
  as the default (D21/D31); comparison only.
  Outputs: `mole_fractions/` in the campaign folder.
- ☑ Diurnal cycle, May 2025 (2026-12-06; all 18 days run, outputs in the campaign's `mole_fractions/`; model − measured +4.7 ppb GUE, +5.0 ppb WEY): campaign `EM27-WEY-GUE_202505_dense-days-2026-12-06`,
  the data-dense days only (≥ 4 hours with ≥ 5 good measurements): Weybourne 1, 4, 9-14, 19, 20,
  30 May (11 days, 107 soundings) and Guernsey 15, 16, 18-20, 22, 28 May (7 days, 78), UKV in
  global met, column species. Analysis: `dev/scripts/em27/model_xch4.py` (any day folders) then
  `dev/scripts/em27/diurnal_cycle.py` (daily anomalies by hour; model split into prior column,
  Σ h a (background − x_a) and enhancement, so the kernel's change with solar zenith angle does
  not show as two large cancelling terms; measured − modelled against SZA).
- ◐ Why the diurnal shape is wrong (2026-12-06). Model vs measured on 17 May 2025 days
  (17 of the 18 days; the 18-day results are in the campaign's `mole_fractions/`): measured anomalies rise to +2.4-2.7 ppb
  before noon and fall to −2.3 to −3.6 ppb by 18 UTC; the model is flat with a slight U (−1.5 to
  +3 ppb). **Not the boundary conditions**: the model's within-day change is almost all the
  averaging kernel changing with SZA on a fixed profile (CAMS 45-95 ppb above the PROFFAST prior
  in the troposphere, kernel > 1 near the ground and growing with SZA, so the model rises at high
  SZA; +1.2 ppb from 09 to 17 UTC on GUE 20 May from the site's CAMS column alone); exit ages are
  ~13 days, so hours shift the exit day very little. No plausible true profile gives the measured
  fall through the kernel (it would need −190 ppb below 470 hPa or +300 ppb above 130 hPa).
  **The measurements depend on SZA** (`dev/scripts/em27/measured_diurnal_survey.py`, all 926
  files, 259 days with morning and afternoon, 10 sites, all seasons): XCH4 anomalies fall
  ≈0.12 ppb per degree (−0.06 to −0.17 by site; UCL +0.05) in both the morning and the
  afternoon, on the same curve: 3-5 ppb from 30° to 70°. Likely an airmass-dependent retrieval or
  instrument effect (PROFFAST XCH4 airmass correction, or the enclosure dome; to ask the data
  providers). Taking each site's slope off the measurements halves the hourly mismatch's spread
  (GUE 3.5 → 2.7 ppb, WEY 2.4 → 1.8); Guernsey keeps a fall of ~0.5 ppb/h through the day.
  **Measurement-only overview** (same script, extended; 270 days, 10 sites, 12 instruments;
  per day a fit of anomaly = a · ΔSZA + b · Δt, t = time from solar noon, which separate the part
  symmetric about noon from a steady change through the day):
  - Airmass part: XCH4 a < 0 on 80% of days, median −0.13 ppb/degree; the same in XCH4_S5P
    (another spectral window; day-to-day correlation of a 0.87); the same instrument at two sites
    agrees (SN200 Cardiff −0.11 / Leicester −0.07; SN199 Leicester −0.09 / York −0.13); all
    seasons. Not O2 or pressure: XAIR has no consistent airmass part, and XCO2's is positive
    (+0.005-0.035 ppm/degree). Only UCL (SN128) has none. The PROFFAST copy on the GEMINI GWS
    (2023, older than v2.4) applies an XCH4 airmass correction of only about +1 ppb from 30° to 70°.
  - Trend part: no common sign across sites (XCH4 b −0.4 to +1.2 ppb/h, mostly within 2 standard
    errors of 0; 48% of days fall, median +0.06 ppb/h); it varies with XCO day to day (rank
    correlation 0.2-0.5 at every site), so it is mostly the air.
    Guernsey's fall is the May days (b −0.37 ± 0.24 ppb/h, 6 of 7 days); summer and autumn there
    −0.1 ± 0.1-0.2. Not a persistent instrument drift.
  - Side findings for the data providers: XCH4_S5P falls relative to XCH4 through the day at most
    sites (to −2.6 ppb/h, York spring); XAIR falls ≈0.0001-0.0006 per hour at most sites.
    Ground temperature (gndT) is one value per day in the files, so instrument warming can't be
    checked from them.
  - **TCCON Harwell** (`dev/scripts/em27/tccon_harwell_comparison.py`; GGG2020 public file from
    /neodc/tccon, to 17 Sep 2024): TCCON XCH4 a = +0.086 ± 0.018 ppb/degree (181 days), slightly
    up at high SZA, as the kernel predicts. EM27 SN197 at Harwell in June 2023 (PROFFAST 2.0 run on
    the GEMINI GWS, ~1 km from TCCON): EM27 − TCCON a = −0.152 ± 0.027 ppb/degree (12 days, 291
    matched 10-minute bins; jackknife by day), the size of the network's EM27 slope. So the SZA
    dependence is in the EM27/PROFFAST XCH4, in PROFFAST 2.0 as in 2.4. TCCON's own empirical
    airmass correction assumes the true daily cycle has no part symmetric about noon, the same
    assumption we would use to correct the EM27s. No EM27 at Harwell overlaps the TCCON file
    (v4 files start Feb 2025); a newer TCCON release would allow a v2.4 comparison.
  Open: correct (per-instrument), cut (SZA limit) or de-weight high SZA (a decision and a
  deviation; ask the data providers first); the future method's boundary term (F9) for the
  +4.5 ppb offset, not the shape.
- ☑ Slant path (2026-12-06, `dev/scripts/em27/slant_path_estimate.py`): should releases follow
  the line of sight to the sun (offset z · tan SZA) instead of the vertical (D31)? Estimated by
  shifting each level's footprint on 12 May 2025 (Weybourne, UKV): enhancement changes ≤ 0.03 ppb
  in most hours, +0.13 ppb at 17 UTC (SZA 72°, of ~12 ppb); the lowest 4 layers give 65-75% of the
  enhancement and move < 5 km (under one grid cell). Releases kept vertical; a NAME test with
  line-of-sight releases only if near-site grids get much finer or a site has a large source
  10-20 km toward a low sun.
- ☐ The D23 (sounding-keyed) layout for EM27, when the inversion reads it.

## Next: surface in situ footprints (planned, after the EM27 work)
- ☐ Add footprint generation for surface in situ sites (point releases at inlet heights) to this
  repository, beyond the original satellite scope (Matt, 19 Dec 2026). Scope, file layout and
  how much is shared with the column code to be decided when it starts.

## Run catalogue (D30)
- ☑ `campaign.yaml` per campaign folder, generated index (`docs/run-catalogue.yaml`, `docs/runs.md`),
  GLIDE and future-method campaigns back-filled (code versions before 1 Dec 2026 approximate).
- ☑ Code version recorded in each run: GLIDE `run.json`; future method `day.json`
  (`prepared_with`) and `code_version.json` (when the job writes its NAME input).
- ☐ Legacy-reproduction runs (validation months on scratch) not catalogued: add them if their
  results are kept or cited.
- ☐ Processing that writes straight into a campaign folder (outputs are copied there by hand).
