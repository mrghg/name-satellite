# The three tracks: legacy, improved and future

This repository makes NAME back-run footprints for column measurements in three ways. Each is a
**track**: a set-up of NAME and a processing method, with its own code, entry points and status.
Everything else in the repository is either shared machinery used by the tracks, an application
built on their footprints, or exploratory work behind a decision.

| Track | What it is for | Status | Code | Read next |
|---|---|---|---|---|
| **Legacy** | Reproduce the ACRG 2019 GOSAT footprints, to show we understand them and to measure every change against them | Done (January 2013) | `src/name_satellite/legacy/` (its settings: `legacy.settings.LEGACY`), `dev/scripts/legacy_validation/` | [Legacy](#legacy) below |
| **Improved** | The production workflow: the legacy method with its bugs fixed and each change logged | Default; under review | `src/name_satellite/` (`prepare` → NAME → `processing`) | [run-a-day.md](run-a-day.md), [workflow.md](workflow.md) |
| **Future** | A proposed replacement: no side boundaries, 10-day runs, nested grids, background from end positions | Experimental | `src/name_satellite/future/` | [future/scoping.md](future/scoping.md) |

The tracks share most of the machinery (reading soundings, planning releases, writing NAME input,
running jobs on LOTUS2, reading NAME output). What makes a run belong to a track is the set of
settings in the next table, and which processing step reads its output.

**Defaults are the improved track.** The shared modules default to the improved settings. The
legacy values are collected in one object, `LEGACY` (`src/name_satellite/legacy/settings.py`),
and anything that reproduces legacy passes them explicitly, so a legacy choice is always visible
where it is made. The two settings that depend on the product, the number of release levels and
the particle rates, have no default at all in `releases.build_release_plan`: improved runs pass
`MODELLED_LEVELS[product]` and `PARTICLE_RATES[product]`, legacy runs `LEGACY.n_levels` and
`LEGACY.particle_rates()`. The future track keeps its own choices in `future.Options`.

## Settings side by side

IDs: `X` entries are deviations from legacy ([deviations.md](deviations.md)); `D` entries are
decisions ([decisions.md](decisions.md)).

| Setting | Legacy (2019 runs) | Improved | Future | IDs | Where it is set |
|---|---|---|---|---|---|
| Satellite product | ESA CCI v7.2 | UoL GOSAT-1 v10.0, GOSAT-2 v2.0, as separate streams | as improved | D7, D17 | `observations.py`, `l2_files.py` |
| Soundings | averaged in grid-cell bins over the day | every sounding kept, keyed by sounding ID | as improved | X22, X23, D18 | `observations.legacy_bin` (legacy only) |
| Shared releases | one release set per bin | soundings in the same grid cell and minute share releases; each keeps its own column footprint | as improved, in 0.1° cells of the global grid | D20, D26 | `release_groups.py` |
| NAME | 7.2, `Random (Parallel)` seed | 8.7.1 with a patch that labels fate records, `Fixed` seed | as improved | D3, X19, X20 | `met.PATCHED_NAME_DIR`, `name_input.RunSettings.random_seed` |
| UM met version | stops at Mk10; runs shortened by hand near changeovers | chosen from archive coverage; the newer version used throughout near a changeover | as improved | X1, X2, D25 | `met.met_version_for_period` |
| Release levels | 17 retrieval levels; the retrieval surface pressure replaced by NAME's before the layer edges (midpoints) are built, so the bottom two layers change and those above do not | 16 levels, all scaled to the model surface pressure | as improved; soundings with implausible model surface pressure are dropped | X9, X10, D16, D19, D21, D27 | `releases.MODELLED_LEVELS`, `releases.scale_to_model_surface`; legacy `LEGACY.n_levels` |
| Particle rates | 30/s for levels 1–12, 3/s above | 30/s levels 1–13, 10/s level 14, 3/s levels 15–16 | as improved | X25, D22 | `releases.PARTICLE_RATES`; legacy `LEGACY.particle_rates()` |
| Release length | 60 s | 60 s (EM27: the whole hour) | 60 s | D31 | `releases.RELEASE_SECONDS` |
| Domain | per site (SOUTHAMERICA for GOSAT Brazil), top 19 km agl | per site, top 20 km agl | no side boundaries; top 20 km agl | X10, D21 | `domains.py`; legacy `LEGACY.dispersion_domain()` |
| Run length | 30 days | 30 days | 10 days | — | `RunSettings.max_age_hours`, `future.setup.MAX_AGE_HOURS` |
| Integration window | 721 h from the first sounding, so later soundings lose their first hours | covers every release and its full 30 days | as improved | X18 | `RunSettings.integration`; legacy `LEGACY.integration` |
| Deep convection | off | off | NAME's "New" scheme | — | `RunSettings.deep_convection`, `future.setup.DEEP_CONVECTION` |
| Minimum boundary-layer depth | 40 m | 40 m | 100 m (the NAME team's value) | — | `RunSettings.min_bl_depth_m`, `future.setup.MIN_BL_DEPTH_M` |
| Near-source turbulence | off | off | 1 h | — | `future.setup.NEAR_SOURCE_HOURS` |
| Release-point met | separate NAME run | from the main run | as improved | X21 | `release_met.py` |
| Background sensitivity | particles that leave through the side faces, renormalised over the faces; top exits and level 17 credited to the faces; corner and edge quirks | every particle counted once: side faces by 1 km height bins, top, or still inside (EM27 legacy-layout files: sides scaled to the column weight, scale factor and top and inside fractions recorded, D34) | where each particle ended: 2.5° × 1 km bins, plus the top | X6, X14, D13, D24 | legacy: `legacy/boundary_histograms.py`; improved: `processing.py`; future: `future/processing.py` |
| Column footprint | legacy level-matching rule | Σ over levels of pressure weight × averaging kernel × level footprint, per sounding | as improved; one NAME species per sounding writes the sum directly | D23, D26, D28 | legacy: `legacy/column.py`; improved: `processing.py` |
| Output grid | the site grid | the site grid | 0.1° and 0.5° boxes around each release group, and a global 2.5° grid | — | `future/grids.py` |
| Footprint storage | rounded to 2⁻¹⁷ (column totals up to 1.4% low) | float32, 10 significant bits (BitRound) | as improved | X7 | `processing.write_footprint_file` |
| Output file | the legacy `fp` file | the new footprint file ([footprint-file-spec.md](footprint-file-spec.md)); EM27 for now in the legacy layout (`legacy_layout.py`, D34) | its own draft ([future/file-format.md](future/file-format.md)) | D4, D23 | `legacy/legacy_pipeline.write_legacy_fp_file`, `processing.write_footprint_file`, `future/processing.write_file` |

The method comparison ([method-comparison.md](method-comparison.md)) ran one day with five
set-ups, changing one group of these settings at a time from legacy to future.

## Legacy

**What "reproduced" means.** There are two levels:

1. **Processing, exactly.** Our code re-processes the legacy NAME 7.2 output of the 2019 run and
   writes the production footprint file again. For January 2013, 26 of 31 days are identical, and
   on the other 5 one cell differs by one rounding step (X7; [reference-data.md](reference-data.md)).
   Entry: `legacy.legacy_pipeline.process_day_legacy`; month check:
   `dev/scripts/legacy_validation/check_month_against_production.py`; tests:
   `tests/test_processing.py` (`refdata` marker).
2. **Running, statistically.** The same releases and settings run with NAME 8.7.1 give the same
   footprints within particle noise, not bit for bit (a different NAME version and seed). The
   release plan built from `LEGACY` matches the legacy NAME sources: source names, times and
   particle rates exactly (1 January 2013, `tests/test_name_input.py`), and layer pressures within
   0.01 Pa too (`prepare_stage2.py` checks each of its days and stops if anything differs). Scripts:
   `dev/scripts/legacy_validation/prepare_stage1.py`, `prepare_stage2.py` and their `process_*`
   partners.

**Included:** 17 levels with the retrieval surface pressure replaced by the legacy NAME surface
pressure before the layer edges are built (so the bottom two layers change); the legacy
particle rates; the 19 km top; the 721 h integration window; the boundary-histogram rules
including the edge and corner quirks and the copy rule (2019 and 2025 variants); the legacy
column rule; the lossy rounding; temperatures in °C labelled K; the legacy binning of soundings.

**Not included:** NAME 7.2 itself and its random seed; the random microsecond offsets legacy
added to duplicate times (X12); the 2018 concentration-to-mixing-ratio conversion (X15); hourly
(HiTRes) footprints. The legacy surface pressures exist only in the 2013 legacy input files
(D16), so the legacy set-up cannot be rebuilt exactly for a new day.

**Approximate legacy set-up for any day.** `prepare --legacy-levels` (17 levels, 19 km top, legacy
particle rates) inside the improved workflow; used as run A of the method comparison. Its
surface pressure comes from our met-only run, and it is processed by `processing`.

## Improved

The default. Every difference from legacy is a deviation or decision in the table above, and
`processing.DEVIATIONS_APPLIED` / `DECISIONS_APPLIED` are written into each footprint file.

```bash
uv run python -m name_satellite.prepare PRODUCT SITE YYYY-MM WORK [--days=...] [--ukv]
bash WORK/<month>/submit.sh                    # LOTUS2: met restore, surface pressure, NAME
uv run python -m name_satellite.processing WORK/<month> OUT [--days=...]
```

Step by step, with checks on every file: [run-a-day.md](run-a-day.md). What each step does:
[workflow.md](workflow.md). Output: [footprint-file-spec.md](footprint-file-spec.md).

## Future

Experimental, kept apart from the shared modules: it imports them, they never import it, and its
choices are `future.Options` fields, not switches in shared code.

```bash
uv run python -m name_satellite.future.setup PRODUCT SITE YYYY-MM WORK [--days=...]
uv run python -m name_satellite.future.training PLACES.csv WORK YYYY-MM-DD[,...]   # GATES samples
bash WORK/<month>/submit.sh
uv run python -m name_satellite.future.processing WORK/<month> OUT [--days=...]
uv run python -m name_satellite.future.training_footprints WORK/<YYYYMMDD> OUT   # GATES samples, each level
```

Method and status: [future/scoping.md](future/scoping.md); file: [future/file-format.md](future/file-format.md);
checks made before a file is written: the same page; run cost: [future/run-sizing.md](future/run-sizing.md); optional particle trajectories:
[future/trajectories.md](future/trajectories.md); viewing a month: `notebooks/future_footprints.ipynb`.

## Built on the footprints

These use a track's footprints; they are not tracks themselves.

| What | Track | Code | Notes |
|---|---|---|---|
| EM27/SUN ground-based columns | improved, with one NAME species per column and UKV met; network runs batched | `em27.py`, `legacy_layout.py`, `prepare`, `batch_runs.py`, `batching.py` | D31–D33, D37; written in the legacy file layout for the current inversion; guide: [run-a-day-em27.md](run-a-day-em27.md) |
| Simulated mole fractions | any | `background.py`, `fluxes.py`, `future/mole_fractions.py` | footprint × flux + background; for checking runs against observations |
| Run catalogue | all | `run_catalogue.py` | where every kept run is, with its code version ([runs.md](runs.md), D30) |

## Exploratory work

`dev/` holds one-off scripts and notes. Nothing in `src/` imports them; each script's docstring
says what it was for and which decision or result it supports.

| Folder | What |
|---|---|
| `dev/notes/` | verified facts about the legacy code, NAME and the L2 data |
| `dev/scripts/legacy_validation/` | legacy track: stage 1–2 reproduction |
| `dev/scripts/method_studies/` | studies behind decisions D19–D22 and D26 |
| `dev/scripts/method_comparison/` | the five-set-up comparison |
| `dev/scripts/name_tests/` | small NAME runs that test NAME itself |
| `dev/future/` | future-method test runs |
| `dev/scripts/em27/` | EM27 analyses (modelled XCH4, the SZA dependence, TCCON comparison) |
| `dev/scripts/fields/`, `dev/scripts/figures/` | input-field preparation and slide figures |
