# Running one EM27/SUN day end to end, and checking every file

This guide runs the improved track for a ground-based **EM27/SUN** site (decisions D31–D33) and
shows what to look at after each step. It covers only what differs from a satellite day: read
[run-a-day.md](run-a-day.md) first for the set-up (accounts, uv, scratch), how the jobs are
chained and what to do when one fails. [workflow.md](workflow.md) ("Ground-based EM27/SUN
columns") explains the method.

The example is a day we ran: **Weybourne (`EM27-WEY`, instrument SN196), 12 May 2025**, with UKV
met nested in the global met. It has 12 hourly soundings, 12 release groups (one per sounding) and
192 NAME releases. Its run is kept in the campaign
`/gws/ssde/j25b/acrg/mattrigby/name-em27/EM27-WEY-GUE_202505_dense-days-2026-12-06/`
(day folder `EM27-WEY_EM27_PROFFAST_v2.4_202505_UKV/20250512/`), so you can compare every file
below with ours.

Expect about **4 hours** of LOTUS2 time for the NAME run with UKV met (2–4 h for most days; up to
9 h for a back-run into early April), seconds for the surface-pressure run and the processing.

## How it differs from a satellite day

| | Satellite (run-a-day.md) | EM27/SUN (this guide) |
|---|---|---|
| Input | an L2 file downloaded from CEDA | the site's daily PROFFAST v2.4 files on the ACRG GWS (`em27.EM27_ROOT`), copied to `$NAME_SATELLITE_SCRATCH/em27_cache` first |
| Soundings | each GOSAT sounding, whole minutes | one per instrument and clock hour: the mean of its good measurements, stamped at the start of the hour |
| Release | 60 s, 10.5 km box, levels scaled to the model surface | the whole hour, 1 km box, layers from the instrument up to 100 hPa (from the model ground only if the instrument is below it) |
| Particles | 30/s for most levels | 0.5/s (30 a minute, 1,800 per hour) on each of the 16 levels |
| Met | global UM | global UM, or with `--ukv` the UKV 1.5 km met nested inside it (D32) |
| Field output | one field per release | one NAME species per sounding and gas (XCH4, XCO2, XCO), so NAME writes each column footprint directly (D33) |
| Processing | `processing`: one footprint file per month | `legacy_layout`: per gas, a footprint file per month and an observation file per day, in the legacy layout the inversion reads now |

## Why there are files besides the NAME input

`prepare` (step 1) writes the observation file and `day.json`. The day's main job then starts with
`prepare main-input`, which reads the surface-pressure run and writes the CSV files and NAME's
`input.txt` together, from the same tables, just before NAME starts. The CSV files are those
tables in readable form, keyed by sounding ID, so that a person can check every number that went
into `input.txt`. Processing reads some of them back and matches NAME's output to soundings by
these IDs, never by row order.

| File | Written by | What it records | Read by |
|---|---|---|---|
| `obs_EM27-<CODE>_YYYYMMDD.nc` | `prepare` | the hourly soundings: mean XCH4/XCO2/XCO, uncertainties, levels, pressure weights, averaging kernels and priors | `main-input`; processing (column weights per gas; the legacy-layout observation files) |
| `day.json` | `prepare` | what was asked (product, site, day, threads, `ukv`) and the code version that prepared it | `main-input`, processing |
| `surface_pressure.csv` | `main-input` | where each sounding's column starts (the instrument, or the model ground if the instrument is below it) | for checking |
| `release_groups.csv`, `release_plan.csv` | `main-input` | which releases make up each sounding; each release's position, time window, box size and particle rate | processing |
| `species.csv` | `main-input` | which NAME species carries which sounding and gas | processing |
| `column_weights.csv` | `main-input` | how strongly each release emits each species (pressure weight × averaging kernel) | for checking (processing recomputes the weights from the observation file) |
| `code_version.json` | `main-input` | the code version that wrote the NAME input (it can differ from `prepare`'s) | provenance |

**The levels.** The column uses the satellite pipeline's 20-level layout, so the same code runs
unchanged (D31). Levels 0–15 are our own layers, evenly spaced in pressure from the instrument up
to 100 hPa. They are not the instrument's levels: its kernel and prior are averaged onto them.
NAME releases particles on these 16. Levels 16–19 (50, 10, 1 and 0.1 hPa) lie above NAME's 20 km
domain top, so nothing is released there; the inversion leaves them to the prior, as for GOSAT.
The 16 modelled levels carry 91–96% of each gas's column weight (Weybourne, 12 May 2025).

**The species.** NAME gets one species per sounding and gas (D33): 12 hourly soundings × 3 gases
= 36 on the example day. The 16 releases of a sounding all emit its species, each at the strength
in `column_weights.csv`. So each NAME output field is already a column footprint for one gas,
instead of 192 per-level fields to sum afterwards. XCO2 and XCO use the same particles as XCH4,
at a small extra cost (not measured separately). NAME always runs all three gases
(`releases.COLUMN_GASES`); processing can be limited to one (`legacy_layout --species=ch4`).

**One run per day.** Each day is a separate NAME run with its own `output/` folder. So
`Particles_C1.txt` and the other output files of one day never overwrite another day's.

## 0. Before you start

As run-a-day.md, step 0. You also need read access to the EM27 files
(`/gws/ssde/j25b/acrg/ihayward/EM27/<site>/`, group `gws_acrg`). The sites are `EM27-<CODE>` in
`domains.EM27_SITES`: BEL, BIR, CAR, GUE, HAR, LEI, NEW, UCL, WEY, YOR. All are in the EUROPE
domain.

The met for the example, global `UMG_Mk11PT` and UKV `UM1p5km_Mk4PT` for April–May 2025, may still
be restored in our met folder. If it is, reuse it (`export
NAME_SATELLITE_MET=/work/scratch-pw5/mattrigby/name-satellite/met`). Otherwise the restore jobs
make it again (step 2).

## 1. Prepare the day (sci node, ~1 minute)

```bash
WORK=/work/scratch-pw5/$USER/name-satellite/em27_review_$(date +%Y%m%d)
uv run python -m name_satellite.prepare "EM27 PROFFAST v2.4" EM27-WEY 2025-05 $WORK --days=2025-05-12 --ukv
```

Leave out `--ukv` to run with global met only. Use `--days` to pick days: the EM27 measures only
in sunshine, so many days have one or two hours. For the dense-days campaign we chose days with at
least 4 hours of at least 5 good measurements. `--test` works as for a satellite day.

The month folder is `$WORK/EM27-WEY_EM27_PROFFAST_v2.4_202505_UKV/` (`_UKV` only with `--ukv`).
Check:

| File | What to look at |
|---|---|
| `summary.csv` | one row per day: `l2_soundings` and `soundings` are both the hourly soundings (12), `sources` the NAME releases (192), `release_groups` (12: hourly soundings never share releases), met version and period |
| `20250512/obs_EM27-WEY_20250512.nc` | **the hourly soundings** (below) |
| `20250512/day.json` | product, site, day, threads, `"ukv": true`, and the code version that prepared it |
| `restore_met.sbatch`, `restore_met_ukv.sbatch` | the global and (with `--ukv`) UKV met restores |
| `20250512/surface_pressure/`, `20250512/job.sbatch`, `submit.sh` | the met-only run, the main job and the script that chains them |

The observation file:

```python
import xarray as xr

obs = xr.open_dataset(
    f"{WORK}/EM27-WEY_EM27_PROFFAST_v2.4_202505_UKV/20250512/obs_EM27-WEY_20250512.nc"
)
obs.sounding_id.values  # "WEY-SN196-2025051206" ... : site, instrument, YYYYMMDDHH
obs.n_measurements  # good measurements in each hour
obs.measurement_offset_s  # mean measurement time, s after the start of the hour
obs[["xch4", "xco2", "xco"]]  # hourly means (ppb, ppm, ppb)
obs.pressure_levels[0]  # 20 levels, hPa: 16 from the instrument to 100 hPa, then 50, 10, 1, 0.1
obs.pressure_weights[0], obs.xch4_averaging_kernel[0]  # also xco2_ and xco_averaging_kernel
```

## 2. Submit, then wait

```bash
bash $WORK/EM27-WEY_EM27_PROFFAST_v2.4_202505_UKV/submit.sh
```

As run-a-day.md, step 2, with two restore jobs (global and UKV) that both must succeed before the
day's jobs start. Our example used:

| Job | Time | Peak memory |
|---|---|---|
| global met restore (already on disk) | 1 min | — |
| UKV met restore (already on disk) | 4 min | — |
| surface-pressure run | 25 s | small |
| main job (patched NAME 8.7.1, 4 threads, 96 GB requested with UKV) | 3 h 44 min | 20.5 GB |

The memory request is set high on purpose (`prepare.py`). Measured since: 19.5-19.8 GB peak on five
pilot days with UKV in Mk11 and Mk12 global met (campaign `EM27-network-pilot-2026-12-18`), so it
will come down to 32 GB. Without `--ukv` the main job asks for 32 GB. Run time depends more on the
node than on the day: most of it is reading 30 days of met (~330 GB with UKV), and the same day has
taken 3-4× longer on a slow node (`dev/notes/name-behaviour.md`).

## 3. Check the NAME input

In `20250512/`, as run-a-day.md step 3, with these differences:

| File | What to check |
|---|---|
| `surface_pressure.csv` | `retrieval_hpa` is the measured pressure at the instrument, `model_hpa` the model's surface pressure (ratio within 0.9–1.1, or the job stops). `release_surface_hpa` is where the layers start: the instrument, unless it lies below the model ground (D31). `level0_above_model_ground_m` is the instrument's height above the model ground: about 30 m at Weybourne with UKV, an open question (below). `domain_top_hpa` is about 55 hPa here, above the top of layer 16 (75 hPa) |
| `release_plan.csv` | 16 rows per sounding: `release_start` is the end of the hour and `release_end` its start (NAME runs backwards), `dlon`/`dlat` a 1 km box, `particles_per_second` 0.5 |
| `species.csv` | one row per sounding and gas (36 here: 12 soundings × 3 gases): `sounding_id`, `gas`, and the NAME species that carries it (`C1_XCH4`, `C1_XCO2`, ...) |
| `column_weights.csv` | one row per sounding, gas and level (576 here): `weight` = pressure weight × that gas's averaging kernel, the strength at which the release emits that species. Per sounding and gas, the weights sum to the modelled share of the column |
| `input.txt` | as for a satellite day, plus a `Species:` and `Species Uses:` block (one species per row of `species.csv`); the sources emit all their group's species, and there is one field request per species, not per release. The `NWP Met Module Instances:` block lists the UKV partitions before the global ones |

```python
import pandas as pd

w = pd.read_csv("column_weights.csv")
w.groupby(["sounding_id", "gas"]).weight.sum().unstack()  # modelled column weight, per gas
```

## 4. Check the NAME output

As run-a-day.md step 4. In `20250512/output/` (107 MB here):

| File | What it is |
|---|---|
| `Fields_grid1_C1_T1_<start>.txt` | one column per **species** (36), not per release: each column is already a sounding's column footprint for one gas (`ppm s`, before conversion), on the EUROPE grid (391 × 293 cells of 0.352° × 0.234°). The header rows name the species (`C1_XCH4`, ...) |
| `Particles_C1.txt` | the particle-fate records (about 346,000 here) |
| `ReleaseMet_S<nnnn>_C1.txt` | a diagnostic only (12 files): one point record per sounding of the met at its lowest release (temperature, pressure, wind, boundary-layer depth, surface pressure), because the legacy footprint files have these variables (X21). It does not limit the transport: NAME moves every particle, from all 16 levels, through the full 3-D met |

## 5. Process into legacy-layout files (sci node, ~10 s, < 1 GB)

```bash
uv run python -m name_satellite.legacy_layout $WORK/EM27-WEY_EM27_PROFFAST_v2.4_202505_UKV $WORK/legacy_layout
```

It processes every day folder of the month once per gas (`processing.process_day`, with that
gas's averaging kernel), with the same checks as `processing` (IDs match, every particle counted
once). Add `--species=ch4` for one gas. The output folder must not hold the files already.

| File | What it is |
|---|---|
| `footprints/EM27-WEY-XCH4-column_EUROPE_202505.nc` (and `-XCO2-`, `-XCO-`) | the month's column footprints in the legacy layout (3 MB each here): `fp` (lat, lon, time), the release-point met and `particle_locations_n/e/s/w` (height, lon or lat, time), scaled so the four sides add up to the column weight (D34); also `mean_age_particles_n/e/s/w`, and per sounding `column_weight`, `particle_fraction_top`, `particle_fraction_inside` and `boundary_scale_factor` (divide by it for the unscaled side fractions); one time per sounding |
| `obs/EM27-WEY/em27-sun_em27_20250512_ch4-column.nc` (and `_co2-`, `_co-`) | the day's observations in the legacy layout: `xch4`, its uncertainty, levels, weights, kernel and prior per sounding (time); global attributes name the data provider (`creator_name`, `creator_email`, `institution`) and the period each time averages (`sampling_period`, 3600 s), as the times have gaps |

```python
import xarray as xr

fp = xr.open_dataset(f"{WORK}/legacy_layout/footprints/EM27-WEY-XCH4-column_EUROPE_202505.nc")
fp.attrs  # site, instrument, species, kernel, domain, met (UKV nested in global), model version
fp.fp.isel(time=6).plot(robust=True)  # one hour's XCH4 column footprint
```

Differences from the legacy files are listed in the `legacy_layout` module docstring: no lossy
rounding (X7), temperature in kelvin (X17), one file per gas. These files do not carry the
`deviations_applied`/`decisions_applied` attributes of the new footprint file.

## Known open questions

- **Model ground below the instrument with UKV.** At Weybourne the UKV model ground is about 30 m
  below the instrument (global met: 6–7 m), and the UKV boundary layer is shallow (46–109 m
  against 154–269 m with global met on 12 May). Still to check: the UKV land/sea mask and
  orography at the coastal sites (plan.md, "Ground-based EM27/SUN columns").
- **Partial hours.** Each sounding releases over its whole clock hour even when the instrument
  measured for only part of it (D31; `measurement_offset_s` shows where in the hour it measured).

## Next: modelled mole fractions

Turning these footprints into modelled XCH4 (EDGAR, wetlands, fires and a CAMS background) is
exploratory work, not part of the pipeline: `dev/scripts/em27/model_xch4.py`, described with the
May 2025 results in the write-up "EM27/SUN XCH4 with NAME: May 2025 results and the SZA
dependence" (https://claude.ai/artifact/D5EDr3hXFLgpJPcpPznGBT).
