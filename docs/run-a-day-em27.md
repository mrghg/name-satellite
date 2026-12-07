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

The memory request is set high on purpose until UKV runs are measured on more days
(`prepare.py`). Without `--ukv` the main job asks for 32 GB.

## 3. Check the NAME input

In `20250512/`, as run-a-day.md step 3, with these differences:

| File | What to check |
|---|---|
| `surface_pressure.csv` | `retrieval_hpa` is the measured pressure at the instrument, `model_hpa` the model's surface pressure (ratio within 0.9–1.1, or the job stops). `release_surface_hpa` is where the layers start: the instrument, unless it lies below the model ground (D31). `level0_above_model_ground_m` is the instrument's height above the model ground: about 30 m at Weybourne with UKV, an open question (below). `domain_top_hpa` is about 55 hPa here, above the top of layer 16 (75 hPa) |
| `release_plan.csv` | 16 rows per sounding: `release_start` is the end of the hour and `release_end` its start (NAME runs backwards), `dlon`/`dlat` a 1 km box, `particles_per_second` 0.5 |
| `species.csv` | one row per sounding and gas (36 here): `sounding_id`, `gas`, and the NAME species that carries it (`C1_XCH4`, `C1_XCO2`, ...) |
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
| `ReleaseMet_S<nnnn>_C1.txt` | met at each sounding's lowest release (12 files) |

## 5. Process into legacy-layout files (sci node, ~10 s, < 1 GB)

```bash
uv run python -m name_satellite.legacy_layout $WORK/EM27-WEY_EM27_PROFFAST_v2.4_202505_UKV $WORK/legacy_layout
```

It processes every day folder of the month once per gas (`processing.process_day`, with that
gas's averaging kernel), with the same checks as `processing` (IDs match, every particle counted
once). Add `--species=ch4` for one gas. The output folder must not hold the files already.

| File | What it is |
|---|---|
| `footprints/EM27-WEY-XCH4-column_EUROPE_202505.nc` (and `-XCO2-`, `-XCO-`) | the month's column footprints in the legacy layout (3 MB each here): `fp` (lat, lon, time), the release-point met and `particle_locations_n/e/s/w` (height, lon or lat, time); one time per sounding |
| `obs/EM27-WEY/em27-sun_em27_20250512_ch4-column.nc` (and `_co2-`, `_co-`) | the day's observations in the legacy layout: `xch4`, its uncertainty, levels, weights, kernel and prior per sounding (time) |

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
