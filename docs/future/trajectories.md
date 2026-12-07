# Future method: particle trajectories (draft)

Branch `future-trajectories`. An optional extra output of the future-method runs (`scoping.md`)
for people who want to look at the particle tracks themselves. The footprints are unchanged: the
same runs write both.

## What is written

* **Which particles:** the first *k* particles of every release (`Options.trajectory_particles_per_release`,
  `--trajectories=K` for `future.setup`). The same *k* on every level; *k* = 63 gives 1,008 tracks
  per release group (16 levels), i.e. per sounding column. NAME still releases and follows every
  particle (D22: 1,801 per release on levels 1–13, 601 on level 14, 181 on levels 15–16, about
  24,400 per column), and the footprints and end-position histograms use them all. Only the
  positions written are a subset.
* **When:** every `trajectory_interval_hours` (default 1 h) from release back to the maximum
  travel time (240 h), plus the point where each particle stopped (from the fate records).
* **What:** longitude, latitude, height above the model ground (m) and travel time. No met along
  the tracks for now (NAME's `Met?` column could add it; about twice the raw size).

### How NAME is asked (observable behaviour, `dev/notes/name-behaviour.md`)

* A second row in the particle-output block with `First Particle` = 1, `Last Particle` = *k*
  (indices per source; NAME docs B01) and an hourly time grid. The fate row of the same block
  keeps every particle.
* NAME writes positions only at its sync times (every 6 min, counted back from the run's start,
  the latest release start), and labels a grid time between two sync times with the grid time
  although the positions are those of the next sync time back. The time grid therefore starts at
  the latest release start, so every output time is a sync time: **output times are whole hours
  before the run's latest release (e.g. 16:45, 15:45, ... on 7 Jan 2013), not whole UTC hours**.
  The reader checks every record (release time − travel time = the labelled time).
* Index 1 is the first particle released (the later end of a back-run release), so the sample is
  the first 2 s of a 60-s release at 30/s (21 s at 3/s). Positions within the release box are
  random, so this is a fair sample (checked below against all particles' end points).

### Weights

Soundings in one release group share its particles. A track of level *j* stands for
`column_weight[s, j] / k` of sounding *s*'s column (pressure weight × averaging kernel, as the
footprints). So a sounding's tracks are its group's tracks with the sounding's own level weights.

## File (one per month, `<SITE>_<PRODUCT>_<YYYYMM>_future_trajectories.nc`)

Written by `name_satellite.future.trajectories` beside the footprint file.

| Variable | Dimensions | Units | Meaning |
|---|---|---|---|
| `lon`, `lat`, `height`, `age` | release_group, trajectory, step | °, °, m agl, hours | position and travel time; NaN once the particle has stopped |
| `step_time` | release_group, step | UTC | time of each step (step 0: the first output time at or before the release) |
| `end_lon`, `end_lat`, `end_height`, `end_age`, `end_fate` | release_group, trajectory | | where and when the particle stopped (fate 16: maximum travel time; 8: left through the 20 km top) |
| `trajectory_level`, `trajectory_particle_index` | trajectory | | release level (1–16) and NAME's particle index (1–*k*) |
| `release_lon`, `release_lat`, `release_time`, `release_pressure` | release_group (, level) | °, UTC, hPa | the shared release |
| `sounding_release_group`, `column_weight`, `sounding_time/lat/lon` | sounding_id (, level) | | which group's tracks a sounding uses, and its weights |

Track arrays are float32, zlib 4 + shuffle, one release group per chunk.

## Results (7 Jan 2013, *k* = 63; campaign `GOSAT-BRAZIL_GOSAT-1_v10.0_20130107_trajectories-2026-12-04`)

**Smoke tests (1 h travel, 4 Dec 2026).**
* The same input with and without the trajectory row gave the same fate records (same lines, in
  a different order).
* The fields differed in 47 values in 119 files, by at most 9 × 10⁻⁷ relative. That is the order
  in which the 2 threads add things up, not a change in the particles.
* The first smoke run had its time grid on whole UTC hours, so its positions were up to 181 s from
  their labelled times. That is how the sync-time behaviour above was found; the reader now rejects
  such a run.

**Full day (240 h; 86 soundings, 59 release groups, 944 releases, 1.44 M particles; Mk6, 2 threads).**

| | Value |
|---|---|
| NAME | 5 h 48 min (20,892 s: particle loop 13,216 s, the rest 7,676 s); peak memory 11.2 GB; empty `inputError.txt` |
| Same day in the January month run (sources layout, 4 threads, no trajectories) | 34,178 s (loop 23,785 s, rest 10,393 s) |
| `Trajectories_C1.txt` | 3.94 GB of text, 14.3 M positions |
| netCDF | 117 MB (about 8 bytes per position for lon, lat, height and age together, about 2× smaller than uncompressed float32) |
| `future.trajectories` | 31 min and 3.4 GB of memory for the day (one LOTUS2 core) |

* **Cost:** writing the trajectories added no measurable cost. The time outside the particle loop
  (met reading and output) was shorter than for the same day in the January run. The loop was
  within the run-sizing model (`run-sizing.md`).
* **Footprints:** identical to the January month run for these 86 soundings:
  * end-position histograms the same;
  * fine, medium and coarse footprints within one storage step of each other (at most
    1.5 × 10⁻⁵ of a cell's value);
  * totals per sounding within 7 × 10⁻⁶.

  This also extends the D28 check (species layout = sources layout) from one part of a day to a
  whole day.
* **Tracks:**
  * every one of the 59,472 tracks is present at step 0, with no gaps;
  * 469 (0.8%) left through the 20 km top, after 16–240 h;
  * the rest stopped at the 240-h maximum travel time.

  Step 240 is always empty: a particle reaching the maximum travel time at an output time is
  dropped there, and its position is in `end_*`.
* **Above the top:** 45 of 14.2 M positions are 0–103 m above 20 km agl. These are particles about
  to leave through the top, and their end heights (20,000–20,103 m) show the same.
* **Sample check** (`dev/future/check_trajectory_sample.py`, end points of all 1.44 M particles):
  * for the first 63 particles of each release, z had a mean of −0.04 to 0.02 and a standard
    deviation of 0.97–1.04 over the 944 releases (173 for top exits);
  * a random 63 per release gave −0.02 to 0.02 and 0.97–1.02.

  The sample is as good as a random one.
* **A month:** January 2013 has 667 release groups (this day has 59), so a month is about 45 GB
  of raw text on scratch and about 1.3 GB of netCDF. If the files need to be smaller, the
  positions could be rounded (e.g. xarray/netCDF BitRound) before compression; not done yet.
