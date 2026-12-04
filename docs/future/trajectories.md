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

## Results

To be filled in from the 7 Jan 2013 runs (smoke test and full day).
