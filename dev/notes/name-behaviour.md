# How NAME 8.7.1 behaves, as observed in our runs

What we have learned from running NAME 8.7.1 on JASMIN: its inputs, outputs, error messages and
our own measurements. NAME itself is Met Office software (Crown copyright) used under licence; this
repository contains none of its code, and notes on its source are kept privately, outside the
repository.

## Particle fate output ("Fate Info? = Yes")
- One comma-separated record per particle when it stops (leaves the domain, or reaches the maximum
  travel time): `Source, Travel Time (hr), X (Lat-Long), Y (Lat-Long), Z (<units>)`, where Source is
  the integer source number. With `Met? = Yes` the met at that point follows (U/V/W Ambient, ...,
  Temperature, Pressure, ...) and each line ends with a comma. Pressure was present for every record.
- The record has no particle identifier and no reason for stopping, so these must be inferred from
  position and travel time.
- In the legacy ACRG 7.2 runs every particle appears exactly once (60 × rate + 1 per source).
- Particles released by a 60-s source are not always 60 × rate + 1: NAME 8.7.1 released 1,801 at
  30/s and 181 at 3/s, but 600 (not 601) at 10/s (smoke test 2026-11-11, job 67020916, all 22
  sources at 10/s). So the number released must be counted from the fate records (each particle
  appears once after `drop_repeated_fate_records`), not computed from the rate.
  All 30 days of the January 2013 future-method month (checked 31 Dec 2026): 1,801 at 30/s, 600 at
  10/s and 181 at 3/s in every release, none missing. `future.run_checks` therefore compares the
  counted number with these.
  NAME 8.7.1 writes extra records (X20):
  - 24-h benchmark: only for releases above the 19 km agl domain top (22 of 425 sources);
  - 30-day stage 1 runs: 406 of 425 sources, +12,348 records (2.2%), mostly lateral exits;
  - minimal example (2 sources, 1 thread, 30 days; `dev/scripts/name_tests/prepare_fate_test.py`,
    `analyse_fate_test.py`): 3,717 records for 3,602 particles (+3.2%); 83 near-duplicate pairs
    (same source, one 10-s time step apart, positions one step apart); the excess clusters just
    before whole clock hours; records are written only at some phases of the 6-min sync cycle.
    Not a threading effect. Reported to the NAME team.
  - With the ACRG-patched build (`met.PATCHED_NAME_DIR`, outside the repository), each record also
    has `Particle Index` (1 to the number released, per source) and `Fate Code` (8 = left the
    domain, 16 = reached the maximum travel time) after Z. The minimal example then gives records
    identical to the stock build, every particle present, and 115 particles written exactly twice:
    10 s apart, both "left the domain", just before a whole hour of travel. Keeping each
    particle's first record removes them exactly (`name_output.drop_repeated_fate_records`).
  - 30-day test day with the patched build (1 Jan 2013, GOSAT-BRAZIL, 352 sources, 6-min sync
    time; procdev_20261112): 545,179 records; 8,929 particles (1.7%) written exactly twice, both
    "left the domain", but **180 s apart in every case** (not 10 s), and only 5% of pairs straddle
    a whole hour of travel. The first record is always outside the domain; the second is back
    inside it in 4.5% of pairs. So the gap is one particle time step, which varies; the first
    record is the exit. `drop_repeated_fate_records` allows gaps up to the sync time.
  - Fate codes are bit flags: one particle in that run has code 24 (= 8 + 16), at exactly the
    maximum travel time and beyond the east edge: it left on its last step. Treated as an exit.
  - 10-day runs, Jan 2013 (22 days, 0.15-1.05 M particles each, patched build): 0-38 particles
    per day written twice, 60-300 s apart (one gap per day). Once, a particle that left through the
    top 45 s before the maximum travel time had a second record at exactly that time with code 24
    (8 + 16); its first record is the exit. `drop_repeated_fate_records` accepts that pair too.
  - In the same run 31 "left the domain" records lie exactly on the east edge as printed (positions
    have 5 decimal places), so beyond it by less than the printed precision. Counted as exits
    through that edge (`processing.classify_fates`).

## Limits met in our runs
- Footprint field requests: **at most 3,000 per run**, counted over all requests that differ only
  in their grids. Tested 26 Nov 2026 (1-hour runs, patched 8.7.1,
  `dev/scripts/name_tests/field_request_limit.py` on `future-method`): 3,000 ran without error
  (until the 30-min debug limit); 3,001 stopped within ~4 min with a fatal error saying a
  field-request limit "is not large enough". Spreading the requests over several identical
  horizontal grids, output groups or time grids does not help (4,560 failed each way). One
  request per source per grid: e.g. three grids per source allow 1,000 sources.
- Fields output lines: a fields file with 2,720 field columns made the run stop at the END with
  "FATAL ERROR: too long an output line required for output group" (after 8 h 21 min, job
  66323622); 2,000 columns per file works. `name_input` writes groups of at most 2,000.
  Lesson: test a new run layout with a 1-hour maximum travel time on the debug queue first.
- Release-point met (`release_met.py`): at most 200 time grids, 12 arrays, 86 values per array and
  5 location sets per run; output groups default to 100 (`Max # Field Output Groups`).
- Horizontal grids: at most 70 per run in stock 8.7.1 ("FATAL ERROR: too many horizontal grids");
  the UM global met definitions use about 40 (with UMG_Mk6PT, 25 extra grids worked and 35 did
  not; debug runs, 24 Nov 2026). The ACRG-patched build allows 1,000 (raised 24 Nov 2026 for the
  future-method grids). Rebuilt with that change, it reproduced the previous build's output except
  one fields value in its 7th significant figure (two runs of the previous build were identical).
- NWP met definitions: **at most 20 per run** in stock 8.7.1. UKV (16 partitions) nested in the
  full global Mk11 (14) stopped at once with an error that there are too many NWP met definitions
  (2 Dec 2026). The NAME team's own nesting uses one global partition; the group's legacy UKV runs
  kept global partitions 2, 5, 6 and 9 (those a EUROPE domain overlaps; their 8.6 build also
  raised the limit). Definitions count when the definition files are read, whether used or not.
- Threads: NAME will not use more threads than OpenMP offers, so the job's CPUs, `OMP_NUM_THREADS`
  and the input file's `Threads` must be equal (`lotus.py`).
- `Max # Full Particles` (particles under the near-source turbulence scheme) behaves as a limit on
  all the particles a run releases, not on those still within the near-source time: with a limit
  of 1,000,000 and a 1 h near-source time, runs releasing 1.36 and 1.44 M particles stopped with
  "Full particle creation stopped because array is full" (at most 0.37 M were within an hour of
  release); runs releasing up to 0.97 M finished (10-day runs, Jan 2013). `future.setup` sets it
  equal to `Max # Particles`.

## Nesting UKV in global met (2 Dec 2026, stock 8.7.1)
- The NAME team's 8.7.1 demo has stock declarations for UKV alone (`Use_UM1p5km_Mk4_L57PTpp.txt`)
  and UKV nested in one global partition (`Use_UM1p5km_Mk4_L57PT_UMG_Mk11_L59PT2.txt`: global PT2
  covers about 45°W-45°E, 25-80°N, smaller than a EUROPE domain). Nesting = the UKV flows listed
  before the global ones in every "Flow Order" block (Update, Convert, Flow, Cloud, Rain).
- The UKV archive (`LimitedArea/UM1p5km_Mk4PT/PT1..PT16`) is hourly, plain files (link, don't
  copy), I and M file per time and partition, from 1 Jul 2017; ~5.8 GB per day.

## Particle rates (2 Dec 2026)
- `# Particles` takes a rate per second, minute or hour (`30/sec`, `30/min`, `1/hr`): an
  hour-long release of 1,800 particles is `30/min`.

## Output formats
- Output Format letters: I = include grid indices, A = align columns, Z = also write all-zero grid
  points (the default omits them), 2 = legacy NAME II layout (NAME docs B01, A01 Table 1.12). We
  use `IA`.
- Fields-file headers (NAME III format) print "X/Y grid origin" equal to the input's `X Min` /
  `Y Min`, which is also the printed coordinate of cell 1: the origin is the centre of the first
  cell (stage 1 8.7.1 and legacy 7.2 files: −91.32900). NAME II-format headers were not checked
  (relevant to X3).
- Point output on a `Locations:` set (unstructured horizontal grid) and on a vertical `Z-Array`
  works. A time grid given as a `T-Array` cannot be used for field output: the run aborts with
  "UNEXPECTED FATAL ERROR in MultiplyShortTime". Use one regular time grid (nT = 1) per time.
- Point-output files (`<group>_C1.txt`): fields-file layout with 15 header rows (request, quantity,
  units, ..., "Z = <value> <units>"), preliminary columns `T Index, Location Index, T, Location`,
  one row per location, 7 significant figures.
- A pressure (Pa) point below the model ground is reported at the ground: its "Pressure (Pa)" is
  exactly the surface pressure, and temperature etc. are the surface values.
- A met-only run works with a single dummy source of one particle (1 h maximum travel time) and
  "Pressure (Pa)" requested at 0 m agl on a `Locations:` set, one time grid per sounding: 46
  soundings of 1 Jan 2013 took 15 s on 1 thread (`surface_pressure.py`). Its surface pressures are
  those the main run reports at the same points and times.
- `Mixing Ratio` output divides the air concentration by the air density at the centre of each
  output grid box at each sampling time, before time integration, with density p / (287.05 T)
  and no humidity term; density never enters per particle (test of 23 Nov 2026, job 6142203;
  details in the name-jasmin skill, `references/outputs.md`). A `Density` request needs
  `Sync? = Yes`.
- NetCDF field output needs the NetCDF executable (`nameiii_eccodes_NetCDF_64bit_par.exe` in
  8.7.1); Mk12 met definitions exist only in 8.7.1.

## GLIDE reference-run smoke test (2026-11-16, job 2295092; Mk10, EUR box, 3 one-hour releases)
- Accepted together: `Deep Convection? = New`, 5-min sync time, boundary-layer limits 100-4500 m
  (met declarations), a zero-size `Cuboid` point source in `m agl` (`dZ-Metres? = Yes`), particle
  positions on an hourly time grid, and point met at the receptor. Empty error file; 21 s.
- `6/sec` for one hour released 21,601 particles per source (rate x 3,600 + 1).
- The maximum travel time is exact: all fate records at 1.000 h. A particle at the limit stops
  moving but stays listed (frozen) until the end of the sync step.
- Position output (`T-Grid` on a particle request): travel time in seconds, per-source particle
  index as in the patched fate records; backwards grid counts back from T0.
- `Land Fraction` at a point is the missing value (-3.402823E+38) with Mk10 met; `Topography`
  works (Mace Head 1.32 m).

### Only some particles, and output times between sync times (4 Dec 2026, patched 8.7.1, Mk6)
1-h smoke test of 7 Jan 2013 (GOSAT-BRAZIL, 944 sources, jobs 11446311/2; future method):
- **`First Particle`, `Last Particle`** (columns of the particle-output block, B01) limit the
  output to those particle indices *of each source* when `Source` is blank: `1` and `63` wrote
  `PP Index` 1–63 (inclusive) for every source, and the file header says "Particle details for
  particle indices in the range 1 to 63". Left blank on the fate row of the same block, the fate
  records still covered every particle.
- Index 1 is the first particle released (the latest time in a back-run), so indices 1..k are
  the first k/rate seconds of a release (2 s at 30/s, 21 s at 3/s).
- **Positions are written only at sync times.** The sync times count back from the run's start
  (the latest source start) in steps of the sync time. A grid time between two sync times is
  written at the next sync time back but **labelled with the grid time**: with a run starting at
  16:45 and 6-min sync, lines labelled 15:00 had `Release Time - Travel Time` = 14:57:00 for every
  live particle. Put grid times on sync times (e.g. T0 = the latest source start, dt a multiple
  of the sync time); then the labels are exact (checked: `Release Time - Travel Time` = label).
- Adding this output did not change the particles: the fate records of runs with and without it
  were the same lines (in a different order), and 47 fields values of 119 files differed in the
  7th significant figure (at most 9e-7 relative; summation order with 2 threads).

## Pressure sources and identical sources (2026-11-16, GLIDE tests 2 and 3, Mk10)
- A `Cuboid` source in `Pa` spreads particles evenly in pressure (job 2296900, Lamont 950-100 hPa:
  flat histogram of starting pressure; 49.8% below the middle pressure).
- Two identical sources in one `Fixed` run do not share random numbers (job 2296902: 0 of 21,601
  end positions equal; footprint totals 13.929 vs 13.924 m2 s/mol after 6 h).
- Lamont, 8 Jul 2019 19:00: model ground 308.9 m, surface pressure 97,643 Pa, BL depth 1,358 m.

## Threading benchmark (2026-11-09; 1 Jan 2013, 425 releases, 24 h, Mk6, debug queue)
| Threads | Total | Particle loop | Other | Speed-up | Efficiency |
|---|---|---|---|---|---|
| 1 | 813 s | 639 s | 174 s | 1× | 100% |
| 4 | 253 s | 162 s | 91 s | 3.2× | 80% |
| 8 | 179 s | 92 s | 87 s | 4.5× | 57% |

The particle loop scales almost linearly; the rest (met reading, output) barely changes. With
`Random Seed = Fixed`, fields and fate files are bit-identical for 1, 4 and 8 threads. NAME's timer
summary is in `<input>Timing.txt`; `sacct` TotalCPU shows 0 under mpirun.

## Timers and met reading (24 Nov 2026)
With on-demand met (the default "new threaded method"), the met-read timers record no calls: the
timer summary covered 12% of a 240 h unbounded run (particle loop 191 s of 1,834 s). Measure met
reading from outside the process (`/proc` CPU per thread and bytes read; `future/sampler.py` on
branch `future-method`).

## Run time and field requests; one species per sounding (27 Nov 2026, patched 8.7.1)
- **Run time grows with particles × field requests in the run**, whatever source or species each
  request is restricted to. Same 240 releases (0.37 M particles, 10-day back-runs, 4 threads,
  Mk6), 720 requests (three per release) vs 126 (three per sounding): particle loop 3,444 s vs
  1,942 s, NAME total 8,126 s vs 5,138 s. About 2.5 s per request for these particles
  (~7 s per request per million particles), on top of ~4,400 s per million particles.
- **A source can emit several species at different rates**: repeat the `Source Strength` column,
  one `<species> <rate> g/s` per column (leave unused columns blank). A field request with a
  `Species` and a blank `Source` collects that species from every source. Declare
  `Max # Species` in `Main Options` (at least the number of species).
- **One species per sounding gives the column footprint directly**: each release emits every
  sounding's species at that sounding's pressure weight × averaging kernel for the level (g/s,
  molecular weight 1); the species field equals the weighted sum of the per-release fields to
  NAME's output precision (42 soundings over 15 release groups, 1 h and 10-day runs: within
  3 × 10⁻⁶ of each field's maximum). Particle paths do not depend on the species they carry.
- Fields files of such requests name the species in the header and "All sources" as the source.
- Particles can carry at most 216 species in 8.7.1 (not yet reached; 42 tested).
- **Threads (27 Nov 2026, same 240 releases, 720 requests).** The particle loop scales almost
  linearly up to 4 threads (1 thread 9,116 s, 2 threads 4,790 s, 4 threads 2,200–2,700 s); the rest
  of the run (~2,700–4,100 s; mostly work for the output fields, not met reading as first
  thought: see "The faster build") does not speed up with threads. Allocated
  core-seconds: 1 thread 12,060, 2 threads 14,980, 4 threads 20,000–27,000. Memory ~10.5 GB
  whatever the thread count.
- **Four identical runs started together** on LOTUS2 did not slow each other down (three took
  5,012 s, one 6,758 s; alone the same run took 5,564 and 6,794 s): run-to-run spread from the
  storage is larger than any contention at this scale.
- Sizing runs from these numbers: `docs/future/run-sizing.md`.

## The faster build (31 Dec 2026, D38)
The default ACRG build since 31 Dec 2026 gives the same particle records and fields as the one before
(fields within 3.2 × 10⁻⁶ of each value, the size of the differences between repeats). **Run times
in the other sections are for the old build unless they say otherwise.**
- **Most of the old build's time outside the particle loop was not reading met**, as earlier notes
  assumed, but work for the output fields. The releases of 7 Jan 2013, moved to 21 Jan (944 releases, 1.44 M particles, 258 requests,
  10-day back-run, 2 threads) spent 12,803 s in the loop and 7,781 s outside it, against 7,501 s and
  483 s with the new build, which also reads fewer met files (about 670 instead of 1,180).
- 10-day unbounded back-runs of the same releases, Mk6, all on one node, partly at the same time:

| Run | Requests | Threads | Total (s) | Particle loop (s) | Peak memory |
|---|---|---|---|---|---|
| 240 releases (0.37 M particles) | 126 | 1 | 4,940 | 4,581 | 9.9 GB |
| same | 126 | 2 | 2,932 | 2,642 | 9.9 GB |
| same | 126 | 4 | 2,930 | 2,002 | 9.9 GB |
| same, three requests per release | 720 | 2 | 3,091 | 2,609 | 10.0 GB |
| 944 releases (1.44 M particles) | 258 | 2 | 8,643 (7,984 and 7,987 in earlier runs) | 8,216 | 10.4 GB |
| same | 258 | 4 | 4,842 | 4,449 | 10.4 GB |
| same, three requests per release | 2,832 | 2 | 10,981 | 9,339 | 10.8 GB |

- **Field requests now cost little**: about 0.7 s per request per million particles with 2 threads
  (old build: about 14 s of NAME total with 4). Three requests per release instead of three per
  sounding took 5% longer with 720 requests and 27-38% with 2,832, with identical particle records
  and the same column footprints (within 4 × 10⁻⁶ of each field's maximum).
- Four threads were no faster than two for the small run, and 1.6-1.8× faster for the large one.
- Short tests, old build to new (total time; peak memory): satellite 12 h, 227 to 166 s, 4.2 GB both;
  EM27 batch 6 h, 618 to 216 s, 20.5 to 8.1 GB; EM27 hourly output 6 h, 375 to 80 s, 20.5 to 5.8 GB;
  trajectories 3 h, 1,100 to 669 s, 10.8 to 4.7 GB. The saving over a full EM27 back-run, and the memory
  of releases spread over the globe, are not yet measured.
- **Particle noise** (same day, two seeds, about 16,700 particles per sounding): footprint totals
  differ by 2.8 / 2.0 / 1.7% (rms) on the 0.1° / 0.5° / 2.5° grids. The noise of one run is
  16 / 11 / 8% in cells at 10-30% of the footprint's peak and 53 / 34 / 26% at 1-3% of it.

## Finer met, releases around the globe (1 Jan 2027, jobs 22657691 and 22657693)
- 992 releases at 62 places around the globe (1.51 M particles, 2,976 requests, 10 days, 2 threads):
  Mk8 (17 km) 15,110 s and 19.6 GB, Mk11 (10 km) 16,813 s and 48.9 GB. The particle loop took the same
  time in both (10,889 and 10,731 s). Sizing: `docs/future/run-sizing.md`.
- **4 threads instead of 2** (the Mk11 run repeated on the same node, job 22721725): 8,402 s against
  16,813 s (particle loop 4,357 s against 10,731 s), same peak memory, and bit-identical fields and
  particle records. One pair; the node may also have been less busy.
- A 1-hour test does not reach the peak memory of such a run (38.5 GB against 48.9 GB, Mk11): it rose
  over the first ~30 hours of back-run, then stayed level.
- Batch of 113 such runs, 2010-2025 (1-2 Jan 2027): median 2.8-3.4 h each (2 threads with Mk6-Mk9, 4 with
  Mk10-Mk11; range 2.4-4.6 h). Peak memory hardly varies within a met version: 10.8 GB (Mk6, Mk7), 20 GB
  (Mk8, Mk9), 49 GB (Mk10, Mk11). No NAME errors.
- Box sums against the global 2.5° grid (1,298 boxes of each size): median ratio 1.000 and totals within
  0.1%, but single boxes at mountain edges (Andes, Tien Shan, Himalaya) differ by up to 29%.
- Slurm forgets a finished job after 15 minutes and then refuses it as a dependency ("Job dependency
  problem"): check `sacct` and leave the dependency out.
- Every particle (1,511,250 in each run) is recorded once. 0.2-0.3% stopped early, all at the 20 km top;
  none at the ±179.9999° edge. A domain exactly 360° wide is refused.
- Output boxes across the dateline (east edge beyond 180°) agree with the global grid as well as
  others do (0.5° box sums within 1%).

## Run time varies by node (2 Dec 2026)
- The same EM27 day (Weybourne, 12 May 2025, 30-day back-run) spent 12,970 s outside the particle
  loop (met reading and work for the output fields) on host1162 and 7,355 s on host1023 with global Mk11 met; with UKV
  32,430 s against 8,732 s. host1162 was also the slowest node in the Nov 2026 profiling. Compare
  run times only within one node, or over several runs.

## UKV runs at scale: memory, met reading and archive problems (18-19 Dec 2026)
- Five EM27 days with UKV nested in global met (Mk11 and Mk12; 1-13 soundings; 4 threads):
  peak memory 19.5-19.8 GB on every day, whatever the number of soundings or the global version.
- About 330 GB read per 30-day back-run (Slurm `AveDiskRead`); the particle loop took 15-48 min
  of 3-10 h, so nearly all the time is met reading and processing. A one-sounding day cost as much
  as a 12-sounding one. The slowest (34,800 s, Weybourne Oct 2024 on host1039) matches the
  slow-node spread above, so it is more likely the node than the age of the met.
- **The UKV archive has whole days missing** (all 16 partitions): 22 Sep, 7 Nov and 25 Nov 2026.
- **And at least one truncated file** (24 Jan 2026 11:00, PT6 I file: 6.75 MB, neighbours ~18 MB).
  NAME stops reading that partition with `ERROR: in reading met data for met module NWP
  Met.UKV_Mk4_PT6` in `<input>Error.txt` and exits 0 (our job script fails the run). A check that
  the files only exist does not catch this; walking the file's record-length markers to the end
  of the file does (~0.1 s per file), as does comparing the record count with neighbouring hours.
- Whole archive scanned 19 Dec 2026 (UKV Mk4 Aug 2024 - Dec 2026, global Mk11 Aug 2024 - Jan 2026,
  Mk12 Dec 2025 - Dec 2026; 865,440 files): only that truncated file is damaged; missing are UKV
  22 Sep, 7 Nov, 25 Nov 2026 and global Mk12 3 Dec 2026 (whole days, all partitions). Global
  files take ~1 s each to walk; one task per partition (~8,600 files) runs in ~2.5 h.

## Hourly output in a 30-day back-run (19 Dec 2026, D36)
- An hourly time grid in a backwards run: NAME steps the output times back from the grid's start
  time, so a grid meant to cover the window has to start at the window's last hour (one starting
  at the window start gave hours before it, where there are no particles).
- An output time with nothing in it gets a fields file with the header only (no data rows).
- Cost (Weybourne 12 May 2025, 12 CO2 species, UKV, two runs on one node): 732 hourly files took
  the run from 3 h 00 min to 6 h 41 min with the same memory; 0.79 GB of text, 29 MB with zstd -10.
  The particles are unchanged: the same fate records, in a different order.

## Runs that look successful but are not
NAME can exit 0 while writing errors to `<input>Error.txt` (e.g. particles lost when two jobs restored
met into the same folder at once). Judge a run by its error file; our job scripts fail if it is not
empty (`lotus.py`).

## Memory and run time with the GLIDE settings (2026-11-16, job 2301599)
5,184,024 particles alive at once (24 one-hour sources at 60/s, 24 h travel, EUR box, Mk10,
deep convection New, 5-min sync, 8 threads): MaxRSS 5.1 GB; 14.5 min wall, 109 CPU-min
(~0.9 CPU-min per million particle-hours).

## Patched against stock 8.7.1, full 240 h runs (2026-11-16, jobs 2306225 and 2306228)
Same input (Fixed seed, 24 one-hour sources at Mace Head, 240 h, EUR box): identical fate records
for all 518,424 particles (as sets of source, age and position); footprints identical except one
value of 24 x 44,361, which differs in the 7th significant figure (10.50166 vs 10.50167 ppm s).
Two runs of the patched build with the same input are bit-identical (jobs 2306225, 2306226).

## No chemistry or decay in back-runs (5 Dec 2026, from the NAME docs; not tested)

NAME's User Guide (A01 §1.2.7.3, running backwards in time) limits back-runs to an inert tracer:
radioactive decay and chemistry are ignored when running backwards. A chemical loss such as
CH4 + OH therefore cannot go into our footprint runs; the method comparison applies it to the
background afterwards (`docs/method-comparison.md`, loss to OH). Whether the "agent decay"
options (UV loss rate, power-law decay) are also ignored backwards is not documented or tested.
Details in the `name-jasmin` skill (`references/input-syntax.md`).
