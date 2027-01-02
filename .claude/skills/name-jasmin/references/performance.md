# NAME 8.7.1 run time and memory (measured on LOTUS2, Nov 2026)

All runs: UM global Mk6 met, GOSAT-BRAZIL releases (16 levels per release group, 60-s releases,
3–30 particles/s per level), patched 8.7.1 unless noted. **All but the next section are for the old
build.**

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

## Finer met, releases around the globe (1 Jan 2027)
Two 10-day unbounded back-runs with the faster build, each 992 releases at 62 places around the globe
(1.51 M particles, 2,976 requests, 2 threads):

| Met | Total | Particle loop | Peak memory | Met-only pressure run |
|---|---|---|---|---|
| Mk8 (17 km), 13 Mar 2015 | 15,110 s | 10,889 s | 19.6 GB | 15.0 GB, 6 min |
| Mk11 (10 km), 25 Jun 2024 | 16,813 s | 10,731 s | 48.9 GB | 33.8 GB, 6 min |

- The particle loop hardly depends on the met's resolution; the rest of the run and the memory do.
- **4 threads instead of 2** (the Mk11 run repeated on the same node, job 22721725): 8,402 s against
  16,813 s (particle loop 4,357 s against 10,731 s), same peak memory, and bit-identical fields and
  particle records. One pair; the node may also have been less busy.
- **A 1-hour test does not reach the peak memory of such a run** (38.5 GB against 48.9 GB with Mk11):
  it kept rising over the first ~30 hours of back-run, then stayed level.
- Batch of 113 such runs, 2010-2025 (1-2 Jan 2027): median 2.8-3.4 h each (2 threads with Mk6-Mk9, 4 with
  Mk10-Mk11; range 2.4-4.6 h). Peak memory hardly varies within a met version: 10.8 GB (Mk6, Mk7), 20 GB
  (Mk8, Mk9), 49 GB (Mk10, Mk11). No NAME errors.
- Box sums against the global 2.5° grid (1,298 boxes of each size): median ratio 1.000 and totals within
  0.1%, but single boxes at mountain edges (Andes, Tien Shan, Himalaya) differ by up to 29%.
- Slurm forgets a finished job after 15 minutes and then refuses it as a dependency ("Job dependency
  problem"): check `sacct` and leave the dependency out.
- Output grids may cross the dateline (an east edge beyond 180°): their sums match the global grid's as
  well as those of other boxes do.
- A dispersion domain exactly 360° wide is refused ("must be less than the coordinate periodicity");
  ±179.9999° works, and no particle stopped at its edge.

## Threads (1 Jan 2013, 425 releases, 24 h travel, debug queue)
| Threads | Total | Particle loop | Other | Speed-up |
|---|---|---|---|---|
| 1 | 813 s | 639 s | 174 s | 1× |
| 4 | 253 s | 162 s | 91 s | 3.2× |
| 8 | 179 s | 92 s | 87 s | 4.5× |
The particle loop scales almost linearly; the rest barely changes. With a fixed
seed, output was bit-identical for 1, 4 and 8 threads (the docs only promise near-identical). 4 threads is a good default.

## Run time: a large fixed cost per run
- 30-day back-run, 352 releases, 4 threads, bounded South America domain: **82 min**.
- Same domain, 48 releases: 54 min. Two releases, 1 thread: 31–37 min.
- So roughly 50 min of every 30-day run is fixed cost (at the time put down to reading 30 days
  of global met; partly work for the output fields), whatever the number of particles. Batching more releases (or days) into one run amortises it.
- Without side boundaries (every particle runs the full time), 48 releases: 92 min at 720 h,
  31 min at 240 h — 1.7× and 0.57× the bounded run, not the 4.5× the particle-hours suggest.
- Particles in a bounded 30-day South America run stop after 159 h on average (median 92 h).

## What NAME's timers miss
With the default on-demand met method ("new threaded method"), the per-thread met-read timers in
`<input>Timing.txt` record no calls, so met reading is not timed. In a 240 h unbounded run of 48
sources the summary accounted for only 12% of the run (particle loop 191 s of 1,834 s); in 1-hour
tests, about 75%. Measure from outside instead: sample the NAME process's `/proc/<pid>/task/*/stat`
(CPU per thread), `/proc/<pid>/io` (`rchar`: bytes read, including from network file systems;
`read_bytes` stays ~0 on Lustre) and `VmHWM`, and count "read from file" lines in `<input>Log.txt`.
`src/name_satellite/future/sampler.py` (branch `future-method`) does this every 5 s. A 1-hour
unbounded test read ~6.5 GB of Mk6 met (`rchar`).

## A month of 10-day unbounded runs (Jan 2013, 22 days, 4 threads, Mk6)
Settings: no side boundaries, 20 km top, deep convection `New`, near-source scheme for 1 h,
0.1° and 0.5° boxes per release group plus a global 2.5° grid (`future-method` branch).
- **Run time follows the particle count**: 43 min (0.15–0.2 M particles) to 5.2 h (1.05 M).
- **Every run read ~134 GB of met** (`rchar`; ~1,170 Mk6 files for 11 days of global met), at
  6–15 GB/min while reading. Peak memory 9.5–10.3 GB.
- **Waiting on met reads is small**: periods with all threads idle while `rchar` rises are 0–5%
  of busy runs, up to ~22% on light ones (too little particle work to hide the reads). With 4
  threads, 3.0 were busy on average.
- NAME's timers: particle loop 30–65% of the total, output < 2%; the rest (25–70%) is untimed
  even with `Summary Only? = No` (met timers still record zero). That untimed time is
  multi-threaded and grows with the particle count, so it is not just reading.
- Variants, each against the same day's normal run:

| Change | Wall time |
|---|---|
| 8 threads instead of 4 | 191 vs 277 min (1.45× for 2× the cores) |
| `Prefetch? = No` | 120.1 vs 120.1 min (no effect) |
| `Deep Convection? = No` | 176 vs 207 min (convection costs ~15%) |
| Detailed timers (`Summary Only? = No`) | 119 vs 123 min (no cost) |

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
- Sizing runs from these numbers: `docs/future/run-sizing.md` in the name-satellite repository.

## Run time varies by node (2 Dec 2026)
- The same EM27 day (Weybourne, 12 May 2025, 30-day back-run) spent 12,970 s outside the particle
  loop (met reading and work for the output fields) on host1162 and 7,355 s on host1023 with global Mk11 met; with UKV
  32,430 s against 8,732 s. host1162 was also the slowest node in the Nov 2026 profiling. Compare
  run times only within one node, or over several runs.

- UKV nested in global met, EM27 30-day back-runs (Dec 2026, five days, Mk11 and Mk12): about
  330 GB read per run, particle loop 15-48 min of 3-10 h. Cost hardly depends on the number of
  releases, so batching several sites and days into one run pays (unlike global-met runs, where
  the particles dominated).

## Memory
- Bounded domain: 3.8 GB (1 h travel) to 5.0–5.4 GB (30 days).
- UKV nested in global met (EUROPE domain): 19.5–19.8 GB peak, Mk11 and Mk12 alike.
- **No side boundaries adds a fixed ~5.6 GB** (9.4 GB), present from the start and not growing as
  particles spread over the globe (9.44 GB after 720 h).
- **Each output grid costs ~20 bytes per cell per field request**: one 0.1° grid over South
  America for 48 releases +0.7 GB; one global 0.1° grid +6.3 GB (and 18× slower even for 1 h).
  A small grid per release group (e.g. 0.1° ±5°, 10,000 cells) costs almost nothing.
- Particles themselves are cheap (~545,000 particles per 352 releases).

## Hourly output over a 30-day back-run (19 Dec 2026, D36)
- Adding an hourly time grid (732 output times, 12 extra requests) to an EM27 UKV run took it from
  3 h 00 min to 6 h 41 min on the same node, with the same memory: writing many output times is
  expensive, unlike adding requests on a single output time. 0.79 GB of text, 29 MB with zstd -10.

## Output size
Fields files list only non-zero cells; see outputs.md for measured sizes. A day of the bounded
30-day South America run: ~600 MB of text (fields plus particle-fate records).

## Footprint noise (for planning particle numbers)
Two runs differing only in seed: column-footprint totals differ ~3–4% per sounding; about a third
of a single sounding's footprint is "in different cells" on a 0.35° grid, falling to ~5% on 5.6°
cells. More particles in the upper levels (30/s up to level 13, 10/s at 14) cut noise variance
~37% for ~10% more compute.

## GLIDE reference-run settings (16 Nov 2026, Mk10, EUR box 30W-40E 32-72N, 0.25° grid)
Memory probe (job 2301599): 24 hourly releases at Mace Head at 60/s (216,001 particles each,
5,184,024 in all, **all alive at once** at the end of the releases), 24 h travel, deep convection
`New`, 5-min sync, 8 threads on QoS high:
- **MaxRSS 5.1 GB** with 5.2 M live particles (the 3-particle smoke test needed far less): roughly
  0.25 kB per live particle on top of ~3.8 GB for met and grids. `Max # Particles` 6,000,000 and
  `--mem=32G` are ample for a 14-day point-receptor block (240 live releases x 21,601 = 5.2 M);
  a Lamont block (24 M live) should need ~10 GB.
- **14.5 min wall, 109 CPU-min**: 1.24e8 particle-hours, ~0.9 CPU-min per million
  particle-hours, with convection on. 8 threads ~94% efficient here.
- Fate codes: 99.998% reached 24 h inside the box; 109 left (95 code 8, 14 code 24).
