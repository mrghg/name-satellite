# Sizing future-method runs (draft, 31 Dec 2026)

How many soundings to put in one NAME run, for the fewest core-hours. Redone for the faster NAME
build that is the default since 31 Dec 2026 (D38); the 28 Nov version, for the build before it, is in
this file's git history. Based on seven 10-day back-runs of one January day with Mk6 met: good to
about ±15% for runs like those. Newer met, with releases spread over the globe, is at the end. The NAME behaviour behind it is in `dev/notes/name-behaviour.md` ("The faster build").

## The runs

GOSAT-BRAZIL soundings of 7 Jan 2013, released 14 days later (21 Jan) because that met was at hand:
the whole day (86 soundings, 59 release groups, 944 releases, 1.44 M particles) and part 4 of it
(42 soundings, 15 release groups, 240 releases, 0.37 M particles). All on one node (host1068), partly at the
same time. No NAME errors in any.

| Run | Layout | Requests | Threads | NAME total (s) | Particle loop (s) | Peak memory |
|---|---|---|---|---|---|---|
| part 4 | species | 126 | 1 | 4,940 | 4,581 | 9.9 GB |
| part 4 | species | 126 | 2 | 2,932 | 2,642 | 9.9 GB |
| part 4 | species | 126 | 4 | 2,930 | 2,002 | 9.9 GB |
| part 4 | sources | 720 | 2 | 3,091 | 2,609 | 10.0 GB |
| whole day | species | 258 | 2 | 8,643 | 8,216 | 10.4 GB |
| whole day | species | 258 | 4 | 4,842 | 4,449 | 10.4 GB |
| whole day | sources | 2,832 | 2 | 10,981 | 9,339 | 10.8 GB |

The whole day with 2 threads had taken 7,984 and 7,987 s in earlier runs (two seeds), so identical
runs differ by about 8%. The build before D38 took 20,584 s for it.

## What a run costs

NAME's run time, 2 threads, 10-day back-runs:

    T ≈ F + a·P + k·P·N

| Term | Value | What it is |
|---|---|---|
| F | 1,150 s per run | Fixed cost, whatever is released. |
| a·P | a ≈ 4,800 s per million particles | Moving the particles. P = particles released in the run. |
| k·P·N | k ≈ 0.7 s per field request per million particles | N = field requests in the run. With the build before, about 14 s (4 threads, NAME total). |

This gives the four 2-thread runs to within 4%. It has three terms fitted to four runs, so treat it as
a summary of them, not as a test.

## Layouts

* **species** (the default, D28): one species per sounding, three field requests per sounding
  (0.1° box, 0.5° box, global 2.5° grid). N = 3 × soundings.
* **sources**: three requests per release, 16 releases per release group, so each level's footprint
  is kept. N = 3 × releases, so 6-11× larger.

Both give the same column footprints: for the whole day, the levels weighted and summed match the
species run within 4 × 10⁻⁶ of each field's maximum, and the particle records are identical.

**Keeping every level is no longer very expensive.** It cost 5% more for part 4 and 27% more for the
whole day (38% against the earlier, faster repeats), with the same memory and about three times the
output text (659 MB against 228 MB). With the build before it cost 58% more for part 4 (4 threads).

## Threads

A LOTUS2 `standard` node has 192 cores and 1.54 TB: about **8 GB per core**. A job takes its cores
*or* its memory, whichever is the larger share of the node, so count its cost as core-equivalents =
max(threads, memory requested / 8 GB), times its run time. Mk6/Mk7 runs request 16 GB:

| Threads | Core-equivalents | Part 4: cost (core-equivalent-s) | Whole day: cost |
|---|---|---|---|
| 1 | 2 (memory) | 9,900 | not run |
| **2** | **2** | **5,900** | **16,000-17,300** |
| 4 | 4 | 11,700 | 19,400 |

**Two threads are still best with Mk6/Mk7 met** and stay the default (`THREADS = 2`, D29); for the 10 km met
see "Memory and met version" below. Four are worth it only
when a large run is needed quickly: 1.6-1.8× faster for the whole day, no faster for part 4.

## Best run size (2 threads)

With p million particles per sounding, the cost per sounding is F/S + a·p + 3·k·p·S (species layout),
which is smallest at S* = √(F / (3·k·p)):

| Layout | Particles | Smallest cost at | Cost there | Within 5% of it |
|---|---|---|---|---|
| species | 16,700 per sounding (this day) | ~180 soundings | 93 s per sounding | ~85 soundings and more |
| sources | 24,400 per release group of 16 levels | ~600 releases (~37 groups) | 178 s per group | ~350-1,000 releases (~22-64 groups) |

(Run time in seconds; multiply by 2 for core-seconds.) So:

* **species: 100-200 soundings per run**, taken in time order (neighbouring soundings share met and
  release groups). The curve is flat: 85, the earlier advice, costs about 4% more than the best. A run of
  200 such soundings should take about 5 h.
* **sources: 20-60 release groups per run.** A run of 62 (2,976 requests, just under NAME's limit)
  should take about 3.2 h.
* Combine consecutive small days: each extra day adds a day of met, not measured for this build.
* Limits per run: 216 soundings (species particles can carry; not yet reached), 3,000 field requests,
  7 M particles (`MAX_PARTICLES`), 24 h on the `high` queue.

## Memory and met version

Later met versions have finer grids. Measured by the two GATES pilot runs (1 Jan 2027, jobs 22657693
and 22657691): each 62 places around the globe, 992 releases, 1.51 M particles, 2,976 requests,
10-day back-run, 2 threads. Neither had NAME errors.

| Version | Grid (whole globe) | Points vs Mk6 | Peak memory | NAME total | Particle loop | Requested |
|---|---|---|---|---|---|---|
| Mk6, Mk7 | 1024 × 769 (~25 km) | 1× | 10.8 GB (whole day, sources, above) | 11,600 s (from the formula above) | | 16 GB |
| Mk8, Mk9 | 1536 × 1152 (~17 km) | 2.2× | 19.6 GB (13 Mar 2015, Mk8) | 15,110 s | 10,889 s | 24 GB |
| Mk10–Mk12 | 2560 × 1920 (~10 km) | 6.0× | 48.9 GB (25 Jun 2024, Mk11) | 16,813 s | 10,731 s | 60 GB |

**The batch of 113 dates (1-2 Jan 2027, same layout, 912-992 releases, 24 runs at a time)**, medians and
range over runs; campaign `gates-training-every-4th-date-2027-01-01`. No run had NAME errors.

| Version | Runs | Threads | NAME total (h) | Particle loop (h) | Largest peak memory |
|---|---|---|---|---|---|
| Mk6 | 23 | 2 | 2.8 (2.4-3.4) | 2.2 | 10.8 GB |
| Mk7 | 9 | 2 | 2.9 (2.7-3.3) | 2.3 | 10.8 GB |
| Mk8 | 7 | 2 | 3.4 (3.0-3.9) | 2.5 | 19.9 GB |
| Mk9 | 14 | 2 | 3.4 (2.9-4.1) | 2.6 | 20.0 GB |
| Mk10 | 35 | 4 | 3.1 (2.4-4.6) | 1.5 | 49.0 GB |
| Mk11 | 25 | 4 | 3.4 (2.5-4.3) | 1.6 | 49.0 GB |

* In all 360 h of run time and 1,110 core-hours, finished in under 20 h including unzipping the met.
* Memory is the same for every date of a met version, so the requests above are safe.
* The 4-thread runs were slower than the single test below (2.3 h). No Mk10-Mk11 run in the batch used
  2 threads, so the batch does not measure the gain from 4 threads.

* **Finer met makes a run 1.3× (Mk8) and 1.45× (Mk11) longer** than the formula gives for Mk6. One
  run each, on different nodes, and identical runs can differ by 8% or more.
* **A 1-hour test underestimates the memory of these runs**: 38.5 GB against 48.9 GB with Mk11. Memory kept rising
  for the first ~30 hours of back-run, then stayed level.
* **With the 10 km met (Mk10–Mk12), use 4 threads.** The job takes 7.5 cores' worth of memory (60 GB at
  8 GB per core) whatever its threads. The 25 Jun 2024 run repeated with 4 threads (job 22721725, same
  node) took 8,402 s against 16,813 s (particle loop 4,357 s against 10,731 s), with the same peak
  memory (48.9 GB) and **identical output**: every field value and particle record. So it costs half as
  much of the node, and the same core-hours. One pair of runs; part of the gain may be a less busy node,
  as the loop sped up by more than 2×. The default is still 2 (`--threads=4` in `future.training`).
  Six or seven threads are not tested.
* The met-only surface-pressure run takes 5-6 minutes but nearly as much memory when the places are
  spread over the globe: 15.0 GB (Mk8) and 33.8 GB (Mk11).
* **Output:** 46 MB per run, gzipped.
* **Unzipped met per 10-day run:** Mk6/Mk7 about 145 GB (from the sizes stored in the gzipped files),
  Mk8/Mk9 323 GB. Scratch counted 25% more than the file sizes for the Mk8 run (377 GiB for 301 GiB).
