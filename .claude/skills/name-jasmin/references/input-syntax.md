# NAME 8.7.1 input files: syntax and traps

Observed in our runs (Nov 2026). Working generator: `src/name_satellite/name_input.py` in the `name-satellite` repository (see SKILL.md, "Key paths").

## General shape
- Plain text made of blocks: a heading line ending in `:`, a header row of column names, then one
  row per item, comma-separated. NAME reads columns **by heading**, so column order is free (rows
  follow their own header's order). Unknown columns give a warning unless the heading starts
  with `!` (B01).
- **A blank line ends a block**: never put blank lines inside one. Text outside blocks is a
  comment; start it with `!` or `#` (B01 Appendix).
- Every row must give one item per heading, so **a row whose last item is blank ends with a
  comma** (the separator); other trailing commas are optional (B01 Appendix).
- `Restart File Options:` and `Multiple Case Options:` blocks were needed in our 8.7.1 runs even
  when unused (our observation; the docs only say they are usually blank / 1). Copy them from the
  NAME team's 8.7.1 demo templates.
- `Main Options`: `Absolute or Relative Time?, Fixed Met?, Flat Earth?, Run Name, Random Seed,
  Max # Sources, Max # Field Reqs, Max # Field Output Groups, Backwards?`.
  - `Max # Sources` defaults to 100; raise it (no hard maximum documented).
  - `Max # Field Reqs` (default 650) must be well above the number of requests: in our runs
    mixing-ratio output needed extra internal fields (not documented). 20,000 works for ~3,000.
  - `Max # Field Output Groups` defaults to 100; raise it if you have many output groups.
  - `Max # Species` defaults to 64 (B01); more species stop the run with "there are too many species".
    Values above 235 abort while reading the input with "UNEXPECTED FATAL ERROR in
    InitAndAddHFBlockForm" (300 aborts; 235 gets past reading the input; enw test 30 Nov 2026,
    job 9134132). Use one species for many sources (each field request selects its `Source`)
    rather than one per release.
  - `Same Results With/Without Update on Demand?` forces consistent sync steps (A01 §1.2.7.2).
- Times: `DD/MM/YYYY HH:MM:SS` (absolute); intervals `HHH:MM` (e.g. `720:00`). In a backwards
  run a source "starts" at the later time and "stops" at the earlier one, and likewise domain
  start/end times; a time grid's T0 is the chronologically **latest** time, dT stays positive
  (A01 §1.2.7.3).
- Command line `-LogFolder=<dir>` moves the Log and Error files; `Output Options: Folder` sets
  where outputs go (B01 §2, §7).
- Met: use the NAME team's declarations (`DemoScripts_v8_7_1/CommonUtilities/MetDeclarations/Use_UMG_Mk<N>_L59PTpp.txt`),
  filling the `%MetRestoreScript%`, `%MetDir%`, `%TopogDir%` placeholders, and the met
  definition file from `<NAME>/Resources/Defns/MetDefnUMG_Mk<N>_L59PTpp.txt` under `Input Files:`.
  Their met module instances are declared over the met's **whole** (global) domain.

## Domains
```
Domains:
Name, H Unbounded?, H-Coord, X Min, X Max, Y Min, Y Max, Z Unbounded?, Z-Coord, Z Max, T Unbounded?, Start Time, End Time, Max Travel Time
Dispersion Domain, No, Lat-Long, -96.329, -19.449, -64.981, 27.557, No, m agl, 20000.0, Yes, , , 720:00
```
- In Domains, X Min / X Max are the domain's **edges** (unlike grids, whose X Min is a cell
  centre); X Max < X Min is allowed for a domain crossing the dateline (B01 Domains).
- **Unbounded horizontally:** `H Unbounded? = Yes` with H-Coord **and** all four bounds left
  blank (likewise Z-Coord/Z Max blank if Z-unbounded, times blank if T-unbounded; B01): `Dispersion Domain, Yes, , , , , , No, m agl, 20000.0, Yes, , , 240:00`. Giving an
  H-Coord fails at once with "H-Coord, Set of Locations, and Location of Centre should not be
  given for unbounded domains". Unbounded runs cross the dateline and reach the poles without
  trouble.
- `Sets of Dispersion Options` names the domain as `Computational Domain` and sets the sync time
  (e.g. `00:06`). In our runs fate records appeared only at certain phases of the sync cycle
  (observation; the docs say only that they are written when a particle is removed).
- **`Deep Convection?` has no default**: it must be `No`, `Old` or `New` (B01). NAME's user guide
  recommends switching it on with `New` (mass-flux scheme, Meneguz and Thomson 2014) for global
  met, except for UKV-only runs, and warns it costs extra run time (A01 §1.7.6). **Our satellite
  runs, the legacy satellite and site templates, and the NAME team's back-run demo template all use
  `No`.** Matt's direction (16 Nov 2026): future runs should follow NAME's recommendations, so
  new setups should use `New`. Changing the satellite pipeline changes its numbers, so it needs a
  `docs/deviations.md` entry (see `docs/decisions.md`, deferred options). The GLIDE reference runs
  use `New`.
- `Mesoscale Motions? = Yes` with no overrides is NAME's standard setup: since NAME 8 the velocity
  variances and timescales come with each met series' definition (A01 §1.1; user values are
  possible, A01 §1.7.5.3).
- `Max # Particles` (same block) caps active particles — leave ~20% headroom (A01 §1.5.6,
  §1.7.2). When it is reached the run stops: "Fatal Error: Particle creation stopped because array
  is full", unless `Allow Particle Creation Error?` = `Yes` in the same block (default `No`, B01),
  which lets the run carry on without the extra particles. In a back-run most particles live to
  the maximum travel time, so size the cap for nearly every particle the run releases (enw GEMMA
  runs, 30 Nov 2026: 20,000 per source against a cap of 700,000 allows only 35 sources).

## Sources
- Cuboid sources in Lat-Long × Pa: `Shape Cuboid, H-Coord Lat-Long, Z-Coord Pa`, `dX/dY` full
  widths in degrees, `dZ` full thickness in Pa, `dH-Metres? No, dZ-Metres? No`.
- `# Particles` as a rate per second, minute or hour (`30/sec`, `30/min`, `1/hr`); the docs call it a lower limit, released uniformly
  through each sync interval (A01 §1.5.4.2). The number actually released by a 60-s source is not
  always 60 × rate + 1 (1,801 at 30/s, 181 at 3/s, but 600 at 10/s): count particles from the
  output, don't compute them.
- A rate on an instantaneous source (start = stop) releases nothing, and a zero maximum travel
  time makes NAME ignore the source (B03). Source `Max Age` defaults to infinity.
- **At most 3,000 field requests per run** (requests differing only in their grids). 3,000 ran;
  3,001 stopped within minutes with a fatal error saying a field-request limit "is not large
  enough". Spreading them over identical copies of a horizontal grid, separate output groups or a
  second time grid does not get round it. One request per source per grid, so with three output
  grids per source a run holds at most 1,000 sources. Check the count before submitting.
- **Several species from one source**: repeat the `Source Strength` column, one
  `<species> <rate> g/s` per column, blanks for unused ones; declare `Max # Species` in
  `Main Options`. A request with a `Species` and a blank `Source` then collects that species from
  every source; run time grows with the number of requests, not of species (performance.md).

## Pressure sources and identical sources (16 Nov 2026, GLIDE tests 2 and 3)
- **A `Cuboid` source with `Z-Coord Pa` spreads its particles evenly in pressure**, not in height
  (job 2296900: Lamont, 950-100 hPa, 300,000 particles; positions in Pa at under 60 s of travel
  were flat across 17 bins of 50 hPa, 49.8% below the middle pressure; even in height would give
  about 30%). So a column release even in air mass needs one source.
- **Two identical sources in one `Fixed`-seed run get different random numbers** (job 2296902:
  same place, height and hour at Mace Head, 6 h; no particle ended in the same place; footprint
  totals 13.929 and 13.924 m2 s/mol). So in a `Fixed` run, sources (and hourly releases) are not
  copies of each other.

## Boundary-layer depth limits (18 Nov 2026, GLIDE task B14)

The limits are the `Min B L Depth` and `Max B L Depth` columns of each row of the
`NWP Met Module Instances` block (A01 Table 1.21); the met definition files carry no such
limit. The NAME team's demo met declarations set their own values on every partition row, so
an input file that copies that block takes whatever limits it writes there: check the block
you copy. name-satellite's `met_declarations_block` writes 100.0, 4500.0 for the GLIDE
reference runs (spec §7).

## Grids and field requests
- `Horizontal Grids: Name, H-Coord, nX, nY, dX, dY, X Min, Y Min` — **X Min / Y Min are the
  centre of the first cell**, not its edge.
- **Every field request names its own source and its own horizontal grid** (`Source`, `H-Grid`
  columns). Requests in the same **output group** must use consistent grids (A01 §1.4.4.1), so
  give each grid its own output group. Different sources can be written on different grids in the same run — e.g. a small
  fine grid per release group plus shared coarse grids. Memory follows grid cells × requests
  (see performance.md), so small per-group grids are cheap and one large shared fine grid is not.
- A time-integrated footprint: `Quantity Mixing Ratio`, `T Av Or Int = Int`, one temporal grid
  with nt = 1 at the chronologically earliest end of the window, `Av Time` = window length,
  `# Av Times` = window / sync time (keep averaging steps aligned with the sync time, A01 §1.4.1.2).
  Mixing ratio needs both an H-grid and a Z-grid and can't be vertically averaged (B01).
- **Backwards runs: a time grid with nT > 1 counts back from T0.** Test of 16 Nov 2026 (job
  2126561; 3 one-hour releases, max age 6 h, `Int` over 9 h): a grid with T0 = 12:00 and nT = 9
  gave output times 12:00, 11:00, ... 04:00. Only the output whose window exactly covered the
  earliest release end − max age to the latest release start (05:00) was complete, and it was
  identical to the nT = 1 request at that time. The outputs at 06:00-12:00 (windows reaching past
  the latest release start) were empty (header only), and 04:00 lacked the last release's first
  hour (84% of its total). A single nT = 1 output after the releases (15:00) was also empty.
  So use one nT = 1 output time at the earliest end of the window.
- A blank H-Grid integrates over the whole computational domain; a blank Z-Grid integrates
  vertically (or averages over the boundary layer with `BL Average` = Yes) (A01 §1.4.1.1).
- **A `T-Array` time grid cannot be used for field output**: the run aborts with "UNEXPECTED
  FATAL ERROR in MultiplyShortTime" (the docs say irregular time grids are not fully supported,
  A01 §1.2.6.4). Use one regular time grid (nT = 1) per time.
- **Output line length:** NAME writes each output group's fields side by side, one column per
  request. 2,720 columns in one group made the run stop **at the end** (after 8 h 21 min) with
  "FATAL ERROR: too long an output line required for output group". 2,000 columns per group works:
  split requests into output groups of at most 2,000.
- **At most 70 horizontal grids per run** (stock 8.7.1, fixed when NAME is compiled; not in the
  docs): more stop the run at once with "FATAL ERROR: too many horizontal grids". The grids of the
  UM global met definitions count too and take about 40: with UMG_Mk6PT, 25 grids of our own
  worked and 35 failed (debug runs, 24 Nov 2026). Several small grids per run (e.g. one per release
  group) therefore need a build with a higher limit: the ACRG-patched build allows 1,000 (from
  24 Nov 2026; SKILL.md, key paths).
- Point output on a `Locations:` set works (unstructured horizontal grid), as does a vertical
  `Z-Array`. Release-point met in one run: at most 200 time grids, 12 arrays, 86 values per array
  and 5 location sets per run (we hit these; one group per ~200 soundings).

## Particle-fate output
```
Output Requirements - Sets of Particle/Puff Information:
Output Name, Particles?, Puffs?, Fate Info?, Met?, Mass?, Plume Rise?, Dispersion Scheme?, Puff Family?, H-Coord, Z-Coord, Sync?, Output Route
Particles, Yes, No, Yes, No, No, No, No, No, Lat-Long, m agl, Yes, D
```
Writes `Particles_C1.txt`: one record per particle when it stops. `Met? = Yes` adds met columns
(incl. Pressure) to each record. Z-Coord can be `m agl` or `Pa`. See outputs.md for its quirks.

## OpenMP
`OpenMP Options: Use OpenMP?, Threads, Output Group Threads` — `Yes, 4, 1` (further columns:
Particle Threads, Particle Update Threads; A01 §1.2.7.7). Threads must equal the job's CPUs and
`OMP_NUM_THREADS`; the docs also recommend `OMP_STACKSIZE=32m`.

## Physics options tried together (24 Nov 2026, patched 8.7.1, Mk6, back-runs)
No side boundaries, `Deep Convection? = New`, and the near-source turbulence scheme (`Velocity
Memory Time` = `Inhomogeneous Time` = `01:00`, `Skew Time` = `00:00`, `Max # Full Particles` =
1,000,000) in back-runs of 160–368 cuboid sources: accepted, empty error file. With the
near-source scheme off, set `Max # Full Particles` to 2 (A01 §1.5.6).

**`Max # Full Particles` limits every particle the run releases**, not just those still within
the near-source time. With 1,000,000 and a 1 h near-source time, 10-day runs releasing 1.36 and
1.44 M particles stopped after 7–9 min with "Full particle creation stopped because array is
full", although at most 0.37 M were ever within an hour of release; runs releasing up to 0.97 M
finished (Jan 2013). Set it equal to `Max # Particles` (we use 7,000,000; peak memory stayed
9.5–10.3 GB).

## Chemistry and decay in back-runs (5 Dec 2026, from the docs; not tested)
- The User Guide says back-runs are limited to an inert tracer: radioactive decay and chemistry
  are ignored when `Backwards? = Yes` (A01 §1.2.7.3, Running NAME backwards in time). So a chemical
  loss (e.g. CH4 + OH) cannot be put into our footprint runs; apply it in post-processing.
- Forward runs offer: `Half Life` (radioactive), `UV Loss Rate` and power-law decay ("agent
  decay"), a built-in OH loss for HYDROGEN only (monthly OH climatology), and the full chemistry
  schemes (STOCHEM-based, on an Eulerian grid, 15-min sync; the docs advise asking the NAME team
  first) (A01 §1.7.8-1.7.10, B01 Species and Chemistry Options blocks).
- Not checked: whether agent decay is also ignored backwards (the docs name only radioactive decay
  and chemistry). A 1 h debug back-run with and without `UV Loss Rate` would show it.

## Messages
A `Message Controls` block can make chosen warnings fatal (e.g. "No flow for particle/puff" =
lost particles) or stop after N messages (B01; A01 §1.2.7.8). Untested whether that changes the
exit code; we rely on checking `<input>Error.txt`.

## Met-only runs
A run that only samples met works with a single dummy source of one particle, 1 h maximum travel,
and e.g. "Pressure (Pa)" requested at 0 m agl on a `Locations:` set (one time grid per point
time): 46 points took 15 s. A pressure point below the model ground is reported at the ground (its
pressure equals the surface pressure exactly).

## Executables
`nameiii_64bit_par.exe` (text output); NetCDF field output needs
`nameiii_eccodes_NetCDF_64bit_par.exe` (libraries: jasmin-lotus.md). Mk12 met definitions exist
only in 8.7.1.

## NetCDF field output (enw GEMMA tests, 30 Nov and 1 Dec 2026, stock 8.7.1 NetCDF executable)
- A field request on `Output Route` N also needs `Separate File` = T, or the run stops at the
  start of the case with a fatal error asking for that column (the message spells it "Seperate";
  the input column is `Separate File`).
- Field requests on route N that share an `Output Group` must give different variable names. The
  name is built from species and quantity, not from the request name or `Source`: 20 Mixing Ratio
  requests on one species (one per source) stopped at "Case 1 started" with "FATAL ERROR: The
  Output Group: cardiff has two nonunique variable names, name: INERT_CH4_00_MIXING_RATIO". The
  same input on route D read and checked fine.
- The field-request column is `BL Average`; `BL Average?` gives a "has not been recognised"
  warning and is ignored.
