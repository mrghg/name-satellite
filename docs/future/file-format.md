# Future method: footprint file format (draft)

One netCDF-4 file per month, written by `name_satellite.future.processing`
(`<SITE>_<PRODUCT>_<YYYYMM>_future.nc`), with the particle ends in a second file beside it
("Particle ends" below). A file holding only some of the month's days has `_subset-<days>` in its
name. Code: `src/name_satellite/future/`; see `scoping.md` for the method.
Everything here is a draft for the group to test in the inversion code.

## Grids

Three output levels, each a cut-out of a **global** grid with origin (−180°, −90°):

| Level | Cell | Extent | Stored as |
|---|---|---|---|
| fine | 0.1° | ±5° around the sounding's release, snapped outward to the 2.5° lines | 125 × 125 block + offset + shape |
| medium | 0.5° | ±25° around the release, snapped outward to the 2.5° lines | 105 × 105 block + offset + shape |
| coarse | 2.5° | the globe (72 × 144) | the grid itself |

A block's cell `[j, i]` is the global cell `[offset[0] + j, offset[1] + i]` of its level, for
`j < shape[0]`, `i < shape[1]`; the rest of the block is zero padding, **not** zero sensitivity.
Because the boxes are snapped to 2.5° lines, every coarse cell is either wholly inside a finer box
or wholly outside it, and finer cells sum into coarser ones, but only approximately, as NAME
converts to mixing ratio cell by cell. In January 2013 (1,269 soundings), a 0.1° box summed agreed
with the 0.5° cells it fills to within 0.2% for 90% of soundings (at most 0.7%); a 0.5° box
summed agreed with the 2.5° cells it fills to within about 1.4% for 90% (at most 9.4%, for
soundings over the Andes). See the check in `notebooks/future_footprints.ipynb`.

## Variables (dimension `sounding_id` first)

| Variable | Dimensions | Units | Meaning |
|---|---|---|---|
| `srr_fine` | sounding, fine_y, fine_x | (mol/mol)/(mol m⁻² s⁻¹) | column footprint on the 0.1° block |
| `fine_offset`, `fine_shape` | sounding, yx | 1 | global 0.1° index (lat, lon) of the block's first cell; cells in the box |
| `srr_medium` | sounding, medium_y, medium_x | (mol/mol)/(mol m⁻² s⁻¹) | column footprint on the 0.5° block |
| `medium_offset`, `medium_shape` | sounding, yx | 1 | as for fine, on the global 0.5° grid |
| `srr_coarse` | sounding, coarse_lat, coarse_lon | (mol/mol)/(mol m⁻² s⁻¹) | column footprint on the global 2.5° grid |
| `end_positions` | sounding, end_height, coarse_lat, coarse_lon | 1 | where the particles were at the end of the back-run: column-weighted fraction per 2.5° × 1 km bin (0–20 km agl); the last height = left through the 20 km top. Sums to the sounding's column weight |
| `end_time` | sounding | time | when particles reached the maximum travel time (240 h before the release) |
| `top_exit_mean_age` | sounding | hours | mean travel time of the particles that left through the top |
| `column_weight` | sounding, release_level | 1 | pressure weight × averaging kernel of each modelled level |
| `time`, `lat`, `lon` | sounding | | the sounding (from the observation file) |
| `release_group`, `release_lat`, `release_lon`, `release_time` | sounding | | the shared release (D20) |
| `fine_lat_global`, `fine_lon_global`, `medium_lat_global`, `medium_lon_global` | | degrees | cell centres of the global 0.1° and 0.5° grids |

Footprints are the column footprint of each sounding, Σ over modelled levels of column weight ×
the level's footprint (one per sounding, D26). Using them:

- **Enhancement**: Σ over the cells of the inversion's grid of footprint × flux, taking for each flux
  cell the finest level the sounding has there; where that level is coarser than the flux cell,
  spread its value evenly (`scoping.md`, "Using the nested grids in an inversion").
- **Boundary term**: Σ over `end_positions` bins of the fraction × the CH₄ mole fraction of a global
  3D field in that bin at `end_time` (top exits: at the 20 km top, `top_exit_mean_age` hours before
  the release).
- **Reading the file**: `name_satellite.future.footprint_file` opens it (`open_footprints`), places
  one sounding's blocks on the global grids (`sounding_footprint`), sums soundings on any level's
  global grid taking the finest level each has (`finest_footprint`), and tabulates per-sounding
  summaries (`sounding_table`). `notebooks/future_footprints.ipynb` plots a month file.

Storage: float32 rounded to 10 significant bits (BitRound, unbiased, 0.05% relative precision),
zlib 4 + shuffle, one sounding per chunk.

## Checks before a file is written

`future.processing` stops, naming the day, if:

- NAME's error file is missing or not empty, or its particle file is missing;
- a release lacks a particle: the number of end records is compared with the number released
  (exactly for the rates used so far: 1,801 at 30/s, 600 at 10/s, 181 at 3/s, all for 60 s);
- a fate code, end position or travel time is not possible;
- a day that was prepared has no finished run (choose the others with `--days` for a subset file);
- two days were run with different settings, NAME builds or met versions, or share a sounding ID.

Each file is written under a temporary name, read back, compared and then renamed. An existing file
is never overwritten.

## Global attributes

| Attribute | Meaning |
|---|---|
| `file_format_version` | version of this layout (see "Versions") |
| `complete_month`, `days`, `days_without_runs` | whether every day of the month is accounted for; the days in the file; the days with nothing to run, and why |
| `product`, `site`, `max_age_hours`, `deep_convection`, `near_source_hours`, `skew_hours`, `output_grids`, `release_layout`, `release_seconds`, `particles_per_second_by_level` | how the soundings were released and followed |
| `name_executable`, `name_executable_sha256` | the NAME build |
| `met_version`, `random_seed`, `sync_minutes`, `domain_top_m_agl`, `min_bl_depth_m`, `mesoscale_motions`, `surface_layer_depth_m` | the other NAME settings |
| `code_prepared_runs`, `code_wrote_name_input`, `software_commit` | name-satellite commits that prepared the runs, wrote the NAME input and processed the output (`+changes`, `-dirty`: with uncommitted changes) |
| `decisions_applied`, `options` | entries of `docs/decisions.md`; the first day's `future.Options` in full |

The NAME build and settings come from `run_record.json`, written in each run folder when its job
starts. Runs made before 31 Dec 2026 have none, so their files say "not recorded" there.

## Particle ends

`<month>_particle_ends.nc` holds the end record of every particle, so that the background can be
worked out differently (other bins, chemical loss, each top exit at its own time) after the raw NAME
output has been deleted from scratch. Same global attributes. About 9 MB for the largest day of
January 2013 (1.44 million particles).

| Variable | Dimension | Units | Meaning |
|---|---|---|---|
| `release_group`, `release_level`, `release_time` | release | | the release: its group (as in the footprint file), modelled level (from 1) and start |
| `particles_released` | release | 1 | particles released |
| `release_index` | particle | 1 | the particle's release: position along `release`, from 0 |
| `particle_number` | particle | 1 | the particle's number within its release, from 1 |
| `end_lon`, `end_lat` | particle | degrees | where it stopped (to 0.001°) |
| `end_height` | particle | m | height above the model ground (to 1 m) |
| `travel_time` | particle | s | time travelled (to 1 s) |
| `fate_code` | particle | 1 | 8 = left through the top, 16 = reached the maximum travel time, 24 = both |

A sounding's particles are those of its `release_group`; each one from level *j* counts
`column_weight[j] / particles_released` of that release.

## Training footprints

The GATES training runs (D39, `future.training`) keep every release level. One pair of files per date,
written by `name_satellite.future.training_footprints`:

- `<SITE>_<YYYYMMDD>_level_footprints.nc`: the footprints below (about 7 MB for 62 places);
- `<SITE>_<YYYYMMDD>_particle_ends.nc`: as "Particle ends" above (about 10 MB).

The grids, blocks, offsets, units and storage are those of the month files, with two differences:
footprints have a `release_level` dimension, and **boxes may cross the dateline**. Block column `i` is then
the global column `(offset[1] + i) mod n`, with n = 3,600 (fine) or 720 (medium).

| Variable | Dimensions | Units | Meaning |
|---|---|---|---|
| `srr_fine`, `srr_medium`, `srr_coarse` | sounding, release_level, y, x | (mol/mol)/(mol m⁻² s⁻¹) | footprint of each level, **not** weighted |
| `fine_offset`, `fine_shape`, `medium_offset`, `medium_shape` | sounding, yx | 1 | the boxes' place in the global grids |
| `pressure_weight`, `averaging_kernel` | sounding, release_level | 1 | GOSAT's (for kind `land`, those of the nearest GOSAT sounding) |
| `release_pressure`, `release_pressure_thickness` | sounding, release_level | Pa | middle and thickness of each release layer |
| `surface_pressure` | sounding | Pa | NAME's surface pressure at the place |
| `time`, `lat`, `lon`, `release_lat`, `release_lon`, `release_time`, `end_time` | sounding | | as in the month files |
| `role`, `kind`, `region` | sounding | | training, validation or test; gosat, glint or land; region |
| `wind_speed`, `surface_heating`, `terrain_roughness` | sounding | m s⁻¹, K, m | ERA5 values the places were chosen by (surface heating = surface minus air temperature) |

- **Column footprint**: Σ over levels of weight × footprint. For GOSAT, weight = `pressure_weight` ×
  `averaging_kernel`. For another satellite, put its weights on these levels (`release_pressure`).
- **Reading**: `training_footprints.place_footprint(ds, sounding_id, grid)` cuts a block to its box and gives
  its coordinates; longitudes continue past 180° in a box across the dateline.
- **Padding is not zero sensitivity**: mask cells beyond `shape` in training.
- **At mountain edges the grids disagree**: NAME converts to mixing ratio cell by cell, so a box's sum and the
  2.5° cells it covers can differ (up to 29% for single places in the Andes, Tien Shan and Himalaya;
  0.1% over all places).

Writing stops if the run has any problem listed in "Checks before a file is written", or if a date's boxes
together differ by more than 5% from the global grid in the same area.

## Versions

- **training-0.1** (2 Jan 2027): training footprints, first version.

- **0.2** (31 Dec 2026): global attributes and the particle-end file added. Variables as 0.1.
- **0.1**: the January 2013 file; no `file_format_version` attribute.
