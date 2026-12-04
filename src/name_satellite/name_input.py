"""Step 3 of the workflow: write the NAME input file for one day of satellite back-runs.

Where this sits (see docs/workflow.md)
--------------------------------------
    2. plan releases (releases.build_release_plan)  ->  **3. write NAME input**  ->  4. run NAME

The input file is plain text made of "blocks" (``Main Options:``, ``Sources:``, ...). NAME reads
the columns of each block by their heading, so the order of columns doesn't matter. This module
builds each block with one small function, then ``write_name_input`` joins them.

Syntax follows NAME 8.7.1 (the NAME team's 8.7.1 demo templates on the NAME GWS); the scientific
settings follow the legacy satellite runs unless a docs/deviations.md entry says otherwise:

* one source per release (cuboid, Lat-Long × Pa), INERT-TRACER at 1 g/s;
* one output request per source: mixing ratio in the 0-40 m layer, integrated over the whole run,
  on the output grid (one column per source in the fields file);
* particle fate output (where/when each particle stopped), replacing the ACRG-modified NAME's
  particle file;
* the UM global met declarations from the NAME team's 8.7.1 demo files;
* met at each release point (``release_met``, X21), unless ``RunSettings.release_met`` is False.

The file (``<day folder>/input.txt``, written by ``prepare.write_main_input``)
---------------------------------------------------------------------------
Plain text; read it in order. The parts worth checking:

* ``Main Options``: run name, random seed, ``Max # Sources`` (= number of releases), ``Backwards?
  Yes``;
* ``Output Options``: the output folder (``<day folder>/output``);
* ``Horizontal Grids`` ``HGrid1`` (output grid), ``Vertical Grids`` ``ZGrid1`` (0-40 m layer),
  ``Temporal Grids`` ``TGridEndOfRun`` (one output time, the window's earliest end);
* ``Domains``: the dispersion domain (degrees, top in m agl) and the maximum travel time (h);
* ``Sources``: one line per release, named ``SourceID_<n>`` as in ``release_plan.csv`` (start =
  the later time; X, Y, Z = box centre in degrees and Pa; dX, dY, dZ = full sizes; ``#
  Particles`` = particles/s);
* ``Output Requirements - Fields``: ``Req_H1Z1_<n>`` for source ``SourceID_<n>``, in output groups
  ``Fields_grid1``, ``Fields_grid1_2``, ... of at most 2,000 (``fields_output_group``);
* ``Output Requirements - Sets of Particle/Puff Information``: the fate records, output name
  ``Particles``;
* the met declarations (met folder, minimum boundary-layer depth) and the release-met requests
  (output groups ``ReleaseMet_S0001``, ...; one per release group).

NAME writes, in the output folder, ``<group>_C1_T1_<time>.txt`` per fields output group,
``Particles_C1.txt`` and ``ReleaseMet_<S...>_C1.txt`` (read by ``name_output``, ``release_met``
and ``processing``).

What's different from the 2019 legacy input (deliberately):
* The time-integration window covers every release of the day (X18). Legacy anchored a 721 h
  window at the FIRST sounding, which seems to cut off the start of later soundings' trajectories.
  ``integration="legacy_2019"`` reproduces the old window.
"""

import math
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from name_satellite.met import (
    DEMO_UTILITIES,
    NAME_DIR,
    NAME_GWS,
    PARTITION,
    MetVersion,
    reduced_definition_name,
    reduced_definition_text,
)
from name_satellite.release_met import release_met_blocks, release_met_soundings

NAME_TIME_FORMAT = "%d/%m/%Y %H:%M:%S"


@dataclass(frozen=True)
class OutputGrid:
    """Horizontal output grid. ``x_min``/``y_min`` are the centre of the first cell (degrees)."""

    nx: int
    ny: int
    dx: float
    dy: float
    x_min: float
    y_min: float


@dataclass(frozen=True)
class DispersionDomain:
    """Region in which particles are followed; they stop when they leave it (degrees, m agl)."""

    x_min: float
    x_max: float
    y_min: float
    y_max: float
    z_max_m_agl: float = 19000.0  # legacy; new runs use 20,000 m (D21, domains.py)


@dataclass(frozen=True)
class ParticlePositionOutput:
    """Every particle's position on a regular time grid (NAME particle output, file
    ``Positions_C1.txt``).

    ``first_time`` is the grid's T0, ``n_times`` and ``interval_minutes`` its size and spacing.
    In a backwards run NAME counts the grid back from T0 (seen for field output,
    dev/notes/name-behaviour.md), so T0 is the chronologically latest time. ``z_coord`` is the
    vertical coordinate of the output ("m agl" or "Pa").
    """

    first_time: pd.Timestamp
    n_times: int
    interval_minutes: int
    z_coord: str = "m agl"


DEEP_CONVECTION_CHOICES = ("No", "Old", "New")


@dataclass(frozen=True)
class RunSettings:
    """Everything about a day's NAME run apart from the releases themselves.

    Defaults are the legacy satellite settings (2013 GOSAT-BRAZIL run) unless noted.
    """

    run_name: str
    output_folder: str
    grid: OutputGrid
    domain: DispersionDomain
    met_version: MetVersion
    met_folder: str  # where met files are restored to (scratch)
    # UKV nested inside the global met (D32): its ``met.UKV_VERSIONS`` entry and met folder, or
    # None for global met only (the satellite runs).
    nested_met_version: MetVersion | None = None
    nested_met_folder: str | None = None
    # Global partitions to keep (D32: NAME's limit of met definitions), or None for all. The
    # reduced definition file is written beside the input (``write_met_definition``).
    global_partitions: tuple[int, ...] | None = None
    max_age_hours: int = 720  # 30 days
    sync_minutes: int = 6
    max_particles: int = 7_000_000
    # NAME counts internal fields too (e.g. air density for mixing ratio, time integration), so
    # this must be well above the number of requests. Legacy value.
    max_field_requirements: int = 20_000
    # One output group for the footprints plus one per sounding for the release-point met
    # (release_met.py); NAME's default is 100.
    max_field_output_groups: int = 1000
    threads: int = 1
    random_seed: str = "Fixed"  # legacy used "Random (Parallel)"; "Fixed" makes runs repeatable
    min_bl_depth_m: float = 40.0  # legacy; the NAME demo declarations use 100 m
    # Maximum boundary-layer depth (m). None keeps the value in the NAME team's met declarations
    # (4,000 m), as legacy. The GLIDE reference runs set 4,500 m (glide_runs/spec.py).
    max_bl_depth_m: float | None = None
    # NAME's deep convection scheme: "No", "Old" or "New" (NAME documentation B01). Legacy and
    # the satellite runs use "No"; NAME's user guide recommends "New" for global met (A01
    # §1.7.6), and the GLIDE reference runs use it (docs/decisions.md, deferred option (c)).
    deep_convection: str = "No"
    # NAME's unresolved mesoscale motions ("meander"); its settings come with the met definition.
    mesoscale_motions: bool = True
    # Optional particle positions on a regular time grid (ParticlePositionOutput), e.g. for the
    # GLIDE single-release runs. None (the satellite runs) writes no position output.
    particle_positions: "ParticlePositionOutput | None" = None
    surface_layer_depth_m: float = 40.0  # footprint layer 0-40 m (legacy ZGrid1)
    fate_z_coord: str = "m agl"  # legacy and D24 (boundary bins in m agl)
    # Add NAME's met columns (incl. Pressure, Pa) to each fate record. Added for D14 (pressure
    # bins); since D24 (heights m agl) nothing uses the pressure. prepare.py still sets it True.
    fate_met: bool = False
    integration: str = "all_releases"  # or "legacy_2019" (X18)
    # Request met at the release points in this run (release_met.py). Legacy used a separate run.
    release_met: bool = True
    use_timers: bool = True  # NAME prints a summary of time spent in each part of the run
    topography_folder: str = str(NAME_GWS / "data" / "UMTopogData")
    met_restore_script: str = str(DEMO_UTILITIES / "MetRestore_JASMIN.sh")
    name_dir: str = str(NAME_DIR)


# ---------------------------------------------------------------------------------------------
# Timing
# ---------------------------------------------------------------------------------------------


def run_timing(plan, settings):
    """Key times of a day's run.

    In a backwards run, time runs from the latest release back to the earliest time any particle
    can reach. NAME integrates each field over one window ending ("end" in run time, i.e.
    chronologically earliest) at ``window_start``.

    Returns:
        dict with ``window_start`` (chronologically earliest time of the window, = earliest release
        end − max age), ``window_hours`` (length of the integration window, whole hours), and
        ``max_travel_hours`` (particles are stopped after this travel time).
    """
    earliest_end = plan["release_end"].min()
    latest_start = plan["release_start"].max()
    window_start = earliest_end - pd.Timedelta(hours=settings.max_age_hours)
    if settings.integration == "all_releases":
        # Cover from window_start up to the latest release start, rounded up to whole hours.
        span = (latest_start - window_start) / pd.Timedelta(hours=1)
        window_hours = math.ceil(span)
        max_travel_hours = settings.max_age_hours
    elif settings.integration == "legacy_2019":
        # Legacy (2019 runs): max age + 1 h from the first sounding, whatever the day's span (X18).
        window_hours = settings.max_age_hours + 1
        max_travel_hours = settings.max_age_hours + 1
    else:
        raise ValueError(f"Unknown integration option {settings.integration!r}")
    return {
        "window_start": window_start,
        "window_hours": window_hours,
        "max_travel_hours": max_travel_hours,
    }


# ---------------------------------------------------------------------------------------------
# Blocks
# ---------------------------------------------------------------------------------------------


def main_options_block(settings, n_sources, n_species=None):
    """``Main Options``; with ``n_species`` (column species, D33) also ``Max # Species``."""
    if n_species is None:
        return (
            "Main Options:\n"
            "Absolute or Relative Time?, Fixed Met?, Flat Earth?, Run Name, Random Seed, "
            "Max # Sources, Max # Field Reqs, Max # Field Output Groups, Backwards?\n"
            f"Absolute, No, No, {settings.run_name}, {settings.random_seed}, {n_sources}, "
            f"{settings.max_field_requirements}, {settings.max_field_output_groups}, Yes\n"
        )
    return (
        "Main Options:\n"
        "Absolute or Relative Time?, Fixed Met?, Flat Earth?, Run Name, Random Seed, "
        "Max # Species, Max # Sources, Max # Field Reqs, Max # Field Output Groups, Backwards?\n"
        f"Absolute, No, No, {settings.run_name}, {settings.random_seed}, {n_species}, "
        f"{n_sources}, {settings.max_field_requirements}, {settings.max_field_output_groups}, "
        "Yes\n"
    )


def restart_and_cases_block():
    # Required by NAME even when unused: no restart files, a single case (no ensembles). Copied
    # from the NAME team's 8.7.1 demo template. NAME needs the trailing commas: a line whose last
    # item is blank must end with a comma.
    return (
        "Restart File Options:\n"
        "# Cases Between Writes, Time Between Writes, Delete Old Files?, Write On Suspend?,\n"
        ", , , ,\n"
        "\n"
        "Multiple Case Options:\n"
        "Dispersion Options Ensemble Size, Met Ensemble Size,\n"
        "1, 1,\n"
    )


def openmp_block(settings):
    # "Threads" applies to every parallel loop (particles, particle update, output processing).
    # "Output Group Threads" parallelises over output groups; kept at 1, as the NAME demo. The job
    # must provide the same number of CPUs and OMP_NUM_THREADS (lotus.py).
    use = "Yes" if settings.threads > 1 else "No"
    return (
        "OpenMP Options:\n"
        "Use OpenMP?, Threads, Output Group Threads\n"
        f"{use}, {settings.threads}, 1\n"
    )


def timer_block(settings):
    use = "Yes" if settings.use_timers else "No"
    return f"Timer Options:\nUse Timers?, Summary Only?\n{use}, Yes\n"


def met_description(settings):
    """The run's met for file attributes, e.g. "UMG_Mk11PT", or with UKV (D32)
    "UM1p5km_Mk4PT nested in UMG_Mk11PT (partitions 2, 5, 6, 9)"."""
    text = settings.met_version.name
    if settings.global_partitions is not None:
        text += f" (partitions {', '.join(str(p) for p in settings.global_partitions)})"
    if settings.nested_met_version is not None:
        text = f"{settings.nested_met_version.name} nested in {text}"
    return text


def global_definition_path(settings):
    """The global met definition file the run reads: NAME's own, or the reduced one written
    beside the input (``settings.global_partitions``, D32)."""
    if settings.global_partitions is None:
        return (
            Path(settings.name_dir) / "Resources" / "Defns" / settings.met_version.definition_file
        )
    name = reduced_definition_name(settings.met_version, settings.global_partitions)
    return Path(settings.output_folder).parent / name


def write_met_definition(settings):
    """Write the reduced global met definition beside the input, if the run uses one (D32).

    Derived from NAME's own file in ``settings.name_dir`` (only on scratch, with the run).
    Returns its path, or None.
    """
    if settings.global_partitions is None:
        return None
    source = Path(settings.name_dir) / "Resources" / "Defns" / settings.met_version.definition_file
    path = global_definition_path(settings)
    path.write_text(reduced_definition_text(source, settings.global_partitions))
    return path


def files_and_coordinates_block(settings):
    defns = Path(settings.name_dir) / "Resources" / "Defns"
    definitions = [global_definition_path(settings)]
    if settings.nested_met_version is not None:
        definitions.insert(0, defns / settings.nested_met_version.definition_file)
    files = "".join(f"{definition}\n" for definition in definitions)
    return (
        "Output Options:\n"
        "Folder\n"
        f"{settings.output_folder}\n"
        "\n"
        "Input Files:\n"
        "File names\n"
        f"{files}"
        "\n"
        "Horizontal Coordinate Systems:\n"
        "Name\n"
        "Lat-Long\n"
        "\n"
        "Vertical Coordinate Systems:\n"
        "Name\n"
        "m agl\n"
        "m asl\n"
        "Pa\n"
    )


def grids_block(settings, timing):
    g = settings.grid
    layer = settings.surface_layer_depth_m
    t0 = timing["window_start"].strftime(NAME_TIME_FORMAT)
    return (
        "Horizontal Grids:\n"
        "Name, H-Coord, nX, nY, dX, dY, X Min, Y Min\n"
        f"HGrid1, Lat-Long, {g.nx}, {g.ny}, {g.dx}, {g.dy}, {g.x_min}, {g.y_min}\n"
        "\n"
        "Vertical Grids:\n"
        "Name, Z-Coord, nZ, Z0, dZ\n"
        # One layer from the ground to `layer` m: centre layer/2, thickness `layer`.
        f"ZGrid1, m agl, 1, {layer / 2}, {layer}\n"
        "\n"
        "Temporal Grids:\n"
        "Name, nt, dt, t0\n"
        # A single output time at the chronologically earliest end of the window.
        f"TGridEndOfRun, 1, 01:00, {t0}\n"
    )


def domain_block(settings, timing):
    d = settings.domain
    return (
        "Domains:\n"
        "Name, H Unbounded?, H-Coord, X Min, X Max, Y Min, Y Max, Z Unbounded?, Z-Coord, Z Max, "
        "T Unbounded?, Start Time, End Time, Max Travel Time\n"
        f"Dispersion Domain, No, Lat-Long, {d.x_min}, {d.x_max}, {d.y_min}, {d.y_max}, No, m agl, "
        f"{d.z_max_m_agl}, Yes, , , {timing['max_travel_hours']}:00\n"
    )


def species_block(names=("INERT-TRACER",)):
    # Molecular weight 1 g/mol and a release of 1 g/s: mixing ratio output then converts to a
    # footprint without any molar-mass factor (footprints.footprint_from_mixing_ratio). Column
    # species (D33) are the same inert tracer, one per sounding and gas.
    lines = ["Species:",
             "Name, Category, Half Life, UV Loss Rate, Surface Resistance, Deposition Velocity, "
             "Molecular Weight, Material Unit"]  # fmt: skip
    lines += [f"{name}, INERT, Stable, 0.00E+00, , 0.0, 1.0, g" for name in names]
    lines += ["", "Species Uses:", "Species, On Particles?, On Fields?, Advect Field?"]
    lines += [f"{name}, Yes, No, No" for name in names]
    return "\n".join(lines) + "\n"


def dispersion_options_block(settings):
    if settings.deep_convection not in DEEP_CONVECTION_CHOICES:
        raise ValueError(
            f"Deep convection must be one of {DEEP_CONVECTION_CHOICES}, "
            f"not {settings.deep_convection!r}"
        )
    mesoscale = "Yes" if settings.mesoscale_motions else "No"
    return (
        "Sets of Dispersion Options:\n"
        "Max # Particles, Max # Full Particles, Velocity Memory Time, "
        "Mesoscale Velocity Memory Time, Inhomogeneous Time, Skew Time, Sync Time, DeltaOpt, "
        "Time of Fixed Met, Computational Domain, Deep Convection?, Radioactive Decay?, "
        "Agent Decay?, Dry Deposition?, Wet Deposition?, Turbulence?, Mesoscale Motions?, "
        "Chemistry?\n"
        f"{settings.max_particles}, 2, 00:00, 00:00, 00:00, 00:00, 00:{settings.sync_minutes:02d}, "
        f"1, , Dispersion Domain, {settings.deep_convection}, No, No, No, No, Yes, {mesoscale}, "
        "No\n"
    )


def particle_output_block(settings):
    """The fate records, and (optionally) particle positions on a time grid."""
    if settings.particle_positions is None:
        return particle_fate_block(settings)
    # Both requests in one block, so the header gains a T-Grid column (blank for the fates).
    met = "Yes" if settings.fate_met else "No"
    p = settings.particle_positions
    t0 = p.first_time.strftime(NAME_TIME_FORMAT)
    dt = f"{p.interval_minutes // 60:02d}:{p.interval_minutes % 60:02d}"
    return (
        "Temporal Grids:\n"
        "Name, nt, dt, t0\n"
        f"TGridPositions, {p.n_times}, {dt}, {t0}\n"
        "\n"
        "Output Requirements - Sets of Particle/Puff Information:\n"
        "Output Name, Particles?, Puffs?, Fate Info?, Met?, Mass?, Plume Rise?, "
        "Dispersion Scheme?, Puff Family?, H-Coord, Z-Coord, T-Grid, Sync?, Output Route\n"
        f"Particles, Yes, No, Yes, {met}, No, No, No, No, Lat-Long, {settings.fate_z_coord}, , "
        "Yes, D\n"
        f"Positions, Yes, No, No, No, No, No, No, No, Lat-Long, {p.z_coord}, TGridPositions, "
        "Yes, D\n"
    )


def particle_fate_block(settings):
    # One line per particle when it stops (left the domain, or reached the maximum travel time):
    # source number, travel time and position (dev/notes/name-behaviour.md; the patched NAME adds
    # particle index and fate code, X20); with fate_met, also the met at that point
    # (U/V/W Ambient ... Pressure ...). Output name "Particles": file Particles_C1.txt.
    met = "Yes" if settings.fate_met else "No"
    return (
        "Output Requirements - Sets of Particle/Puff Information:\n"
        "Output Name, Particles?, Puffs?, Fate Info?, Met?, Mass?, Plume Rise?, "
        "Dispersion Scheme?, Puff Family?, H-Coord, Z-Coord, Sync?, Output Route\n"
        f"Particles, Yes, No, Yes, {met}, No, No, No, No, Lat-Long, {settings.fate_z_coord}, "
        "Yes, D\n"
    )


# NAME writes each output group's fields side by side, one column per field request, and stops
# with "too long an output line required for output group" if the line is too long - but only
# when it first writes, i.e. at the END of the run. 2,720 columns in one group failed after 8 h
# (stage 2 batch); 2,000 per group works (dev/notes/name-behaviour.md).
MAX_FIELD_COLUMNS_PER_GROUP = 2000
FIELDS_GROUP = "Fields_grid1"


def fields_output_group(index):
    """Output group of the release at 0-based position ``index`` in the plan.

    The first MAX_FIELD_COLUMNS_PER_GROUP releases go to "Fields_grid1" (the legacy name), the next
    to "Fields_grid1_2", and so on. NAME writes one fields file per group
    (``<group>_C1_T1_<time>.txt``); ``name_output.read_fields_folder`` reads them all.
    """
    group = index // MAX_FIELD_COLUMNS_PER_GROUP + 1
    return FIELDS_GROUP if group == 1 else f"{FIELDS_GROUP}_{group}"


def source_vertical(release):
    """Vertical coordinate, centre and full depth of one release.

    Satellite plans give ``z_pa``/``dz_pa`` (Pa). Other plans (the GLIDE reference runs) give
    ``z_coord`` ("Pa" or "m agl"), ``z`` and ``dz`` in that coordinate. Returns (z_coord, z, dz).
    """
    if hasattr(release, "z_coord"):
        if release.z_coord not in ("Pa", "m agl"):
            raise ValueError(f"Unknown vertical coordinate {release.z_coord!r}")
        return release.z_coord, float(release.z), float(release.dz)
    return "Pa", release.z_pa, release.dz_pa


def particle_rate(per_second):
    """NAME's ``# Particles`` rate for ``per_second`` particles/s, as a whole number per second,
    minute or hour (NAME accepts ``N/sec``, ``N/min``, ``N/hr``), e.g. 30 -> "30/sec",
    0.5 -> "30/min".

    Raises:
        ValueError if no whole number per hour gives the rate.
    """
    for factor, unit in ((1, "sec"), (60, "min"), (3600, "hr")):
        count = per_second * factor
        if abs(count - round(count)) < 1e-9 and round(count) > 0:
            return f"{round(count)}/{unit}"
    raise ValueError(f"Particle rate {per_second}/s is not a whole number per hour")


def sources_and_requests_block(plan, settings, timing):
    """One cuboid source and one integrated mixing-ratio field request per release.

    Field requests are split into output groups of at most MAX_FIELD_COLUMNS_PER_GROUP releases
    (see ``fields_output_group``).
    """
    n_steps = timing["window_hours"] * 60 // settings.sync_minutes
    lines = [
        "Sources:",
        "Name, Start Time, Stop Time, # Particles, Source Strength, Shape, H-Coord, Z-Coord, "
        "Set of Locations, Location, dH-Metres?, dZ-Metres?, X, Y, Z, dX, dY, dZ, Angle, "
        "Top Hat, Plume Rise?, Temperature, Volume Flow Rate, Max Age, No Reflect?",
    ]
    for release in plan.itertuples():
        z_coord, z, dz = source_vertical(release)
        # dZ in metres for m agl sources (as the group's site template); in Pa otherwise.
        dz_metres = "Yes" if z_coord == "m agl" else "No"
        # Backwards run: the source "starts" at the later time and "stops" at the earlier one.
        lines.append(
            f"{release.source_name}, {release.release_start.strftime(NAME_TIME_FORMAT)}, "
            f"{release.release_end.strftime(NAME_TIME_FORMAT)}, "
            f"{particle_rate(release.particles_per_second)}, INERT-TRACER 1.0 g/s, Cuboid, "
            "Lat-Long, "
            f"{z_coord}, , , No, {dz_metres}, {release.lon!r}, {release.lat!r}, {z!r}, "
            f"{release.dlon!r}, {release.dlat!r}, {dz!r}, 0.0, Yes, No, 0.0, 0.0, infinity, Yes"
        )
    lines += [
        "",
        "Output Requirements - Fields:",
        "Name, Quantity, Species, Source, H-Grid, Z-Grid, T-Grid, BL Average, T Av Or Int, "
        "Av Time, # Av Times, Sync?, Output Route, Across, Separate File, Output Format, "
        "Output Group",
    ]
    for index, release in enumerate(plan.itertuples()):
        number = release.source_name.removeprefix("SourceID_")
        lines.append(
            f"Req_H1Z1_{number}, Mixing Ratio, INERT-TRACER, {release.source_name}, HGrid1, "
            f"ZGrid1, TGridEndOfRun, No, Int, {timing['window_hours']}:00, {n_steps}, No, D, TZ, "
            f"T, IA, {fields_output_group(index)}"
        )
    return "\n".join(lines) + "\n"


def _filled_declarations(version, met_folder, settings):
    """The NAME team's 8.7.1 demo declarations of one met version, placeholders filled in."""
    path = DEMO_UTILITIES / "MetDeclarations" / version.declaration_file
    text = (
        path.read_text()
        .replace("%MetRestoreScript%", settings.met_restore_script)
        .replace("%MetDir%", met_folder)
        .replace("%TopogDir%", settings.topography_folder)
    )
    if "%" in text:
        raise ValueError(f"Unfilled placeholder left in {path.name}")
    return text


def _declaration_blocks(text):
    """Split declarations into (comment lines, {block title: (column line, rows)}), in order.

    Blocks are separated by blank lines; a block is a title line ending in ":" (e.g. "Flow Order:
    Update"), a column line, then rows.
    """
    comments, blocks = [], {}
    for chunk in text.strip().split("\n\n"):
        lines = [line for line in chunk.splitlines() if line.strip()]
        if not lines:
            continue
        if all(line.startswith("!") for line in lines):
            comments += lines
            continue
        title = lines[0].strip()
        if not title.endswith(":") and not title.startswith("Flow Order:"):
            raise ValueError(f"Unexpected met declaration block {title!r}")
        blocks[title] = (lines[1], lines[2:])
    return comments, blocks


def _columns(line):
    return [cell.strip() for cell in line.split(",")]


def _keep_partitions(text, partitions):
    """Declarations without the rows (met and flow instances, flow orders) of other partitions."""
    kept = []
    for line in text.splitlines():
        tags = {int(n) for n in PARTITION.findall(line)}
        if tags and not tags <= set(partitions):
            continue
        kept.append(line)
    return "\n".join(kept) + "\n"


def nest_declarations(inner, outer):
    """Declarations that use ``inner`` met (e.g. UKV) where it covers a particle, else ``outer``.

    Every block of the two declarations is merged row by row, the inner rows first: NAME takes
    the first flow in each "Flow Order" that covers a point (NAME documentation A01: nested met;
    the NAME team's demo ``Use_UM1p5km_Mk4_L57PT_UMG_Mk11_L59PT2.txt`` is built the same way,
    with one global partition). "Flow Attributes" is the same in both and kept once.

    Raises:
        ValueError if the two have different blocks or columns, or a name is used in both.
    """
    inner_comments, inner_blocks = _declaration_blocks(inner)
    outer_comments, outer_blocks = _declaration_blocks(outer)
    if list(inner_blocks) != list(outer_blocks):
        raise ValueError("The met declarations have different blocks")
    out = [*inner_comments, *outer_comments, ""]
    for title, (columns, outer_rows) in outer_blocks.items():
        inner_columns, inner_rows = inner_blocks[title]
        if _columns(inner_columns) != _columns(columns):
            raise ValueError(f"Different columns in {title!r}")
        if title == "Flow Attributes:":
            if [_columns(r) for r in inner_rows] != [_columns(r) for r in outer_rows]:
                raise ValueError("Different flow attributes")
            rows = outer_rows
        else:
            rows = inner_rows + outer_rows
            if not title.startswith("Flow Order:"):
                names = [_columns(r)[0] for r in rows]
                if len(set(names)) != len(names):
                    raise ValueError(f"A name is used in both declarations ({title!r})")
        out += [title, columns, *rows, ""]
    return "\n".join(out)


# Species particles can carry in NAME 8.7.1 (D33; not yet reached): soundings x gases per run.
MAX_SPECIES_PER_RUN = 216


def column_sources_and_requests_block(plan, weights, species, settings, timing):
    """Sources and field requests with one species per sounding and gas (D33).

    Each release emits, for every sounding of its release group and every gas, that sounding's
    species at its weight for the release's level (g/s, i.e. mol/s at molecular weight 1). A
    species' field is then Σ_j weight_j x (level j's field at 1 g/s): the column footprint once
    converted (``footprints.footprint_from_mixing_ratio``), as the per-release fields combined
    with the same weights (``processing``), but from one field request per species instead of one
    per release. Requests are by species, not restricted to a source, in output groups of at most
    MAX_FIELD_COLUMNS_PER_GROUP.

    Args:
        plan: release plan (``releases.build_release_plan``).
        weights: ``releases.column_weights_table`` for the plan's release groups.
        species: ``releases.column_species`` (sounding_id, gas, species).
        settings, timing: as ``sources_and_requests_block``.
    """
    name_of = species.set_index(["sounding_id", "gas"])["species"]
    weight = weights.set_index(["release_group", "level_number"])
    per_release = {key: rows for key, rows in weight.groupby(level=[0, 1], sort=False)}
    n_columns = max(len(rows) for rows in per_release.values())
    lines = [
        "Sources:",
        "Name, Start Time, Stop Time, # Particles, "
        + ", ".join(["Source Strength"] * n_columns)
        + ", Shape, H-Coord, Z-Coord, Set of Locations, Location, dH-Metres?, dZ-Metres?, X, Y, "
        "Z, dX, dY, dZ, Angle, Top Hat, Plume Rise?, Temperature, Volume Flow Rate, Max Age, "
        "No Reflect?",
    ]
    for release in plan.itertuples():
        rows = per_release[(release.release_group, release.level_number)]
        strengths = [f"{name_of[(s, g)]} {w:.6e} g/s"
                     for s, g, w in zip(rows["sounding_id"], rows["gas"], rows["weight"],
                                        strict=True)]  # fmt: skip
        strengths += [""] * (n_columns - len(strengths))
        z_coord, z, dz = source_vertical(release)
        dz_metres = "Yes" if z_coord == "m agl" else "No"
        # Backwards run: the source "starts" at the later time and "stops" at the earlier one.
        lines.append(
            f"{release.source_name}, {release.release_start.strftime(NAME_TIME_FORMAT)}, "
            f"{release.release_end.strftime(NAME_TIME_FORMAT)}, "
            f"{particle_rate(release.particles_per_second)}, {', '.join(strengths)}, Cuboid, "
            f"Lat-Long, {z_coord}, , , No, {dz_metres}, {release.lon!r}, {release.lat!r}, {z!r}, "
            f"{release.dlon!r}, {release.dlat!r}, {dz!r}, 0.0, Yes, No, 0.0, 0.0, infinity, Yes"
        )
    n_steps = timing["window_hours"] * 60 // settings.sync_minutes
    lines += [
        "",
        "Output Requirements - Fields:",
        "Name, Quantity, Species, Source, H-Grid, Z-Grid, T-Grid, BL Average, T Av Or Int, "
        "Av Time, # Av Times, Sync?, Output Route, Across, Separate File, Output Format, "
        "Output Group",
    ]
    for index, name in enumerate(species["species"]):
        lines.append(
            f"Req_H1Z1_{name}, Mixing Ratio, {name}, , HGrid1, ZGrid1, TGridEndOfRun, No, Int, "
            f"{timing['window_hours']}:00, {n_steps}, No, D, TZ, T, IA, "
            f"{fields_output_group(index)}"
        )
    return "\n".join(lines) + "\n"


def met_declarations_block(settings):
    """The NAME team's 8.7.1 met declarations for this run's met, filled in for this run.

    Global met: the demo file of the met version. With ``settings.nested_met_version`` (UKV,
    D32): its demo declarations nested inside the global ones (``nest_declarations``). The demo
    files have placeholders %MetRestoreScript%, %MetDir% and %TopogDir%. The minimum
    boundary-layer depth (first number in each "NWP Met Module Instances" row) is set to
    ``settings.min_bl_depth_m`` (legacy 40 m; demo 100 m), and the maximum (second number) to
    ``settings.max_bl_depth_m`` if given (otherwise the demo's 4,000 m is kept).
    """
    path = DEMO_UTILITIES / "MetDeclarations" / settings.met_version.declaration_file
    text = _filled_declarations(settings.met_version, settings.met_folder, settings)
    if settings.global_partitions is not None:
        text = _keep_partitions(text, settings.global_partitions)
    if settings.nested_met_version is not None:
        inner = _filled_declarations(
            settings.nested_met_version, settings.nested_met_folder, settings
        )
        text = nest_declarations(inner, text)

    lines = text.splitlines()
    in_met_instances = False
    for i, line in enumerate(lines):
        if line.startswith("NWP Met Module Instances:"):
            in_met_instances = True
            continue
        if in_met_instances:
            if not line.strip():
                in_met_instances = False
            elif line.startswith("Name,"):
                # Fail loudly if the demo file's columns ever move.
                header = [cell.strip() for cell in line.split(",")]
                if header[1:3] != ["Min B L Depth", "Max B L Depth"]:
                    raise ValueError(f"Unexpected met module columns in {path.name}: {header}")
            else:
                cells = line.split(",")
                cells[1] = f" {settings.min_bl_depth_m}"
                if settings.max_bl_depth_m is not None:
                    cells[2] = f" {settings.max_bl_depth_m}"
                lines[i] = ",".join(cells)
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------------------------
# The whole file
# ---------------------------------------------------------------------------------------------


def name_input_text(plan, settings, weights=None, species=None):
    """Text of the NAME input file for one day's release plan.

    Args:
        plan: release plan (``releases.build_release_plan``), one row per NAME source.
        settings: ``RunSettings``.
        weights, species: for column species (D33; ``releases.column_weights_table`` and
            ``releases.column_species``); None for one field request per release.

    Raises:
        ValueError for an unknown ``settings.integration``, a placeholder left unfilled in the
        met declarations, or more release groups than release met allows
        (``release_met.MAX_SOUNDINGS``).
    """
    timing = run_timing(plan, settings)
    if (weights is None) != (species is None):
        raise ValueError("Column species need both weights and species names")
    if species is None:
        names = ("INERT-TRACER",)
        sources = sources_and_requests_block(plan, settings, timing)
    else:
        if len(species) > MAX_SPECIES_PER_RUN:
            raise ValueError(f"{len(species)} column species in one run; particles can carry at "
                             f"most {MAX_SPECIES_PER_RUN}")  # fmt: skip
        names = tuple(species["species"])
        sources = column_sources_and_requests_block(plan, weights, species, settings, timing)
    blocks = [
        "! NAME input file written by name_satellite (https://github.com/mrghg/name-satellite)\n",
        main_options_block(settings, len(plan), None if species is None else len(species)),
        restart_and_cases_block(),
        openmp_block(settings),
        timer_block(settings),
        files_and_coordinates_block(settings),
        grids_block(settings, timing),
        domain_block(settings, timing),
        species_block(names),
        dispersion_options_block(settings),
        particle_output_block(settings),
        sources,
        met_declarations_block(settings),
    ]
    if settings.release_met:
        soundings = release_met_soundings(plan)
        blocks.append(release_met_blocks(soundings, settings.grid.dx, settings.grid.dy))
    return "\n".join(blocks)


def write_name_input(path, plan, settings, weights=None, species=None):
    """Write the NAME input file (``name_input_text``) to ``path``; returns the path."""
    path = Path(path)
    write_met_definition(settings)
    path.write_text(name_input_text(plan, settings, weights, species))
    return path
