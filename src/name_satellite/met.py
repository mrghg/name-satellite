"""Which Met Office global (UM) met data a NAME run uses, and whether it is all in the archive.

Where this sits (see docs/workflow.md)
--------------------------------------
    2. plan releases  ->  **choose met**  ->  3. write NAME inputs

A back-run of one day needs met from (earliest release - maximum particle age) to the latest
release. The UM global model is archived in "versions" (Mk6 ... Mk12); a run must use one version
throughout (the legacy scripts shortened the run near changeovers, docs/deviations.md X2).

Changeovers (D25): a run uses the version in use on its LAST day of met. If its back-run reaches
before that version's official first day, the run still uses it, as long as the archive holds that
version from the run's first day (``archive_first_day``: each newer version's archive starts 19-50
days before its official date). So a 30-day back-run never mixes versions and is never shortened,
except for days 29 Apr - 11 May 2013, whose back-runs reach before the Mk7 archive starts
(2013-04-11): those are refused.

The version dates below are those of the NAME team's own 8.7.1 demo scripts
(``~/name/examples/DemoScripts_v8_7_1/AirHistoryBackRuns/BackRuns_OneSite_ByDay.sh``), NOT the
legacy ACRG dates (which stopped at Mk10, X1). File names come from NAME's met definition files,
so the archive check uses exactly the files NAME will ask for.

Used by: ``prepare.run_settings`` (which version), ``met_restore`` (run as the month's restore
job: ``required_met_files`` + ``restore_met_files``) and ``name_input`` (the met definition and
declarations of the version). Files: reads the met definition file of the NAME installation and
the UM archive (``MET_ARCHIVE``, read only); writes the restored met files into a met folder
(``prepare.MET_ROOT/<version>``, e.g. ``.../name-satellite/met/UMG_Mk6PT/``), shared by every run
that uses that version. Paths of the NAME installations: ``NAME_DIR`` (stock 8.7.1) and
``PATCHED_NAME_DIR`` (X20).
"""

import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

NAME_GWS = Path("/gws/ssde/j25a/name")
NAME_DIR = NAME_GWS / "code" / "NAME-8.7.1"
# ACRG-patched copy of NAME 8.7.1 (X20, open question 3; decided 2026-11-10): its fate records also
# give each particle's per-source index and a fate code (dev/notes/name-behaviour.md). The copy
# is NOT in this repository (Met Office licence) and is readable only by the gws_name group.
# Since D38 this is the faster build, which gives the same results. Runs before 31 Dec 2026 used
# NAME-8.7.1-fateid, kept unchanged beside it.
PATCHED_NAME_DIR = Path("/gws/ssde/j25b/acrg/mattrigby/NAME-8.7.1-fateid-fast")
MET_ARCHIVE = NAME_GWS / "met_archive"
DEMO_UTILITIES = NAME_GWS / "examples" / "DemoScripts_v8_7_1" / "CommonUtilities"


@dataclass(frozen=True)
class MetVersion:
    """One UM global met version, as used by the NAME 8.7.1 demo scripts."""

    name: str  # e.g. "UMG_Mk6PT"
    first_day: str  # first and last day this version is used for (inclusive), YYYY-MM-DD
    last_day: str | None  # None = still current
    # First day from which the archive holds every file of this version (including the time step
    # before midnight that NAME interpolates from), found by listing the archive on 2026-11-13
    # and checked by tests/test_name_input.py. Earlier than first_day for Mk7 onwards (D25).
    archive_first_day: str
    definition_file: str  # in NAME's Resources/Defns
    declaration_file: str  # in the demo CommonUtilities/MetDeclarations
    archive_folder: str  # under met_archive
    # The archive keeps each partition in its own folder (``PT<n>/``): the UKV archive.
    partition_folders: bool = False


MET_VERSIONS = (
    MetVersion("UMG_Mk6PT", "2010-03-09", "2013-04-29", "2010-03-09",
               "MetDefnUMG_Mk6_L59PTpp.txt",
               "Use_UMG_Mk6_L59PTpp.txt", "Global/UMG_Mk6PT"),
    MetVersion("UMG_Mk7PT", "2013-04-30", "2014-07-14", "2013-04-11",
               "MetDefnUMG_Mk7_L59PTpp.txt",
               "Use_UMG_Mk7_L59PTpp.txt", "Global/UMG_Mk7PT"),
    MetVersion("UMG_Mk8PT", "2014-07-15", "2015-08-24", "2014-06-13",
               "MetDefnUMG_Mk8_L59PTpp.txt",
               "Use_UMG_Mk8_L59PTpp.txt", "Global/UMG_Mk8PT"),
    MetVersion("UMG_Mk9PT", "2015-08-25", "2017-07-10", "2015-07-21",
               "MetDefnUMG_Mk9_L59PTpp.txt",
               "Use_UMG_Mk9_L59PTpp.txt", "Global/UMG_Mk9PT"),
    MetVersion("UMG_Mk10PT", "2017-07-11", "2022-05-03", "2017-06-02",
               "MetDefnUMG_Mk10_L59PTpp.txt",
               "Use_UMG_Mk10_L59PTpp.txt", "Global/UMG_Mk10PT"),
    MetVersion("UMG_Mk11PT", "2022-05-04", "2026-01-20", "2022-04-02",
               "MetDefnUMG_Mk11_L59PTpp.txt",
               "Use_UMG_Mk11_L59PTpp.txt", "Global/UMG_Mk11PT"),
    MetVersion("UMG_Mk12PT", "2026-01-21", None, "2025-12-02",
               "MetDefnUMG_Mk12_L59PTpp.txt",
               "Use_UMG_Mk12_L59PTpp.txt", "Global/UMG_Mk12PT"),
)  # fmt: skip


# UKV (UM 1.5 km over the UK and Ireland), nested inside the global met (D32): the NAME team's
# 8.7.1 declaration and definition for UKV alone (demo Notes.txt: Mk4 from 1 Jul 2017). The archive
# (LimitedArea/UM1p5km_Mk4PT/PT1..PT16, hourly, plain files) was complete from 1 Jul 2017 to
# 24 Nov 2026 when listed on 2 Dec 2026. Mk4 is the only version used: the group's legacy site
# runs used it from 11 Jul 2017 (NAME_scripts BackRuns_OneSite_ByDay.scr).
UKV_VERSIONS = (
    MetVersion("UM1p5km_Mk4PT", "2017-07-11", None, "2017-07-01",
               "MetDefnUM1p5km_Mk4_L57PTpp.txt",
               "Use_UM1p5km_Mk4_L57PTpp.txt", "LimitedArea/UM1p5km_Mk4PT",
               partition_folders=True),
)  # fmt: skip


def ukv_version_for_period(start, end):
    """The UKV met version for a run needing met from ``start`` to ``end`` (D32).

    Raises:
        ValueError if no UKV version is archived for the whole period.
    """
    start = pd.Timestamp(start).normalize()
    end = pd.Timestamp(end).normalize()
    for version in UKV_VERSIONS:
        last = pd.Timestamp(version.last_day) if version.last_day else pd.Timestamp.max
        if pd.Timestamp(version.archive_first_day) <= start and end <= last:
            return version
    raise ValueError(f"No UKV met version covers {start.date()} to {end.date()}")


def archive_path(version, name, archive=None):
    """Where a met file (name from ``required_met_files``) is in the archive (plain name)."""
    folder = Path(archive if archive is not None else MET_ARCHIVE) / version.archive_folder
    if version.partition_folders:
        partition = re.search(r"PT(\d+)\.pp$", name)
        if partition is None:
            raise ValueError(f"Can't tell the partition of {name}")
        folder = folder / f"PT{partition.group(1)}"
    return folder / name


# Stock NAME 8.7.1 accepts at most this many NWP met definitions in one run (it stops with "too
# many NWP Met Definitions"; seen 2 Dec 2026 with UKV's 16 and global Mk11's 14). UKV runs
# therefore keep only the global partitions their dispersion domain needs (D32).
MAX_MET_DEFINITIONS = 20

PARTITION = re.compile(r"PT(\d+)")


def _definition_sections(lines):
    """{section title: (index of its column line, [indices of its rows])} of a definition file."""
    sections, i = {}, 0
    while i < len(lines):
        if lines[i].rstrip().endswith(":") and not lines[i].startswith("!"):
            title, columns, rows = lines[i].strip(), i + 1, []
            i += 2
            while i < len(lines) and lines[i].strip():
                rows.append(i)
                i += 1
            sections[title] = (columns, rows)
        i += 1
    return sections


def _cells(line):
    return [cell.strip() for cell in line.split(",")]


def partition_extents(definition_path):
    """Longitude and latitude extent of every partition of a global met definition (degrees).

    From each partition's "Whole" domain (grid-index units) and the horizontal coordinate system
    (origin and unit, degrees). Returns a DataFrame: ``partition``, ``lon_min``, ``lon_max``
    (0-360; lon_min > lon_max means the partition crosses 0°; NaN = all longitudes),
    ``lat_min``, ``lat_max``.
    """
    lines = Path(definition_path).read_text().splitlines()
    sections = _definition_sections(lines)
    coords_columns, coords_rows = sections["Horizontal Coordinate Systems:"]
    header = _cells(lines[coords_columns])
    systems = {}
    for i in coords_rows:
        row = dict(zip(header, _cells(lines[i]), strict=False))
        systems[row["Name"]] = row
    domain_columns, domain_rows = sections["Domains:"]
    header = _cells(lines[domain_columns])
    extents = []
    for i in domain_rows:
        row = dict(zip(header, _cells(lines[i]), strict=False))
        if not row["Name"].endswith(" Whole"):
            continue
        system = systems[row["H-Coord"]]
        x0, y0 = float(system["x-origin"]), float(system["y-origin"])
        dx, dy = float(system["x-unit"]), float(system["y-unit"])
        unbounded = row["X Unbounded?"].lower() == "yes"
        extents.append({
            "partition": int(PARTITION.search(row["Name"]).group(1)),
            "lon_min": float("nan") if unbounded else (x0 + float(row["X Min"]) * dx) % 360,
            "lon_max": float("nan") if unbounded else (x0 + float(row["X Max"]) * dx) % 360,
            "lat_min": y0 + float(row["Y Min"]) * dy,
            "lat_max": y0 + float(row["Y Max"]) * dy,
        })  # fmt: skip
    return pd.DataFrame(extents)


def _lon_intervals(lon_min, lon_max):
    """[(a, b), ...] covering lon_min..lon_max (0-360) without crossing 0°."""
    if lon_min <= lon_max:
        return [(lon_min, lon_max)]
    return [(lon_min, 360.0), (0.0, lon_max)]


def partitions_for_domain(definition_path, domain):
    """The partitions of a global met definition that a dispersion domain overlaps, sorted.

    domain: ``name_input.DispersionDomain`` (degrees east -180..180, north). Partitions tile the
    globe, so these together cover the domain.
    """
    wanted = _lon_intervals(domain.x_min % 360, domain.x_max % 360)
    chosen = []
    for row in partition_extents(definition_path).itertuples():
        if row.lat_max <= domain.y_min or row.lat_min >= domain.y_max:
            continue
        if pd.isna(row.lon_min):
            chosen.append(row.partition)
            continue
        have = _lon_intervals(row.lon_min, row.lon_max)
        if any(a < d and c < b for a, b in wanted for c, d in have):
            chosen.append(row.partition)
    return sorted(chosen)


def reduced_definition_text(definition_path, partitions):
    """A met definition file keeping only ``partitions`` (D32; written beside a run's input on
    scratch, never in the repository: it is derived from NAME's own file).

    Every row whose name carries a partition number (``...PT<n>...``: met definitions, their
    domains and grids) is kept only for those partitions; everything else is kept as it is.

    Raises:
        ValueError if a partition asked for is not in the file.
    """
    lines = Path(definition_path).read_text().splitlines()
    drop, found = set(), set()
    for _, rows in _definition_sections(lines).values():
        for i in rows:
            tag = PARTITION.search(_cells(lines[i])[0])
            if tag:
                found.add(int(tag.group(1)))
                if int(tag.group(1)) not in partitions:
                    drop.add(i)
    if not set(partitions) <= found:
        raise ValueError(f"Partitions {sorted(set(partitions) - found)} not in {definition_path}")
    kept = [line for i, line in enumerate(lines) if i not in drop]
    return "\n".join(kept) + "\n"


def reduced_definition_name(version, partitions):
    """e.g. ``MetDefnUMG_Mk11_L59PT2569pp.txt`` (the naming of the group's legacy file)."""
    tag = "".join(str(p) for p in partitions)
    return version.definition_file.replace("PTpp", f"PT{tag}pp")


def met_version_for_period(start, end):
    """The met version for a run needing met from ``start`` to ``end`` (inclusive; D25).

    The version is the one in use (official dates) on the day of ``end``. If ``start`` is before
    that version's official first day, the version is still used when its archive covers
    ``start`` (``archive_first_day``), so a run near a changeover uses the newer version
    throughout instead of mixing versions or being shortened.

    Args:
        start, end: first and last time of met needed (anything ``pandas.Timestamp`` reads; only
            the dates count).

    Returns:
        The ``MetVersion``.

    Raises:
        ValueError if no version is in use on ``end``'s day, or the archive of that version
        starts after ``start`` (the run would span a changeover; only days 29 Apr - 11 May 2013
        for 30-day back-runs).
    """
    start = pd.Timestamp(start).normalize()
    end = pd.Timestamp(end).normalize()
    if start > end:
        raise ValueError(f"Met period starts after it ends: {start.date()} to {end.date()}")
    for version in MET_VERSIONS:
        first = pd.Timestamp(version.first_day)
        last = pd.Timestamp(version.last_day) if version.last_day else pd.Timestamp.max
        if not first <= end <= last:
            continue
        if start >= pd.Timestamp(version.archive_first_day):
            return version
        raise ValueError(
            f"No single met version covers {start.date()} to {end.date()}: {version.name} is "
            f"used from {version.first_day} and archived from {version.archive_first_day}"
        )
    raise ValueError(f"No single met version covers {start.date()} to {end.date()}")


def read_met_file_patterns(definition_path):
    """File-name pattern of every met "partition" (PT1..PT14) in a NAME met definition file.

    Returns:
        DataFrame with columns ``met_name`` (e.g. "UMG_Mk6_L59PT1pp"), ``dt_hours``, ``prefix``
        and ``suffixes`` (list of file suffixes; from Mk7 there are two files per time, "_I_" and
        "_M_").
        A met file is called <prefix><YYYYMMDDHHMM>.<suffix>.
    """
    lines = Path(definition_path).read_text().splitlines()
    header_index = next(
        i for i, line in enumerate(lines) if re.match(r"\s*Name,\s*Binary Format,", line)
    )
    headers = [h.strip() for h in lines[header_index].split(",")]
    rows = []
    for line in lines[header_index + 1 :]:
        if not line.strip():
            break
        cells = dict(zip(headers, (c.strip() for c in line.split(",")), strict=False))
        hours, minutes = cells["Dt"].split(":")
        rows.append(
            {
                "met_name": cells["Name"],
                "dt_hours": int(hours) + int(minutes) / 60,
                "prefix": cells["Prefix"],
                "suffixes": [s.strip() for s in cells["Suffix"].split(";") if s.strip()],
            }
        )
    return pd.DataFrame(rows)


def required_met_files(version, start, end, name_dir=NAME_DIR):
    """Every met file NAME needs for times from ``start`` to ``end``.

    One extra time step is included at each end, because NAME interpolates in time between met
    files on either side.

    Args:
        version: ``MetVersion``.
        start, end: first and last time of met needed (UTC).
        name_dir: NAME installation whose met definition file lists the files.

    Returns:
        Sorted list of file names (e.g. "MO201212310000.UMG_Mk6_L59PT7.pp").

    Raises:
        ValueError if the met partitions have different time steps.
    """
    patterns = read_met_file_patterns(
        Path(name_dir) / "Resources" / "Defns" / version.definition_file
    )
    dt_hours = patterns["dt_hours"].unique()
    if len(dt_hours) != 1:
        raise ValueError("Met partitions have different time steps")
    step = pd.Timedelta(hours=float(dt_hours[0]))
    first = pd.Timestamp(start).floor(step) - step
    last = pd.Timestamp(end).ceil(step) + step
    names = []
    for time in pd.date_range(first, last, freq=step):
        for _, partition in patterns.iterrows():
            for suffix in partition["suffixes"]:
                names.append(f"{partition['prefix']}{time:%Y%m%d%H%M}.{suffix}")
    return sorted(names)


def missing_met_files(version, file_names, archive=MET_ARCHIVE):
    """File names (from ``required_met_files``) found in the archive neither plain nor gzipped."""
    missing = []
    for name in file_names:
        plain = archive_path(version, name, archive)
        if not plain.exists() and not plain.with_name(f"{name}.gz").exists():
            missing.append(name)
    return missing


def _gzip_uncompressed_size(path):
    """Uncompressed size recorded in a gzip file's last 4 bytes (modulo 2**32)."""
    with open(path, "rb") as f:
        f.seek(-4, 2)
        return int.from_bytes(f.read(4), "little")


def restore_met_files(version, file_names, met_folder, archive=MET_ARCHIVE):
    """Make every met file available in ``met_folder`` before any NAME run starts.

    This replaces NAME's on-demand restore for batch runs: several NAME jobs restoring into the
    same folder at once read half-written files and lost particles (docs/jasmin.md). Here:

    * a gzipped archive file is decompressed under a temporary name of this process's own
      ("<name>.<host>.<process>.partial") and only then given its final name, so a file under its
      final name is always complete, also when two restore jobs work in the same folder;
    * an uncompressed archive file is linked, not copied (as the NAME team's restore script);
    * a file already present is kept if its size matches the archive, otherwise an error is
      raised (it is never silently overwritten). That includes a file another restore job
      finished while this one was decompressing it: a NAME run may already be reading it.

    Args:
        version: ``MetVersion``.
        file_names: from ``required_met_files``.
        met_folder: where to put them (created if needed).
        archive: the UM met archive (read only).

    Returns:
        dict with counts: ``restored``, ``linked``, ``already_present``.

    Raises:
        FileNotFoundError if a file is not in the archive; ValueError if a file already in
        ``met_folder``, or a decompressed one, has the wrong size.
    """
    import gzip
    import os
    import shutil
    import socket

    def check_size(target, expected):
        # gzip records the uncompressed size modulo 2**32.
        if target.stat().st_size % 2**32 != expected % 2**32:
            raise ValueError(f"{target} exists but its size differs from the archive")

    folder = Path(met_folder)
    folder.mkdir(parents=True, exist_ok=True)
    counts = {"restored": 0, "linked": 0, "already_present": 0}
    for name in file_names:
        target = folder / name
        plain = archive_path(version, name, archive)
        zipped = plain.with_name(f"{name}.gz")
        if plain.exists():
            expected = plain.stat().st_size
        elif zipped.exists():
            expected = _gzip_uncompressed_size(zipped)
        else:
            raise FileNotFoundError(f"{name} is not in {plain.parent}")

        if target.exists():
            check_size(target, expected)
            counts["already_present"] += 1
        elif plain.exists():
            try:
                target.symlink_to(plain)
                counts["linked"] += 1
            except FileExistsError:  # another restore job linked it just now
                check_size(target, expected)
                counts["already_present"] += 1
        else:
            partial = folder / f"{name}.{socket.gethostname()}.{os.getpid()}.partial"
            try:
                with gzip.open(zipped, "rb") as source, open(partial, "wb") as destination:
                    shutil.copyfileobj(source, destination, length=16 * 2**20)
                if partial.stat().st_size % 2**32 != expected % 2**32:
                    raise ValueError(f"Decompressed {name} has the wrong size")
                # A hard link, unlike a rename, fails if the final name exists already.
                os.link(partial, target)
                counts["restored"] += 1
            except FileExistsError:  # another restore job finished it first: keep that one
                check_size(target, expected)
                counts["already_present"] += 1
            finally:
                partial.unlink(missing_ok=True)
    return counts
