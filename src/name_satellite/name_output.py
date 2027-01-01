"""Step 5 of the workflow: read the output files written by a NAME run.

Where this sits (see docs/workflow.md)
--------------------------------------
    ... -> 4. run NAME  ->  **5. read NAME output**  ->  6. combine into column footprints

A NAME back-run for one day writes, in its output folder:

* **fields files** ``Fields_grid1_C1_T1_<time>.txt`` (and ``Fields_grid1_2_...`` etc. for runs
  with more than 2,000 releases): for every release (NAME "source"), the time-integrated mixing
  ratio (ppm s) in the 0-40 m layer on the output grid. Turned into footprints in step 6. Read
  with ``read_fields`` / ``read_fields_folder``. The header's "Key: value" lines give the run
  name and grid (``X grid origin``, ``X grid size``, ...); the rows between ``Fields:`` and the
  ``X Index, Y Index, ...`` line give each column's request, quantity, units ("ppm s"), source
  (``SourceID_<n>``) and averaging; then one row per grid cell with any non-zero value.
* a **particle-fate file**: one line per particle, giving where and when it stopped (left the
  domain, or reached the maximum travel time). Used for the boundary sensitivities.
    - New runs (patched NAME 8.7.1, X20): ``Particles_C1.txt``, read with ``read_name_fate_file``
      and ``drop_repeated_fate_records``. After a header, a heading line ``Source,Travel Time
      (hr),X (Lat-Long),Y (Lat-Long),Z (m agl),Particle Index,Fate Code,...`` and one
      comma-separated line per record.
    - Legacy runs (ACRG-modified NAME): ``particle_location_<run>_<date>.txt.gz``, read with
      ``read_acrg_particle_file``.
* release-point met files ``ReleaseMet_<S...>_C1.txt``: read with ``release_met``.

Every NAME output file starts with a line naming the NAME version, e.g. "NAME III (version
8.7.1)". Files can be large (a fields file has one column per release); ``head -40`` shows the
header.

These readers only *read* and *check*: they do no unit conversion or other processing. Every
release is identified by its NAME source name (e.g. ``SourceID_17``) or source number, never by
the position of a column or line.
"""

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

# ---------------------------------------------------------------------------------------------
# Fields files
# ---------------------------------------------------------------------------------------------

# NAME III text fields files (Output Format "IA") have one header row per piece of column
# metadata, between the "Fields:" line and the "X Index, Y Index, ..." line. Checked for the
# NAME 7.2 legacy files (docs/reference-data.md). Empty names mark rows that are always blank.
FIELD_HEADER_ROWS = (
    "species_category",  # e.g. INERT
    "request",  # output request name, e.g. Req_H1Z1_17
    "quantity",  # e.g. Mixing Ratio, Air concentration
    "species",  # e.g. INERT-TRACER
    "units",  # e.g. ppm s, g s / m^3
    "source",  # NAME source name, e.g. SourceID_17  (our release ID)
    "ensemble_averaging",
    "time_averaging",  # e.g. "30day 1hr 0min integral"
    "horizontal_averaging",
    "vertical_averaging",  # e.g. "No vertical averaging" / "Boundary layer average"
    "",
    "",
    "",
    "field_time",  # end of the integration period, e.g. "02/12/2012 14:58 UTC"
    "z_level",  # e.g. "Z = 20.00000 m agl" or "Boundary layer average"
    "",
)
N_PRELIMINARY_COLUMNS = 4  # X Index, Y Index, X (Lat-Long), Y (Lat-Long)


def _open_text(path):
    """Open a plain or gzip-compressed text file."""
    path = Path(path)
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


def output_file(folder, name):
    """Path of one NAME output file, plain or gzipped (the future method's jobs gzip their output).

    Raises:
        ValueError unless exactly one of ``name`` and ``name.gz`` is in ``folder``.
    """
    found = [p for p in (Path(folder) / name, Path(folder) / f"{name}.gz") if p.exists()]
    if len(found) != 1:
        raise ValueError(f"{folder}: expected {name} or {name}.gz, found {found}")
    return found[0]


def _read_field_header(path):
    """Read the header of a NAME fields file.

    Returns:
        (info, column_metadata, n_header_lines):
          * ``info``: dict of the "Key: value" lines at the top (run name, grid origin, ...);
          * ``column_metadata``: DataFrame, one row per field column, columns named as in
            FIELD_HEADER_ROWS;
          * ``n_header_lines``: number of lines before the first data row.
    """
    with _open_text(path) as f:
        header_lines = []
        for line in f:
            header_lines.append(line)
            if line.lstrip().startswith("X Index"):
                break
        else:
            raise ValueError(f"No 'X Index' column-heading line in {path}")

    fields_line = next(
        (i for i, line in enumerate(header_lines) if line.strip() == "Fields:"), None
    )
    if fields_line is None:
        raise ValueError(f"No 'Fields:' line in {path}")

    # Lines before "Fields:" are "Key: value" pairs (run name, grid origin, ...).
    info = {}
    for line in header_lines[:fields_line]:
        if ":" in line:
            key, value = line.split(":", 1)
            info[key.strip()] = value.strip()

    # Lines between "Fields:" and "X Index" hold the per-column metadata.
    metadata_rows = [
        [cell.strip() for cell in line.rstrip("\n").split(",")]
        for line in header_lines[fields_line + 1 : -1]
    ]
    if len(metadata_rows) != len(FIELD_HEADER_ROWS):
        raise ValueError(
            f"{path}: expected {len(FIELD_HEADER_ROWS)} column-metadata rows, "
            f"found {len(metadata_rows)}; the NAME header layout has changed"
        )
    n_fields = int(info["Number of field cols"])
    first = N_PRELIMINARY_COLUMNS
    column_metadata = pd.DataFrame(
        {
            name: row[first : first + n_fields]
            for name, row in zip(FIELD_HEADER_ROWS, metadata_rows, strict=True)
            if name
        }
    )
    if len(column_metadata) != n_fields:
        raise ValueError(f"{path}: header has fewer than {n_fields} field columns")
    return info, column_metadata, len(header_lines)


def read_fields(path, label="source"):
    """Read a NAME III text fields file (time-integrated, Output Format "IA") into memory.

    NAME omits grid rows in which every field is zero; they are restored here as zeros, so the
    result always covers the whole output grid (a file with no rows at all is all zeros).

    Args:
        path: fields file, plain text or ``.gz``.
        label: the column header that names each field, and the name of the first dimension:
            "source" (the default: one field per release) or e.g. "species" (one field per
            species, requests not restricted to a source).

    Returns:
        xarray.DataArray ``fields`` with dims ``(label, lat, lon)``, by default
        ``(source, lat, lon)``:
          * values exactly as written by NAME, in the units given by the ``units`` coordinate
            (e.g. "ppm s" for mixing ratio, "g s / m^3" for air concentration);
          * ``source``: NAME source name of each column (our release ID);
          * per-source coordinates ``request``, ``quantity``, ``units``, ``species``,
            ``time_averaging``, ``vertical_averaging``, ``field_time``, ``z_level``;
          * ``lon``/``lat``: the grid positions as NAME prints them (origin + index × resolution);
          * attrs: the "Key: value" lines from the top of the file (run name, grid, ...).

    Raises:
        ValueError if the header is not as expected, a label is repeated, a grid index is
        out of range or repeated, or the printed coordinates disagree with the grid definition.
    """
    info, meta, n_header_lines = _read_field_header(path)
    if label not in meta.columns:
        raise ValueError(f"{path}: no {label!r} row in the header")
    if meta[label].duplicated().any():
        raise ValueError(f"{path}: repeated {label} names in the header")

    nx = int(info["X grid size"])
    ny = int(info["Y grid size"])
    lon = float(info["X grid origin"]) + float(info["X grid resolution"]) * np.arange(nx)
    lat = float(info["Y grid origin"]) + float(info["Y grid resolution"]) * np.arange(ny)

    try:
        table = pd.read_csv(path, skiprows=n_header_lines, header=None, skipinitialspace=True)
    except pd.errors.EmptyDataError:
        # NAME writes the header only when every field is zero everywhere (seen for hourly
        # fields with no particles near the ground in that hour, D36).
        table = pd.DataFrame(np.zeros((0, N_PRELIMINARY_COLUMNS + len(meta))))
    # Lines end with a trailing comma, which gives one extra empty column.
    n_columns = N_PRELIMINARY_COLUMNS + len(meta)
    if table.shape[1] == n_columns + 1 and table.iloc[:, -1].isna().all():
        table = table.iloc[:, :-1]
    if table.shape[1] != n_columns:
        raise ValueError(f"{path}: expected {n_columns} columns, found {table.shape[1]}")

    ix = table.iloc[:, 0].to_numpy(dtype=int) - 1  # NAME indices are 1-based
    iy = table.iloc[:, 1].to_numpy(dtype=int) - 1
    if len(table) and (ix.min() < 0 or ix.max() >= nx or iy.min() < 0 or iy.max() >= ny):
        raise ValueError(f"{path}: grid index out of range")
    if pd.Series(ix * ny + iy).duplicated().any():
        raise ValueError(f"{path}: a grid cell appears more than once")
    # NAME prints coordinates to 5 decimal places.
    if not (
        np.allclose(table.iloc[:, 2], lon[ix], atol=1e-4)
        and np.allclose(table.iloc[:, 3], lat[iy], atol=1e-4)
    ):
        raise ValueError(f"{path}: printed coordinates disagree with the grid definition")

    values = np.zeros((len(meta), ny, nx))
    values[:, iy, ix] = table.iloc[:, N_PRELIMINARY_COLUMNS:].to_numpy(dtype=float).T

    per_field = {name: (label, meta[name].to_numpy()) for name in meta.columns if name != label}
    return xr.DataArray(
        values,
        dims=(label, "lat", "lon"),
        coords={label: meta[label].to_numpy(), "lat": lat, "lon": lon, **per_field},
        name="fields",
        attrs=info,
    )


def read_fields_folder(folder, label="source"):
    """Read every footprint fields file of one NAME run and combine them by source (or species).

    A run with more releases than fit in one fields file writes several output groups
    (``name_input.fields_output_group``): ``Fields_grid1_C1_T1_*.txt``,
    ``Fields_grid1_2_C1_T1_*.txt``, ... Each is read with ``read_fields``; the result is ordered
    by source number (SourceID_<n>).

    label: "source" (one field per release: ordered by source number) or "species" (one field
    per column species, D33: ordered by name).

    Raises:
        ValueError if no fields file is found, a source appears in more than one file, or the
        files' grids differ.
    """
    files = sorted(Path(folder).glob("Fields_grid1*_C1_T1_*.txt*"))
    if not files:
        raise ValueError(f"No Fields_grid1 files in {folder}")
    parts = [read_fields(path, label=label) for path in files]
    for part in parts[1:]:
        if not (
            np.array_equal(part["lat"], parts[0]["lat"])
            and np.array_equal(part["lon"], parts[0]["lon"])
        ):
            raise ValueError(f"Fields files in {folder} have different grids")
    fields = xr.concat(parts, dim=label)
    names = fields[label].values.tolist()
    if len(set(names)) != len(names):
        raise ValueError(f"A {label} appears in more than one fields file in {folder}")
    if label == "source":
        order = np.argsort([int(name.removeprefix("SourceID_")) for name in names])
    else:
        order = np.argsort(names)
    fields = fields.isel({label: order})
    fields.attrs = parts[0].attrs
    return fields


# ---------------------------------------------------------------------------------------------
# Particle files
# ---------------------------------------------------------------------------------------------


def read_acrg_particle_file(path):
    """Read a particle file written by the ACRG-modified NAME (legacy runs).

    The ACRG modification writes one line for every particle when it stops, i.e. when it leaves
    the domain or reaches the end of the run::

          Long    Lat    Ht  Age(hr)   Id
         -59.62 -14.93 19924    0.00  238

    Args:
        path: particle file, plain text or ``.gz``.

    Returns:
        DataFrame with one row per particle:
          * ``lon``, ``lat``: final position (degrees, 2 decimal places);
          * ``height_m_agl``: final height, metres above ground (verified, see
            dev/notes/legacy-processing.md);
          * ``age_hours``: travel time since release (hours, 2 decimal places);
          * ``source_number``: NAME source number, 1-based, i.e. ``SourceID_<source_number>``.

    Raises:
        ValueError if any line does not have exactly five values (the fixed-width format can run
        values together, e.g. longitudes below -99.99).
    """
    with _open_text(path) as f:
        header = f.readline().split()
        if header != ["Long", "Lat", "Ht", "Age(hr)", "Id"]:
            raise ValueError(f"{path}: unexpected header {header}")
        rows = [line.split() for line in f]
    bad = [i for i, row in enumerate(rows) if len(row) != 5]
    if bad:
        raise ValueError(f"{path}: {len(bad)} lines without 5 values (first: line {bad[0] + 2})")

    particles = pd.DataFrame(
        rows, columns=["lon", "lat", "height_m_agl", "age_hours", "source_number"]
    )
    return particles.astype(
        {
            "lon": float,
            "lat": float,
            "height_m_agl": float,
            "age_hours": float,
            "source_number": int,
        }
    )


def particle_counts(particles):
    """Number of particles recorded for each NAME source number (Series indexed by number)."""
    return particles["source_number"].value_counts().sort_index()


def read_name_fate_file(path):
    """Read a standard NAME (8.x) particle-fate file ("Fate Info? = Yes" particle output).

    NAME writes one line per particle when it stops: when it leaves the domain, or when it reaches
    the maximum travel time. After a header ending
    with the column-heading line, each line is::

        Source,Travel Time (hr),X (Lat-Long),Y (Lat-Long),Z (m agl)
        1,3,-33.83381,-10.57067,177.79

    Unlike the legacy ACRG file, the vertical coordinate is whatever the input requested (the
    ``Z-Coord`` of the particle output block), and is named in the heading. With
    ``RunSettings.fate_met`` NAME also writes met columns (U Ambient, ..., Pressure, ...); of these
    only the pressure is kept (added for D14; unused since D24, which bins heights in m agl).

    The ACRG-patched NAME (``met.PATCHED_NAME_DIR``, X20) adds two columns after Z:
    ``Particle Index`` (the particle's number within its source, 1 to the number released) and
    ``Fate Code`` (why it stopped: 8 = left the domain, sides or top; 16 = reached the maximum
    travel time; codes add if there are several reasons).

    Args:
        path: fate file, plain text or ``.gz``.

    Returns:
        (particles, z_units): DataFrame with ``source_number`` (1-based NAME source number),
        ``age_hours``, ``lon``, ``lat``, ``z`` (and ``pressure_pa`` if the file has met columns,
        ``particle_index`` and ``fate_code`` if it comes from the patched NAME); and the vertical
        coordinate name, e.g. "m agl" or "Pa".

    Raises:
        ValueError if the heading line is missing or has unexpected columns, or a line has the
        wrong number of values.
    """
    with _open_text(path) as f:
        lines = f.read().splitlines()
    heading = next(
        (i for i, line in enumerate(lines) if line.strip().startswith("Source,Travel Time")), None
    )
    if heading is None:
        raise ValueError(f"{path}: no 'Source,Travel Time ...' heading line")
    # With "Met? = Yes" NAME adds met columns after Z and ends each line with a comma.
    columns = [c.strip() for c in lines[heading].rstrip().rstrip(",").split(",")]
    expected = ["Source", "Travel Time (hr)", "X (Lat-Long)", "Y (Lat-Long)"]
    if columns[:4] != expected or not columns[4].startswith("Z ("):
        raise ValueError(f"{path}: unexpected columns {columns}")
    patched = columns[5:7] == ["Particle Index", "Fate Code"]
    n_basic = 7 if patched else 5
    if len(columns) != n_basic and "Pressure" not in columns:
        raise ValueError(f"{path}: unexpected columns {columns}")
    z_units = columns[4][3:-1]

    rows = [line.rstrip().rstrip(",").split(",") for line in lines[heading + 1 :] if line.strip()]
    bad = [i for i, row in enumerate(rows) if len(row) != len(columns)]
    if bad:
        raise ValueError(f"{path}: {len(bad)} lines without {len(columns)} values")
    table = pd.DataFrame(rows, columns=columns)
    particles = pd.DataFrame(
        {
            "source_number": table["Source"].astype(int),
            "age_hours": table["Travel Time (hr)"].astype(float),
            "lon": table["X (Lat-Long)"].astype(float),
            "lat": table["Y (Lat-Long)"].astype(float),
            "z": table[columns[4]].astype(float),
        }
    )
    if "Pressure" in columns:
        particles["pressure_pa"] = table["Pressure"].astype(float)
    if patched:
        particles["particle_index"] = table["Particle Index"].astype(int)
        particles["fate_code"] = table["Fate Code"].astype(int)
    return particles, z_units


def drop_repeated_fate_records(particles, max_gap_seconds=360.0):
    """Keep one fate record per particle: its first (X20).

    NAME 8.7.1 writes some particles twice when they leave the domain: a second record one
    particle time step after the first, with the same fate (dev/notes/name-behaviour.md). The
    step varies: 10 s in a 2-source test, 180 s for every repeat in a 30-day, 352-source run. The
    first record is always outside the domain (the second is sometimes back inside), so it is the
    exit. With the patched NAME each record carries the particle's per-source index, so the
    repeats can be removed exactly.

    Args:
        particles: ``read_name_fate_file`` output from the patched NAME (``particle_index``,
            ``fate_code``).
        max_gap_seconds: largest travel-time gap allowed between a particle's records (s). The
            default is our runs' 6-min sync time (``name_input.RunSettings.sync_minutes``): a
            particle's time step is never longer.

    Returns:
        ``particles`` with one row per (source_number, particle_index), in the original order.

    Raises:
        ValueError if the file has no particle index, or a particle's records are further apart
        than ``max_gap_seconds``, or the later record's fate code is neither the first's nor the
        first's plus 16 (not the known X20 pattern).
    """
    if "particle_index" not in particles:
        raise ValueError("Needs the patched NAME's particle index (met.PATCHED_NAME_DIR)")
    key = ["source_number", "particle_index"]
    repeated = particles[particles.duplicated(key, keep=False)]
    if len(repeated):
        groups = repeated.sort_values("age_hours", kind="stable").groupby(key)
        gap_seconds = groups["age_hours"].agg(lambda a: (a.max() - a.min()) * 3600.0)
        # The two records share a fate code, except that a particle leaving within one step of the
        # maximum travel time can get a second record at that time with the "maximum travel time"
        # bit (16) added (8 -> 24; seen once in 22 days of 10-day runs, Jan 2013).
        first_code = groups["fate_code"].first()
        last_code = groups["fate_code"].last()
        codes_ok = (last_code == first_code) | (last_code == (first_code | 16))
        if (gap_seconds > max_gap_seconds).any() or (~codes_ok).any():
            raise ValueError("Repeated fate records that don't match the known X20 pattern")
    first = particles.sort_values("age_hours", kind="stable").drop_duplicates(key, keep="first")
    return particles.loc[sorted(first.index)]


# Time stamps in NAME's particle-position files, e.g. "08/01/2019 06:00:00 UTC".
POSITION_TIME_FORMAT = "%d/%m/%Y %H:%M:%S UTC"


def read_particle_positions(path):
    """Read NAME's particle positions on a time grid (a particle output with a time grid, e.g.
    ``Trajectories_C1.txt`` written for the future method's trajectory sample).

    The file has a header, then a column-heading line starting ``Puff?``, then one line per
    particle and output time: ``Puff?, PP Index, Source Index, Source, Release Time, Time,
    Travel Time`` (seconds), ``X (Lat-Long), Y (Lat-Long), Z (m agl)``, then turbulent velocities
    and puff spreads (not kept) (dev/notes/name-behaviour.md).

    Args:
        path: the file, plain text or ``.gz``.

    Returns:
        DataFrame: ``source_name``, ``particle_index`` (NAME's per-source number, from 1),
        ``release_time`` (when the particle was released, UTC), ``time`` (the output time NAME
        labels the line with, UTC), ``age_hours``, ``lon``, ``lat`` (degrees), ``height`` (m above
        the model ground).

    Raises:
        ValueError if the heading is missing, a needed column is missing, the height is not in
        m agl, or a line is a puff.
    """
    with _open_text(path) as f:
        heading = next((i for i, line in enumerate(f) if line.lstrip().startswith("Puff?")), None)
    if heading is None:
        raise ValueError(f"{path}: no column-heading line (starting 'Puff?')")
    columns = {"Puff?": "puff", "PP Index": "particle_index", "Source": "source_name",
               "Release Time": "release_time", "Time": "time", "Travel Time": "age_seconds",
               "X (Lat-Long)": "lon", "Y (Lat-Long)": "lat", "Z (m agl)": "height"}  # fmt: skip
    # Text columns as categories: a day has ~14 million lines but only ~250 output times, ~1,000
    # sources and a few thousand release times, so each distinct string is parsed once.
    raw = pd.read_csv(
        path, skiprows=heading, skipinitialspace=True, usecols=lambda c: c.strip() in columns,
        dtype={"Puff?": "category", "Source": "category", "Time": "category",
               "Release Time": "category"},
    )  # fmt: skip
    raw.columns = [columns[c.strip()] for c in raw.columns]
    missing = set(columns.values()) - set(raw.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)} (height must be in m agl)")
    if set(raw["puff"].cat.categories.str.strip()) != {"N"}:
        raise ValueError(f"{path}: puff records found; expected particles only")
    raw["source_name"] = raw["source_name"].cat.rename_categories(
        raw["source_name"].cat.categories.str.strip()
    )
    times = pd.to_datetime(raw["time"].cat.categories.str.strip(), format=POSITION_TIME_FORMAT)
    released = pd.to_datetime(
        raw["release_time"].cat.categories.str.strip(), format=POSITION_TIME_FORMAT
    )
    return pd.DataFrame({
        "source_name": raw["source_name"].astype(str),
        "particle_index": raw["particle_index"].astype(int),
        "release_time": released[raw["release_time"].cat.codes.to_numpy()],
        "time": times[raw["time"].cat.codes.to_numpy()],
        "age_hours": raw["age_seconds"].astype(float) / 3600.0,
        "lon": raw["lon"].astype(float),
        "lat": raw["lat"].astype(float),
        "height": raw["height"].astype(float),
    })  # fmt: skip
