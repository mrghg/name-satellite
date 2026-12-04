"""Prepare the method-comparison runs: five set-ups, one day, the same soundings.

Where this sits (docs/method-comparison.md)
-------------------------------------------
    L2 file (1 Jan 2013, GOSAT-1 v10.0)  ->  **this script**: five run folders, each prepared by
    the normal workflow (``prepare`` or ``future.setup``) with one set-up changed, and one
    ``submit_all.sh``  ->  on LOTUS2: per run, surface-pressure run, then the main run  ->
    ``processing`` (A-C) / ``future.processing`` (D, E)  ->
    ``compare_runs.py`` (to come, once the CAMS field for the period is in).

Each run differs from the one above it in one respect (two for D), so the differences between
methods can be read step by step:

    A_legacy_setup      legacy levels: 17 levels, only level 0 moved to the model surface (X9),
                        19 km domain top (X10), legacy particle rates; deep convection off,
                        minimum boundary layer 40 m; 30 days; SOUTHAMERICA domain
    B_improved          the improved workflow: 16 levels scaled to the model surface (D19), 20 km
                        top (D21), D22 rates. Otherwise as A
    C_convection        B with deep convection New (only change)
    D_future_30d        the future method (no side boundaries, nested grids, end positions, NAME's
                        recommended physics: deep convection New, near-source turbulence 1 h,
                        minimum boundary layer 100 m) travelling 30 days
    E_future_10d        the future method as proposed: 10 days (only change from D)

Every run releases the same soundings in the same release groups (D20; A releases them with the
legacy levels), with the fixed random seed. Legacy binning of soundings and the old CCI product
are left out on purpose: they change the soundings, not the method.

The met (UMG_Mk6PT, 2 Dec 2012 - 31 Jan 2013) is already restored in ``prepare.MET_ROOT``, so
``submit_all.sh`` restores nothing; this script stops if the met does not cover every run. The
per-run ``submit.sh`` and ``restore_met.sbatch`` that ``prepare_month`` writes are not used.

    uv run python dev/scripts/method_comparison/prepare_runs.py WORK [--test]

WORK must not exist (a new dated scratch folder). ``--test``: 1-hour travel on the debug queue,
to check every set-up runs before the real runs.
"""

import sys
from pathlib import Path

import pandas as pd

from name_satellite import prepare
from name_satellite.future import setup as future_setup

PRODUCT = "GOSAT-1 v10.0"
SITE = "GOSAT-BRAZIL"
DAY = "2013-01-01"
MONTH = "2013-01"
FUTURE_THREADS = 4  # both future runs alike (thread count does not change the particles)

RUNS = {
    "A_legacy_setup": {"workflow": "improved", "legacy_levels": True, "deep_convection": "No"},
    "B_improved": {"workflow": "improved", "legacy_levels": False, "deep_convection": "No"},
    "C_convection": {"workflow": "improved", "legacy_levels": False, "deep_convection": "New"},
    "D_future_30d": {"workflow": "future", "max_age_hours": 720},
    "E_future_10d": {"workflow": "future", "max_age_hours": 240},
}


def prepare_run(name, spec, work, test):
    """Prepare one run in ``work/name``; returns its day folder (``.../YYYYMMDD``)."""
    run_work = work / name
    if spec["workflow"] == "improved":
        summary = prepare.prepare_month(
            PRODUCT, SITE, MONTH, run_work, test=test, days=[DAY],
            deep_convection=spec["deep_convection"], legacy_levels=spec["legacy_levels"],
        )  # fmt: skip
    else:
        options = future_setup.Options(test=test, threads=FUTURE_THREADS,
                                       max_age_hours=spec["max_age_hours"])  # fmt: skip
        summary = future_setup.prepare_month(PRODUCT, SITE, MONTH, run_work, options,
                                             days=[DAY])  # fmt: skip
    month_folders = [p for p in run_work.iterdir() if p.is_dir()]
    if len(month_folders) != 1 or (summary["status"] != "prepared").any():
        raise ValueError(f"{name}: expected one prepared day, got\n{summary}")
    return month_folders[0] / pd.Timestamp(DAY).strftime("%Y%m%d"), summary.iloc[0]


def check_met_covers(rows):
    """Stop unless the restored met covers every run's met period (file names give the times)."""
    versions = {row["met_version"] for row in rows}
    if len(versions) != 1:
        raise ValueError(f"The runs need different met versions: {versions}")
    folder = prepare.MET_ROOT / versions.pop()
    times = sorted(pd.to_datetime(f.name[2:14], format="%Y%m%d%H%M") for f in folder.glob("MO*"))
    if not times:
        raise ValueError(f"No met restored in {folder}")
    start = min(pd.Timestamp(row["met_start"]) for row in rows)
    end = max(pd.Timestamp(row["met_end"]) for row in rows)
    if times[0] > start or times[-1] < end:
        raise ValueError(f"Met in {folder} covers {times[0]} - {times[-1]}, runs need "
                         f"{start} - {end}: restore it first")  # fmt: skip
    print(f"Met {folder.name}: {times[0]} - {times[-1]} covers {start} - {end}")


def main(work, test):
    work = Path(work)
    if work.exists():
        raise SystemExit(f"{work} already exists; choose a new folder")
    work.mkdir(parents=True)
    day_folders, rows = {}, []
    for name, spec in RUNS.items():
        day_folders[name], row = prepare_run(name, spec, work, test)
        rows.append(row)
    check_met_covers(rows)

    lines = ["#!/bin/bash",
             "# Method comparison: per run the surface-pressure run, then the main run (afterok).",
             "# The met is already restored (prepare_runs.py checked it).", "set -e"]  # fmt: skip
    for name, folder in day_folders.items():
        lines += [f"ps=$(sbatch --parsable {folder}/surface_pressure/job.sbatch)",
                  f"main=$(sbatch --parsable --dependency=afterok:$ps {folder}/job.sbatch)",
                  f'echo "{name}: surface pressure $ps, main $main"']  # fmt: skip
    (work / "submit_all.sh").write_text("\n".join(lines) + "\n")
    table = pd.DataFrame(rows, index=list(RUNS))[["soundings", "release_groups", "sources",
                                                   "met_start", "met_end"]]  # fmt: skip
    table.to_csv(work / "runs.csv")
    print(table.to_string())
    print(f"Submit with: bash {work / 'submit_all.sh'}")


if __name__ == "__main__":
    arguments = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(arguments) != 1:
        sys.exit(__doc__)
    main(arguments[0], test="--test" in sys.argv[1:])
