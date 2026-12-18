"""Repeat one NAME day several times with different random numbers, to see the sampling noise.

Where this sits: NAME's particles are released with random numbers, so the footprint of a sounding
is a Monte Carlo estimate. Running the same day N times, each with a new random sequence
(``Random Seed = Random``, which NAME starts from a different seed every run), gives N footprints
of every sounding. Their spread shows where the footprint is noisy.
``notebooks/compare-replicates.ipynb`` then maps that spread.

NAME takes no numeric seed, so the replicates are independent but cannot be repeated exactly
(``Fixed`` repeats exactly but gives one realisation only; docs/run-a-day.md, step 2).

Two steps, each a normal pipeline step run once per replicate in its own folder under ROOT:

    # 1. Prepare N copies of the day (nothing is submitted; ~1 minute each on a sci node)
    uv run python dev/scripts/replicates/replicates.py prepare PRODUCT SITE YYYY-MM ROOT \
        --n=5 --days=2013-01-01 [--test]
    bash ROOT/submit_all.sh          # then wait for the jobs (squeue -u $USER)

    # 2. After every replicate's NAME run has finished, process each into a footprint file
    uv run python dev/scripts/replicates/replicates.py process ROOT [--test]

Layout written under ROOT (use a new, empty ROOT for each attempt):

    ROOT/rep01/<site>_<product>_<YYYYMM>/...    one ``prepare`` work folder per replicate
    ROOT/submit_all.sh                          submits the replicates one after another
    ROOT/processed/rep01/<footprint file>.nc    written by ``process``
    ROOT/replicates.json                        what was asked (read by ``process``)

``--test`` makes particles travel for 1 hour only (debug queue; to check the set-up and the
notebook, not for science). Set ``NAME_SATELLITE_MET`` first if you want to reuse restored met
(docs/run-a-day.md, step 0), so the replicates do not each restore it.
"""

import json
import sys
from pathlib import Path

from name_satellite.prepare import prepare_month
from name_satellite.processing import (
    assemble,
    footprint_file_name,
    process_day,
    write_footprint_file,
)


def replicate_name(number):
    """Folder name of replicate ``number`` (1, 2, ...): ``rep01``, ``rep02``, ..."""
    return f"rep{number:02d}"


def month_folder_of(replicate_folder):
    """The single month folder ``prepare_month`` wrote inside a replicate's folder."""
    folders = [p for p in Path(replicate_folder).iterdir() if (p / "summary.csv").exists()]
    if len(folders) != 1:
        raise RuntimeError(f"Expected one month folder in {replicate_folder}, found {folders}")
    return folders[0]


def prepare_replicates(product, site, month, root, n, days, test):
    """Prepare ``n`` copies of the same day(s), each with ``Random Seed = Random``.

    Args:
        product, site, month, days, test: as ``prepare.prepare_month`` (``days`` is a list of
            "YYYY-MM-DD" or None for the whole month).
        root: new folder that will hold the replicates (must not exist yet: a replicate refuses
            to write into an existing month folder, and a mix of attempts would be confusing).
        n: number of replicates (at least 2, or there is nothing to compare).

    Writes ``root/rep01`` ... ``root/repNN``, ``root/submit_all.sh`` and ``root/replicates.json``.
    Submits nothing.
    """
    root = Path(root)
    if n < 2:
        raise ValueError("Need at least 2 replicates to see any spread")
    if root.exists():
        raise FileExistsError(f"{root} already exists: use a new folder for each attempt")
    root.mkdir(parents=True)

    submit_lines = [
        "#!/bin/bash",
        "# Submit every replicate (each: met restore, surface pressure, main job).",
    ]
    for number in range(1, n + 1):
        folder = root / replicate_name(number)
        prepare_month(product, site, month, folder, test=test, days=days, random_seed="Random")
        month_folder = month_folder_of(folder)
        submit_lines.append(f"bash {month_folder}/submit.sh")
    (root / "submit_all.sh").write_text("\n".join(submit_lines) + "\n")

    asked = {"product": product, "site": site, "month": month, "days": days, "n": n, "test": test}
    (root / "replicates.json").write_text(json.dumps(asked, indent=2) + "\n")
    print(f"Prepared {n} replicates in {root}; submit with: bash {root}/submit_all.sh")


def process_replicates(root, test):
    """Process every replicate under ``root`` into its own footprint file.

    Each replicate is processed exactly as ``python -m name_satellite.processing`` does (same
    checks: it stops if a replicate's NAME run did not finish or does not add up). ``test`` accepts
    ``--test`` runs.

    Returns:
        List of the footprint file paths written, one per replicate, in replicate order.
    """
    root = Path(root)
    asked = json.loads((root / "replicates.json").read_text())
    written = []
    for number in range(1, asked["n"] + 1):
        month_folder = month_folder_of(root / replicate_name(number))
        day_folders = sorted(
            p.name for p in month_folder.iterdir() if p.is_dir() and p.name.isdigit()
        )
        month = assemble([process_day(month_folder / d, allow_test=test) for d in day_folders])
        out_folder = root / "processed" / replicate_name(number)
        out_folder.mkdir(parents=True, exist_ok=True)
        path = out_folder / footprint_file_name(month)
        write_footprint_file(month, path)
        print(f"{path}: {month.sizes['sounding_id']} soundings")
        written.append(path)
    return written


def option(name):
    """Value of ``--name=value`` on the command line, or None."""
    values = [a.removeprefix(f"--{name}=") for a in sys.argv[1:] if a.startswith(f"--{name}=")]
    return values[0] if values else None


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    test = "--test" in sys.argv[1:]
    if args and args[0] == "prepare" and len(args) == 5:
        days = option("days")
        prepare_replicates(*args[1:5], n=int(option("n") or 5),
                           days=days.split(",") if days else None, test=test)  # fmt: skip
    elif args and args[0] == "process" and len(args) == 2:
        process_replicates(args[1], test)
    else:
        sys.exit(__doc__)
