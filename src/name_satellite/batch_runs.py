"""Many site-days of a ground-based column network in few NAME runs (batches; D37).

Where this sits (see docs/workflow.md)
--------------------------------------
    daily EM27 files  ->  **prepare_network** (now, sci node or a LOTUS job): a day folder per
    site-day as ``prepare`` writes them, grouped into batches  ->  on LOTUS2: met restore ->
    per batch one job: every day's surface-pressure run, then **write_batch_input**, then one NAME
    run  ->  ``legacy_layout`` per site and month (``processing.read_day`` takes each day's part
    of its batch's output)

Why: a 30-day UKV back-run spends most of its time outside the particle loop and reads ~330 GB of
met, whatever the number of soundings (measured with the NAME build before D38;
dev/notes/name-behaviour.md), so one run per site-day reads the same met
again and again. A batch holds every site's soundings over up to ``max_days`` consecutive days, so
its met window is 30 days plus the batch's span, read once. Each particle still travels at most
30 days (``RunSettings.integration`` "all_releases"), so the footprints are those of one run per
day, with other random particles.

Folders (``WORK`` must not exist yet)::

    WORK/summary.csv              one row per site-day: status ("prepared", "skipped: met ...",
                                  "no soundings in the box", "no usable soundings (profiles
                                  missing in the file)"), soundings, unusable_soundings (dropped:
                                  no water-vapour or prior profile in the file), batch
    WORK/batches.csv              one row per batch: days, sites, soundings, met period
    WORK/restore_<version>.sbatch met restore jobs, one per met version, for all batches
    WORK/submit.sh                submits the restores, then every batch after them (afterok)
    WORK/<site>_<product>_<YYYYMM>[_UKV]/<YYYYMMDD>/   day folders, as ``prepare_day`` writes
                                  them (no job scripts), plus ``batch.json`` (its batch folder);
                                  after the batch's input is written: ``release_plan.csv`` and
                                  ``species.csv`` naming the batch's sources and species
    WORK/batches/B<nnn>/batch.json  the batch: its day folders, first and last day, options
    WORK/batches/B<nnn>/job.sbatch  surface-pressure runs, ``write_batch_input``, NAME
    WORK/batches/B<nnn>/release_plan.csv, column_weights.csv, species.csv, input.txt, output/

Command line::

    uv run python -m name_satellite.batch_runs prepare WORK FIRST LAST [--sites=EM27-WEY,...]
        [--gases=ch4] [--ukv] [--bad-met=FILE.csv] [--max-soundings=50] [--max-days=7] [--test]
    uv run python -m name_satellite.batch_runs batch-input WORK/batches/B001   (run by the job)

``--bad-met``: a CSV of met that is missing or damaged (columns ``met_version``, ``start``,
``end``, UTC; one row per gap or damaged file): site-days whose met period (31 days before to
the day after) overlaps one are not prepared (D35), and are listed in summary.csv.
"""

import json
import sys
from pathlib import Path

import pandas as pd

from name_satellite import em27
from name_satellite.batching import assign_batches, combine_column_days
from name_satellite.domains import SITES
from name_satellite.lotus import REPO, write_job_script, write_met_restore_job
from name_satellite.met import NAME_DIR, PATCHED_NAME_DIR, ukv_version_for_period
from name_satellite.name_input import write_name_input
from name_satellite.prepare import (
    MET_ROOT,
    THREADS,
    column_gases,
    day_release_inputs,
    prepare_day,
    run_settings,
)

MAX_SOUNDINGS = 50  # per run: the particle loop grows with soundings (~1.5-4 min each, pilot)
MAX_DAYS = 7  # calendar days per run: met window 37 days instead of 30
MET_DAYS_BEFORE = 31  # a day's met period, as prepare.run_settings: 31 days before ...
MET_DAYS_AFTER = 1  # ... to the day after
MAIN_MEMORY = "40G"  # UKV pilot days peaked at 19.5-19.8 GB; a batch has more particles
MAIN_TIME = "24:00:00"  # pilot days took 3-10 h; batches add up to 7 days of met and particles


def em27_site_days(sites, first, last, root=em27.EM27_ROOT):
    """Every (site, day) from ``first`` to ``last`` (dates, inclusive) with an EM27 file.

    Args:
        sites: ``domains.Site`` objects with an ``em27_code``.
        first, last: anything ``pandas.Timestamp`` reads.

    Returns:
        DataFrame (site, day), sorted by day then site.
    """
    first, last = pd.Timestamp(first).normalize(), pd.Timestamp(last).normalize()
    rows = []
    for site in sites:
        folder = Path(root) / em27.SITE_FOLDERS[site.em27_code]
        for path in folder.glob("gemini_uk_SN*.nc"):
            match = em27.FILE_PATTERN.search(path.name)
            if match is None or match.group(2) != site.em27_code.lower():
                continue
            day = pd.Timestamp(f"20{match.group(3)}")
            if first <= day <= last:
                rows.append((site.name, day))
    days = pd.DataFrame(rows, columns=["site", "day"]).drop_duplicates()
    return days.sort_values(["day", "site"]).reset_index(drop=True)


def read_bad_met(path):
    """Missing or damaged met (D35): DataFrame (met_version, start, end, ...), times UTC."""
    bad = pd.read_csv(path, parse_dates=["start", "end"])
    missing = {"met_version", "start", "end"} - set(bad.columns)
    if missing:
        raise ValueError(f"{path}: no columns {sorted(missing)}")
    if (bad["end"] < bad["start"]).any():
        raise ValueError(f"{path}: a row ends before it starts")
    return bad


def bad_met_for_day(day, bad):
    """The rows of ``bad`` (``read_bad_met``) inside a day's met period, 31 days before the day
    to the end of the day after (as ``prepare.run_settings``); empty if none."""
    day = pd.Timestamp(day).normalize()
    start = day - pd.Timedelta(days=MET_DAYS_BEFORE)
    end = day + pd.Timedelta(days=MET_DAYS_AFTER + 1)
    return bad[(bad["start"] < end) & (bad["end"] >= start)]


def month_folder_for(work, product, site, day, ukv):
    """``WORK/<site>_<product>_<YYYYMM>[_UKV]``, as ``prepare.prepare_month`` names it."""
    name = f"{site.name}_{product.replace(' ', '_')}_{pd.Timestamp(day):%Y%m}"
    return Path(work) / (name + "_UKV" if ukv else name)


def prepare_network(product, work, first, last, sites, gases=None, ukv=False, bad_met=None,
                    max_soundings=MAX_SOUNDINGS, max_days=MAX_DAYS, test=False):  # fmt: skip
    """Prepare every site-day with soundings, in batches, and the jobs to run them.

    Args:
        product: ``em27.PRODUCT``.
        work: folder for everything (must not exist; scratch).
        first, last: dates (inclusive).
        sites: site names (``domains.SITES`` keys with an ``em27_code``).
        gases: column gases to run (default all of the product's; e.g. ("ch4",)).
        ukv: nest UKV met inside the global met (D32).
        bad_met: optional path of the missing or damaged met list (module docstring; D35).
        max_soundings, max_days: batch limits (``batching.assign_batches``).
        test: 1-hour travel, the debug queue (to check a set-up; batches of 1-2 days).

    Returns:
        (summary, batches): DataFrames, as summary.csv and batches.csv.

    Raises:
        SystemExit if ``work`` exists or nothing is to run; ValueError from ``prepare_day``.
    """
    if product != em27.PRODUCT:
        raise ValueError(f"Batched network runs are set up for {em27.PRODUCT}, not {product}")
    work = Path(work)
    if work.exists():
        raise SystemExit(f"{work} already exists; choose a new folder")
    work.mkdir(parents=True)
    site_objects = [SITES[name] for name in sites]
    bad = read_bad_met(bad_met) if bad_met else None

    rows = []
    for row in em27_site_days(site_objects, first, last).itertuples():
        site = SITES[row.site]
        summary = {"site": site.name, "day": f"{row.day:%Y-%m-%d}", "status": "", "soundings": 0}
        if bad is not None:
            hits = bad_met_for_day(row.day, bad)
            if len(hits):
                summary["status"] = "skipped: met missing or damaged (D35)"
                summary["bad_met"] = "; ".join(
                    f"{h.met_version} {h.start:%Y-%m-%d %H:%M}" for h in hits.itertuples()
                )
                rows.append(summary)
                continue
        month_folder = month_folder_for(work, product, site, row.day, ukv)
        month_folder.mkdir(exist_ok=True)
        result = prepare_day(product, site, row.day, month_folder, test=test, ukv=ukv,
                             gases=gases, jobs=False)  # fmt: skip
        summary.update({k: result.get(k, 0) for k in ("status", "soundings", "unusable_soundings")})
        if result["status"] == "prepared":
            summary.update(folder=str(month_folder / f"{row.day:%Y%m%d}"),
                           met_version=result["met_version"], met_start=result["met_start"],
                           met_end=result["met_end"])  # fmt: skip
        rows.append(summary)
        print(
            f"{site.name} {row.day:%Y-%m-%d}: {result['status']}, {result['soundings']} soundings"
        )
    summary = pd.DataFrame(rows)
    prepared = summary[summary["status"] == "prepared"]
    if prepared.empty:
        summary.to_csv(work / "summary.csv", index=False)
        raise SystemExit("No site-day to run")

    batched = assign_batches(prepared, max_soundings, max_days)
    batch_rows = []
    for number, days in batched.groupby("batch"):
        folder = work / "batches" / f"B{number:03d}"
        (folder / "output").mkdir(parents=True)
        first_day, last_day = days["day"].min(), days["day"].max()
        info = {"product": product, "days": list(days["folder"]),
                "first_day": f"{first_day:%Y-%m-%d}", "last_day": f"{last_day:%Y-%m-%d}",
                "met_version": days["met_version"].iloc[0], "threads": THREADS, "test": test,
                "ukv": ukv}  # fmt: skip
        (folder / "batch.json").write_text(json.dumps(info, indent=2) + "\n")
        for day_folder in days["folder"]:
            (Path(day_folder) / "batch.json").write_text(
                json.dumps({"batch_folder": str(folder)}, indent=2) + "\n"
            )
        write_batch_job(folder, days["folder"], test)
        batch_rows.append({"batch": folder.name, "first_day": f"{first_day:%Y-%m-%d}",
                           "last_day": f"{last_day:%Y-%m-%d}", "site_days": len(days),
                           "sites": " ".join(sorted(days["site"].unique())),
                           "soundings": int(days["soundings"].sum()),
                           "met_version": info["met_version"],
                           "met_start": days["met_start"].min(),
                           "met_end": days["met_end"].max()})  # fmt: skip
    batches = pd.DataFrame(batch_rows)
    batch_of = dict(zip(batched["folder"], batched["batch"], strict=True))
    summary["batch"] = summary["folder"].map(batch_of) if "folder" in summary else None
    summary.to_csv(work / "summary.csv", index=False)
    batches.to_csv(work / "batches.csv", index=False)
    write_submit_script(work, batches, ukv)
    print(summary["status"].value_counts().to_string())
    print(f"{len(batches)} batches, {batches['soundings'].sum()} soundings; submit with: "
          f"bash {work}/submit.sh")  # fmt: skip
    return summary, batches


def write_batch_job(folder, day_folders, test):
    """The batch's job: each day's surface-pressure run (stock NAME), ``write_batch_input``, then
    the batch's NAME run (patched NAME, X20). Stops at the first failure."""
    stock = NAME_DIR / "Executables_Linux" / "nameiii_64bit_par.exe"
    lines = ["# Surface-pressure runs (stock NAME), one per day, one after another."]
    for day_folder in day_folders:
        sp = Path(day_folder) / "surface_pressure"
        lines += [
            f"cd {sp}",
            f'echo "Surface pressure: {day_folder} $(date)"',
            f"mpirun -np 1 {stock} input.txt > name_screen.txt 2>&1 || "
            "{ echo 'surface-pressure run failed'; tail -20 name_screen.txt; exit 1; }",
            "if [ -s inputError.txt ]; then cat inputError.txt; exit 1; fi",
        ]
    lines += [
        f"cd {REPO}",
        f"~/.local/bin/uv run --no-sync python -m name_satellite.batch_runs batch-input {folder}"
        " || exit 1",
    ]
    qos, time = ("debug", "00:59:00") if test else ("high", MAIN_TIME)
    write_job_script(folder / "job.sbatch", folder, folder / "input.txt", threads=THREADS,
                     qos=qos, time=time, memory=MAIN_MEMORY, job_name=f"em27_{folder.name}",
                     before_name="\n".join(lines), name_dir=PATCHED_NAME_DIR)  # fmt: skip


def met_periods(batches):
    """The batches' met periods, overlapping or touching ones merged.

    Restores cover only these periods, not everything from the first start to the last end: a
    gap between them can hold missing met (D35) that no batch needs, and asking for it fails.

    Args:
        batches: table with ``met_start`` and ``met_end`` (ISO time strings, UTC).

    Returns:
        list of (start, end) ISO strings, in time order, not overlapping.
    """
    periods = []
    for row in batches.sort_values("met_start").itertuples():
        start, end = pd.Timestamp(row.met_start), pd.Timestamp(row.met_end)
        if periods and start <= periods[-1][1]:
            periods[-1][1] = max(periods[-1][1], end)
        else:
            periods.append([start, end])
    return [(s.strftime("%Y-%m-%dT%H:%M"), e.strftime("%Y-%m-%dT%H:%M")) for s, e in periods]


def write_submit_script(work, batches, ukv):
    """Restore jobs (one per global met version, and UKV) for the batches' met periods
    (``met_periods``), then every batch after the restores it needs (Slurm afterok). Writes
    ``WORK/submit.sh``."""
    lines = ["#!/bin/bash", "# Met restores, then every batch after them (afterok).", "set -e",
             f"cd {work}"]  # fmt: skip
    restore_of = {}
    for version, of_version in batches.groupby("met_version"):
        start, end = of_version["met_start"].min(), of_version["met_end"].max()
        path = work / f"restore_{version}.sbatch"
        write_met_restore_job(path, work, version, start, end, MET_ROOT / version,
                              time="12:00:00", periods=met_periods(of_version))  # fmt: skip
        lines += [f"r_{version}=$(sbatch --parsable {path.name})",
                  f'echo "met restore {version}: job $r_{version}"']  # fmt: skip
        restore_of[version] = f"$r_{version}"
    ukv_restore = ""
    if ukv:
        start, end = batches["met_start"].min(), batches["met_end"].max()
        version = ukv_version_for_period(start, end)
        path = work / f"restore_{version.name}.sbatch"
        write_met_restore_job(path, work, version.name, start, end, MET_ROOT / version.name,
                              time="12:00:00", periods=met_periods(batches))  # fmt: skip
        lines += [f"r_ukv=$(sbatch --parsable {path.name})", 'echo "UKV met restore: job $r_ukv"']
        ukv_restore = ":$r_ukv"
    for batch in batches.itertuples():
        after = restore_of[batch.met_version] + ukv_restore
        job = f"batches/{batch.batch}/job.sbatch"
        lines += [f"j=$(sbatch --parsable --dependency=afterok:{after} {job})",
                  f'echo "{batch.batch}: job $j"']  # fmt: skip
    (work / "submit.sh").write_text("\n".join(lines) + "\n")


def write_batch_input(batch_folder):
    """Write a batch's NAME input from its days' surface-pressure runs (run by the batch's job).

    For each day: ``prepare.day_release_inputs`` (surface pressure, release groups, column
    weights in the day folder). Then the days are combined (``batching.combine_column_days``) and
    written: in each day folder its ``release_plan.csv`` and ``species.csv`` with the batch's
    source and species names (what ``processing.read_day`` picks from the batch's output), and in
    the batch folder the combined ``release_plan.csv`` (with ``day`` and ``day_source_name``),
    ``column_weights.csv``, ``species.csv`` and ``input.txt``.

    Raises:
        ValueError if the days need different met versions or settings, or from
        ``day_release_inputs`` and ``combine_column_days``.
    """
    batch_folder = Path(batch_folder)
    info = json.loads((batch_folder / "batch.json").read_text())
    days, inputs = {}, {}
    for day_folder in info["days"]:
        day = day_release_inputs(day_folder)
        key = f"{day['site'].name}/{day['day']:%Y%m%d}"
        days[key] = (day["plan"], day["weights"])
        inputs[key] = (Path(day_folder), day)
    plan, weights, species = combine_column_days(days)

    first = next(iter(inputs.values()))[1]
    settings = run_settings(first["site"], batch_folder, pd.Timestamp(info["first_day"]),
                            info["threads"], info["test"], info["ukv"],
                            last_day=pd.Timestamp(info["last_day"]))  # fmt: skip
    gases = None
    for key, (day_folder, day) in inputs.items():
        if day["site"].domain.name != first["site"].domain.name:
            raise ValueError(
                f"{key}: domain {day['site'].domain.name}, not {first['site'].domain.name}"
            )
        if gases is None:
            gases = column_gases(day["info"])
        elif column_gases(day["info"]) != gases:
            raise ValueError(f"{key}: gases {column_gases(day['info'])}, not {gases}")
        own = run_settings(day["site"], day_folder, day["day"], info["threads"], info["test"],
                           info["ukv"])  # fmt: skip
        if (own.met_version, own.nested_met_version) != (settings.met_version,
                                                         settings.nested_met_version):  # fmt: skip
            raise ValueError(
                f"{key}: met {own.met_version.name}, batch {settings.met_version.name}"
            )
        of_day = plan[plan["day"] == key]
        of_day.to_csv(day_folder / "release_plan.csv", index=False)
        species[species["day"] == key].drop(columns="day").to_csv(day_folder / "species.csv",
                                                                  index=False)  # fmt: skip
    plan.to_csv(batch_folder / "release_plan.csv", index=False)
    weights.to_csv(batch_folder / "column_weights.csv", index=False)
    species.to_csv(batch_folder / "species.csv", index=False)
    write_name_input(batch_folder / "input.txt", plan, settings, weights, species)
    print(f"{batch_folder}: {len(inputs)} site-days, {species['sounding_id'].nunique()} soundings, "
          f"{plan['release_group'].nunique()} release groups, {len(plan)} releases, "
          f"{len(species)} species; met {settings.met_version.name}")  # fmt: skip
    return plan


def main(argv):
    args = [a for a in argv if not a.startswith("--")]
    options = dict(a.removeprefix("--").split("=", 1) for a in argv if "=" in a)
    if args[0] == "batch-input":
        write_batch_input(args[1])
    elif args[0] == "prepare":
        work, first, last = args[1:4]
        sites = (options["sites"].split(",") if "sites" in options
                 else [name for name, s in SITES.items() if s.em27_code is not None])  # fmt: skip
        prepare_network(em27.PRODUCT, work, first, last, sites,
                        gases=tuple(options["gases"].split(",")) if "gases" in options else None,
                        ukv="--ukv" in argv, bad_met=options.get("bad-met"),
                        max_soundings=int(options.get("max-soundings", MAX_SOUNDINGS)),
                        max_days=int(options.get("max-days", MAX_DAYS)),
                        test="--test" in argv)  # fmt: skip
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
