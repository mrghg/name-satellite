"""Future-method checks: is a run complete, and do the runs of a month belong together?

Where this sits
---------------
    ``future.setup`` -> NAME on LOTUS2 -> ``future.processing`` (uses **future.run_checks**)

In: a day's run folder (written by ``future.setup``, run by NAME) and the month's ``summary.csv``.
Out: nothing, or a ValueError saying what is wrong; and the settings of a run, which
``future.processing`` compares between days and writes in the month file. Next step: the month's
footprint and particle-end files.

Why: NAME can lose particles and still exit normally. End positions are divided by the number of
particle records, so a release that lost particles would still sum to 1 and look correct.
"""

import calendar
import dataclasses
import json
from pathlib import Path

import numpy as np
import pandas as pd

from name_satellite.future.setup import (
    MAX_AGE_HOURS,
    RUN_RECORD,
    Options,
    name_executable,
    particles_per_release,
)

ERROR_FILE = "inputError.txt"  # NAME names it after the input file, input.txt
PARTICLE_FILE = Path("output") / "Particles_C1.txt"

# Fate codes of the patched NAME (X20): bit flags.
LEFT_DOMAIN = 8  # the particle left the domain (unbounded sideways, so through the top)
REACHED_MAX_AGE = 16
KNOWN_FATE_CODES = (LEFT_DOMAIN, REACHED_MAX_AGE, LEFT_DOMAIN + REACHED_MAX_AGE)

# Particles NAME released, by (particles per second, release duration in s), where that is not
# rate x duration + 1 (``setup.particles_per_release``): 600, not 601, at 10/s for 60 s, in every
# release of every run so far (dev/notes/name-behaviour.md).
RELEASED_EXCEPTIONS = {(10, 60): 600}
# (rate, duration) pairs whose count has been seen in runs, so that it can be checked exactly.
VERIFIED_RELEASES = {(30, 60), (10, 60), (3, 60)}

# Options that change how a run is carried out or what else it writes, not the footprints.
OPERATIONAL_OPTIONS = ("threads", "prefetch", "detailed_timers",
                       "trajectory_particles_per_release", "trajectory_interval_hours")  # fmt: skip
NOT_RECORDED = "not recorded"


# ---------------------------------------------------------------------------------------------
# One run
# ---------------------------------------------------------------------------------------------


def run_problems(run_folder):
    """Quick look at a run folder: a list of what is missing or wrong (empty if nothing).

    NAME's error file must exist and be empty: NAME can exit normally after losing particles, and
    then says so only there.
    """
    run_folder = Path(run_folder)
    if not run_folder.is_dir():
        return [f"{run_folder.name}: no run folder"]
    problems = []
    error_file = run_folder / ERROR_FILE
    if not error_file.exists():
        problems.append(f"{run_folder.name}: no {ERROR_FILE} (did NAME run?)")
    elif error_file.stat().st_size > 0:
        first_line = error_file.read_text(errors="replace").strip().split("\n")[0]
        problems.append(f"{run_folder.name}: NAME reported errors in {ERROR_FILE}: {first_line}")
    particle_file = run_folder / PARTICLE_FILE  # the jobs may gzip it after a successful run
    if not (particle_file.exists() or Path(f"{particle_file}.gz").exists()):
        problems.append(f"{run_folder.name}: no {PARTICLE_FILE} (did NAME finish?)")
    return problems


def expected_particles(plan):
    """How many particles each release of a plan should have: (smallest, largest) count.

    The two are equal for rates and durations seen in earlier runs (``VERIFIED_RELEASES``).
    For others NAME may release rate x duration or one more, and either is accepted.
    Returns two integer Series indexed as ``plan``.
    """
    largest = particles_per_release(plan)
    smallest = largest.copy()
    seconds = (plan["release_start"] - plan["release_end"]).dt.total_seconds()
    for i in plan.index:
        release = (plan.loc[i, "particles_per_second"], seconds[i])
        if release in RELEASED_EXCEPTIONS:
            smallest[i] = largest[i] = RELEASED_EXCEPTIONS[release]
        elif release not in VERIFIED_RELEASES:
            smallest[i] = largest[i] - 1
    return smallest, largest


def check_particles(particles, plan, max_age_hours, run_name=""):
    """Every particle released has exactly one valid end record.

    Args:
        particles: fate records, repeats removed (``name_output.drop_repeated_fate_records``).
        plan: the run's release plan (``release_plan.csv``).
        max_age_hours: the run's maximum travel time (h).
        run_name: for the error messages.

    Raises:
        ValueError if the releases differ from the plan's, a release has too few or too many
        particles, particle numbers have gaps, or a fate code, position or travel time is not
        possible.
    """
    planned = plan["source_name"].str.removeprefix("SourceID_").astype(int)
    if set(particles["source_number"]) != set(planned):
        differ = sorted(set(particles["source_number"]) ^ set(planned))
        raise ValueError(f"{run_name}: releases without end records, or not in the plan: "
                         f"{differ[:5]} ({len(differ)} in all)")  # fmt: skip

    # Particles are numbered 1..n within a release. Comparing n with the plan also finds
    # particles missing from the end of the sequence, which leave no gap.
    index = particles.groupby("source_number")["particle_index"]
    count = index.size().reindex(planned).to_numpy()
    smallest, largest = expected_particles(plan)
    wrong = (count < smallest.to_numpy()) | (count > largest.to_numpy())
    if wrong.any():
        k = np.flatnonzero(wrong)[0]
        raise ValueError(f"{run_name}: {wrong.sum()} releases have the wrong number of particles, "
                         f"e.g. {plan['source_name'].iloc[k]}: {count[k]}, expected "
                         f"{largest.iloc[k]}")  # fmt: skip
    gaps = (index.min() != 1) | (index.max() != index.size()) | (index.nunique() != index.size())
    if gaps.any():
        raise ValueError(f"{run_name}: particle numbers have gaps or repeats in releases "
                         f"{list(gaps[gaps].index[:5])}")  # fmt: skip

    code = particles["fate_code"]
    if not code.isin(KNOWN_FATE_CODES).all():
        raise ValueError(f"{run_name}: unknown fate codes "
                         f"{sorted(set(code) - set(KNOWN_FATE_CODES))}")  # fmt: skip
    # NaN fails every one of these comparisons, so it is caught too.
    if not (particles["lon"].between(-180, 180) & particles["lat"].between(-90, 90)
            & (particles["z"] >= 0) & np.isfinite(particles["z"])).all():  # fmt: skip
        raise ValueError(f"{run_name}: end positions outside the globe or below the ground")
    age_tolerance = 0.001  # h; NAME prints the travel time to a few decimals
    age = particles["age_hours"]
    if not age.between(0, max_age_hours + age_tolerance).all():
        raise ValueError(f"{run_name}: travel times outside 0..{max_age_hours} h")
    stopped_early = (code == REACHED_MAX_AGE) & (age < max_age_hours - age_tolerance)
    if stopped_early.any():
        raise ValueError(f"{run_name}: {stopped_early.sum()} particles stopped before the "
                         f"maximum travel time without leaving the domain")  # fmt: skip


# ---------------------------------------------------------------------------------------------
# A run's settings
# ---------------------------------------------------------------------------------------------


def run_settings_record(run_folder, info, plan):
    """The settings that determine a run's footprints: a flat dict of names and values.

    Args:
        run_folder: the run folder (its ``run_record.json`` and job script are read).
        info: its ``day.json``. plan: its ``release_plan.csv``.

    Runs prepared before ``run_record.json`` existed (31 Dec 2026) get "not recorded" for what
    only that file holds.
    """
    run_folder = Path(run_folder)
    # Options added after a run was prepared: their value then. "sources" was the only layout.
    options = dataclasses.asdict(Options()) | {"layout": "sources"} | info["options"]
    if options.pop("test"):
        options["max_age_hours"] = 1
    for name in OPERATIONAL_OPTIONS:
        options.pop(name)
    # The footprint file's own "layout" attribute names the file format.
    options["release_layout"] = options.pop("layout")

    record_file = run_folder / RUN_RECORD
    record = json.loads(record_file.read_text()) if record_file.exists() else {}
    names = ("name_executable_sha256", "met_version", "random_seed", "sync_minutes",
             "domain_top_m_agl", "min_bl_depth_m", "mesoscale_motions",
             "surface_layer_depth_m")  # fmt: skip
    seconds = (plan["release_start"] - plan["release_end"]).dt.total_seconds()
    rates = plan.groupby("level_number")["particles_per_second"].unique()
    return {
        "product": info["product"],
        "site": info["site"],
        **options,
        "name_executable": record.get("name_executable")
        or name_executable(run_folder / "job.sbatch"),
        **{name: record.get(name, NOT_RECORDED) for name in names},
        "release_seconds": ", ".join(f"{s:g}" for s in sorted(seconds.unique())),
        "particles_per_second_by_level": ", ".join(
            "/".join(f"{r:g}" for r in sorted(level)) for level in rates
        ),
    }


def code_versions_of_run(run_folder, info):
    """Commits of this repository that prepared the run and wrote its NAME input: (str, str).

    "+changes" marks code with uncommitted changes.
    """
    file = Path(run_folder) / "code_version.json"
    wrote_input = json.loads(file.read_text()) if file.exists() else None

    def text(version):
        if version is None:
            return NOT_RECORDED
        return version["commit"] + ("+changes" if version["uncommitted_changes"] else "")

    return text(info.get("prepared_with")), text(wrote_input)


# ---------------------------------------------------------------------------------------------
# A month
# ---------------------------------------------------------------------------------------------


def month_days(month_folder, days=None):
    """Which days to process, checked against the month's ``summary.csv``.

    Args:
        month_folder: written by ``future.setup.prepare_month``.
        days: days to process ("YYYYMMDD"), or None for every day prepared.

    Returns:
        (chosen, complete, not_run): the days to process, sorted; whether they are everything
        there is for the calendar month; and {day: reason} for the days with nothing to run (no L2
        file, no soundings).

    Raises:
        ValueError if a day asked for was not prepared, or a day folder is not in the summary.
    """
    month_folder = Path(month_folder)
    summary = pd.read_csv(month_folder / "summary.csv")
    summary["day"] = pd.to_datetime(summary["day"])
    summary["name"] = summary["day"].dt.strftime("%Y%m%d")
    is_prepared = summary["status"] == "prepared"
    prepared = sorted(summary.loc[is_prepared, "name"])
    not_run = dict(summary.loc[~is_prepared, ["name", "status"]].itertuples(index=False))

    folders = {p.name for p in month_folder.iterdir()
               if p.is_dir() and p.name.isdigit() and len(p.name) == 8}  # fmt: skip
    if folders - set(prepared):
        raise ValueError(f"{month_folder}: day folders not in summary.csv: "
                         f"{sorted(folders - set(prepared))}")  # fmt: skip
    chosen = prepared if days is None else sorted(set(days))
    if set(chosen) - set(prepared):
        raise ValueError(
            f"{month_folder}: days not prepared: {sorted(set(chosen) - set(prepared))}"
        )
    if not chosen:
        raise ValueError(f"No days to process in {month_folder}")

    first = summary["day"].min()
    n_calendar_days = calendar.monthrange(first.year, first.month)[1]
    complete = chosen == prepared and summary["name"].nunique() == n_calendar_days
    return chosen, complete, not_run


def check_runs_finished(month_folder, days):
    """Raise a ValueError naming every day whose run is missing, unfinished or had errors."""
    problems = [p for day in days for p in run_problems(Path(month_folder) / day)]
    if problems:
        raise ValueError("Runs not fit to process (choose the others with --days for a subset "
                         "file):\n  " + "\n  ".join(problems))  # fmt: skip


def check_same_settings(settings_by_day):
    """Raise a ValueError if days were run with different settings.

    settings_by_day: {day: ``run_settings_record``}.
    """
    days = list(settings_by_day)
    first = settings_by_day[days[0]]
    for day in days[1:]:
        other = settings_by_day[day]
        differ = [f"{name}: {first.get(name)} / {other.get(name)}"
                  for name in sorted(set(first) | set(other))
                  if first.get(name) != other.get(name)]  # fmt: skip
        if differ:
            raise ValueError(f"{days[0]} and {day} were run with different settings: "
                             + "; ".join(differ))  # fmt: skip


def run_max_age_hours(options):
    """A run's maximum travel time (h) from the options in its ``day.json``."""
    # Runs prepared before Options.max_age_hours existed travelled MAX_AGE_HOURS.
    return 1 if options["test"] else options.get("max_age_hours", MAX_AGE_HOURS)
