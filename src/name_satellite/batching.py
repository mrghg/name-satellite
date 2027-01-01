"""Several days of soundings in one NAME run (batching), and splitting the output back into days.

Two uses:

* Satellite days (``combine_release_plans``, ``split_batched_output``): optional and NOT used by
  ``prepare`` (one NAME run per day). Tested in stage 2 (1-7 Jan 2013), where it saved little
  compute, because particle work dominates those runs.
* Ground-based column sites (EM27, D37; ``assign_batches``, ``combine_column_days``, used by
  ``batch_runs``): several sites and up to a week of days in one run. Here most of the
  run time is outside the particle loop, whatever the number of soundings (30-day UKV back-runs,
  ~330 GB of met read per run; measured with the NAME build before D38),
  so one run for a week of all sites reads the met once instead of once per site-day. Each day
  keeps its own folder; in it, the release plan and species names are the batch's, so processing
  reads the batch's output and keeps that day's part (``processing.read_day``).

Where this sits (see docs/workflow.md)
--------------------------------------
    2. release plan per day  ->  **combine days**  ->  3. write NAME input  ->  4. run NAME
    5. read NAME output  ->  **split into days**  ->  6. process each day as usual

Why batch: each NAME run reads the met for its whole integration window, and a day's soundings
need the 30 days of met before them. A run per day therefore reads mostly the same met as the
day before; one run for several days reads the overlap only once. Each particle still travels
for at most the maximum travel time, so footprints are unchanged as long as the window covers
every release (``integration="all_releases"``, deviation X18).

Naming: NAME needs unique source names within a run, so the combined plan numbers the sources
consecutively (``SourceID_1 .. SourceID_N`` over all days, in day order) and keeps each source's
per-day name in ``day_source_name``. Splitting reverses this, so each day's output looks exactly
like that of a one-day run (``SourceID_1 ..`` in that day's order) and goes through the same
processing.

Limit: NAME 8.7.1 allows at most 3,000 field requests per output time. Every source has one
time-integrated field request at the same time, so a batched run can hold at most 3,000 sources.

Second limit: one output group (one fields file) cannot hold all of them: NAME refuses output lines
it considers too long, and checks this only when it first writes, i.e. at the END of the run. The
first 7-day batch (2,720 sources in one group) failed after 8 h; 2,000 per group works
(dev/notes/name-behaviour.md).
``name_input`` therefore splits the field requests into output groups of at most 2,000
(``fields_output_group``), and ``name_output.read_fields_folder`` reads them back together.
"""

import pandas as pd

from name_satellite.releases import column_species

MAX_SOURCES_PER_RUN = 3000  # NAME 8.7.1: field requests per output time


def combine_release_plans(plans_by_day):
    """Combine one-day release plans into the plan for a single NAME run.

    Args:
        plans_by_day: dict {day label (e.g. "20130101"): release plan from
            ``releases.build_release_plan``}, in the order the sources should appear.

    Returns:
        DataFrame with the same columns, plus ``day`` and ``day_source_name`` (the name in the
        one-day plan); ``source_name`` becomes ``SourceID_<n>`` numbered over the whole run.

    Raises:
        ValueError if a day's plan is not named SourceID_1..n in order, or the run would exceed
        NAME's limit of MAX_SOURCES_PER_RUN sources.
    """
    parts = []
    for day, plan in plans_by_day.items():
        expected = [f"SourceID_{n}" for n in range(1, len(plan) + 1)]
        if plan["source_name"].tolist() != expected:
            raise ValueError(f"Plan for {day} is not SourceID_1..{len(plan)} in order")
        part = plan.copy()
        part.insert(0, "day", day)
        part.insert(1, "day_source_name", part["source_name"])
        parts.append(part)
    combined = pd.concat(parts, ignore_index=True)
    if len(combined) > MAX_SOURCES_PER_RUN:
        raise ValueError(
            f"{len(combined)} sources in one run; NAME allows at most {MAX_SOURCES_PER_RUN}"
        )
    combined["source_name"] = [f"SourceID_{n}" for n in range(1, len(combined) + 1)]
    return combined


def split_batched_output(fields, particles, combined_plan, day):
    """The part of a batched run's output that belongs to one day, renamed as a one-day run.

    Args:
        fields: ``name_output.read_fields`` output of the batched run (dim ``source``).
        particles: particle DataFrame of the batched run with a 1-based ``source_number``
            (the position of the source in the input file = n in ``SourceID_<n>``).
        combined_plan: the plan from ``combine_release_plans`` used to write the run.
        day: day label, as in ``combined_plan["day"]``.

    Returns:
        (fields, particles) for that day only: sources renamed to the day's own
        ``SourceID_1..n``, and particle ``source_number`` renumbered to match.
    """
    of_day = combined_plan[combined_plan["day"] == day]
    if of_day.empty:
        raise ValueError(f"No sources for day {day} in the combined plan")

    day_fields = fields.sel(source=of_day["source_name"].to_numpy())
    day_fields = day_fields.assign_coords(source=of_day["day_source_name"].to_numpy())

    # Global source number -> number within the day (both 1-based).
    global_numbers = of_day["source_name"].str.removeprefix("SourceID_").astype(int)
    day_numbers = of_day["day_source_name"].str.removeprefix("SourceID_").astype(int)
    renumber = dict(zip(global_numbers, day_numbers, strict=True))
    day_particles = particles[particles["source_number"].isin(renumber)].copy()
    day_particles["source_number"] = day_particles["source_number"].map(renumber)
    return day_fields, day_particles.reset_index(drop=True)


# ---------------------------------------------------------------------------------------------
# Ground-based column sites (EM27, D37): several sites and days per run
# ---------------------------------------------------------------------------------------------


def assign_batches(days, max_soundings, max_days):
    """Put site-days into batches: consecutive in time, one met version each.

    Greedy, in order of (met version, day, site): a batch takes the next site-day unless that
    would give it more than ``max_soundings`` soundings, or more than ``max_days`` calendar days
    from its first day to its last, or a different met version. A site-day is never split.

    Args:
        days: DataFrame, one row per site-day, with ``day`` (date), ``site``, ``soundings``
            (number) and ``met_version`` (name).
        max_soundings: most soundings per run (run time grows with particles).
        max_days: most calendar days per run (the met window is 30 days + the batch's span).

    Returns:
        ``days`` sorted as above, with a ``batch`` column (1, 2, ...).

    Raises:
        ValueError if one site-day alone has more than ``max_soundings`` soundings.
    """
    if (days["soundings"] > max_soundings).any():
        raise ValueError(f"A site-day has more than {max_soundings} soundings")
    ordered = days.assign(day=pd.to_datetime(days["day"])).sort_values(
        ["met_version", "day", "site"], kind="stable"
    )
    batch, numbers = 0, []
    first_day, version, count = None, None, 0
    for row in ordered.itertuples():
        full = count + row.soundings > max_soundings
        long = first_day is not None and (row.day - first_day).days + 1 > max_days
        if batch == 0 or full or long or row.met_version != version:
            batch += 1
            first_day, version, count = row.day, row.met_version, 0
        count += row.soundings
        numbers.append(batch)
    return ordered.assign(batch=numbers).reset_index(drop=True)


def combine_column_days(days):
    """Combine several site-days' release plans and column weights into one NAME run's.

    Sources are renumbered over the run (``combine_release_plans``) and the column species
    named over the run (``releases.column_species``: ``C<n>_<GAS>``, soundings numbered in day
    order). Release groups are matched by ID (a group's ID is its earliest sounding's ID, unique
    across sites and days).

    Args:
        days: dict {day key, e.g. "EM27-WEY/20250512": (plan, weights)}: each day's release plan
            (SourceID_1..n) and column weights (``releases.column_weights_table``).

    Returns:
        (plan, weights, species): the run's plan (with ``day`` = the key and
        ``day_source_name``), all weights (with ``day``) and the run's species table (sounding_id,
        gas, species, day).

    Raises:
        ValueError if a release group or sounding appears in two days, or a day's weights name
        groups that are not in its plan.
    """
    plan = combine_release_plans({key: p for key, (p, _) in days.items()})
    parts = []
    for key, (day_plan, weights) in days.items():
        if not set(weights["release_group"]) <= set(day_plan["release_group"]):
            raise ValueError(f"{key}: column weights for groups not in the release plan")
        parts.append(weights.assign(day=key))
    weights = pd.concat(parts, ignore_index=True)
    groups_per_day = plan.groupby("release_group")["day"].nunique()
    if (groups_per_day > 1).any():
        repeated = list(groups_per_day.index[groups_per_day > 1])
        raise ValueError(f"Release groups in more than one day: {repeated[:3]}")
    soundings_per_day = weights.groupby("sounding_id")["day"].nunique()
    if (soundings_per_day > 1).any():
        raise ValueError("A sounding appears in more than one day")
    species = column_species(weights)
    day_of = weights.drop_duplicates("sounding_id").set_index("sounding_id")["day"]
    species["day"] = species["sounding_id"].map(day_of)
    return plan, weights, species
