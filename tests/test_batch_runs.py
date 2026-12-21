"""Batched network runs (D37): batch assignment, combining site-days, the bad-met check, and
reading a day's part of a batch's output."""

import json

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from name_satellite import processing
from name_satellite.batch_runs import bad_met_for_day, em27_site_days, month_folder_for
from name_satellite.batching import assign_batches, combine_column_days
from name_satellite.domains import SITES


def site_days(rows):
    return pd.DataFrame(rows, columns=["site", "day", "soundings", "met_version"])


def test_batches_respect_soundings_days_and_met_version():
    days = site_days([
        ("EM27-WEY", "2025-05-01", 10, "Mk11"),
        ("EM27-GUE", "2025-05-01", 10, "Mk11"),
        ("EM27-WEY", "2025-05-03", 10, "Mk11"),  # 30 soundings: still batch 1
        ("EM27-WEY", "2025-05-04", 5, "Mk11"),  # would make 35 > 30: batch 2
        ("EM27-WEY", "2025-05-12", 5, "Mk11"),  # 9 days after batch 2's first: batch 3
        ("EM27-WEY", "2025-05-13", 5, "Mk12"),  # new met version: batch 4
    ])  # fmt: skip
    out = assign_batches(days, max_soundings=30, max_days=7)
    assert out["batch"].tolist() == [1, 1, 1, 2, 3, 4]
    assert out.groupby("batch")["soundings"].sum().max() <= 30


def test_a_site_day_over_the_limit_is_refused():
    with pytest.raises(ValueError, match="more than 5 soundings"):
        assign_batches(site_days([("EM27-WEY", "2025-05-01", 6, "Mk11")]), 5, 7)


def plan_and_weights(groups, sounding_prefix, n_levels=2):
    """A tiny release plan (one release per group and level) and its column weights."""
    rows, weights = [], []
    for g in groups:
        for level in range(1, n_levels + 1):
            rows.append({"release_group": g, "level_number": level})
            weights.append((f"{g}", g, "ch4", level, 0.5))
    plan = pd.DataFrame(rows)
    plan.insert(0, "source_name", [f"SourceID_{n}" for n in range(1, len(plan) + 1)])
    return plan, pd.DataFrame(weights, columns=["sounding_id", "release_group", "gas",
                                                "level_number", "weight"])  # fmt: skip


def test_combined_days_number_sources_and_species_over_the_run():
    a = plan_and_weights(["WEY-1", "WEY-2"], "WEY")
    b = plan_and_weights(["GUE-1"], "GUE")
    plan, weights, species = combine_column_days({"EM27-WEY/20250512": a, "EM27-GUE/20250512": b})
    assert plan["source_name"].tolist() == [f"SourceID_{n}" for n in range(1, 7)]
    expected = ["SourceID_1", "SourceID_2", "SourceID_3", "SourceID_4", "SourceID_1", "SourceID_2"]
    assert plan["day_source_name"].tolist() == expected
    gue = plan[plan["day"] == "EM27-GUE/20250512"]
    assert set(gue["release_group"]) == {"GUE-1"}
    assert gue["source_name"].tolist() == ["SourceID_5", "SourceID_6"]
    assert species["species"].tolist() == ["C1_XCH4", "C2_XCH4", "C3_XCH4"]
    assert species.set_index("sounding_id").loc["GUE-1", "day"] == "EM27-GUE/20250512"
    assert len(weights) == 6


def test_a_release_group_in_two_days_is_refused():
    a = plan_and_weights(["WEY-1"], "WEY")
    with pytest.raises(ValueError, match="more than one day"):
        combine_column_days({"EM27-WEY/20250512": a, "EM27-WEY/20250513": a})


def test_bad_met_covers_31_days_before_to_the_day_after():
    bad = pd.DataFrame({"met_version": ["UKV"], "start": [pd.Timestamp("2026-01-24 11:00")],
                        "end": [pd.Timestamp("2026-01-24 11:00")]})  # fmt: skip
    assert len(bad_met_for_day("2026-01-23", bad)) == 1  # the day after the day
    assert len(bad_met_for_day("2026-01-22", bad)) == 0
    assert len(bad_met_for_day("2026-02-24", bad)) == 1  # 31 days before
    assert len(bad_met_for_day("2026-02-25", bad)) == 0


def test_site_days_from_file_names(tmp_path):
    folder = tmp_path / "weybourne"
    folder.mkdir()
    for name in ["gemini_uk_SN117_wey_250512.nc", "gemini_uk_SN117_wey_250514.nc",
                 "gemini_uk_SN118_wey_250512.nc", "gemini_uk_SN117_wey_250601.nc"]:  # fmt: skip
        (folder / name).touch()
    days = em27_site_days([SITES["EM27-WEY"]], "2025-05-01", "2025-05-31", root=tmp_path)
    assert days["day"].dt.strftime("%Y%m%d").tolist() == ["20250512", "20250514"]
    assert (days["site"] == "EM27-WEY").all()


def test_a_batched_day_reads_only_its_part_of_the_batch_output(tmp_path, monkeypatch):
    """read_day picks the day's sources' fate records and its groups' met from the batch."""
    site = SITES["EM27-WEY"]
    day_folder = month_folder_for(tmp_path, "EM27 PROFFAST v2.4", site, "2025-05-12", True)
    day_folder = day_folder / "20250512"
    day_folder.mkdir(parents=True)
    (day_folder / "day.json").write_text(json.dumps({
        "product": "EM27 PROFFAST v2.4", "site": site.name, "day": "2025-05-12", "threads": 4,
        "test": False, "ukv": True, "gases": ["ch4"]}))  # fmt: skip
    (day_folder / "batch.json").write_text(json.dumps({"batch_folder": str(tmp_path / "B001")}))
    xr.Dataset({"sounding_id": ("sounding_id", ["WEY-1"])}).to_netcdf(
        day_folder / "obs_EM27-WEY_20250512.nc"
    )
    pd.DataFrame({"sounding_id": ["WEY-1"], "release_group": ["WEY-1"]}).to_csv(
        day_folder / "release_groups.csv", index=False
    )
    # The day's releases are the batch's sources 3 and 4.
    pd.DataFrame({"source_name": ["SourceID_3", "SourceID_4"], "release_group": ["WEY-1"] * 2,
                  "level_number": [1, 2],
                  "release_start": ["2025-05-12 10:00"] * 2,
                  "release_end": ["2025-05-12 09:00"] * 2}).to_csv(
        day_folder / "release_plan.csv", index=False)  # fmt: skip
    pd.DataFrame({"sounding_id": ["WEY-1"], "gas": ["ch4"], "species": ["C2_XCH4"]}).to_csv(
        day_folder / "species.csv", index=False
    )
    particles = pd.DataFrame({"source_number": [1, 2, 3, 3, 4, 5],
                              "particle_index": [1, 1, 1, 2, 1, 1],
                              "age_hours": np.ones(6)})  # fmt: skip
    met = pd.DataFrame({"release_group": ["GUE-1", "WEY-1", "GUE-2"], "pressure_pa": [1, 2, 3]})
    seen = []

    def fake_output(run_folder, label):
        seen.append((run_folder, label))
        return {"fields": "batch fields", "particles": particles, "met": met,
                "name_version": "NAME III (version 8.7.1)"}  # fmt: skip

    monkeypatch.setattr(processing, "read_run_output", fake_output)
    monkeypatch.setattr(processing, "drop_repeated_fate_records", lambda p, max_gap_seconds: p)
    day = processing.read_day(day_folder)
    assert seen == [(str(tmp_path / "B001"), "species")]
    assert sorted(day["particles"]["source_number"]) == [3, 3, 4]
    assert day["met"]["release_group"].tolist() == ["WEY-1"]
    assert day["fields"] == "batch fields"
    assert day["species"]["species"].tolist() == ["C2_XCH4"]


def test_met_periods_merge_overlaps_and_keep_gaps():
    """Restores cover only the batches' met periods, so missing met between is not asked for."""
    from name_satellite.batch_runs import met_periods

    batches = pd.DataFrame({
        "met_start": ["2026-08-20T08:00", "2026-07-25T10:00", "2026-09-24T08:00"],
        "met_end": ["2026-09-20T13:00", "2026-08-25T12:00", "2026-11-02T15:00"],
    })  # fmt: skip
    assert met_periods(batches) == [
        ("2026-07-25T10:00", "2026-09-20T13:00"),
        ("2026-09-24T08:00", "2026-11-02T15:00"),
    ]


def test_restore_job_has_one_command_per_period(tmp_path):
    from name_satellite.lotus import write_met_restore_job

    periods = [("2026-07-25T10:00", "2026-09-20T13:00"), ("2026-09-24T08:00", "2026-11-02T15:00")]
    text = write_met_restore_job(tmp_path / "r.sbatch", tmp_path, "UM1p5km_Mk4PT", None, None,
                                 "/m", periods=periods).read_text()  # fmt: skip
    assert text.count("name_satellite.met_restore") == 2
    assert "set -e" in text  # a failed period fails the job
    assert "UM1p5km_Mk4PT 2026-09-24T08:00 2026-11-02T15:00 /m" in text
