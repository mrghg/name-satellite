"""Tests for the future method's safeguards: complete runs, consistent months, safe files."""

import json

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from name_satellite.future import processing
from name_satellite.future.particle_ends import (
    combine_particle_ends,
    particle_ends_of_run,
    write_particle_ends,
)
from name_satellite.future.run_checks import (
    check_particles,
    check_same_settings,
    expected_particles,
    month_days,
    run_problems,
    run_settings_record,
)
from name_satellite.future.write_netcdf import write_new_file


def small_plan(group="g1", rates=(30, 10, 3)):
    """One release group with a one-minute release per rate."""
    start = pd.Timestamp("2013-01-07 15:01")
    return pd.DataFrame(
        {
            "source_name": [f"SourceID_{n}" for n in range(1, len(rates) + 1)],
            "level_number": range(1, len(rates) + 1),
            "release_start": start,
            "release_end": start - pd.Timedelta(minutes=1),
            "particles_per_second": rates,
            "release_group": group,
        }
    )


def complete_particles(counts=(1801, 600, 181), max_age_hours=240.0):
    """End records of every particle, all but one stopped at the maximum travel time."""
    tables = []
    for source, n in enumerate(counts, start=1):
        tables.append(
            pd.DataFrame(
                {
                    "source_number": source,
                    "particle_index": np.arange(1, n + 1),
                    "lon": np.linspace(-179.99999, 179.99999, n),
                    "lat": np.linspace(-60.0, 60.0, n),
                    "z": np.linspace(1.0, 19999.0, n),
                    "age_hours": max_age_hours,
                    "fate_code": 16,
                }
            )
        )
    particles = pd.concat(tables, ignore_index=True)
    particles.loc[5, ["z", "age_hours", "fate_code"]] = [20003.0, 100.5, 8]
    return particles


# --- one run -----------------------------------------------------------------------------------


def test_expected_particles_are_exact_for_known_rates_only():
    smallest, largest = expected_particles(small_plan(rates=(30, 10, 3, 7)))
    assert largest.tolist() == [1801, 600, 181, 421]
    assert smallest.tolist() == [1801, 600, 181, 420]


def test_complete_run_passes():
    check_particles(complete_particles(), small_plan(), 240)


@pytest.mark.parametrize("lost", [0, 700, 1800])  # first, middle and last particle of release 1
def test_one_missing_particle_is_found(lost):
    with pytest.raises(ValueError, match="wrong number of particles"):
        check_particles(complete_particles().drop(index=lost), small_plan(), 240)


def test_release_without_records_is_found():
    particles = complete_particles()
    with pytest.raises(ValueError, match="without end records"):
        check_particles(particles[particles["source_number"] != 2], small_plan(), 240)


@pytest.mark.parametrize(
    ("column", "value", "message"),
    [
        ("particle_index", 2, "gaps or repeats"),
        ("fate_code", 0, "unknown fate codes"),
        ("lat", 91.0, "outside the globe"),
        ("z", np.nan, "outside the globe"),
        ("age_hours", 240.1, "travel times outside"),
        ("age_hours", 200.0, "stopped before"),
    ],
)
def test_impossible_record_is_found(column, value, message):
    particles = complete_particles()
    particles.loc[10, column] = value
    with pytest.raises(ValueError, match=message):
        check_particles(particles, small_plan(), 240)


def test_run_with_name_errors_is_a_problem(tmp_path):
    (tmp_path / "output").mkdir()
    (tmp_path / "output" / "Particles_C1.txt").write_text("records")
    assert "did NAME run?" in run_problems(tmp_path)[0]
    (tmp_path / "inputError.txt").write_text("")
    assert run_problems(tmp_path) == []
    (tmp_path / "inputError.txt").write_text("ERROR: particle lost\n")
    assert "particle lost" in run_problems(tmp_path)[0]


def test_particle_file_may_be_gzipped_but_not_missing(tmp_path):
    (tmp_path / "output").mkdir()
    (tmp_path / "inputError.txt").write_text("")
    assert "did NAME finish?" in run_problems(tmp_path)[0]
    (tmp_path / "output" / "Particles_C1.txt.gz").write_bytes(b"records")
    assert run_problems(tmp_path) == []


# --- settings ----------------------------------------------------------------------------------


def write_run_folder(folder, options=None, record=None):
    """A run folder with a day.json-like dict (returned), job script and run record."""
    folder.mkdir()
    (folder / "job.sbatch").write_text("time mpirun -np 1 /name/nameiii.exe /run/input.txt\n")
    if record is not None:
        (folder / "run_record.json").write_text(json.dumps(record))
    return {"product": "GOSAT-1 v10.0", "site": "GOSAT-BRAZIL",
            "options": {"test": False, "threads": 2, **(options or {})}}  # fmt: skip


def settings_of(folder, **kwargs):
    return run_settings_record(folder, write_run_folder(folder, **kwargs), small_plan())


def test_days_with_different_settings_are_refused(tmp_path):
    base = settings_of(tmp_path / "a", options={"max_age_hours": 240})
    threads = settings_of(tmp_path / "b", options={"max_age_hours": 240, "threads": 8})
    longer = settings_of(tmp_path / "c", options={"max_age_hours": 720})
    check_same_settings({"a": base, "b": threads})  # threads don't change the footprints
    with pytest.raises(ValueError, match="max_age_hours: 240 / 720"):
        check_same_settings({"a": base, "c": longer})


def test_days_with_different_name_builds_are_refused(tmp_path):
    old = settings_of(tmp_path / "a", record={"name_executable_sha256": "1"})
    new = settings_of(tmp_path / "b", record={"name_executable_sha256": "2"})
    with pytest.raises(ValueError, match="name_executable_sha256"):
        check_same_settings({"a": old, "b": new})


def test_settings_of_an_older_run_say_what_was_not_recorded(tmp_path):
    settings = settings_of(tmp_path / "a")
    assert settings["name_executable"] == "/name/nameiii.exe"
    assert settings["met_version"] == "not recorded"
    assert settings["release_layout"] == "sources"  # the only layout before the option existed
    assert settings["particles_per_second_by_level"] == "30, 10, 3"


def test_run_record_identifies_the_executable(tmp_path):
    import hashlib

    from name_satellite.domains import SITES
    from name_satellite.future.setup import Options, run_settings, write_run_record

    executable = tmp_path / "nameiii.exe"
    executable.write_bytes(b"a build of NAME")
    (tmp_path / "job.sbatch").write_text(f"time mpirun -np 1 {executable} /run/input.txt\n")
    day = pd.Timestamp("2013-01-07")
    settings = run_settings(SITES["GOSAT-BRAZIL"], tmp_path, day, day, Options())
    write_run_record(tmp_path, settings)
    record = json.loads((tmp_path / "run_record.json").read_text())
    assert record["name_executable_sha256"] == hashlib.sha256(b"a build of NAME").hexdigest()
    assert record["met_version"] == "UMG_Mk6PT"
    assert record["domain_top_m_agl"] == 20000


# --- the month ---------------------------------------------------------------------------------


def write_month(folder, prepared, n_days=31):
    """A month folder whose summary lists ``n_days`` days of January, ``prepared`` of them run."""
    folder.mkdir()
    days = pd.date_range("2013-01-01", periods=n_days)
    status = ["prepared" if d.day in prepared else "no L2 file" for d in days]
    pd.DataFrame({"day": days.strftime("%Y-%m-%d"), "status": status}).to_csv(
        folder / "summary.csv", index=False
    )
    for d in prepared:
        (folder / f"201301{d:02d}").mkdir()
    return folder


def test_month_days_knows_a_complete_month_from_a_subset(tmp_path):
    month = write_month(tmp_path / "m", prepared=[1, 2, 5])
    chosen, complete, not_run = month_days(month)
    assert (chosen, complete, len(not_run)) == (["20130101", "20130102", "20130105"], True, 28)
    assert month_days(month, ["20130102"])[:2] == (["20130102"], False)
    with pytest.raises(ValueError, match="not prepared"):
        month_days(month, ["20130103"])
    # Prepared for some days only (prepare --days): not a complete month either.
    assert month_days(write_month(tmp_path / "p", prepared=[1], n_days=1))[1] is False


def test_unlisted_day_folder_is_refused(tmp_path):
    month = write_month(tmp_path / "m", prepared=[1])
    (month / "20130109").mkdir()
    with pytest.raises(ValueError, match="day folders not in summary"):
        month_days(month)


def test_unfinished_days_are_all_named(tmp_path):
    month = write_month(tmp_path / "m", prepared=[1, 2])
    with pytest.raises(ValueError, match=r"(?s)20130101.*20130102"):
        processing.process_month(month)


def test_subset_gets_its_own_file_name_and_nothing_is_overwritten(tmp_path):
    month = write_month(tmp_path / "month", prepared=[1, 2, 5, 9])
    names = [p.name for p in processing.output_paths(month, tmp_path)]
    assert names == ["month.nc", "month_particle_ends.nc"]
    subset, _ = processing.output_paths(month, tmp_path, ["20130105", "20130101"])
    assert subset.name == "month_subset-20130101-20130105.nc"
    (tmp_path / "month_particle_ends.nc").write_text("")
    with pytest.raises(FileExistsError):
        processing.output_paths(month, tmp_path)


def fake_month(tmp_path, monkeypatch, ids_by_day):
    """A finished month whose runs hold only what ``process_month`` itself uses."""
    month = write_month(tmp_path / "month", prepared=[1, 2])
    for day in ids_by_day:
        (month / day / "output").mkdir()
        (month / day / "output" / "Particles_C1.txt").write_text("records")
        (month / day / "inputError.txt").write_text("")
        (month / day / "job.sbatch").write_text("time mpirun -np 1 /name/a.exe input.txt\n")

    def read_run(folder, allow_test=False):
        info = {"product": "p", "site": "s", "options": {"test": False}}
        return {"folder": folder, "info": info, "plan": small_plan(group=f"g{folder.name}"),
                "particles": complete_particles()}  # fmt: skip

    def process_run(run):
        day = run["folder"].name
        ids = ids_by_day[day]
        return xr.Dataset({"time": ("sounding_id", [pd.Timestamp(day)] * len(ids))},
                          coords={"sounding_id": ids},
                          attrs={"max_age_hours": 240, "options": "{}"})  # fmt: skip

    monkeypatch.setattr(processing, "read_run", read_run)
    monkeypatch.setattr(processing, "process_run", process_run)
    return month


def test_process_month_combines_days_and_describes_them(tmp_path, monkeypatch):
    month = fake_month(tmp_path, monkeypatch, {"20130101": ["b", "a"], "20130102": ["c"]})
    ds, ends = processing.process_month(month)
    assert ds["sounding_id"].values.tolist() == ["a", "b", "c"]
    assert ds.attrs["complete_month"] == "yes"
    assert ds.attrs["days"] == "20130101, 20130102"
    assert ds.attrs["name_executable"] == "/name/a.exe"
    assert "D28" not in ds.attrs["decisions_applied"]  # these runs have the older layout
    assert ends.sizes == {"release": 6, "particle": 2 * (1801 + 600 + 181)}


def test_process_month_refuses_a_sounding_in_two_days(tmp_path, monkeypatch):
    month = fake_month(tmp_path, monkeypatch, {"20130101": ["a"], "20130102": ["a"]})
    with pytest.raises(ValueError, match="Soundings in two days"):
        processing.process_month(month)


# --- files -------------------------------------------------------------------------------------


def test_particle_ends_file_gives_back_every_particle(tmp_path):
    runs = [{"plan": small_plan(group=g), "particles": complete_particles()} for g in ("g1", "g2")]
    ends = combine_particle_ends([particle_ends_of_run(run) for run in runs])
    path = write_particle_ends(ends, tmp_path / "ends.nc", {"site": "GOSAT-BRAZIL"})
    with xr.open_dataset(path) as ds:
        assert ds.attrs["site"] == "GOSAT-BRAZIL"
        assert ds["particles_released"].values.tolist() == [1801, 600, 181] * 2
        # The second run's second release (its 10/s level).
        release = np.flatnonzero((ds["release_group"] == "g2") & (ds["release_level"] == 2))[0]
        mine = ds.isel(particle=np.flatnonzero(ds["release_index"] == release))
        expected = complete_particles().query("source_number == 2")
        np.testing.assert_allclose(mine["end_lon"], expected["lon"], atol=0.000501)
        np.testing.assert_allclose(mine["end_height"], expected["z"], atol=0.501)
        top_exit = ds.isel(particle=np.flatnonzero(ds["fate_code"] == 8))
        assert top_exit["travel_time"].values.tolist() == [100.5 * 3600] * 2


def test_particle_ends_refuse_the_same_release_twice():
    part = particle_ends_of_run({"plan": small_plan(), "particles": complete_particles()})
    with pytest.raises(ValueError, match="in two runs"):
        combine_particle_ends([part, part])


def test_write_new_file_checks_what_it_wrote_and_never_overwrites(tmp_path):
    ds = xr.Dataset({"x": ("i", [1.23456789, 2.0])})
    coarse = {"x": {"dtype": "int16", "scale_factor": 0.1, "_FillValue": -32768}}
    with pytest.raises(ValueError, match="differs from what was written"):
        write_new_file(ds, tmp_path / "bad.nc", coarse, {})
    assert not (tmp_path / "bad.nc").exists()
    path = write_new_file(ds, tmp_path / "good.nc", coarse, {}, {"x": 0.0501})
    assert [p.name for p in tmp_path.glob("good*")] == ["good.nc"]
    with pytest.raises(FileExistsError):
        write_new_file(ds, path, coarse, {}, {"x": 0.0501})
