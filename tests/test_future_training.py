"""Tests for future.training (places around the globe), boxes across the dateline and gzipped
NAME output."""

import gzip
import subprocess

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from name_satellite.future.grids import COARSE_NX, MEDIUM, box_offset, box_shape, snapped_box
from name_satellite.future.setup import Options, add_gzip, write_main_job
from name_satellite.future.training import (
    distance_km,
    surface_pressure_from_sea_level,
    training_table,
)
from name_satellite.met import MET_VERSIONS
from name_satellite.name_output import output_file


def soundings_table():
    """Two good soundings, at (10 N, 20 E) and (-30 N, 150 E), with 20 levels."""
    fraction = np.linspace(1.0, 0.001, 20)
    pressure = np.array([1000.0 * fraction, 900.0 * fraction])
    per_level = ("sounding", "level")
    return xr.Dataset(
        {
            "sounding_id": ("sounding", ["A", "B"]),
            "exposure_id": ("sounding", ["A", "B"]),
            "time": ("sounding", pd.to_datetime(["2015-03-13 11:00", "2015-03-13 03:00"]).values),
            "latitude": ("sounding", np.array([10.0004, -30.0], dtype="float32")),
            "longitude": ("sounding", np.array([20.0, 150.0], dtype="float32")),
            "xch4": ("sounding", [1800.0, 1750.0]),
            "xch4_uncertainty": ("sounding", [10.0, 10.0]),
            "retr_flag": ("sounding", [0, 1]),
            "pressure_levels": (per_level, pressure.astype("float32")),
            "pressure_weight": (per_level, np.full((2, 20), 0.05)),
        }
    )


def places(kinds, lats, lons, times):
    return pd.DataFrame({"kind": kinds, "lat": lats, "lon": lons, "time": pd.to_datetime(times)})


def test_training_table_matches_soundings_and_makes_up_the_others():
    listed = places(
        ["gosat", "land"], [10.0, -25.0], [20.0, 140.0],
        ["2015-03-13 11:00:00.0", "2015-03-13 04:00:10.7"],
    )  # fmt: skip
    table, listed = training_table(listed, soundings_table(), lambda lat, lon, time: 450.0)
    # In time order: the made-up one (04:00) first.
    assert list(table["sounding_id"].values) == ["MADEUP-20150313-02", "A"]
    assert list(listed["sounding_id"]) == ["MADEUP-20150313-02", "A"]
    made = table.isel(sounding=0)
    assert pd.Timestamp(made["time"].values) == pd.Timestamp("2015-03-13 04:00:10")
    assert float(made["latitude"]) == -25.0
    assert np.isnan(made["xch4"])
    # Levels of the nearest sounding (B, 900 hPa at the surface) scaled to 450 hPa.
    nearest = soundings_table()["pressure_levels"].values[1]
    np.testing.assert_allclose(made["pressure_levels"], nearest / 2.0, rtol=1e-6)
    assert float(table["xch4"][1]) == 1800.0


def test_training_table_refuses_a_place_without_its_sounding():
    listed = places(["gosat"], [11.0], [20.0], ["2015-03-13 11:00"])
    with pytest.raises(ValueError, match="No good sounding"):
        training_table(listed, soundings_table(), None)
    listed = places(["sea"], [11.0], [20.0], ["2015-03-13 11:00"])
    with pytest.raises(ValueError, match="kind"):
        training_table(listed, soundings_table(), None)


def test_two_soundings_of_one_spot_give_the_lower_id():
    twice = xr.concat([soundings_table()] * 2, dim="sounding").isel(sounding=[0, 2])
    twice["sounding_id"] = ("sounding", ["A2", "A1"])
    table, _ = training_table(places(["gosat"], [10.0], [20.0], ["2015-03-13 11:00"]), twice, None)
    assert list(table["sounding_id"].values) == ["A1"]


def test_distance_and_surface_pressure():
    assert distance_km(0.0, 179.0, [0.0], [-179.0])[0] == pytest.approx(222.4, abs=0.1)
    assert surface_pressure_from_sea_level(101325.0, 288.15, 0.0) == pytest.approx(101325.0)
    # Standard atmosphere: 795.0 hPa at 2,000 m, where the air is at 275.15 K.
    assert surface_pressure_from_sea_level(101325.0, 275.15, 2000.0) == pytest.approx(
        79500, rel=2e-3
    )


def test_box_across_the_dateline_keeps_its_size_and_starts_inside_the_globe():
    for lon in (179.95, -179.95, 160.4, -160.4):
        box = snapped_box(lon, 10.0, MEDIUM.half_width_deg, across_dateline=True)
        assert -180.0 <= box.west < 180.0 < box.east
        assert box.east - box.west in (50.0, 52.5)
        assert (lon - box.west) % 360.0 >= 25.0
        assert (box.east - lon) % 360.0 >= 25.0
        _, first_column = box_offset(box, MEDIUM.cell_deg)
        n_global = COARSE_NX * 5
        assert 0 <= first_column < n_global < first_column + box_shape(box, MEDIUM.cell_deg)[1]
    # A box that does not cross it is unchanged.
    assert snapped_box(20.0, 0.0, 5.0, across_dateline=True) == snapped_box(20.0, 0.0, 5.0)


def test_main_job_gzips_the_output_only_after_a_good_run(tmp_path):
    met = next(v for v in MET_VERSIONS if v.name == "UMG_Mk6PT")
    write_main_job(tmp_path, "test", Options(), met)
    lines = (tmp_path / "job.sbatch").read_text().splitlines()
    assert lines[-1] == "exit $status"
    # Run the end of the job (after NAME) with a good and a bad status.
    output = tmp_path / "output"
    output.mkdir()
    end = "\n".join(lines[-2:])
    for status, name in ((1, "Particles_C1.txt"), (0, "Particles_C1.txt.gz")):
        (output / "Particles_C1.txt").write_text("a\n")
        done = subprocess.run(["bash", "-c", f"status={status}\n{end}"], check=False)
        assert done.returncode == status
        assert [p.name for p in output.iterdir()] == [name]
        assert output_file(output, "Particles_C1.txt").name == name
    with gzip.open(output / "Particles_C1.txt.gz", "rt") as f:
        assert f.read() == "a\n"
    (output / "Particles_C1.txt").write_text("a\n")
    with pytest.raises(ValueError, match="expected"):  # both: which one is right?
        output_file(output, "Particles_C1.txt")


def test_add_gzip_refuses_an_unexpected_job(tmp_path):
    (tmp_path / "job.sbatch").write_text("echo\n")
    with pytest.raises(ValueError, match="layout"):
        add_gzip(tmp_path / "job.sbatch", tmp_path)
