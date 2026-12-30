"""EM27/SUN ground-based columns (em27, legacy_layout): hourly soundings from a synthetic file."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from name_satellite import em27
from name_satellite.domains import SITES
from name_satellite.legacy_layout import footprint_file_name, legacy_obs
from name_satellite.observations import to_obs
from name_satellite.prepare import read_day_table

N_GRID = 49


def synthetic_file(
    path, times, flags, xch4_ppm, surface_hpa=1000.0, ak=None, xco_ppm=0.09, h2o=0.01
):
    """A daily file in the PROFFAST layout (times: list of strings, UTC)."""
    height_km = np.linspace(0.02, 75.0, N_GRID)
    pressure = surface_hpa * np.exp(-height_km / 7.5)
    pressure[-1] = 0.0
    n = len(times)
    seconds = (pd.to_datetime(times) - pd.Timestamp("1970-01-01")).total_seconds()
    kernel = np.ones((n, N_GRID)) if ak is None else np.broadcast_to(ak, (n, N_GRID))
    data = {
        "latitude": ((), 52.951),
        "longitude": ((), 1.123),
        "obs_height": ((), 18.0),
        "qual_flag": ("time", np.array(flags, dtype=np.uint8)),
        "gndP": ("time", np.full(n, surface_hpa)),
        "height_grid": ("altitude", height_km),
        "pressure_grid": ("altitude", pressure),
        "h2o_apriori": ("altitude", np.full(N_GRID, h2o)),
        "ch4_apriori": ("altitude", np.linspace(1900.0, 1500.0, N_GRID)),
        "co2_apriori": ("altitude", np.full(N_GRID, 420.0)),
        "co_apriori": ("altitude", np.full(N_GRID, 90.0)),
    }
    xco = np.broadcast_to(np.asarray(xco_ppm, dtype=float), (n,))
    for gas, value in (("XCH4", xch4_ppm), ("XCO2", np.full(n, 420.0)), ("XCO", xco)):
        data[gas] = ("time", np.asarray(value, dtype=float))
        data[f"sigma_{gas}"] = ("time", np.linspace(0.001, 0.002, n))
        data[f"{gas}_AK"] = (("time", "altitude"), kernel)
    ds = xr.Dataset(data)
    ds["time"] = ("time", seconds.to_numpy().astype(np.uint64))
    ds["time"].attrs = {"units": "seconds since 1970-01-01 00:00:00.0 UTC",
                        "calendar": "proleptic gregorian"}  # fmt: skip
    ds.to_netcdf(path)
    return path


@pytest.fixture
def em27_root(tmp_path):
    folder = tmp_path / "root" / "weybourne"
    folder.mkdir(parents=True)
    times = ["2025-05-12 10:10", "2025-05-12 10:20", "2025-05-12 10:50", "2025-05-12 11:05",
             "2025-05-12 11:30"]  # fmt: skip
    synthetic_file(folder / "gemini_uk_SN196_wey_250512.nc", times, [1, 1, 0, 1, 1],
                   [1.90, 1.92, 5.0, 1.88, 1.89])  # fmt: skip
    return tmp_path / "root"


def test_hourly_soundings_average_the_good_measurements(em27_root, tmp_path):
    table = em27.day_table("WEY", "2025-05-12", tmp_path / "cache", root=em27_root)
    assert list(table["sounding_id"].values) == ["WEY-SN196-2025051210", "WEY-SN196-2025051211"]
    assert list(table["n_measurements"].values) == [2, 2]  # the flagged 10:50 one is dropped
    # Stamped at the start of the hour (released over it); mean time 10:15 kept as an offset.
    assert table["time"].values[0] == np.datetime64("2025-05-12T10:00:00")
    assert table["measurement_offset_s"].values[0] == pytest.approx(900.0)
    assert table["xch4"].values == pytest.approx([1910.0, 1885.0])  # ppm -> ppb
    assert table["xco"].values == pytest.approx([90.0, 90.0])
    assert table["xco2"].values == pytest.approx([420.0, 420.0])
    # Uncertainty: the largest of the hour's (sigma in ppm, here 1.00-2.00e-3 over 5 values).
    assert table["xch4_uncertainty"].values == pytest.approx([1.25, 2.0])
    assert table["pressure_weight"].sum("level").values == pytest.approx([1.0, 1.0])
    levels = table["pressure_levels"].values[0]
    assert levels[0] == pytest.approx(1000.0)
    assert levels[15] == pytest.approx(100.0)
    assert list(levels[16:]) == [50.0, 10.0, 1.0, 0.1]
    assert (tmp_path / "cache" / "weybourne" / "gemini_uk_SN196_wey_250512.nc").exists()


def test_layer_means_keep_the_column_operator(em27_root, tmp_path):
    """With a kernel of 1, Σ weight × prior over the 20 levels equals the dry-air-weighted column
    mean of the prior on a fine grid; a uniform prior comes back exactly."""
    table = em27.day_table("WEY", "2025-05-12", tmp_path / "cache", root=em27_root)
    weight = table["pressure_weight"].values[0]
    assert (weight * table["co2_profile_apriori"].values[0]).sum() == pytest.approx(420.0)
    assert table["xco2_averaging_kernel"].values[0] == pytest.approx(np.ones(20))
    ds = em27.read_file(em27_root / "weybourne" / "gemini_uk_SN196_wey_250512.nc")
    p = np.linspace(1000.0, 0.0, 200_001)
    xp = ds["pressure_grid"].values[::-1]
    prior = np.interp(p, xp, ds["ch4_apriori"].values[::-1])
    height = np.interp(p, xp, ds["height_grid"].values[::-1]) * 1000.0
    dry_air = 1.0 / (em27.gravity(height) * (1.0 + 0.01 * em27.M_H2O / em27.M_AIR))
    expected = (dry_air * prior).sum() / dry_air.sum()
    got = (weight * table["ch4_profile_apriori"].values[0]).sum()
    assert got == pytest.approx(expected, rel=1e-5)


def test_no_file_gives_none_and_sites_need_their_product(em27_root, tmp_path):
    assert em27.day_table("WEY", "2025-05-13", tmp_path / "cache", root=em27_root) is None
    with pytest.raises(ValueError, match="is not an EM27 site"):
        read_day_table(em27.PRODUCT, SITES["GOSAT-BRAZIL"], "2025-05-12")
    with pytest.raises(ValueError, match="is an EM27 site"):
        read_day_table("GOSAT-1 v10.0", SITES["EM27-WEY"], "2025-05-12")


def test_observation_files_carry_every_species(em27_root, tmp_path):
    table = em27.day_table("WEY", "2025-05-12", tmp_path / "cache", root=em27_root)
    obs = to_obs(table)
    for name in ("xco2", "xco2_averaging_kernel", "co_profile_apriori", "n_measurements"):
        assert name in obs
    assert obs["xco2_averaging_kernel"].dims == ("sounding_id", "lev")
    legacy = legacy_obs(obs, "co")
    assert legacy["xco"].dims == ("time",)
    assert "xch4" not in legacy
    assert legacy["time"].values[0] == np.datetime64("2025-05-12T10:00:00")
    assert legacy.attrs["creator_name"] == em27.DATA_CREATOR["creator_name"]
    assert legacy.attrs["creator_email"] == em27.DATA_CREATOR["creator_email"]
    assert legacy.attrs["sampling_period"] == "3600"
    name = footprint_file_name("EM27-WEY", "ch4", "EUROPE", "2025-05")
    assert name == "EM27-WEY-XCH4-column_EUROPE_202505.nc"


def test_ground_based_columns_start_at_the_instrument_unless_below_the_model_ground():
    from name_satellite.releases import (
        height_above_model_ground_m,
        layer_boundaries_hpa,
        release_surface_hpa,
        scale_to_model_surface,
    )

    measured = np.array([1000.0, 1000.0])
    model = np.array([1002.4, 997.0])  # instrument ~19 m above / ~24 m below the model ground
    start = release_surface_hpa(measured, model, ground_based=True)
    assert list(start) == [1000.0, 997.0]
    assert list(release_surface_hpa(measured, model, ground_based=False)) == [1002.4, 997.0]
    levels = em27.em27_levels_hpa(1000.0)
    bottom = layer_boundaries_hpa(scale_to_model_surface(levels, start[0]))[0]
    assert bottom == pytest.approx(1000.0)  # the column starts at the instrument
    heights = height_above_model_ground_m(measured, model)
    assert heights[0] == pytest.approx(19.2, abs=0.2)
    assert heights[1] < 0
    assert SITES["EM27-WEY"].ground_based
    assert not SITES["GOSAT-BRAZIL"].ground_based


def test_release_met_accepts_levels_printed_identically(monkeypatch, tmp_path):
    """Two hours with almost the same surface pressure: NAME prints both level-1 pressures as
    100256.8 Pa (0.1 Pa resolution above 1000 hPa), the same point; a different level is still
    refused."""
    from name_satellite import release_met

    labels = ["Z = 100256.8 Pa", "Z = 100256.8 Pa", "Z = 100198 Pa"]
    rows = []
    for suffix in ("T", "P", "WS", "WD"):
        rows += [(f"S0001_{suffix}", z) for z in labels]
    rows += [("S0001_BL", "Z = 0 m agl"), ("S0001_PS", "Z = 0 m agl")]
    columns = pd.DataFrame(rows, columns=["request", "z"])
    values = pd.DataFrame([np.arange(len(rows), dtype=float)], index=["S0001"])
    monkeypatch.setattr(release_met, "read_release_met_file", lambda path: (columns, values))
    soundings = pd.DataFrame({"sounding": ["S0001"], "z_pa": [100256.79875]})
    met = release_met.read_release_met(tmp_path, soundings)
    assert met["temperature_k"].iloc[0] == 0.0  # the first of the two identical columns
    soundings["z_pa"] = [100250.0]
    with pytest.raises(ValueError, match="can't identify level"):
        release_met.read_release_met(tmp_path, soundings)


def test_release_met_tells_apart_levels_0p03_pa_apart(monkeypatch, tmp_path):
    """Guernsey, 22 May 2025: the 07 and 09 UTC hours have level-1 pressures 99898.638 and
    99898.611 Pa, printed 99898.64 and 99898.61 (0.01 Pa resolution below 1000 hPa). Each sounding
    gets its own column; NAME's single-precision labels (0.008 Pa off) are still accepted."""
    from name_satellite import release_met

    labels = ["Z = 99898.64 Pa", "Z = 99898.61 Pa", "Z = 99849.23 Pa"]
    rows = []
    for suffix in ("T", "P", "WS", "WD"):
        rows += [(f"S0001_{suffix}", z) for z in labels]
    rows += [("S0001_BL", "Z = 0 m agl"), ("S0001_PS", "Z = 0 m agl")]
    columns = pd.DataFrame(rows, columns=["request", "z"])
    values = pd.DataFrame([np.arange(len(rows), dtype=float)], index=["S0001"])
    monkeypatch.setattr(release_met, "read_release_met_file", lambda path: (columns, values))
    for z_pa, expected_column in ((99898.638021, 0), (99898.610526, 1), (99849.222727, 2)):
        soundings = pd.DataFrame({"sounding": ["S0001"], "z_pa": [z_pa]})
        met = release_met.read_release_met(tmp_path, soundings)
        assert met["temperature_k"].iloc[0] == expected_column
    soundings = pd.DataFrame({"sounding": ["S0001"], "z_pa": [99898.625]})  # between the two
    with pytest.raises(ValueError, match="can't identify level"):
        release_met.read_release_met(tmp_path, soundings)


def test_em27_soundings_release_over_their_clock_hour(em27_root, tmp_path):
    from name_satellite.legacy_layout import instrument_of
    from name_satellite.name_input import particle_rate
    from name_satellite.releases import PARTICLE_RATES, RELEASE_SECONDS, build_release_plan

    assert particle_rate(30) == "30/sec"
    assert particle_rate(0.5) == "30/min"
    assert particle_rate(1 / 3600) == "1/hr"
    with pytest.raises(ValueError, match="whole number"):
        particle_rate(1e-5)
    table = em27.day_table("WEY", "2025-05-12", tmp_path / "cache", root=em27_root)
    obs = to_obs(table)
    plan = build_release_plan(obs, n_levels=16, footprint_diameter_km=1.0,
                              particle_rates=PARTICLE_RATES[em27.PRODUCT],
                              release_seconds=RELEASE_SECONDS[em27.PRODUCT])  # fmt: skip
    first = plan.iloc[0]
    # NAME's backwards run: released from the end of the hour back to its start.
    assert first["release_end"] == pd.Timestamp("2025-05-12 10:00")
    assert first["release_start"] == pd.Timestamp("2025-05-12 11:00")
    # 1,800 particles per level, as a 60-s GOSAT release at 30/s.
    assert first["particles_per_second"] * RELEASE_SECONDS[em27.PRODUCT] == pytest.approx(1800)
    assert list(instrument_of(obs["sounding_id"].values)) == ["SN196", "SN196"]


def _processed_day(rng):
    """A small synthetic ``process_day`` output: 2 soundings, 3x4 grid, 2 heights, 2 levels.

    Each sounding's sides, top and inside add up to its column weight W, as processing ensures.
    """
    import xarray as xr

    n_fp, ny, nx, nh = 2, 3, 4, 2
    weights = np.array([[0.5, 0.4], [0.6, 0.3]])  # W = 0.9 for both
    sides = {f: rng.random((n_fp, nh, nx if f in "ns" else ny)) for f in "nesw"}
    top = rng.random((n_fp, ny, nx))
    total = sum(v.sum(axis=(1, 2)) for v in sides.values()) + top.sum(axis=(1, 2))
    inside = np.array([0.1, 0.4]) * total  # then scale everything to W
    factor = weights.sum(axis=1) / (total + inside)
    sides = {f: v * factor[:, None, None] for f, v in sides.items()}
    top, inside = top * factor[:, None, None], inside * factor
    sounding = np.array(["WEY-SN196-2025051210", "WEY-SN196-2025051211"])
    return xr.Dataset(
        {
            "srr": (("footprint", "latitude", "longitude"), rng.random((n_fp, ny, nx))),
            **{f"particle_locations_{f}": (("footprint", "height", "longitude" if f in "ns"
                                            else "latitude"), v) for f, v in sides.items()},
            **{f"mean_age_particles_{f}": (("footprint", "height", "longitude" if f in "ns"
                                            else "latitude"), 100 * rng.random(v.shape))
               for f, v in sides.items()},
            "particle_locations_top": (("footprint", "latitude", "longitude"), top),
            "particle_fraction_inside": ("footprint", inside),
            "footprint_sounding_id": ("footprint", sounding),
            "time": ("sounding_id", pd.to_datetime(["2025-05-12T10", "2025-05-12T11"])),
            "column_weight": (("sounding_id", "release_level"), weights),
            **{name: ("sounding_id", np.ones(n_fp)) for name in (
                "air_temperature", "air_pressure", "wind_speed", "wind_from_direction",
                "atmosphere_boundary_layer_thickness", "release_lat", "release_lon")},
        },
        coords={"sounding_id": sounding, "footprint": np.arange(n_fp),
                "latitude": np.arange(ny) + 50.0, "longitude": np.arange(nx) + 0.0,
                "height": [500.0, 1500.0], "release_level": [1, 2]},
        attrs={"max_level": 2},
    )  # fmt: skip


def test_legacy_footprints_scale_the_sides_to_the_column_weight_and_record_it():
    from name_satellite.legacy_layout import legacy_footprints

    day = _processed_day(np.random.default_rng(1))
    out = legacy_footprints(day)
    weight = day["column_weight"].sum("release_level").values
    faces = {"n": "lon", "e": "lat", "s": "lon", "w": "lat"}
    scaled_sides = sum(out[f"particle_locations_{f}"].sum(["height", dim]).values
                       for f, dim in faces.items())  # fmt: skip
    np.testing.assert_allclose(scaled_sides, weight, rtol=1e-12)
    np.testing.assert_allclose(out["column_weight"].values, weight)
    np.testing.assert_allclose(out["particle_fraction_inside"].values,
                               day["particle_fraction_inside"].values)  # fmt: skip
    top = day["particle_locations_top"].sum(["latitude", "longitude"]).values
    np.testing.assert_allclose(out["particle_fraction_top"].values, top)
    # Undoing the scaling gives back the unscaled side fractions exactly.
    for f in "nesw":
        unscaled = out[f"particle_locations_{f}"] / out["boundary_scale_factor"]
        expected = day[f"particle_locations_{f}"].transpose("footprint", ..., "height").values
        np.testing.assert_allclose(unscaled.values, expected, rtol=1e-12)
        np.testing.assert_array_equal(
            out[f"mean_age_particles_{f}"].values,
            day[f"mean_age_particles_{f}"].transpose("footprint", ..., "height").values,
        )
    # Sides + top + inside = W, so the factor is W / (W - top - inside).
    expected_factor = weight / (
        weight - out["particle_fraction_top"] - out["particle_fraction_inside"]
    )
    np.testing.assert_allclose(out["boundary_scale_factor"].values, expected_factor, rtol=1e-12)


def test_boundary_shares_refuse_shares_that_do_not_add_up():
    from name_satellite.legacy_layout import boundary_shares

    day = _processed_day(np.random.default_rng(2))
    day["particle_fraction_inside"] = day["particle_fraction_inside"] + 0.01
    with pytest.raises(ValueError, match="do not add up"):
        boundary_shares(day)


def test_a_ch4_run_keeps_hours_without_co(tmp_path):
    """D37: measurements need only the run's gases; others are averaged where defined."""
    folder = tmp_path / "root" / "weybourne"
    folder.mkdir(parents=True)
    times = ["2025-05-12 10:10", "2025-05-12 10:20", "2025-05-12 11:05"]
    synthetic_file(folder / "gemini_uk_SN196_wey_250512.nc", times, [1, 1, 1],
                   [1.90, 1.92, 1.88], xco_ppm=[0.09, np.nan, np.nan])  # fmt: skip
    root, cache = tmp_path / "root", tmp_path / "cache"
    every_gas = em27.day_table("WEY", "2025-05-12", cache, root=root)
    assert every_gas["sounding_id"].values.tolist() == ["WEY-SN196-2025051210"]
    ch4 = em27.day_table("WEY", "2025-05-12", cache, root=root, gases=("ch4",))
    assert ch4.sizes["sounding"] == 2
    assert ch4["xch4"].values[0] == pytest.approx(1910.0)  # both measurements of 10:00
    assert ch4["xco"].values[0] == pytest.approx(90.0)  # the one with CO
    assert np.isnan(ch4["xco"].values[1])
    assert ch4.attrs["good_measurements_need"] == "ch4"


def test_soundings_without_profiles_are_not_usable(tmp_path):
    folder = tmp_path / "root" / "weybourne"
    folder.mkdir(parents=True)
    synthetic_file(folder / "gemini_uk_SN196_wey_250512.nc", ["2025-05-12 10:10"], [1], [1.9],
                   h2o=np.nan)  # fmt: skip
    table = em27.day_table("WEY", "2025-05-12", tmp_path / "cache", root=tmp_path / "root")
    assert not em27.usable_soundings(table, ("ch4",)).any()
