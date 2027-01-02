"""Tests for future.training_footprints: each level's footprint, and boxes across the dateline."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from name_satellite.footprints import grid_cell_area_m2
from name_satellite.future import training_footprints
from name_satellite.future.grids import COARSE, FINE, MEDIUM, global_box, snapped_box
from name_satellite.future.training_footprints import (
    check_box_totals,
    level_footprint_dataset,
    place_footprint,
    read_places,
    write_level_footprints,
)

N_LEVELS = 16
RELEASE_SECONDS = 60.0
# Two places: one whose boxes cross the dateline, one whose boxes do not.
PLACES = {"PACIFIC": (178.3, 10.2), "AFRICA": (20.1, -5.3)}
# Each place's footprint is in one 0.1° cell, this far (degrees) east of it: for PACIFIC at
# -178.65° E, beyond the dateline.
EAST_OF_PLACE = 3.05


def one_cell_field(box, cell, lon, lat, sources, footprints):
    """NAME field (source, lat, lon), ppm s, whose footprint is in the one cell holding lon/lat."""
    lats = np.arange(box.south + cell / 2, box.north, cell)
    lons = np.arange(box.west + cell / 2, box.east, cell)
    values = np.zeros((len(sources), len(lats), len(lons)))
    j = int(np.floor((lat - box.south) / cell))
    i = int(np.floor(((lon - box.west) % 360.0) / cell))
    area = grid_cell_area_m2(lats, lons)[j, i]
    values[:, j, i] = np.array(footprints) * RELEASE_SECONDS / (1e-6 * area)
    return xr.DataArray(values, dims=("source", "lat", "lon"),
                        coords={"source": sources, "lat": lats, "lon": lons})  # fmt: skip


def small_run(folder):
    """A run as ``processing.read_run`` returns it. Level j's footprint is j (PACIFIC), 100 + j."""
    plan, boxes, fields, coarse = [], [], {}, []
    release = pd.Timestamp("2015-03-13 01:01")
    for number, (group, (lon, lat)) in enumerate(PLACES.items()):
        sources = [f"SourceID_{number * N_LEVELS + j}" for j in range(1, N_LEVELS + 1)]
        footprints = [100.0 * number + j for j in range(1, N_LEVELS + 1)]
        row = {"release_group": group}
        for grid in (FINE, MEDIUM):
            box = snapped_box(lon, lat, grid.half_width_deg, across_dateline=True)
            for side in ("west", "east", "south", "north"):
                row[f"{grid.name}_{side}"] = getattr(box, side)
            row[f"{grid.name}_grid"] = f"{grid.name}{number}"
            fields[f"{grid.name}{number}"] = one_cell_field(
                box, grid.cell_deg, lon + EAST_OF_PLACE, lat, sources, footprints
            )
        boxes.append(row)
        coarse.append(one_cell_field(global_box(), COARSE.cell_deg, lon + EAST_OF_PLACE, lat,
                                     sources, footprints))  # fmt: skip
        for j, source in enumerate(sources, start=1):
            plan.append({"source_name": source, "level_number": j, "release_group": group,
                         "release_start": release, "lon": lon, "lat": lat,
                         "release_end": release - pd.Timedelta(seconds=RELEASE_SECONDS),
                         "z_pa": 1e5 - 5e3 * j, "dz_pa": 5e3})  # fmt: skip
    fields["HGridC"] = xr.concat(coarse, dim="source")
    ids = list(PLACES)
    weights = np.tile(np.arange(1.0, 21.0) / 210.0, (2, 1))
    obs = xr.Dataset(
        {
            "time": ("sounding_id", np.array([release.to_datetime64()] * 2)),
            "lon": ("sounding_id", [PLACES[i][0] for i in ids]),
            "lat": ("sounding_id", [PLACES[i][1] for i in ids]),
            "pressure_weights": (("sounding_id", "lev"), weights),
            "xch4_averaging_kernel": (("sounding_id", "lev"), np.full((2, 20), 0.9)),
        },
        coords={"sounding_id": ids},
    )
    pd.DataFrame({"sounding_id": ids[::-1], "model_hpa": [950.0, 1010.0]}).to_csv(
        folder / "surface_pressure.csv", index=False
    )
    info = {"product": "GOSAT-1 v10.0", "day": "2015-03-13", "options": {"max_age_hours": 240,
            "test": False}}  # fmt: skip
    return {"folder": folder, "info": info, "obs": obs, "plan": pd.DataFrame(plan),
            "members": pd.DataFrame({"sounding_id": ids, "release_group": ids}),
            "boxes": pd.DataFrame(boxes), "fields": fields, "layout": "sources"}  # fmt: skip


def write_places(folder, ids):
    """``places.csv`` with the places in the order given."""
    pd.DataFrame(
        {"sounding_id": ids, "role": "training", "kind": "gosat", "region": [f"R-{i}" for i in ids],
         "wind": 3.0, "heat": 1.0, "sdor": 20.0}
    ).to_csv(folder / "places.csv", index=False)  # fmt: skip


@pytest.fixture
def dataset(tmp_path):
    write_places(tmp_path, ["DROPPED", "AFRICA", "PACIFIC"])
    return level_footprint_dataset(small_run(tmp_path), read_places(tmp_path, list(PLACES)))


@pytest.mark.parametrize("grid", ["fine", "medium", "coarse"])
@pytest.mark.parametrize(("number", "place"), list(enumerate(PLACES)))
def test_every_level_is_kept_at_its_place(dataset, grid, number, place):
    footprint = place_footprint(dataset, place, grid)
    expected = [100.0 * number + j for j in range(1, N_LEVELS + 1)]
    np.testing.assert_allclose(footprint.sum(("lat", "lon")), expected, rtol=1e-6)
    _, j, i = np.nonzero(footprint.values)
    lon, lat = PLACES[place]
    cell = {"fine": 0.1, "medium": 0.5, "coarse": 2.5}[grid]
    away = (footprint["lon"].values[i] - (lon + EAST_OF_PLACE) + 180.0) % 360.0 - 180.0
    assert (np.abs(away) <= cell / 2 + 1e-6).all()
    assert (np.abs(footprint["lat"].values[j] - lat) <= cell / 2 + 1e-6).all()


def test_box_across_the_dateline_has_steady_longitudes_and_a_wrapping_index(dataset):
    lon = place_footprint(dataset, "PACIFIC", "medium")["lon"].values
    assert lon[0] < 180.0 < lon[-1]
    np.testing.assert_allclose(np.diff(lon), 0.5)
    offset = int(dataset["medium_offset"].sel(sounding_id="PACIFIC")[1])
    beyond = (offset + np.flatnonzero(lon > 180.0)) % 720
    np.testing.assert_allclose(-180.0 + 0.5 * (beyond + 0.5), lon[lon > 180.0] - 360.0)


def test_places_and_pressures_are_matched_by_id_not_by_order(dataset):
    assert list(dataset["region"].values) == ["R-PACIFIC", "R-AFRICA"]
    np.testing.assert_allclose(dataset["surface_pressure"], [101000.0, 95000.0])
    assert pd.Timestamp(dataset["end_time"].values[0]) == pd.Timestamp("2015-03-03 01:00")


def test_read_places_refuses_an_unlisted_sounding(tmp_path):
    write_places(tmp_path, ["AFRICA"])
    with pytest.raises(ValueError, match="soundings not in places"):
        read_places(tmp_path, list(PLACES))


def test_wrong_runs_are_refused(tmp_path):
    write_places(tmp_path, list(PLACES))
    places = read_places(tmp_path, list(PLACES))
    with pytest.raises(ValueError, match="no footprints of single levels"):
        level_footprint_dataset(small_run(tmp_path) | {"layout": "species"}, places)
    run = small_run(tmp_path)
    run["plan"] = run["plan"].iloc[1:]
    with pytest.raises(ValueError, match="lacks levels"):
        level_footprint_dataset(run, places)
    run = small_run(tmp_path)  # the two places' 0.5° grids swapped
    run["boxes"]["medium_grid"] = run["boxes"]["medium_grid"].values[::-1]
    with pytest.raises(ValueError, match="medium grid"):
        level_footprint_dataset(run, places)
    run = small_run(tmp_path)
    run["members"]["release_group"] = "PACIFIC"
    with pytest.raises(ValueError, match="share releases"):
        level_footprint_dataset(run, places)


def test_boxes_must_add_up_to_the_global_grid():
    check_box_totals(1.01, 1.0, "fine")
    for wrong in (0.9, 1.1, np.nan):
        with pytest.raises(ValueError, match="add up"):
            check_box_totals(wrong, 1.0, "fine")


def test_file_gives_back_the_footprints_and_is_never_overwritten(dataset, tmp_path):
    path = write_level_footprints(dataset, tmp_path / "x.nc", {"day": "2015-03-13"})
    with xr.open_dataset(path) as ds:
        back = place_footprint(ds, "PACIFIC", "fine")
        assert ds.attrs["day"] == "2015-03-13"
        assert set(training_footprints.ATTRIBUTES) == set(ds.data_vars)
    np.testing.assert_allclose(back, place_footprint(dataset, "PACIFIC", "fine"), rtol=5e-4)
    with pytest.raises(FileExistsError):
        write_level_footprints(dataset, path, {})
