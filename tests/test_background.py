"""Background CH4 from a global 3D field (background.py)."""

import numpy as np
import pytest
import xarray as xr

from name_satellite.background import (
    background_mole_fraction,
    cell_containing,
    ch4_on_height_bins,
    curtain_values,
    layer_mean,
    read_cams_ch4,
)
from name_satellite.name_input import DispersionDomain, OutputGrid


def synthetic_cams(path, n_times=2):
    """A 1° global CAMS-like file: 4 layers with interfaces at ground + 0, 5, 10, 21, 40 km and
    CH4 = 1900 + layer index x 10 + latitude / 10 (ppb), same every day; ground 300 m asl."""
    lat = np.arange(-89.5, 90, 1.0)
    lon = np.arange(-179.5, 180, 1.0)
    interfaces = 300.0 + np.array([0.0, 5000.0, 10000.0, 21000.0, 40000.0])
    ch4 = 1900.0 + 10.0 * np.arange(4)[:, None, None] + lat[None, :, None] / 10 + 0 * lon
    ds = xr.Dataset(
        {
            "CH4": (
                ("time", "level", "latitude", "longitude"),
                np.repeat(ch4[None], n_times, axis=0),
                {"units": "1e-9"},
            ),
            "altitude": (
                ("time", "hlevel", "latitude", "longitude"),
                np.broadcast_to(
                    interfaces[None, :, None, None], (n_times, 5, lat.size, lon.size)
                ).copy(),
                {"units": "m"},
            ),
        },
        coords={
            "latitude": lat,
            "longitude": lon,
            "level": np.arange(1, 5),
            "hlevel": np.arange(1, 6),
            "time": np.arange(n_times).astype("datetime64[D]"),
        },
        attrs={"source": "test", "release": "t1"},
    )
    ds.to_netcdf(path)
    return path


def test_layer_mean_weights_by_metres_in_each_layer():
    ch4 = np.array([1900.0, 1800.0])
    heights = np.array([0.0, 1500.0, 5000.0])
    assert layer_mean(ch4, heights, 1000.0, 2000.0) == pytest.approx(1850.0)
    assert layer_mean(ch4, heights, 0.0, 1000.0) == pytest.approx(1900.0)
    with pytest.raises(ValueError, match="top is below"):
        layer_mean(ch4, heights, 4000.0, 6000.0)


def test_bins_are_heights_above_the_columns_own_ground(tmp_path):
    cams = read_cams_ch4(synthetic_cams(tmp_path / "cams.nc"))
    assert cams["height_agl"].isel(interface=0).max() == 0
    bins, top = ch4_on_height_bins(cams)
    at_equator = bins.sel(lat=0.5, lon=0.5)
    np.testing.assert_allclose(at_equator.sel(height=500.0), 1900.05)  # first layer, 0-5 km
    np.testing.assert_allclose(at_equator.sel(height=5500.0), 1910.05)  # second, 5-10 km
    np.testing.assert_allclose(at_equator.sel(height=10500.0), 1920.05)
    np.testing.assert_allclose(top.sel(lat=0.5, lon=0.5), 1920.05)  # 19.5-20.5 km: third layer


def test_cams_units_are_checked(tmp_path):
    path = synthetic_cams(tmp_path / "cams.nc")
    ds = xr.open_dataset(path).load()
    ds["CH4"].attrs["units"] = "ppm"
    ds.to_netcdf(tmp_path / "bad.nc")
    with pytest.raises(ValueError, match="1e-9"):
        read_cams_ch4(tmp_path / "bad.nc")


def test_cell_containing_refuses_points_outside():
    centres = np.arange(-89.5, 90, 1.0)
    np.testing.assert_array_equal(cell_containing(centres, [-90.0, 0.2, 89.9]), [0, 90, 179])
    with pytest.raises(ValueError, match="outside"):
        cell_containing(centres, [90.5])


def test_curtains_are_taken_on_the_dispersion_faces_along_the_output_grid():
    lat = np.arange(-89.5, 90, 1.0)
    lon = np.arange(-179.5, 180, 1.0)
    heights = np.array([500.0, 1500.0])
    # Value encodes the cell: 1000 x height index + lat + lon / 1000.
    field = (1000.0 * np.arange(2)[:, None, None] + lat[None, :, None]
             + lon[None, None, :] / 1000)  # fmt: skip
    bins = xr.DataArray(field, dims=("height", "lat", "lon"),
                        coords={"height": heights, "lat": lat, "lon": lon})  # fmt: skip
    top = bins.isel(height=0, drop=True) + 5000.0
    grid = OutputGrid(nx=3, ny=2, dx=1.0, dy=1.0, x_min=-60.5, y_min=-10.5)
    dispersion = DispersionDomain(x_min=-66.2, x_max=-52.7, y_min=-14.9, y_max=-4.2,
                                  z_max_m_agl=20000.0)  # fmt: skip
    values = curtain_values(bins, top, grid, dispersion)
    np.testing.assert_allclose(values["n"][1], 1000 - 4.5 + np.array([-60.5, -59.5, -58.5]) / 1000)
    np.testing.assert_allclose(values["s"][0], -14.5 + np.array([-60.5, -59.5, -58.5]) / 1000)
    np.testing.assert_allclose(values["e"][0], np.array([-10.5, -9.5]) - 52.5 / 1000)
    np.testing.assert_allclose(values["w"][0], np.array([-10.5, -9.5]) - 66.5 / 1000)
    assert values["top"].shape == (2, 3)
    np.testing.assert_allclose(values["top"][0, 0], 5000 - 10.5 - 60.5 / 1000)


def test_background_is_the_share_weighted_mean():
    shares = {"a": np.array([0.2, 0.2]), "b": np.array([0.6])}
    values = {"a": np.array([1800.0, 1900.0]), "b": np.array([2000.0])}
    background, total = background_mole_fraction(shares, values)
    assert total == pytest.approx(1.0)
    assert background == pytest.approx(0.2 * 1800 + 0.2 * 1900 + 0.6 * 2000)
    with pytest.raises(ValueError, match="differ"):
        background_mole_fraction({"a": shares["a"]}, values)
