"""Fluxes on footprint grids (fluxes.py): conservative regridding and the enhancement sum."""

import numpy as np
import pytest
import xarray as xr

from name_satellite.domains import SOUTHAMERICA
from name_satellite.fluxes import (
    column_enhancement,
    domain_grid_edges,
    edges_match_centres,
    fraction_inside,
    read_edgar_ch4,
    regrid_area_mean,
    regular_grid_edges,
)

EARTH_RADIUS_M = 6_371_000.0


def global_flux(cell_deg, seed=0):
    """A random flux (mol m-2 s-1) on a global grid of cell_deg cells, origin (-180, -90)."""
    n_lat, n_lon = round(180 / cell_deg), round(360 / cell_deg)
    lat = -90 + cell_deg / 2 + cell_deg * np.arange(n_lat)
    lon = -180 + cell_deg / 2 + cell_deg * np.arange(n_lon)
    values = np.random.default_rng(seed).random((n_lat, n_lon)) * 1e-8
    return xr.DataArray(values, dims=("lat", "lon"), coords={"lat": lat, "lon": lon})


def emission_mol_s(flux, lat_edges, lon_edges):
    """Σ flux × cell area (mol s-1) for a flux on the grid with these edges."""
    area = EARTH_RADIUS_M**2 * np.outer(
        np.diff(np.sin(np.deg2rad(lat_edges))), np.deg2rad(np.diff(lon_edges))
    )
    return float((np.asarray(flux) * area).sum())


def test_regridding_onto_the_same_grid_changes_nothing():
    flux = global_flux(1.0)
    edges_lat = regular_grid_edges(-89.5, 1.0, 180)
    edges_lon = regular_grid_edges(-179.5, 1.0, 360)
    out = regrid_area_mean(flux, edges_lat, edges_lon)
    np.testing.assert_allclose(out.values, flux.values, rtol=1e-12)


def test_regridding_conserves_emission_on_an_unaligned_grid():
    """Onto the legacy SOUTHAMERICA grid (0.234 x 0.352, edges on no 0.1° line): the emission in
    the target grid equals the source emission inside its edges, partial cells by area."""
    flux = global_flux(0.1)
    lat_edges, lon_edges = domain_grid_edges(SOUTHAMERICA.grid)
    out = regrid_area_mean(flux, lat_edges, lon_edges)
    source_lat_edges = regular_grid_edges(-89.95, 0.1, 1800)
    source_lon_edges = regular_grid_edges(-179.95, 0.1, 3600)
    inside = fraction_inside(
        source_lat_edges, source_lon_edges, lat_edges[[0, -1]], lon_edges[[0, -1]]
    )
    expected = emission_mol_s(flux.values * inside, source_lat_edges, source_lon_edges)
    assert emission_mol_s(out, lat_edges, lon_edges) == pytest.approx(expected, rel=1e-10)


def test_uniform_flux_stays_uniform():
    flux = global_flux(0.5) * 0 + 3e-9
    lat_edges, lon_edges = domain_grid_edges(SOUTHAMERICA.grid)
    out = regrid_area_mean(flux, lat_edges, lon_edges)
    np.testing.assert_allclose(out.values, 3e-9, rtol=1e-12)


def test_target_beyond_the_source_is_refused():
    flux = global_flux(1.0).sel(lat=slice(-30, 30))
    with pytest.raises(ValueError, match="beyond the source"):
        regrid_area_mean(flux, np.array([-40.0, 0.0]), np.array([0.0, 1.0]))


def test_fraction_inside_a_box():
    lat_edges = np.array([0.0, 1.0, 2.0])
    lon_edges = np.array([10.0, 11.0, 12.0])
    fraction = fraction_inside(lat_edges, lon_edges, (0.0, 2.0), (10.5, 12.0))
    np.testing.assert_allclose(fraction, [[0.5, 1.0], [0.5, 1.0]])


def test_file_coordinates_must_match_the_grid():
    lat_edges, _ = domain_grid_edges(SOUTHAMERICA.grid)
    centres = (lat_edges[:-1] + lat_edges[1:]) / 2
    edges_match_centres(lat_edges, centres.astype("float32"))
    with pytest.raises(ValueError, match="differ from the grid"):
        edges_match_centres(lat_edges, centres + 0.01)


def test_enhancement_is_the_sum_of_footprint_times_flux():
    footprint = np.array([[1.0, 2.0], [3.0, 4.0]])
    flux = np.array([[1e-9, 0.0], [0.0, 2e-9]])
    assert column_enhancement(footprint, flux) == pytest.approx(9e-9)
    with pytest.raises(ValueError, match="differs from flux"):
        column_enhancement(footprint, flux[:1])


def test_edgar_reader_converts_to_mol_and_checks_units(tmp_path):
    flux = global_flux(1.0) * 0.01604  # kg m-2 s-1 of CH4 equal to the mol values
    path = tmp_path / "edgar.nc"
    flux.attrs = {"units": "kg m-2 s-1", "substance": "CH4", "year": "2024"}
    flux.to_dataset(name="fluxes").to_netcdf(path)
    out = read_edgar_ch4(path)
    np.testing.assert_allclose(out.values, global_flux(1.0).values, rtol=1e-12)
    assert out.attrs["units"] == "mol m-2 s-1"
    flux.attrs["units"] = "g m-2 s-1"
    flux.to_dataset(name="fluxes").to_netcdf(tmp_path / "bad.nc")
    with pytest.raises(ValueError, match="kg m-2 s-1"):
        read_edgar_ch4(tmp_path / "bad.nc")
