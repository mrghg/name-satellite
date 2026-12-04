"""Surface fluxes on footprint grids, and the column enhancement they give.

Where this sits (see docs/workflow.md)
--------------------------------------
Not part of the run or processing chain: it *uses* processed footprints. In:

* a gridded surface flux (e.g. EDGAR, ``read_edgar_ch4``) in kg m-2 s-1 on a regular lat/lon grid;
* the edges of the grid a footprint is on (``regular_grid_edges``, ``domain_grid_edges``).

Out: the flux on that grid in mol m-2 s-1 (``regrid_area_mean``, which ``background`` also
uses for mole fractions), and a sounding's column enhancement from it, Σ footprint × flux
(``column_enhancement``), in mol/mol. The next step is the comparison of methods in
``dev/scripts/method_studies/compare_mole_fractions.py``; later, an inversion.

How the regridding works
------------------------
A footprint value is the response to a *uniform* flux of 1 mol m-2 s-1 over its cell, so the flux
that goes with it is the cell's **area-weighted mean** flux: the emission inside the cell divided
by the cell's area. That is mass-conservative regridding: each target cell gets the flux of every
source cell it overlaps, weighted by the overlap area. On a sphere the area of a lat/lon rectangle
is R² × (sin(north) − sin(south)) × (east − west in radians); it factorises into a latitude part
and a longitude part, so the overlap weights are built separately along each axis and the radius
cancels. The method is that of ``lpdm.comparison.regrid_conservative`` (GLIDE repository),
rewritten here for flux densities (that one regrids per-cell totals).

Emission outside the target grid is dropped; a target cell not wholly covered by the source grid
raises an error (no silent partial cells).
"""

from pathlib import Path

import numpy as np
import xarray as xr

CH4_KG_PER_MOL = 0.01604  # molar mass of CH4 (kg mol-1)
MOL_PER_MOL_TO_PPB = 1e9


def regular_grid_edges(first_centre, spacing, n_cells):
    """Cell edges (degrees) of a regular grid from its first cell centre, spacing and size.

    Built from the nominal spacing rather than from the stored centres, which are float32 in the
    footprint files and wander by ~1e-5 degrees.
    Returns n_cells + 1 edges, ascending.
    """
    return first_centre - spacing / 2 + spacing * np.arange(n_cells + 1)


def domain_grid_edges(grid):
    """(lat_edges, lon_edges) in degrees of a NAME output grid (``name_input.OutputGrid``)."""
    lat_edges = regular_grid_edges(grid.y_min, grid.dy, grid.ny)
    lon_edges = regular_grid_edges(grid.x_min, grid.dx, grid.nx)
    return lat_edges, lon_edges


def edges_match_centres(edges, centres, tolerance_deg=1e-3):
    """Raise if ``centres`` (degrees) are not the midpoints of ``edges`` within the tolerance.

    Use it to check that a footprint file's coordinates are the grid the edges describe.
    """
    centres = np.asarray(centres, dtype=float)
    midpoints = (edges[:-1] + edges[1:]) / 2
    if midpoints.shape != centres.shape:
        raise ValueError(f"{len(centres)} centres but {len(midpoints)} cells between the edges")
    worst = np.abs(midpoints - centres).max()
    if worst > tolerance_deg:
        raise ValueError(f"Cell centres differ from the grid by up to {worst:.2e} degrees")


def read_edgar_ch4(path):
    """Read an EDGAR CH4 flux map and convert it to mol m-2 s-1.

    path: an EDGAR "flx" netCDF file (variable ``fluxes``, kg m-2 s-1, dimensions lat, lon:
        cell centres of a regular global grid, e.g. EDGAR_2025_GHG_CH4_2024_TOTALS_flx.nc).
    Returns a DataArray (lat, lon) in mol m-2 s-1, float64. EDGAR's values are not altered
    otherwise (its few negative cells are kept).
    """
    ds = xr.open_dataset(Path(path))
    flux = ds["fluxes"]
    units = flux.attrs.get("units", ds.attrs.get("units"))
    if units != "kg m-2 s-1":
        raise ValueError(f"{path}: expected fluxes in kg m-2 s-1, got {units!r}")
    if flux.dims != ("lat", "lon"):
        raise ValueError(f"{path}: expected dimensions (lat, lon), got {flux.dims}")
    if flux.attrs.get("substance", "CH4") != "CH4":
        raise ValueError(f"{path}: not a CH4 file ({flux.attrs.get('substance')})")
    out = flux.astype("float64").load() / CH4_KG_PER_MOL
    out.attrs = {
        "units": "mol m-2 s-1",
        "source_file": Path(path).name,
        "year": str(flux.attrs.get("year", "")),
        "release": str(flux.attrs.get("release", "")),
    }
    return out


def _overlaps_1d(source_edges, target_edges, use_sine):
    """Overlap of every source interval with every target interval: (n_source, n_target).

    For latitude (``use_sine``) the overlap is measured as the difference of sin(latitude), so
    that it is proportional to area; for longitude it is the overlap in degrees.
    """
    lower = np.maximum(source_edges[:-1, None], target_edges[None, :-1])
    upper = np.minimum(source_edges[1:, None], target_edges[None, 1:])
    upper = np.maximum(upper, lower)  # no overlap -> zero length
    if use_sine:
        return np.sin(np.deg2rad(upper)) - np.sin(np.deg2rad(lower))
    return upper - lower


def _check_covered(source_edges, target_edges, axis):
    """Raise if the target grid reaches beyond the source grid along one axis."""
    tolerance = 1e-9
    if (
        target_edges[0] < source_edges[0] - tolerance
        or target_edges[-1] > source_edges[-1] + tolerance
    ):
        raise ValueError(
            f"Target {axis} edges {target_edges[0]}..{target_edges[-1]} reach beyond the source "
            f"grid {source_edges[0]}..{source_edges[-1]}"
        )


def regrid_area_mean(field, lat_edges, lon_edges):
    """Area-weighted (mass-conservative) regridding onto a regular lat/lon grid.

    field: DataArray with dimensions lat and lon (any others, e.g. height, come first and are kept)
        of a quantity per unit area (a flux, mol m-2 s-1) or an area mean (a mole fraction), on a
        regular grid with ascending cell centres ``lat``, ``lon`` (degrees); its edges are the
        midpoints.
    lat_edges, lon_edges: the target grid's cell edges (degrees, ascending).
    Returns a DataArray (..., lat, lon) on the target cell centres, same units: each target
    cell's area-weighted mean of the source cells it overlaps. For a flux, flux × area summed
    over any region made of whole target cells equals the source emission over that region.
    """
    lat_edges = np.asarray(lat_edges, dtype=float)
    lon_edges = np.asarray(lon_edges, dtype=float)
    source_lat = field["lat"].values.astype(float)
    source_lon = field["lon"].values.astype(float)
    source_lat_edges = regular_grid_edges(
        source_lat[0], np.diff(source_lat).mean(), len(source_lat)
    )
    source_lon_edges = regular_grid_edges(
        source_lon[0], np.diff(source_lon).mean(), len(source_lon)
    )
    _check_covered(source_lat_edges, lat_edges, "latitude")
    _check_covered(source_lon_edges, lon_edges, "longitude")

    lat_overlap = _overlaps_1d(source_lat_edges, lat_edges, use_sine=True)
    lon_overlap = _overlaps_1d(source_lon_edges, lon_edges, use_sine=False)
    other_dims = [dim for dim in field.dims if dim not in ("lat", "lon")]
    values = field.transpose(*other_dims, "lat", "lon").values
    # Amount in each target cell (up to the constant R² × pi/180, which cancels below).
    amount = lat_overlap.T @ values @ lon_overlap  # matmul repeats over leading dimensions
    target_area = np.outer(np.diff(np.sin(np.deg2rad(lat_edges))), np.diff(lon_edges))
    coords = {dim: field[dim].values for dim in other_dims if dim in field.coords}
    coords["lat"] = (lat_edges[:-1] + lat_edges[1:]) / 2
    coords["lon"] = (lon_edges[:-1] + lon_edges[1:]) / 2
    return xr.DataArray(
        amount / target_area,
        dims=(*other_dims, "lat", "lon"),
        coords=coords,
        attrs=dict(field.attrs),
    )


def fraction_inside(lat_edges, lon_edges, box_lat_edges, box_lon_edges):
    """Fraction of each cell's area inside a lat/lon box: (n_lat, n_lon), values 0 to 1.

    lat_edges, lon_edges: the grid's cell edges (degrees). box_lat_edges, box_lon_edges:
    (south, north) and (west, east) of the box (degrees). Used to keep only the flux inside a
    domain (e.g. the legacy SOUTHAMERICA grid), cells on its edge in proportion.
    """
    lat_inside = _overlaps_1d(np.asarray(lat_edges, float), np.asarray(box_lat_edges, float), True)
    lon_inside = _overlaps_1d(np.asarray(lon_edges, float), np.asarray(box_lon_edges, float), False)
    lat_fraction = lat_inside[:, 0] / np.diff(np.sin(np.deg2rad(lat_edges)))
    lon_fraction = lon_inside[:, 0] / np.diff(lon_edges)
    return np.outer(lat_fraction, lon_fraction)


def column_enhancement(footprint, flux):
    """A sounding's column enhancement from a flux: Σ over cells of footprint × flux.

    footprint: (mol/mol) / (mol m-2 s-1), any shape. flux: mol m-2 s-1, the same grid and shape
        (from ``regrid_area_mean`` onto the footprint's grid).
    Returns mol/mol (multiply by ``MOL_PER_MOL_TO_PPB`` for ppb). Raises if the shapes differ.
    """
    footprint = np.asarray(footprint, dtype=float)
    flux = np.asarray(flux, dtype=float)
    if footprint.shape != flux.shape:
        raise ValueError(f"Footprint shape {footprint.shape} differs from flux {flux.shape}")
    return float((footprint * flux).sum())
