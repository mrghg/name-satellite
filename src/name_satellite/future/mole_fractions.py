"""Column enhancement from a surface flux for future-method footprints (nested grids).

Where this sits (layout: docs/future/file-format.md)
----------------------------------------------------
    ``future.processing`` (month file) -> ``future.footprint_file`` (reading) -> **this module**
    -> ``dev/scripts/method_studies/compare_mole_fractions.py`` (comparison with the legacy and
    improved methods)

In: a month file and a flux on the global 0.1° grid (mol m-2 s-1; e.g. EDGAR, which is on that
grid exactly), and a global 3D CH4 field binned by height (``background.ch4_on_height_bins``).
Out: one row per sounding with its enhancement in mol/mol, split by level (``enhancements``),
and its background mole fraction (``backgrounds``): the field at its particles' end positions
(2.5° x 1 km bins, plus the top exits), weighted by their shares.

The rule (docs/future/scoping.md, "Using the nested grids in an inversion"): each place on the
globe is counted once, at the finest level the sounding has there:

* inside its 0.1° box: Σ fine footprint × 0.1° flux;
* inside its 0.5° box but outside the 0.1° box: Σ medium footprint × 0.5° flux;
* everywhere else: Σ coarse footprint × 2.5° flux.

The 0.5° and 2.5° fluxes are the area-weighted means of the 0.1° flux (``fluxes.regrid_area_mean``),
because a footprint value is the response to a uniform flux over its cell. (The inversion rule
"spread a coarse value evenly over the finer cells" instead weights the finer cells equally,
not by area; the two differ only by how cell area changes with latitude inside one coarse cell.)
Because every box is snapped to the 2.5° lines, each coarse and medium cell is wholly inside or
wholly outside a finer box, so the three parts never overlap.
"""

import numpy as np
import pandas as pd

from name_satellite.background import background_mole_fraction
from name_satellite.fluxes import regrid_area_mean, regular_grid_edges
from name_satellite.future.grids import COARSE, FINE, MEDIUM, ORIGIN_LAT, ORIGIN_LON


def global_edges(level):
    """(lat_edges, lon_edges) of the global grid of a level (``grids.FINE`` etc.), degrees."""
    n_lat = round(180 / level.cell_deg)
    n_lon = round(360 / level.cell_deg)
    lat_edges = regular_grid_edges(ORIGIN_LAT + level.cell_deg / 2, level.cell_deg, n_lat)
    lon_edges = regular_grid_edges(ORIGIN_LON + level.cell_deg / 2, level.cell_deg, n_lon)
    return lat_edges, lon_edges


def fluxes_on_levels(flux):
    """A flux on the three global grids: {"fine": ..., "medium": ..., "coarse": ...}.

    flux: DataArray (lat, lon), mol m-2 s-1, on a regular global grid (any resolution).
    Returns DataArrays (lat, lon) in mol m-2 s-1, each the area-weighted mean of ``flux`` over
    the level's cells (``fluxes.regrid_area_mean``).
    """
    out = {}
    for level in (FINE, MEDIUM, COARSE):
        lat_edges, lon_edges = global_edges(level)
        out[level.name] = regrid_area_mean(flux, lat_edges, lon_edges)
    return out


def _check_grids(ds, level_fluxes):
    """Raise if the fluxes are not on the file's global grids (same cell centres)."""
    pairs = {
        "fine": (ds["fine_lat_global"].values, ds["fine_lon_global"].values),
        "medium": (ds["medium_lat_global"].values, ds["medium_lon_global"].values),
        "coarse": (ds["coarse_lat"].values, ds["coarse_lon"].values),
    }
    for name, (lat, lon) in pairs.items():
        flux = level_fluxes[name]
        if flux.shape != (len(lat), len(lon)):
            raise ValueError(f"{name} flux has shape {flux.shape}, file grid {len(lat), len(lon)}")
        if not (
            np.allclose(flux["lat"], lat, atol=1e-4) and np.allclose(flux["lon"], lon, atol=1e-4)
        ):
            raise ValueError(f"{name} flux is not on the file's {name} grid")


def enhancements(ds, level_fluxes, sounding_ids=None):
    """Column enhancement of each sounding from a flux, by the finest-level rule.

    ds: a month file (``footprint_file.open_footprints``).
    level_fluxes: the flux on the three global grids (``fluxes_on_levels``), mol m-2 s-1.
    sounding_ids: the soundings to use (default: all).
    Returns a DataFrame indexed by sounding_id with columns, all in mol/mol:
    ``fine`` (inside the 0.1° box), ``medium`` (in the 0.5° box, outside the 0.1° box),
    ``coarse`` (outside the 0.5° box) and ``total`` (their sum).
    """
    _check_grids(ds, level_fluxes)
    if sounding_ids is None:
        sounding_ids = ds["sounding_id"].values
    sub = ds.sel(sounding_id=np.atleast_1d(sounding_ids))
    flux = {name: level_fluxes[name].values for name in ("fine", "medium", "coarse")}
    fine_per_medium = round(MEDIUM.cell_deg / FINE.cell_deg)  # 5
    medium_per_coarse = round(COARSE.cell_deg / MEDIUM.cell_deg)  # 5

    rows = []
    for k, sounding in enumerate(sub["sounding_id"].values):
        one = sub.isel(sounding_id=k)
        (fj, fi), (fny, fnx) = one["fine_offset"].values, one["fine_shape"].values
        (mj, mi), (mny, mnx) = one["medium_offset"].values, one["medium_shape"].values
        if (np.array([fj, fi, fny, fnx]) % fine_per_medium).any():
            raise ValueError(f"{sounding}: the 0.1° box is not on whole 0.5° cells")
        if (np.array([mj, mi, mny, mnx]) % medium_per_coarse).any():
            raise ValueError(f"{sounding}: the 0.5° box is not on whole 2.5° cells")

        # Inside the 0.1° box.
        fine_footprint = one["srr_fine"].values[:fny, :fnx].astype(float)
        fine_part = (fine_footprint * flux["fine"][fj : fj + fny, fi : fi + fnx]).sum()

        # Inside the 0.5° box, without the cells the 0.1° box covers.
        medium_footprint = one["srr_medium"].values[:mny, :mnx].astype(float)
        medium_product = medium_footprint * flux["medium"][mj : mj + mny, mi : mi + mnx]
        bj, bi = fj // fine_per_medium - mj, fi // fine_per_medium - mi  # 0.1° box in the block
        bny, bnx = fny // fine_per_medium, fnx // fine_per_medium
        if bj < 0 or bi < 0 or bj + bny > mny or bi + bnx > mnx:
            raise ValueError(f"{sounding}: the 0.1° box is not inside the 0.5° box")
        medium_product[bj : bj + bny, bi : bi + bnx] = 0.0
        medium_part = medium_product.sum()

        # Everywhere else, on the 2.5° grid.
        coarse_product = one["srr_coarse"].values.astype(float) * flux["coarse"]
        cj, ci = mj // medium_per_coarse, mi // medium_per_coarse
        cny, cnx = mny // medium_per_coarse, mnx // medium_per_coarse
        coarse_product[cj : cj + cny, ci : ci + cnx] = 0.0
        coarse_part = coarse_product.sum()

        rows.append(
            {
                "sounding_id": sounding,
                "fine": fine_part,
                "medium": medium_part,
                "coarse": coarse_part,
                "total": fine_part + medium_part + coarse_part,
            }
        )
    return pd.DataFrame(rows).set_index("sounding_id")


def field_on_coarse_grid(bins, top):
    """A binned 3D field (``background.ch4_on_height_bins``) on the global 2.5° grid.

    Returns a numpy array (end_height, coarse_lat, coarse_lon) in ppb laid out as the file's
    ``end_positions``: the height bins, then the top-exit value last. Each 2.5° value is the
    area-weighted mean of the field's cells (``fluxes.regrid_area_mean``).
    """
    lat_edges, lon_edges = global_edges(COARSE)
    on_bins = regrid_area_mean(bins.transpose("height", "lat", "lon"), lat_edges, lon_edges)
    on_top = regrid_area_mean(top, lat_edges, lon_edges)
    return np.concatenate([on_bins.values, on_top.values[None]], axis=0)


def backgrounds(ds, field, sounding_ids=None):
    """Background mole fraction of each sounding: the field at its particles' end positions.

    ds: a month file (``footprint_file.open_footprints``).
    field: (end_height, coarse_lat, coarse_lon) in ppb, from ``field_on_coarse_grid``.
    sounding_ids: the soundings to use (default: all).
    Returns a DataFrame indexed by sounding_id: ``background_ppb`` (mean of the field weighted
    by ``end_positions``) and ``share_total`` (Σ end_positions, which equals the column weight).
    """
    n_heights = ds.sizes["end_height"]
    if field.shape != (n_heights, ds.sizes["coarse_lat"], ds.sizes["coarse_lon"]):
        raise ValueError(f"Field shape {field.shape} differs from the end positions")
    if sounding_ids is None:
        sounding_ids = ds["sounding_id"].values
    rows = []
    for sounding in np.atleast_1d(sounding_ids):
        shares = ds["end_positions"].sel(sounding_id=sounding).values.astype(float)
        background, total = background_mole_fraction({"end": shares}, {"end": field})
        rows.append({"sounding_id": sounding, "background_ppb": background, "share_total": total})
    return pd.DataFrame(rows).set_index("sounding_id")
