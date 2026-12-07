"""Background CH4: a global 3D field sampled where a sounding's air came from.

Where this sits (see docs/workflow.md)
--------------------------------------
Not part of the run or processing chain: it *uses* processed footprint files. In:

* a global 3D CH4 field (CAMS, ``read_cams_ch4``): mole fraction on model layers, with the
  altitude of the layer interfaces;
* the boundary sensitivities of a footprint file: the share of the column's particles that left
  through each face (and the top) of the domain, or, for the future method, that ended in each
  place at the end of the back-run. Every method bins heights in the same 1 km bins above
  ground, 0-20 km (D24).

Out: the field averaged over those height bins (``ch4_on_height_bins``), its values on the faces
of a NAME domain (``curtain_values``), and a sounding's background mole fraction, the mean of
the field over where its particles went weighted by their shares (``background_mole_fraction``).
The next step is ``dev/scripts/method_studies/compare_mole_fractions.py``.

Choices (keep them in mind when reading the numbers)
----------------------------------------------------
* **Heights above ground.** Each CAMS column is averaged over every 1 km bin above *its own*
  ground (the lowest interface altitude), weighting each CAMS layer by how many metres of it lie
  in the bin. Particles leaving through the 20 km top are given the mean over 19.5-20.5 km.
* **Faces.** Particles leave through the faces of the *dispersion* domain (several degrees
  outside the output grid), and their position along the face is clipped to the output grid
  (D13, X14). The field is taken in the CAMS cell containing each such point (no interpolation:
  CAMS values are cell means).
* **Time.** This module works on one field at a time. Which day's field each boundary bin takes
  is up to the caller: the EM27 analysis (``dev/scripts/em27/model_xch4.py``) takes each bin's
  field on the day its particles left (sounding time minus their mean age); the method
  comparison averages the field over its period.
"""

from pathlib import Path

import numpy as np
import xarray as xr

HEIGHT_BIN_EDGES_M = np.arange(0.0, 20001.0, 1000.0)  # D24: 20 bins of 1 km above ground
TOP_EXIT_LAYER_M = (19500.0, 20500.0)  # where particles leaving through the 20 km top are


def read_cams_ch4(path):
    """Read a CAMS CH4 file (TM5-MP inversion, "cams73" daily or monthly means).

    path: netCDF with ``CH4`` (time, level, latitude, longitude) in ppb ("1e-9") and
        ``altitude`` (time, hlevel, latitude, longitude) in m, the interfaces of the layers,
        surface first (hlevel = level + 1).
    Returns a Dataset with dimensions (time, level, lat, lon) and (time, interface, lat, lon):
    ``ch4`` (ppb) and ``height_agl`` (m above the column's own ground: interface altitude minus
    the lowest interface's). Raises on other units or interfaces that do not rise.
    """
    ds = xr.open_dataset(Path(path))
    ch4 = ds["CH4"]
    if ch4.attrs.get("units") != "1e-9":
        raise ValueError(f"{path}: expected CH4 in 1e-9 (ppb), got {ch4.attrs.get('units')!r}")
    if ds["altitude"].attrs.get("units") != "m":
        raise ValueError(f"{path}: expected altitude in m")
    altitude = ds["altitude"].rename(hlevel="interface")
    if altitude.sizes["interface"] != ch4.sizes["level"] + 1:
        raise ValueError(f"{path}: expected one more interface than layers")
    height_agl = altitude - altitude.isel(interface=0)
    if (height_agl.diff("interface") <= 0).any():
        raise ValueError(f"{path}: layer interfaces do not rise with hlevel")
    out = xr.Dataset({"ch4": ch4.astype("float64"), "height_agl": height_agl.astype("float64")})
    out = out.rename(latitude="lat", longitude="lon").load()
    out.attrs = {"source_file": Path(path).name, "source": ds.attrs.get("source", ""),
                 "release": ds.attrs.get("release", "")}  # fmt: skip
    return out


def layer_mean(ch4, interface_heights, bottom_m, top_m):
    """Mean of a column's mole fraction between two heights, weighted by metres in each layer.

    ch4: array (level, ...) in ppb; interface_heights: array (level + 1, ...) in m above ground,
        rising. bottom_m, top_m: the height range (m above ground).
    Returns an array (...) in ppb. Raises if a column does not reach ``top_m``.
    """
    if (interface_heights[-1] < top_m).any():
        raise ValueError(f"A column's top is below {top_m} m above ground")
    lower = np.clip(interface_heights[:-1], bottom_m, top_m)
    upper = np.clip(interface_heights[1:], bottom_m, top_m)
    metres = upper - lower  # metres of each layer inside the range
    return (ch4 * metres).sum(axis=0) / metres.sum(axis=0)


def ch4_on_height_bins(cams, bin_edges_m=HEIGHT_BIN_EDGES_M, top_layer_m=TOP_EXIT_LAYER_M):
    """The CAMS field averaged over height bins above ground, and over its whole period.

    cams: from ``read_cams_ch4``.
    Returns (bins, top): ``bins`` DataArray (height, lat, lon) in ppb with ``height`` the bin
    centres (m above ground), and ``top`` DataArray (lat, lon) in ppb over ``top_layer_m``. Each
    day is binned first, then the days are averaged.
    """
    n_times = cams.sizes["time"]
    bins = np.zeros((len(bin_edges_m) - 1, cams.sizes["lat"], cams.sizes["lon"]))
    top = np.zeros((cams.sizes["lat"], cams.sizes["lon"]))
    for t in range(n_times):
        ch4 = cams["ch4"].isel(time=t).transpose("level", "lat", "lon").values
        heights = cams["height_agl"].isel(time=t).transpose("interface", "lat", "lon").values
        for b in range(len(bin_edges_m) - 1):
            bins[b] += layer_mean(ch4, heights, bin_edges_m[b], bin_edges_m[b + 1]) / n_times
        top += layer_mean(ch4, heights, *top_layer_m) / n_times
    centres = (bin_edges_m[:-1] + bin_edges_m[1:]) / 2
    coords = {"lat": cams["lat"].values, "lon": cams["lon"].values}
    attrs = {"units": "ppb", **cams.attrs}
    bins = xr.DataArray(bins, dims=("height", "lat", "lon"),
                        coords={"height": centres, **coords}, attrs=attrs)  # fmt: skip
    top = xr.DataArray(top, dims=("lat", "lon"), coords=coords, attrs=attrs)
    return bins, top


def cell_containing(centres, values):
    """Index of the cell of a regular grid (given by its centres) containing each value.

    centres: ascending cell centres (degrees); values: positions (degrees).
    Raises if a value lies outside the grid.
    """
    centres = np.asarray(centres, dtype=float)
    spacing = np.diff(centres).mean()
    index = np.floor((np.asarray(values, dtype=float) - (centres[0] - spacing / 2)) / spacing)
    if (index < 0).any() or (index >= len(centres)).any():
        raise ValueError("A position lies outside the field's grid")
    return index.astype(int)


def curtain_values(bins, top, grid, dispersion):
    """The binned field on the faces and top of a NAME domain, laid out as the footprint files.

    bins, top: from ``ch4_on_height_bins`` (ppb).
    grid: the output grid (``name_input.OutputGrid``): positions along the faces, and the top.
    dispersion: the dispersion domain (``name_input.DispersionDomain``): where the faces are.
    Returns {"n", "s": (height, lon), "e", "w": (height, lat), "top": (lat, lon)} numpy arrays
    in ppb, on the output grid's cell centres, matching ``particle_locations_*``.
    """
    lon = grid.x_min + grid.dx * np.arange(grid.nx)
    lat = grid.y_min + grid.dy * np.arange(grid.ny)
    field = bins.transpose("height", "lat", "lon").values
    i_lon = cell_containing(bins["lon"].values, lon)
    j_lat = cell_containing(bins["lat"].values, lat)
    j_north, j_south = cell_containing(bins["lat"].values, [dispersion.y_max, dispersion.y_min])
    i_east, i_west = cell_containing(bins["lon"].values, [dispersion.x_max, dispersion.x_min])
    return {
        "n": field[:, j_north, :][:, i_lon],
        "s": field[:, j_south, :][:, i_lon],
        "e": field[:, :, i_east][:, j_lat],
        "w": field[:, :, i_west][:, j_lat],
        "top": top.transpose("lat", "lon").values[np.ix_(j_lat, i_lon)],
    }


def background_mole_fraction(shares, values):
    """Mean mole fraction over where a column's particles went, weighted by their shares.

    shares: {name: array} of the shares of the column's particles (any normalisation, e.g. the
        column-weighted fractions of a footprint file); values: {name: array} of the field there,
        same keys and shapes (ppb).
    Returns (background in ppb, Σ shares). Shares not in the dictionary (e.g. particles still
    inside the domain) are left out, which treats them as having the mean of the rest.
    """
    if set(shares) != set(values):
        raise ValueError(f"Shares {sorted(shares)} and values {sorted(values)} differ")
    total_share = 0.0
    weighted = 0.0
    for name, share in shares.items():
        share = np.asarray(share, dtype=float)
        value = np.asarray(values[name], dtype=float)
        if share.shape != value.shape:
            raise ValueError(f"{name}: shares {share.shape} and values {value.shape} differ")
        total_share += share.sum()
        weighted += (share * value).sum()
    if total_share <= 0:
        raise ValueError("No particles to weight the background by")
    return weighted / total_share, total_share
