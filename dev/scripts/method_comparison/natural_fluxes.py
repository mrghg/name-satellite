"""Wetland and fire CH4 fluxes for December 2012, for the method comparison (a test).

Where this sits
---------------
A one-off preparation step for ``compare_runs.py``, which adds these fluxes to EDGAR's (EDGAR has
neither wetlands nor open fires) to see whether the missing natural sources explain why the 30-day
future run (D) sits below the 10-day one (E) once the background loses CH4 to OH.

In:

* WetCHARTs v1.3.3 (Bloom et al. 2017, GMD; ORNL DAAC doi:10.3334/ORNLDAAC/2346), monthly, 0.5°,
  18-member extended ensemble, mg m-2 d-1, the user's download, unzipped on the ACRG GWS;
* BB4CMIP6 v1.2 (van Marle et al. 2017, GMD), the CMIP6 biomass-burning emissions, which are
  GFED4s for 1997-2015; monthly, 0.25°, kg m-2 s-1, on CEDA.

Out: two files in ``fields/natural-ch4/`` on the ACRG GWS, each one map (lat, lon) named
``fluxes`` in kg m-2 s-1, lat rising, lon -180 to 180, the layout of the EDGAR files, so
``fluxes.read_edgar_ch4`` reads them.

Choices
-------
* **December 2012 only.** The runs end at 00 UTC on 1 Jan 2013 and go back at most 30 days, so
  the footprints lie (almost) wholly in December 2012.
* **Wetlands: the mean of the 18 ensemble members**, as in the WetCHARTs user guide's GEOS-Chem
  comparison. Missing values (ocean, ice) in either file become zero.
"""

import argparse
from pathlib import Path

import numpy as np
import xarray as xr

FIELDS = Path("/gws/ssde/j25b/acrg/mattrigby/fields")
WETCHARTS = FIELDS / "wetcharts-v1.3.3/WetCHARTs_v1_3_3_2012.nc"
FIRES = Path(
    "/badc/cmip6/data/input4MIPs/CMIP6/CMIP/VUA/VUA-CMIP-BB4CMIP6-1-2/atmos/mon/"
    "CH4-em-biomassburning/gn/v20161213/"
    "CH4-em-biomassburning_input4MIPs_emissions_CMIP_VUA-CMIP-BB4CMIP6-1-2_gn_185001-201512.nc"
)
MONTH = "2012-12"
SECONDS_PER_DAY = 86400.0
KG_PER_MG = 1e-6
EARTH_RADIUS_M = 6.371e6


def cell_areas_m2(lat, lon):
    """Areas (m2) of a regular lat/lon grid's cells from their centres (degrees)."""
    dlat, dlon = np.radians(lat[1] - lat[0]), np.radians(lon[1] - lon[0])
    lat_rad = np.radians(lat)
    band = np.sin(lat_rad + dlat / 2) - np.sin(lat_rad - dlat / 2)
    return EARTH_RADIUS_M**2 * np.abs(band)[:, None] * dlon * np.ones(len(lon))[None, :]


def tg_per_year(flux):
    """A flux map's global total (kg m-2 s-1) as Tg yr-1, a check against published totals."""
    areas = cell_areas_m2(flux["lat"].values, flux["lon"].values)
    return float((flux.values * areas).sum()) * 365.25 * SECONDS_PER_DAY / 1e9


def wetlands():
    """WetCHARTs' ensemble mean for MONTH, kg m-2 s-1, (lat, lon)."""
    ds = xr.open_dataset(WETCHARTS)
    if ds["wetland_CH4_emissions"].attrs["units"] != "mg m-2 d-1":
        raise ValueError("WetCHARTs: expected mg m-2 d-1")
    month = ds["wetland_CH4_emissions"].sel(time=MONTH)
    if month.sizes["time"] != 1 or month.sizes["model"] != 18:
        raise ValueError(f"WetCHARTs: expected one month and 18 members, got {dict(month.sizes)}")
    mean = month.isel(time=0).mean("model", skipna=False).fillna(0.0)
    if (mean < 0).any():
        raise ValueError("WetCHARTs: negative emissions")
    flux = (mean * KG_PER_MG / SECONDS_PER_DAY).transpose("lat", "lon").sortby("lat")
    return flux.astype("float64"), f"WetCHARTs v1.3.3, mean of 18 members, {MONTH}"


def fires():
    """BB4CMIP6 (GFED4s) for MONTH, kg m-2 s-1, (lat, lon), lon -180 to 180."""
    ds = xr.open_dataset(FIRES, decode_times=xr.coders.CFDatetimeCoder(use_cftime=True))
    if ds["CH4"].attrs["units"] != "kg m-2 s-1":
        raise ValueError("BB4CMIP6: expected kg m-2 s-1")
    month = ds["CH4"].sel(time=MONTH)
    if month.sizes["time"] != 1:
        raise ValueError(f"BB4CMIP6: expected one month, got {month.sizes['time']}")
    flux = month.isel(time=0).rename(latitude="lat", longitude="lon").drop_vars("time")
    flux = flux.assign_coords(lon=((flux["lon"] + 180) % 360) - 180).sortby("lon").sortby("lat")
    if (flux < 0).any():
        raise ValueError("BB4CMIP6: negative emissions")
    # Missing values are the cells with no land (about 75% of the grid): no fires there.
    if not 0.6 < float(flux.isnull().mean()) < 0.8:
        raise ValueError("BB4CMIP6: missing values are not just the oceans")
    flux = flux.fillna(0.0)
    return flux.astype("float64"), f"BB4CMIP6 v1.2 (GFED4s), {MONTH}"


def write(flux, source, path):
    """Write one flux map in the EDGAR layout (variable ``fluxes``, kg m-2 s-1)."""
    flux = flux.copy()
    flux.attrs = {"units": "kg m-2 s-1", "substance": "CH4", "year": "2012",
                  "release": source, "month": MONTH}  # fmt: skip
    out = xr.Dataset({"fluxes": flux})
    out.attrs = {"source": source, "made_by": "name-satellite natural_fluxes.py"}
    out.to_netcdf(path)
    print(f"{path.name}: {source}; global total at this month's rate {tg_per_year(flux):.1f} Tg/yr")


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    write(*wetlands(), out / "ch4_wetcharts-v1.3.3-mean_201212.nc")
    write(*fires(), out / "ch4_bb4cmip6-gfed4s_201212.nc")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out", help="a new folder for the two files")
    main(parser.parse_args().out)
