"""Wetland and fire CH4 fluxes for one calendar month, averaged over the years available.

Where this sits
---------------
A one-off preparation step for simulated mole fractions in years the wetland and fire inventories
do not reach (first use: the EM27 Weybourne test day, 12 May 2025,
``dev/scripts/em27/model_xch4.py``). It adds the natural sources EDGAR leaves out. For a month
the inventories do cover, ``dev/scripts/method_comparison/natural_fluxes.py`` (method-comparison
branch) takes that month itself.

In:

* WetCHARTs v1.3.3 (Bloom et al. 2017, GMD; ORNL DAAC doi:10.3334/ORNLDAAC/2346), monthly, 0.5°,
  2001-2022, 18-member extended ensemble, mg m-2 d-1, on the ACRG GWS (``fields/wetcharts-v1.3.3``);
* BB4CMIP6 v1.2 (van Marle et al. 2017, GMD), the CMIP6 biomass-burning emissions (GFED4s for
  1997-2015), monthly, 0.25°, kg m-2 s-1, on CEDA.

Out: two files in a new folder, each one map (lat, lon) named ``fluxes`` in kg m-2 s-1, lat rising,
lon -180 to 180: the layout of the EDGAR files, so ``fluxes.read_edgar_ch4`` reads them.

Choices
-------
* **A climatology, not the year itself.** Neither inventory reaches 2025, so each gives the mean
  of the chosen calendar month over all its years (WetCHARTs 2001-2022, BB4CMIP6 1997-2015). This
  misses the year's own anomalies (e.g. a spring with large moorland fires).
* **Wetlands: the mean of the 18 ensemble members** each year, as in the WetCHARTs user guide's
  GEOS-Chem comparison, then the mean over the years. Missing values (ocean, ice) become zero.

Run:
    uv run python dev/scripts/fields/natural_flux_climatology.py MONTH OUT_FOLDER
with MONTH 1-12 and OUT_FOLDER a new folder.
"""

import argparse
from pathlib import Path

import numpy as np
import xarray as xr

FIELDS = Path("/gws/ssde/j25b/acrg/mattrigby/fields")
WETCHARTS_FOLDER = FIELDS / "wetcharts-v1.3.3"
WETCHARTS_YEARS = range(2001, 2023)
FIRES = Path(
    "/badc/cmip6/data/input4MIPs/CMIP6/CMIP/VUA/VUA-CMIP-BB4CMIP6-1-2/atmos/mon/"
    "CH4-em-biomassburning/gn/v20161213/"
    "CH4-em-biomassburning_input4MIPs_emissions_CMIP_VUA-CMIP-BB4CMIP6-1-2_gn_185001-201512.nc"
)
FIRE_YEARS = range(1997, 2016)  # the GFED4s years of BB4CMIP6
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


def wetlands(month):
    """WetCHARTs: mean over 2001-2022 of each year's 18-member mean for ``month``; kg m-2 s-1."""
    yearly = []
    for year in WETCHARTS_YEARS:
        ds = xr.open_dataset(WETCHARTS_FOLDER / f"WetCHARTs_v1_3_3_{year}.nc")
        emissions = ds["wetland_CH4_emissions"]
        if emissions.attrs["units"] != "mg m-2 d-1":
            raise ValueError(f"WetCHARTs {year}: expected mg m-2 d-1")
        one_month = emissions.sel(time=f"{year}-{month:02d}")
        if one_month.sizes["time"] != 1 or one_month.sizes["model"] != 18:
            raise ValueError(f"WetCHARTs {year}: expected one month and 18 members")
        member_mean = one_month.isel(time=0).mean("model", skipna=False).fillna(0.0)
        yearly.append(member_mean.drop_vars("time", errors="ignore").load())
    mean = xr.concat(yearly, dim="year").mean("year")
    if (mean < 0).any():
        raise ValueError("WetCHARTs: negative emissions")
    flux = (mean * KG_PER_MG / SECONDS_PER_DAY).transpose("lat", "lon").sortby("lat")
    years = f"{WETCHARTS_YEARS[0]}-{WETCHARTS_YEARS[-1]}"
    return flux.astype("float64"), f"WetCHARTs v1.3.3, mean of 18 members, month {month}, {years}"


def fires(month):
    """BB4CMIP6 (GFED4s): mean over 1997-2015 of ``month``; kg m-2 s-1, lon -180 to 180."""
    ds = xr.open_dataset(FIRES, decode_times=xr.coders.CFDatetimeCoder(use_cftime=True))
    if ds["CH4"].attrs["units"] != "kg m-2 s-1":
        raise ValueError("BB4CMIP6: expected kg m-2 s-1")
    times = ds["time"].values
    chosen = [i for i, t in enumerate(times) if t.month == month and t.year in FIRE_YEARS]
    if len(chosen) != len(FIRE_YEARS):
        raise ValueError(f"BB4CMIP6: expected {len(FIRE_YEARS)} months, found {len(chosen)}")
    maps = ds["CH4"].isel(time=chosen)
    # Missing values are the cells with no land (about 75% of the grid): no fires there.
    if not 0.6 < float(maps.isel(time=0).isnull().mean()) < 0.8:
        raise ValueError("BB4CMIP6: missing values are not just the oceans")
    flux = maps.fillna(0.0).mean("time")
    flux = flux.rename(latitude="lat", longitude="lon")
    flux = flux.assign_coords(lon=((flux["lon"] + 180) % 360) - 180).sortby("lon").sortby("lat")
    if (flux < 0).any():
        raise ValueError("BB4CMIP6: negative emissions")
    years = f"{FIRE_YEARS[0]}-{FIRE_YEARS[-1]}"
    return flux.astype("float64"), f"BB4CMIP6 v1.2 (GFED4s), month {month}, mean {years}"


def write(flux, source, month, path):
    """Write one flux map in the EDGAR layout (variable ``fluxes``, kg m-2 s-1)."""
    flux = flux.copy()
    flux.attrs = {"units": "kg m-2 s-1", "substance": "CH4", "year": "climatology",
                  "release": source, "month": str(month)}  # fmt: skip
    out = xr.Dataset({"fluxes": flux})
    out.attrs = {"source": source, "made_by": "name-satellite natural_flux_climatology.py"}
    out.to_netcdf(path)
    print(f"{path.name}: {source}; global total at this month's rate {tg_per_year(flux):.1f} Tg/yr")


def main(month, out):
    if not 1 <= month <= 12:
        raise ValueError(f"month must be 1-12, got {month}")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    wet_years = f"{WETCHARTS_YEARS[0]}-{WETCHARTS_YEARS[-1]}"
    fire_years = f"{FIRE_YEARS[0]}-{FIRE_YEARS[-1]}"
    write(
        *wetlands(month), month, out / f"ch4_wetcharts-v1.3.3-mean_clim{wet_years}_m{month:02d}.nc"
    )
    write(*fires(month), month, out / f"ch4_bb4cmip6-gfed4s_clim{fire_years}_m{month:02d}.nc")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("month", type=int, help="calendar month, 1-12")
    parser.add_argument("out", help="a new folder for the two files")
    args = parser.parse_args()
    main(args.month, args.out)
