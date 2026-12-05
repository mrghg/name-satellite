"""CH4 loss frequency to OH from CESM2-WACCM, scaled to a chosen lifetime, binned like CAMS.

Where this sits
---------------
    CMIP6 CESM2-WACCM historical monthly OH, temperature, pressure (CEDA archive)  ->  **this
    script**: k(T)[OH] per month, scaled so CH4's lifetime against tropospheric OH is
    ``TARGET_LIFETIME_YEARS``, averaged over the same 1 km height bins and 1° grid as the CAMS
    backgrounds (``background.ch4_on_height_bins``)  ->  ``compare_runs.py`` multiplies each
    background by exp(-loss frequency x age) where the air left the domain (A-C) or ended (D, E).

Why CESM2-WACCM: of the three AerChemMIP models with full tropospheric chemistry, its 2005-2014
CH4 chemical lifetime (8.19 years) is the middle one (UKESM1-0-LL 8.08, GFDL-ESM4 8.60;
Stevenson et al. 2020, ACP 20, 12905, Table 3). All three have more OH than observations imply,
so only its pattern (space, season) is kept: its OH is scaled to the lifetime below.

Method
------
* Months: CESM2-WACCM's model levels; pressure p = a p0 + b ps (Pa); temperature T from
  ``CFmon ta`` (model levels); OH number density = OH mole fraction x p / (k_B T).
* Loss frequency L = k(T) [OH], k = 2.45e-12 exp(-1775 / T) cm3 molecule-1 s-1 (JPL).
* Scaling: over the 12 months of ``SCALING_YEAR``, the model's lifetime against tropospheric OH
  is tau = whole-atmosphere air mass / Σ over the troposphere (p > the model's tropopause
  pressure ``ptp``) of air mass x L (CH4 taken as well mixed; air mass from ``airmass`` x cell
  area); L is multiplied by tau / TARGET_LIFETIME_YEARS everywhere.
* Height above ground of each level: hypsometric equation from the surface (dry air, T on the
  levels, the mean of neighbouring levels' T between them). Each 1 km bin (0-20 km) and the
  top-exit layer (19.5-20.5 km) takes the metre-weighted mean of L (``background.layer_mean``),
  as the CAMS field is binned.
* Horizontal: CESM2-WACCM's 0.94° x 1.25° grid, longitudes moved to -180..180 and wrapped, then
  area-weighted onto the CAMS 1° grid (``fluxes.regrid_area_mean``).

Writes OUTPUT_FILE (netCDF): ``loss_frequency`` (month, height, lat, lon) and
``loss_frequency_top`` (month, lat, lon), s-1, for the months in ``MONTHS``.

    uv run python dev/scripts/method_comparison/oh_loss_field.py OUTPUT_FILE
"""

import sys
from pathlib import Path

import numpy as np
import xarray as xr

from name_satellite.background import HEIGHT_BIN_EDGES_M, TOP_EXIT_LAYER_M, layer_mean
from name_satellite.fluxes import regrid_area_mean

MEMBER = Path("/badc/cmip6/data/CMIP6/CMIP/NCAR/CESM2-WACCM/historical/r1i1p1f1")
PERIOD = "185001-201412"
MONTHS = [(2012, 12), (2013, 1)]  # the months the method-comparison air travelled in
SCALING_YEAR = 2013
# CH4 lifetime against tropospheric OH, 11.2 years (Prather et al. 2012, GRL).
TARGET_LIFETIME_YEARS = 11.2
K_BOLTZMANN = 1.380649e-23  # J K-1
R_DRY = 287.05  # J kg-1 K-1
GRAVITY = 9.80665  # m s-2
SECONDS_PER_YEAR = 365.25 * 86400
CAMS_LAT = np.arange(-89.5, 90.0, 1.0)
CAMS_LON = np.arange(-179.5, 180.0, 1.0)


def path_of(table, variable):
    """The CEDA file holding one CESM2-WACCM variable (the whole 1850-2014 run)."""
    path = MEMBER / table / variable / "gn" / "latest"
    path = path / f"{variable}_{table}_CESM2-WACCM_historical_r1i1p1f1_gn_{PERIOD}.nc"
    if not path.exists():
        raise FileNotFoundError(path)
    return path


def month_fields(year, month):
    """One month's fields on the model levels, surface first: p (Pa), T (K), OH (mol mol-1),
    air mass per cell (kg m-2 x cos latitude), dims (lev, lat, lon); tropopause and surface
    pressure (Pa), dims (lat, lon)."""
    fields = {}
    for table, variable in (("AERmon", "oh"), ("AERmon", "ps"), ("AERmon", "ptp"),
                            ("AERmon", "airmass"), ("CFmon", "ta")):  # fmt: skip
        ds = xr.open_dataset(path_of(table, variable), use_cftime=True)
        when = (ds["time"].dt.year == year) & (ds["time"].dt.month == month)
        if int(when.sum()) != 1:
            raise ValueError(f"{variable}: {int(when.sum())} fields for {year}-{month:02d}")
        fields[variable] = ds[variable].isel(time=np.flatnonzero(when.values)[0]).load()
        if variable == "oh":
            a, b, p0 = ds["a"].load(), ds["b"].load(), float(ds["p0"])
    pressure = (a * p0 + b * fields["ps"]).transpose("lev", "lat", "lon")
    surface_first = slice(None, None, -1)  # the files' levels run from the top down
    out = {
        "p": pressure.values[surface_first],
        "T": fields["ta"].transpose("lev", "lat", "lon").values[surface_first],
        "oh": fields["oh"].transpose("lev", "lat", "lon").values[surface_first],
        "mass": fields["airmass"].transpose("lev", "lat", "lon").values[surface_first]
        * np.cos(np.deg2rad(fields["oh"]["lat"].values))[None, :, None],
        "ptp": fields["ptp"].values,
        "ps": fields["ps"].values,
        "lat": fields["oh"]["lat"].values,
        "lon": fields["oh"]["lon"].values,
    }
    if not (np.diff(out["p"], axis=0) < 0).all():
        raise ValueError("Pressure does not fall upwards")
    if not 9.0e4 < np.median(out["p"][0]) < 1.05e5:
        raise ValueError(f"Lowest level at {np.median(out['p'][0])} Pa: coefficients wrong?")
    return out


def loss_frequency(f):
    """k(T) [OH] (s-1) on the model levels."""
    rate = 2.45e-12 * np.exp(-1775.0 / f["T"])  # cm3 molecule-1 s-1
    air = f["p"] / (K_BOLTZMANN * f["T"]) * 1e-6  # molecules cm-3
    return rate * f["oh"] * air


def lifetime_years(months):
    """Lifetime (years) against tropospheric OH over a list of month_fields: whole-atmosphere
    air mass / tropospheric loss, summed over the months."""
    mass, loss = 0.0, 0.0
    for f in months:
        troposphere = f["p"] > f["ptp"][None]
        mass += f["mass"].sum()
        loss += (f["mass"] * loss_frequency(f))[troposphere].sum()
    return mass / loss / SECONDS_PER_YEAR


def level_heights(f):
    """Height above ground (m) of each model level, and of the interfaces between them (level +
    1: the ground, the midpoints, the top extrapolated), by the hypsometric equation from the
    surface pressure (the lowest level at its own T)."""
    p, temperature = f["p"], f["T"]
    heights = np.empty_like(p)
    heights[0] = R_DRY * temperature[0] / GRAVITY * np.log(f["ps"] / p[0])
    for k in range(1, p.shape[0]):
        mean_t = (temperature[k - 1] + temperature[k]) / 2
        heights[k] = heights[k - 1] + R_DRY * mean_t / GRAVITY * np.log(p[k - 1] / p[k])
    interfaces = np.concatenate(
        [np.zeros_like(heights[:1]), (heights[:-1] + heights[1:]) / 2,
         2 * heights[-1:] - heights[-2:-1]]
    )  # fmt: skip
    return heights, interfaces


def binned(f, scale):
    """Scaled loss frequency (s-1) averaged over the 1 km bins and the top-exit layer, on the
    model grid: (bins (height, lat, lon), top (lat, lon))."""
    loss = loss_frequency(f) * scale
    _, interfaces = level_heights(f)
    bins = np.stack([layer_mean(loss, interfaces, HEIGHT_BIN_EDGES_M[b], HEIGHT_BIN_EDGES_M[b + 1])
                     for b in range(len(HEIGHT_BIN_EDGES_M) - 1)])  # fmt: skip
    top = layer_mean(loss, interfaces, *TOP_EXIT_LAYER_M)
    return bins, top


def on_cams_grid(values, lat, lon):
    """(..., lat, lon) on CESM2-WACCM's grid (lon 0-360) -> the CAMS 1° grid (lon -180..180),
    area-weighted; the longitudes are wrapped by one cell each side so the CAMS grid is covered."""
    lon = np.where(lon >= 180, lon - 360, lon)
    order = np.argsort(lon)
    lon, values = lon[order], values[..., order]
    lon = np.concatenate([lon[-1:] - 360, lon, lon[:1] + 360])
    values = np.concatenate([values[..., -1:], values, values[..., :1]], axis=-1)
    dims = [f"d{i}" for i in range(values.ndim - 2)] + ["lat", "lon"]
    field = xr.DataArray(values, dims=dims, coords={"lat": lat, "lon": lon})
    lat_edges = np.arange(-90.0, 90.1, 1.0)
    lon_edges = np.arange(-180.0, 180.1, 1.0)
    out = regrid_area_mean(field, lat_edges, lon_edges).values
    if np.isnan(out).any():
        raise ValueError("NaN after regridding")
    return out


def main(output):
    output = Path(output)
    if output.exists():
        raise FileExistsError(output)
    year_months = [month_fields(SCALING_YEAR, m) for m in range(1, 13)]
    model_lifetime = lifetime_years(year_months)
    scale = model_lifetime / TARGET_LIFETIME_YEARS
    print(f"CESM2-WACCM {SCALING_YEAR}: lifetime against tropospheric OH {model_lifetime:.2f} "
          f"years; OH scaled by {scale:.3f} to {TARGET_LIFETIME_YEARS} years")  # fmt: skip

    bins_by_month, top_by_month = [], []
    for year, month in MONTHS:
        f = month_fields(year, month)
        bins, top = binned(f, scale)
        bins_by_month.append(on_cams_grid(bins, f["lat"], f["lon"]))
        top_by_month.append(on_cams_grid(top, f["lat"], f["lon"]))
    months = [f"{y}-{m:02d}" for y, m in MONTHS]
    centres = (HEIGHT_BIN_EDGES_M[:-1] + HEIGHT_BIN_EDGES_M[1:]) / 2
    ds = xr.Dataset(
        {
            "loss_frequency": (("month", "height", "lat", "lon"), np.stack(bins_by_month)),
            "loss_frequency_top": (("month", "lat", "lon"), np.stack(top_by_month)),
        },
        coords={"month": months, "height": centres, "lat": CAMS_LAT, "lon": CAMS_LON},
    )
    ds["loss_frequency"].attrs = {"units": "s-1", "long_name": "CH4 loss frequency to OH, "
                                  "mean over 1 km bins above ground"}  # fmt: skip
    ds["loss_frequency_top"].attrs = {"units": "s-1", "long_name": "CH4 loss frequency to OH, "
                                      f"mean over {TOP_EXIT_LAYER_M} m above ground"}  # fmt: skip
    ds.attrs = {
        "source": f"CMIP6 CESM2-WACCM historical r1i1p1f1 AERmon oh, ps, ptp, airmass; CFmon ta "
        f"({MEMBER})",
        "scaling": f"OH x {scale:.4f}: model lifetime against tropospheric OH in "
        f"{SCALING_YEAR} {model_lifetime:.3f} years -> {TARGET_LIFETIME_YEARS} years",
        "rate_constant": "2.45e-12 exp(-1775/T) cm3 molecule-1 s-1 (JPL)",
        "script": "name-satellite dev/scripts/method_comparison/oh_loss_field.py",
    }
    ds.to_netcdf(output)
    print(f"Wrote {output}")
    for k, m in enumerate(months):
        surface = ds["loss_frequency"].isel(month=k, height=slice(0, 5)).mean("height")
        for band, (a, b) in {
            "30S-30N": (-30, 30),
            "30-60S": (-60, -30),
            "30-60N": (30, 60),
        }.items():
            mean = float(surface.sel(lat=slice(a, b)).mean())
            print(f"  {m} 0-5 km {band}: local lifetime {1 / mean / SECONDS_PER_YEAR:.1f} years")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
