"""Future-method particle ends: where and when every particle stopped, kept in a compact file.

Where this sits
---------------
    ``future.setup`` -> NAME on LOTUS2 -> ``future.processing`` (writes this beside the footprints)

In: a run read by ``future.processing.read_run`` (NAME's particle records, checked complete).
Out: ``<month>_particle_ends.nc``, one file beside each footprint file.

Why: NAME's raw output is on scratch, which deletes it after 28 days, and the footprint file keeps
the end positions only as 2.5° x 1 km fractions per sounding, with one mean age for the top exits.
With this file the background can be worked out another way (other bins, a loss along the way,
each top exit at its own time) without running NAME again.

Layout (docs/future/file-format.md, "Particle ends"): a table of releases (dimension ``release``:
its group and level) and a table of particles (dimension ``particle``), whose ``release_index``
points into the first. A sounding's particles are those of its ``release_group`` (footprint file);
each particle of level j counts ``column_weight[j] / particles released at level j``.
"""

import numpy as np
import pandas as pd
import xarray as xr

from name_satellite.future.write_netcdf import write_new_file

# Storage: whole multiples of these steps (int32, compressed). 0.001° is about 100 m.
STEPS = {"end_lon": 0.001, "end_lat": 0.001, "end_height": 1.0, "travel_time": 1.0}
ATTRIBUTES = {
    "release_group": ("Release group (as in the footprint file)", None),
    "release_level": ("Modelled level the release is at (1 = lowest)", "1"),
    "release_time": ("Start of the release, going backwards (the latest time)", None),
    "particles_released": ("Particles released", "1"),
    "release_index": ("The particle's release: position along ``release``, from 0", "1"),
    "particle_number": ("Number of the particle within its release, from 1", "1"),
    "end_lon": ("Longitude where the particle stopped", "degrees_east"),
    "end_lat": ("Latitude where the particle stopped", "degrees_north"),
    "end_height": ("Height above the model ground where the particle stopped", "m"),
    "travel_time": ("Time travelled before it stopped", "s"),
    "fate_code": ("Why it stopped (sum): 8 left through the top, 16 reached the maximum travel "
                  "time", "1"),
}  # fmt: skip


def particle_ends_of_run(run):
    """The particle ends of one run (``processing.read_run``): xarray.Dataset, see the module
    docstring. Positions in degrees, heights in m above the model ground, travel times in s."""
    plan, particles = run["plan"], run["particles"]
    source_numbers = plan["source_name"].str.removeprefix("SourceID_").astype(int)
    position = pd.Series(np.arange(len(plan)), index=source_numbers)
    release_index = position.loc[particles["source_number"]].to_numpy()
    particles = particles.assign(release_index=release_index)
    particles = particles.sort_values(["release_index", "particle_index"], kind="stable")
    released = np.bincount(release_index, minlength=len(plan))
    return xr.Dataset(
        {
            "release_group": ("release", plan["release_group"].astype(str).to_numpy(dtype=object)),
            "release_level": ("release", plan["level_number"].to_numpy(dtype="int32")),
            "release_time": ("release", plan["release_start"].to_numpy(dtype="datetime64[ns]")),
            "particles_released": ("release", released.astype("int32")),
            "release_index": ("particle", particles["release_index"].to_numpy(dtype="int32")),
            "particle_number": ("particle", particles["particle_index"].to_numpy(dtype="int32")),
            "end_lon": ("particle", particles["lon"].to_numpy(dtype=float)),
            "end_lat": ("particle", particles["lat"].to_numpy(dtype=float)),
            "end_height": ("particle", particles["z"].to_numpy(dtype=float)),
            "travel_time": ("particle", particles["age_hours"].to_numpy(dtype=float) * 3600.0),
            "fate_code": ("particle", particles["fate_code"].to_numpy(dtype="int8")),
        }
    )


def combine_particle_ends(parts):
    """The runs' particle ends as one Dataset (``release_index`` renumbered).

    Raises:
        ValueError if two runs have the same release group and level.
    """
    shifted, n_releases = [], 0
    for part in parts:
        shifted.append(part.assign(release_index=part["release_index"] + n_releases))
        n_releases += part.sizes["release"]
    releases = [part.drop_dims("particle") for part in shifted]
    particles = [part.drop_dims("release") for part in shifted]
    ds = xr.merge([xr.concat(releases, dim="release"), xr.concat(particles, dim="particle")])
    ids = pd.DataFrame({"group": ds["release_group"].values, "level": ds["release_level"].values})
    if ids.duplicated().any():
        raise ValueError(f"Release in two runs: {ids[ids.duplicated()].iloc[0].to_dict()}")
    return ds.assign(release_index=ds["release_index"].astype("int32"))


def write_particle_ends(ds, path, attributes):
    """Write the file. ds: ``combine_particle_ends``; attributes: global attributes to add."""
    ds = ds.copy()
    for name, (long_name, units) in ATTRIBUTES.items():
        ds[name].attrs = {"long_name": long_name, **({"units": units} if units else {})}
    ds.attrs = {"title": "NAME particle end positions (future method; draft)", **attributes}
    encoding = {}
    for name in ds.data_vars:
        if name in STEPS:
            encoding[name] = {"dtype": "int32", "scale_factor": STEPS[name],
                              "_FillValue": np.iinfo("int32").min}  # fmt: skip
        elif ds[name].dtype.kind == "i":
            encoding[name] = {}
        else:
            continue
        encoding[name].update(zlib=True, complevel=4, shuffle=True)
    # Rounding to the nearest step changes a value by up to half of it.
    tolerance = {name: 0.501 * step for name, step in STEPS.items()}
    return write_new_file(ds, path, encoding, {}, tolerance)
