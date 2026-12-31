"""Write a future-method netCDF file so that a file under its final name is always complete.

Where this sits: the last step of ``future.processing`` (the month's footprint file) and
``future.particle_ends`` (the month's particle-end file). In: an xarray.Dataset. Out: the file.
"""

import os
from pathlib import Path

import numpy as np
import xarray as xr

CHECK_CHUNK = 100_000_000  # values compared at a time, to limit memory


def write_new_file(ds, path, encoding, relative_tolerance, absolute_tolerance=None):
    """Write ``ds`` under a temporary name, read it back, compare, then rename it to ``path``.

    Args:
        ds: the Dataset. path: the file; it must not exist (nothing is overwritten).
        encoding: as ``xarray.Dataset.to_netcdf``.
        relative_tolerance: {variable: largest relative difference its storage may cause};
            variables not named must be stored exactly.
        absolute_tolerance: the same for absolute differences, in the variable's units.

    Raises:
        FileExistsError if ``path`` exists; ValueError if the file differs from ``ds`` (the
        temporary file is then left for inspection).
    """
    path = Path(path)
    if path.exists():
        raise FileExistsError(f"{path} already exists; choose a new folder")
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(f"{path.name}.{os.getpid()}.partial")
    ds.to_netcdf(partial, engine="netcdf4", format="NETCDF4", encoding=encoding)
    with xr.open_dataset(partial, engine="netcdf4") as written:
        if dict(written.sizes) != dict(ds.sizes) or set(written.variables) != set(ds.variables):
            raise ValueError(f"{partial}: dimensions or variables differ from what was written")
        for name in ds.variables:
            _check_variable(ds[name], written[name], relative_tolerance.get(name, 0.0),
                            (absolute_tolerance or {}).get(name, 0.0), partial)  # fmt: skip
    os.replace(partial, path)
    return path


def _check_variable(expected, written, rtol, atol, path):
    """Raise a ValueError if a variable read back differs by more than the tolerances."""
    if expected.ndim == 0:
        expected, written = expected.expand_dims("one"), written.expand_dims("one")
    per_row = max(1, int(np.prod(expected.shape[1:])))
    step = max(1, CHECK_CHUNK // per_row)
    for start in range(0, expected.shape[0], step):
        a = expected[start : start + step].values
        b = written[start : start + step].values
        if a.dtype.kind == "f":
            same = np.allclose(b, a, rtol=rtol, atol=atol, equal_nan=True)
        else:
            same = np.array_equal(a, b)
        if not same:
            raise ValueError(f"{path}: {expected.name} differs from what was written")
