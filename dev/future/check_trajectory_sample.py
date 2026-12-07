"""Is the trajectory sample (the first k particles of each release) a fair sample of all of them?

Part of the trajectory option of the future method (docs/future/trajectories.md). The trajectory
output keeps the first k particles NAME releases from each source; they all leave in the first
k / rate seconds of the 60-s release. This compares their end points with those of every
particle of the release, using the patched NAME's fate records, which cover every particle:

* per release and quantity (fraction leaving through the top; mean end position as a unit vector
  x, y, z on the sphere, so the dateline does not matter; mean end height of particles still in
  the domain at the maximum travel time), z = (sample mean - all mean) / its standard error for
  a random sample of k of the N particles (with the finite-population correction);
* the same for a control sample: k particle indices drawn at random in each release.

For a fair sample, z has mean ~0 and standard deviation ~1 over releases, as for the control.

    uv run python dev/future/check_trajectory_sample.py RUN_FOLDER [--allow-test]
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from name_satellite.future.processing import read_run

TOP = 8  # fate-code bit: left the domain (here: through the 20 km top)
QUANTITIES = ("top_exit", "x", "y", "z", "end_height")


def end_point_table(particles):
    """Per particle: the quantities compared (top exit 0/1; unit vector; height or NaN)."""
    lon = np.radians(particles["lon"].to_numpy())
    lat = np.radians(particles["lat"].to_numpy())
    top = (particles["fate_code"].to_numpy() & TOP) > 0
    return pd.DataFrame({
        "source_number": particles["source_number"].astype(int).to_numpy(),
        "particle_index": particles["particle_index"].astype(int).to_numpy(),
        "top_exit": top.astype(float),
        "x": np.cos(lat) * np.cos(lon),
        "y": np.cos(lat) * np.sin(lon),
        "z": np.sin(lat),
        "end_height": np.where(top, np.nan, particles["z"].to_numpy()),
    })  # fmt: skip


def z_scores(table, chosen):
    """z of the chosen particles' mean against all particles' mean, per release and quantity."""
    rows = []
    for source, release in table.groupby("source_number"):
        sample = release[chosen(release)]
        k = len(sample)
        row = {"source_number": source}
        for q in QUANTITIES:
            everyone = release[q].dropna()
            picked = sample[q].dropna()
            n, m = len(everyone), len(picked)
            if m < 2 or n <= m or everyone.std() == 0:
                row[q] = np.nan
                continue
            error = everyone.std() / np.sqrt(m) * np.sqrt((n - m) / (n - 1))
            row[q] = (picked.mean() - everyone.mean()) / error
        row["k"] = k
        rows.append(row)
    return pd.DataFrame(rows)


def main(run_folder, allow_test=False):
    run = read_run(run_folder, allow_test, with_fields=False)
    k = run["info"]["options"]["trajectory_particles_per_release"]
    table = end_point_table(run["particles"])
    rng = np.random.default_rng(20261204)
    random_indices = {}

    def first_k(release):
        return release["particle_index"] <= k

    def random_k(release):
        source = int(release["source_number"].iloc[0])
        if source not in random_indices:
            random_indices[source] = rng.choice(release["particle_index"].to_numpy(), k,
                                                replace=False)  # fmt: skip
        return release["particle_index"].isin(random_indices[source])

    summary = {}
    for name, chosen in (("first_k", first_k), ("random_k", random_k)):
        z = z_scores(table, chosen)
        if not (z["k"] == k).all():
            raise ValueError(f"{name}: releases with fewer than {k} sampled particles")
        summary[name] = {q: {"mean_z": round(float(z[q].mean()), 3),
                             "sd_z": round(float(z[q].std()), 3),
                             "releases": int(z[q].notna().sum())} for q in QUANTITIES}  # fmt: skip
    print(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    main(Path(sys.argv[1]), allow_test="--allow-test" in sys.argv[2:])
