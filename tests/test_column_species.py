"""Column species (D33): one NAME species per sounding and gas, weights as source strengths."""

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from name_satellite.met import MET_VERSIONS
from name_satellite.name_input import (
    DispersionDomain,
    OutputGrid,
    RunSettings,
    column_sources_and_requests_block,
    main_options_block,
    name_input_text,
    run_timing,
)
from name_satellite.releases import build_release_plan, column_species, column_weights_table


def two_soundings():
    """Two soundings sharing one release group, 3 levels, kernels for two gases."""
    pw = np.array([[0.2, 0.3, 0.5], [0.25, 0.25, 0.5]])
    obs = xr.Dataset(
        {
            "pressure_weights": (("sounding_id", "lev"), pw),
            "xch4_averaging_kernel": (("sounding_id", "lev"), np.ones((2, 3))),
            "xco2_averaging_kernel": (("sounding_id", "lev"), np.full((2, 3), 2.0)),
        },
        coords={"sounding_id": ["A", "B"]},
    )
    members = pd.DataFrame({"sounding_id": ["A", "B"], "release_group": ["A", "A"]})
    return obs, members


def test_weights_and_species_names():
    obs, members = two_soundings()
    weights = column_weights_table(obs, members, 2, ("ch4", "co2"))
    assert len(weights) == 2 * 2 * 2  # gases x soundings x modelled levels
    co2_b = weights.query("gas == 'co2' and sounding_id == 'B'")["weight"].tolist()
    assert co2_b == pytest.approx([0.5, 0.5])
    species = column_species(weights)
    assert list(species["species"]) == ["C1_XCH4", "C2_XCH4", "C1_XCO2", "C2_XCO2"]
    obs["xch4_averaging_kernel"][0, 0] = -1.0
    with pytest.raises(ValueError, match="negative"):
        column_weights_table(obs, members, 2, ("ch4",))


def test_each_release_emits_every_sounding_and_gas_at_its_weight():
    obs, members = two_soundings()
    weights = column_weights_table(obs, members, 2, ("ch4", "co2"))
    species = column_species(weights)
    points = xr.Dataset(
        {
            "release_group": ("p", ["A"]),
            "time": ("p", [np.datetime64("2025-05-12T10:00")]),
            "lat": ("p", [52.95]),
            "lon": ("p", [1.12]),
            "pressure_levels": (("p", "lev"), [[1000.0, 900.0, 800.0]]),
        }
    )
    plan = build_release_plan(points, n_levels=2, footprint_diameter_km=1.0,
                              particle_rates=(0.5, 0.5), release_seconds=3600)  # fmt: skip
    mk11 = next(v for v in MET_VERSIONS if v.name == "UMG_Mk11PT")
    settings = RunSettings(run_name="t", output_folder="/tmp/out",
                           grid=OutputGrid(nx=2, ny=2, dx=1, dy=1, x_min=0, y_min=50),
                           domain=DispersionDomain(x_min=-1, x_max=3, y_min=49, y_max=53,
                                                   z_max_m_agl=20000.0),
                           met_version=mk11, met_folder="/tmp/met", release_met=False)  # fmt: skip
    block = column_sources_and_requests_block(plan, weights, species, settings,
                                              run_timing(plan, settings))  # fmt: skip
    level_1 = next(line for line in block.splitlines() if line.startswith("SourceID_1,"))
    assert "C1_XCH4 2.000000e-01 g/s" in level_1
    assert "C2_XCH4 2.500000e-01 g/s" in level_1
    assert "C1_XCO2 4.000000e-01 g/s" in level_1
    assert "30/min" in level_1
    requests = [line for line in block.splitlines() if line.startswith("Req_")]
    assert len(requests) == 4  # one per species, not per release
    assert requests[0].startswith("Req_H1Z1_C1_XCH4, Mixing Ratio, C1_XCH4, , HGrid1")
    assert "Max # Species" in main_options_block(settings, 2, 4)
    text = name_input_text(plan, settings, weights, species)
    assert text.count(", INERT, Stable,") == 4
    with pytest.raises(ValueError, match="both"):
        name_input_text(plan, settings, weights, None)
