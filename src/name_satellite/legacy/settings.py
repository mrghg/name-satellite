"""The legacy set-up in one place: ``LEGACY``, the settings of the 2019 ACRG GOSAT footprints.

Where this sits (see docs/tracks.md, "Legacy")
-----------------------------------------------
The shared modules (``releases``, ``name_input``, ``prepare``, ``processing``) default to the
IMPROVED settings. Anything that reproduces the legacy pipeline passes these values explicitly,
so every legacy choice is visible at the call and listed here once:

* the legacy-track scripts in ``dev/scripts/legacy_validation/`` (and the NAME tests in
  ``dev/scripts/name_tests/``) that build a legacy NAME run;
* ``prepare --legacy-levels`` (the legacy release set-up, for comparing methods);
* ``legacy_pipeline`` (the legacy processing), whose own defaults are these values;
* the tests that check legacy behaviour.

Each field names the deviation (docs/deviations.md, X...) or decision (docs/decisions.md, D...)
that changed it for the improved track.

Not here, because they are data rather than settings:

* the legacy surface pressure of level 0 (X9, D16): ``legacy_files.legacy_surface_pressure_hpa``
  reads it from the legacy NAME input file and is passed to ``releases.build_release_plan``;
* the legacy averaging of soundings in bins (X23): ``observations.legacy_bin``.
"""

from dataclasses import dataclass, replace

from name_satellite.domains import SOUTHAMERICA
from name_satellite.releases import particles_per_second


@dataclass(frozen=True)
class LegacySetup:
    """The legacy (2019 GOSAT-BRAZIL) satellite settings. See the module docstring."""

    # --- Releases (``releases.build_release_plan``) ------------------------------------------
    # Retrieval levels released per sounding, from the surface (improved: 16, X10/D21).
    n_levels: int = 17
    # Particle rates (particles/s): ``low_rate`` up to level ``level_split``, ``high_rate``
    # above (legacy ``BackRuns_satellite.scr`` LevelSplit; improved: ``PARTICLE_RATES``, X25/D22).
    level_split: int = 12
    low_rate: int = 30
    high_rate: int = 3
    # Length of each release (s); the improved satellite runs keep 60 s.
    release_seconds: int = 60

    # --- The NAME run (``name_input.RunSettings``) ---------------------------------------------
    # Dispersion domain top (m above ground; improved: 20,000 m, X10/D21).
    domain_top_m: float = 19000.0
    # NAME random seed (improved: "Fixed", so runs can be repeated; X19).
    random_seed: str = "Random (Parallel)"
    # Integration window: 721 h ending at the first sounding (improved: "all_releases", X18).
    integration: str = "legacy_2019"
    # Unchanged in the improved track, listed so the legacy set-up is complete.
    min_bl_depth_m: float = 40.0
    deep_convection: str = "No"

    # --- Processing (``legacy_pipeline``) -------------------------------------------------------
    # Boundary-histogram code: "2019", the code that made the production files
    # (``boundary_histograms``; improved: particle-fate accounting, X6/X14/D13).
    histogram_variant: str = "2019"
    # Footprint storage: rounded to the legacy least significant digit (improved: "none", X7).
    rounding: str = "legacy"

    def particle_rates(self):
        """Particles/s for levels 1..n_levels under the legacy rule (tuple of int)."""
        return tuple(
            particles_per_second(level, self.level_split, self.low_rate, self.high_rate)
            for level in range(1, self.n_levels + 1)
        )

    def dispersion_domain(self):
        """The legacy SOUTHAMERICA dispersion domain (degrees), with the legacy 19 km top.

        Same horizontal box as ``domains.SOUTHAMERICA`` (copied from the 2019 NAME input).
        """
        return replace(SOUTHAMERICA.dispersion, z_max_m_agl=self.domain_top_m)


LEGACY = LegacySetup()
