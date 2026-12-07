"""name_satellite: NAME back-run footprints for satellite column retrievals.

See README.md for an overview, docs/workflow.md for the end-to-end workflow (``prepare`` ->
NAME on LOTUS2 -> ``processing``) and docs/plan.md for the implementation plan.

Three tracks (docs/tracks.md): the modules directly in this package are the shared machinery
and the IMPROVED track, and default to its settings; ``name_satellite.legacy`` reproduces the
LEGACY pipeline (its settings: ``legacy.settings.LEGACY``); ``name_satellite.future`` is the
experimental FUTURE method.
"""

__version__ = "0.0.1"
