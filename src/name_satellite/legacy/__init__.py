"""The LEGACY track: reproducing the 2019 ACRG GOSAT pipeline, and comparing runs.

The improved workflow (``prepare`` -> NAME -> ``processing``) uses only the modules directly in
``name_satellite``; nothing here is needed for it. This sub-package holds what reproduces the
legacy pipeline and checks the improved runs against it (docs/tracks.md, "Legacy"):

* ``settings``: ``LEGACY``, every legacy setting in one place. The shared modules default to the
  improved settings; legacy runs pass these explicitly;
* ``legacy_files``: readers for files written by the legacy ACRG pipeline (incl. the legacy
  surface pressure of level 0, D16);
* ``legacy_pipeline``: the legacy satellite processing, reproduced exactly, with
  ``boundary_histograms`` and ``column`` (its steps 6b and 6c), and the legacy file writer;
* ``refdata``: the registry of legacy reference data in ``data/``;
* ``compare``: measures for comparing two sets of processed footprints (totals, shapes,
  edge histograms), used against legacy and between seeds.
"""
