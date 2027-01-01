# AGENTS.md

Handoff notes for coding agents. Humans: start with README.md.

## Purpose
Rebuild the ACRG NAME satellite-footprint pipeline (run + process) cleanly on JASMIN. The scope has
grown to ground-based columns (EM27/SUN, D31), and surface in situ footprints are planned next, once
the EM27 work is complete. The outputs are read by the ACRG inversion code and by downstream tools
such as OpenGHG; tool-specific code for those belongs in their own repositories, not here.
Accuracy is paramount: **reproduce legacy behaviour first, then change it only deliberately.**

## Read before changing anything
- `docs/tracks.md`: the three tracks (legacy, improved, future), which code belongs to each and
  their settings side by side
- `docs/plan.md`: phases and current status
- `docs/decisions.md`: decisions already made (don't re-litigate without the user)
- `docs/deviations.md`: every intentional difference from legacy output. **Add an entry for any
  change that alters numbers.**
- `dev/notes/`: verified facts about the legacy code, NAME 8.7.1 and the L2 data, with file:line
  references

## Clarity first
The code will be read and checked by scientists, not just run. **Prefer clear over clever or
"perfect" code.**
- Write straightforward, linear code with descriptive names. Avoid deep abstraction, metaprogramming
  and dense one-liners. A little repetition is fine if it reads more easily.
- Every module starts with a docstring that says **where it sits in the workflow** (what comes in,
  what goes out, what step comes next). Every public function's docstring states what it does,
  its inputs and outputs **with units**, and any assumptions.
- Comment the *why*, especially physics, unit conversions and anything that reproduces a legacy
  quirk (cite the legacy file:line and the `docs/deviations.md` ID).
- Keep `docs/workflow.md` (the end-to-end workflow) up to date whenever a step changes.

## Data safety
- `data/` is **read-only** (`chmod -R a-w`). Never make it writable or modify it without the user
  asking. To add new reference data the user (or you, when asked) runs `chmod u+w` on the specific
  folder, adds the files, then restores `a-w`.
- Never point legacy or experimental code at `data/` through symlinks. **Copy** the inputs into a
  new dated scratch folder (`/work/scratch-pw5/$USER/name-satellite/...`) and write outputs only
  there.
- No `rm -rf` on paths built from variables. Use a new folder per attempt; leave cleanup to the user.

## NAME licence
NAME is Met Office software (Crown copyright), used under a licence that restricts its use,
duplication and **disclosure**. This repository is meant to be shareable, so:
- Never commit NAME source code, patches or diffs of it (a diff contains NAME code), executables,
  demo or met-definition files, or met data. The patched build for X20 lives outside the repo.
- Never quote NAME source, or describe its internals with file names, line numbers or internal
  variable names, in code comments or docs. Describe only behaviour a NAME user can observe (input
  syntax, output files, error messages, our measurements): `dev/notes/name-behaviour.md`.
- Notes from reading NAME source go in `~/name-satellite-private/notes/` in the user's own home
  (outside git, mode 700; create it if missing).
- The `name-jasmin` skill (`.claude/skills/name-jasmin/`) holds what we know about running NAME on
  JASMIN, with pointers to NAME's own documentation. Add new NAME findings there as well as to
  `dev/notes/name-behaviour.md`; paraphrase the NAME docs (Crown copyright), never copy them.
- NAME files are read where they are installed (e.g. the met declarations on the NAME GWS),
  never copied into the repo.

## Legacy settings live in one place
Shared modules default to the **improved** settings. Every legacy setting is in `LEGACY`
(`src/name_satellite/legacy/settings.py`), and legacy-track code passes it explicitly. Never put a
legacy value back as a default in a shared module; add it to `LEGACY` instead.

## The experimental future method
`src/name_satellite/future/` (docs: `docs/future/`) is a proposed new method, kept apart from the
legacy-reproducing workflow: never add future switches to shared modules (its choices are
`future.Options` fields), shared modules never import `future`, and the legacy tests must keep
passing. New experimental features go on short branches off main.

## Run campaigns (D30)
Every set of NAME runs whose results are kept or cited is a campaign:
`/gws/ssde/j25b/acrg/mattrigby/<project>/<campaign>-<YYYY-MM-DD>/` with a `campaign.yaml`.
Start one with `uv run python -m name_satellite.run_catalogue new PROJECT CAMPAIGN`, keep its
`campaign.yaml` up to date (status, outputs, where the raw runs are), then run `... update` and
commit `docs/run-catalogue.yaml` and `docs/runs.md` (generated: never edit them by hand).
`... check` reports folders not catalogued. No NAME inputs or met declarations in
`campaign.yaml`.

## Rules
- Tooling: `uv` only (`uv sync`, `uv run ...`, `uv add ...`); never pip-install into the system.
  Python 3.12.
- Before committing: `uv run ruff check . && uv run ruff format --check . && uv run pytest`.
  Pre-commit runs ruff and gitleaks.
- Never commit data, NAME output, `.nc` or `.txt.gz` files, credentials or tokens. Reference data
  live in `data/` (git-ignored); register new ones in `src/name_satellite/legacy/refdata.py` with a
  sha256, and in `docs/reference-data.md`.
- Fail loudly: raise on inconsistent input. No silent `return None` (a major legacy problem).
- Match records by explicit IDs (sounding ID, level, source name), never by file or row order.
- Keep functions small and pure where possible; I/O at the edges.
- Compute: small tests and single-day processing are fine on the sci/login node. NAME runs and
  anything heavy go to LOTUS2 via SLURM (see `docs/jasmin.md`). Don't run NAME interactively.
- Commit or push only when the user asks.

## Key paths (JASMIN)
- NAME GWS: `/gws/ssde/j25a/name` (executables and UM met archive; group `gws_name`). Use
  absolute paths: `~/name`, `~/acrg` are personal symlinks some users have, not something to rely
  on.
- Patched NAME 8.7.1 (X20, D38): `/gws/ssde/j25b/acrg/mattrigby/NAME-8.7.1-fateid-fast` (runs before
  31 Dec 2026: `NAME-8.7.1-fateid`), group `gws_name` only. Its patch is recorded in a local git
  repository there; never copy it into this repo.
- ACRG GWS: `/gws/ssde/j25b/acrg` (each user's folder `/gws/ssde/j25b/acrg/$USER`)
- EM27/SUN data (GEMINI-UK): `/gws/ssde/j25b/geminiuk/netcdf_data_v4/<site>/` (group
  `gws_geminiuk`). `em27.EM27_ROOT` reads a byte-identical copy in `/gws/ssde/j25b/acrg/ihayward/EM27`
  (checked 18 Dec 2026).
- Scratch: `/work/scratch-pw5/$USER/name-satellite/` (`prepare.SCRATCH`; `NAME_SATELLITE_SCRATCH`
  moves it)
- Legacy code (read-only reference): the GitHub repositories `ACRG-Bristol/NAME_scripts`,
  `ACRG-Bristol/NAME_processing` and `ACRG-Bristol/acrg`. Ask the user where they are cloned
  (the notes in `dev/notes/` cite them as `~/code/NAME_scripts` etc., where they were read).
