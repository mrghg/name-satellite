"""Catalogue of NAME run campaigns: what was run, with which code and settings, and where it is.

Where this sits
---------------
    set-up code (``prepare``, ``future.setup``) writes each run with
    ``code_version()`` -> LOTUS2 -> outputs in a **campaign folder** on the ACRG GWS, described by
    its ``campaign.yaml`` -> **this module** collects every ``campaign.yaml`` into the index in the
    repository (``docs/run-catalogue.yaml``) and a readable table (``docs/runs.md``).

Layout (D30)
------------
    ROOT/<project>/<campaign>/campaign.yaml

* ROOT: ``/gws/ssde/j25b/acrg/mattrigby`` (Matt's folder, kept apart from other NAME work for
  now; ``NAME_RUNS_ROOT`` moves it).
* <project>: one folder per project (``PROJECTS``), e.g. ``glide-reference-runs``.
* <campaign>: one set of runs with one purpose and one configuration, named
  ``<what>-<YYYY-MM-DD>`` (the date the runs were prepared). Its ``campaign.yaml`` is the source
  of truth; the index is generated from it and never edited by hand.

A campaign folder holds the processed outputs, run records and (for small campaigns) the raw NAME
runs. Raw runs on scratch are only pointed to (``raw``): scratch is purged, so ``raw_status`` says
whether they are still there.

**NAME licence**: ``campaign.yaml`` and the index must not contain NAME input files or met
declarations (they stay in the run folders on the GWS); names of met versions and settings are
fine.

Commands
--------
    uv run python -m name_satellite.run_catalogue new PROJECT CAMPAIGN  # template campaign.yaml
    uv run python -m name_satellite.run_catalogue update   # rewrite the index and table
    uv run python -m name_satellite.run_catalogue check    # fail if they are out of date
"""

import datetime
import os
import subprocess
import sys
from pathlib import Path

import yaml

REPOSITORY = Path(__file__).resolve().parents[2]
ROOT = Path(os.environ.get("NAME_RUNS_ROOT", "/gws/ssde/j25b/acrg/mattrigby"))
INDEX = REPOSITORY / "docs" / "run-catalogue.yaml"
TABLE = REPOSITORY / "docs" / "runs.md"

# Project folders under ROOT, and what they hold. Other folders under ROOT are not scanned.
PROJECTS = {
    "glide-reference-runs": "NAME reference runs for the GLIDE model comparison "
    "(code removed 7 Dec 2026: each campaign names the commit that made it)",
    "name-satellite": "Satellite footprints with the legacy-reproducing and improved workflow "
    "(docs/plan.md)",
    "name-satellite-future": "Satellite footprints with the experimental future method "
    "(docs/future/)",
    "name-em27": "Column footprints for the UK EM27/SUN ground-based network (D31, "
    "docs/workflow.md)",
}
# Folders inside a project that are not campaigns (path relative to ROOT: why).
NOT_CAMPAIGNS = {
    "glide-reference-runs/deliverables": "copies of the delivered files, as GLIDE reads them",
}
STATUSES = ("in-progress", "complete", "delivered", "superseded", "abandoned")
RAW_STATUSES = ("in-campaign-folder", "on-scratch", "deleted", "none")
REQUIRED = {
    "id": "the folder name",
    "project": "the project folder name",
    "title": "one line",
    "purpose": "why the runs were made",
    "status": f"one of {', '.join(STATUSES)}",
    "prepared": "YYYY-MM-DD",
    "code": "commit (and note if approximate or with uncommitted changes)",
    "config": "the settings that define the runs (method, met, NAME build, options, spec)",
    "outputs": "processed outputs, relative to the campaign folder",
    "raw": "where the raw NAME runs are",
    "raw_status": f"one of {', '.join(RAW_STATUSES)}",
}
OPTIONAL = ("finished", "records", "cited_in", "superseded_by", "notes")


def code_version():
    """Which version of this repository's code is writing a run (for its run file).

    Returns a dict: ``commit`` (the git commit checked out) and ``uncommitted_changes`` (files
    under ``src/``, ``pyproject.toml`` or ``uv.lock`` that differ from that commit; an empty
    list means the run was written by exactly that commit). Changes elsewhere (docs, notes,
    scripts) cannot alter a run and are not listed.

    Raises:
        subprocess.CalledProcessError if the code is not in a git checkout.
    """
    commit = subprocess.run(
        ["git", "-C", str(REPOSITORY), "rev-parse", "HEAD"],
        capture_output=True, text=True, check=True,
    ).stdout.strip()  # fmt: skip
    status = subprocess.run(
        ["git", "-C", str(REPOSITORY), "status", "--porcelain", "--",
         "src", "pyproject.toml", "uv.lock"],
        capture_output=True, text=True, check=True,
    ).stdout  # fmt: skip
    changed = [line[3:] for line in status.splitlines()]
    return {"commit": commit, "uncommitted_changes": changed}


def read_campaign(folder):
    """Read and check one campaign's ``campaign.yaml``.

    folder: ROOT/<project>/<campaign>. Returns the campaign as a dict (keys in REQUIRED, plus
    any of OPTIONAL).

    Raises:
        ValueError if a key is missing or unknown, ``id``/``project`` do not match the folder,
        a status is not allowed, a date is not YYYY-MM-DD, or a listed output is missing.
    """
    folder = Path(folder)
    campaign = yaml.safe_load((folder / "campaign.yaml").read_text())
    where = folder / "campaign.yaml"
    if not isinstance(campaign, dict):
        raise ValueError(f"{where}: not a mapping")
    missing = [key for key in REQUIRED if key not in campaign]
    unknown = [key for key in campaign if key not in REQUIRED and key not in OPTIONAL]
    if missing or unknown:
        raise ValueError(f"{where}: missing {missing}, unknown {unknown}")
    if campaign["id"] != folder.name or campaign["project"] != folder.parent.name:
        raise ValueError(f"{where}: id/project do not match the folder")
    if campaign["status"] not in STATUSES:
        raise ValueError(f"{where}: status {campaign['status']!r} not in {STATUSES}")
    if campaign["raw_status"] not in RAW_STATUSES:
        raise ValueError(f"{where}: raw_status {campaign['raw_status']!r} not in {RAW_STATUSES}")
    for key in ("prepared", "finished"):
        if key in campaign:
            # YAML reads an unquoted date as a date; keep them as text in the index.
            campaign[key] = str(campaign[key])
            datetime.date.fromisoformat(campaign[key])
    for path in campaign["outputs"] or []:
        if not (folder / path).exists():
            raise ValueError(f"{where}: output {path} does not exist")
    return campaign


def scan(root=ROOT):
    """Every campaign under ``root``, and every folder in a project that is not catalogued.

    Returns (campaigns: list of dicts, sorted by project then prepared date then id;
    uncatalogued: list of folder paths relative to root without a ``campaign.yaml`` that are
    not in NOT_CAMPAIGNS).

    Raises:
        ValueError if a project folder is missing or a campaign.yaml is invalid.
    """
    root = Path(root)
    campaigns, uncatalogued = [], []
    for project in PROJECTS:
        project_folder = root / project
        if not project_folder.is_dir():
            raise ValueError(f"Project folder {project_folder} does not exist")
        for folder in sorted(p for p in project_folder.iterdir() if p.is_dir()):
            relative = f"{project}/{folder.name}"
            if (folder / "campaign.yaml").exists():
                campaigns.append(read_campaign(folder))
            elif relative not in NOT_CAMPAIGNS:
                uncatalogued.append(relative)
    campaigns.sort(key=lambda c: (c["project"], c["prepared"], c["id"]))
    return campaigns, uncatalogued


def index_text(campaigns, root=ROOT):
    """The index file (``docs/run-catalogue.yaml``) for these campaigns, as text."""
    header = (
        "# Catalogue of NAME run campaigns. GENERATED from each campaign's campaign.yaml by\n"
        "# `uv run python -m name_satellite.run_catalogue update`: do not edit by hand.\n"
    )
    body = {"root": str(root), "projects": PROJECTS, "campaigns": campaigns}
    return header + yaml.safe_dump(body, sort_keys=False, allow_unicode=True, width=100)


def _cell(text):
    return " ".join(str(text).split()).replace("|", "\\|")


def table_text(campaigns, root=ROOT):
    """The readable catalogue (``docs/runs.md``), as Markdown text."""
    lines = [
        "# NAME run campaigns",
        "",
        "GENERATED by `uv run python -m name_satellite.run_catalogue update` from each campaign's",
        "`campaign.yaml`; do not edit by hand. Full entries (settings, outputs, notes):",
        "`docs/run-catalogue.yaml`. How campaigns are kept: `src/name_satellite/run_catalogue.py`",
        "(D30).",
        "",
        f"Campaign folders: `{root}/<project>/<campaign>/`.",
        "",
    ]
    for project, about in PROJECTS.items():
        lines += [f"## {project}", "", about, ""]
        lines += [
            "| Campaign | Prepared | Status | What | Code | Raw runs |",
            "|---|---|---|---|---|---|",
        ]
        for c in campaigns:
            if c["project"] != project:
                continue
            code = c["code"]["commit"] if isinstance(c["code"], dict) else c["code"]
            lines.append(
                f"| `{c['id']}` | {c['prepared']} | {c['status']} | {_cell(c['title'])} | "
                f"`{_cell(code)}` | {c['raw_status']} |"
            )
        lines.append("")
    return "\n".join(lines)


def new_campaign(project, campaign, root=ROOT):
    """Make ROOT/<project>/<campaign>/ with a template ``campaign.yaml`` to fill in.

    campaign: ``<what>-<YYYY-MM-DD>``. Returns the folder.

    Raises:
        ValueError for an unknown project or a name not ending in a date; FileExistsError if
        the folder exists.
    """
    if project not in PROJECTS:
        raise ValueError(f"Unknown project {project!r}: add it to PROJECTS first")
    prepared = datetime.date.fromisoformat(campaign[-10:])
    folder = Path(root) / project / campaign
    folder.mkdir(parents=False)
    version = code_version()
    changes = ", ".join(version["uncommitted_changes"]) or "none"
    template = {
        "id": campaign,
        "project": project,
        "title": "TODO one line",
        "purpose": "TODO why the runs were made",
        "status": "in-progress",
        "prepared": str(prepared),
        "code": {
            "commit": version["commit"],
            "note": f"uncommitted changes: {changes}",
        },
        "config": {"method": "TODO", "met": "TODO", "name_build": "TODO"},
        "outputs": [],
        "raw": "TODO path to the raw NAME runs",
        "raw_status": "on-scratch",
    }
    text = yaml.safe_dump(template, sort_keys=False, allow_unicode=True, width=100)
    (folder / "campaign.yaml").write_text(text)
    return folder


def update(root=ROOT, index=INDEX, table=TABLE):
    """Rewrite the index (``docs/run-catalogue.yaml``) and table (``docs/runs.md``) from the
    campaign folders. Returns the folders that are not catalogued (relative to root), to report.
    """
    campaigns, uncatalogued = scan(root)
    Path(index).parent.mkdir(exist_ok=True)
    Path(index).write_text(index_text(campaigns, root))
    Path(table).write_text(table_text(campaigns, root))
    return uncatalogued


def check(root=ROOT, index=INDEX, table=TABLE):
    """Problems with the catalogue, as a list of messages (empty: all is well).

    Problems: a folder in a project without ``campaign.yaml``; the index or table out of date
    with the campaign folders (run ``update``).
    """
    campaigns, uncatalogued = scan(root)
    problems = [f"Not catalogued: {root}/{path} (add a campaign.yaml)" for path in uncatalogued]
    index, table = Path(index), Path(table)
    if not index.exists() or index.read_text() != index_text(campaigns, root):
        problems.append(f"{index} is out of date: run `update`")
    if not table.exists() or table.read_text() != table_text(campaigns, root):
        problems.append(f"{table} is out of date: run `update`")
    return problems


def main(args):
    if args[:1] == ["new"] and len(args) == 3:
        print(new_campaign(args[1], args[2]) / "campaign.yaml")
    elif args == ["update"]:
        for path in update():
            print(f"Not catalogued: {ROOT}/{path}")
        print(f"Wrote {INDEX} and {TABLE}")
    elif args == ["check"]:
        problems = check()
        for problem in problems:
            print(problem)
        sys.exit(1 if problems else 0)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
