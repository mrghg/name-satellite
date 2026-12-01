"""The run catalogue (run_catalogue): campaign.yaml checks, the generated index and table."""

import pytest
import yaml

from name_satellite import run_catalogue
from name_satellite.run_catalogue import (
    NOT_CAMPAIGNS,
    PROJECTS,
    check,
    code_version,
    read_campaign,
    scan,
    update,
)


def campaign(project, name, **changes):
    entry = {
        "id": name,
        "project": project,
        "title": "Test runs",
        "purpose": "testing",
        "status": "complete",
        "prepared": "2026-12-01",
        "code": {"commit": "abc1234", "note": "exact"},
        "config": {"method": "test", "met": "UMG_Mk6PT", "name_build": "8.7.1"},
        "outputs": ["footprints.nc"],
        "raw": "/work/scratch/somewhere",
        "raw_status": "on-scratch",
    }
    entry.update(changes)
    return entry


@pytest.fixture
def root(tmp_path):
    """A catalogue root with every project folder and one campaign in the first."""
    for project in PROJECTS:
        (tmp_path / project).mkdir()
    for path in NOT_CAMPAIGNS:
        (tmp_path / path).mkdir()
    project = next(iter(PROJECTS))
    folder = tmp_path / project / "first-2026-12-01"
    folder.mkdir()
    (folder / "footprints.nc").write_text("")
    (folder / "campaign.yaml").write_text(yaml.safe_dump(campaign(project, folder.name)))
    return tmp_path


def write(root, entry):
    folder = root / entry["project"] / entry["id"]
    folder.mkdir(exist_ok=True)
    for path in entry["outputs"]:
        (folder / path).write_text("")
    (folder / "campaign.yaml").write_text(yaml.safe_dump(entry))
    return folder


def test_campaign_must_match_its_folder_and_list_existing_outputs(root):
    project = next(iter(PROJECTS))
    good = write(root, campaign(project, "good-2026-12-02"))
    assert read_campaign(good)["prepared"] == "2026-12-01"  # text, not a date
    wrong_id = write(root, campaign(project, "other-2026-12-02"))
    (wrong_id / "campaign.yaml").write_text(yaml.safe_dump(campaign(project, "good-2026-12-02")))
    with pytest.raises(ValueError, match="do not match"):
        read_campaign(wrong_id)
    bad = write(root, campaign(project, "bad-2026-12-02", status="finished"))
    with pytest.raises(ValueError, match="status"):
        read_campaign(bad)
    entry = campaign(project, "nooutput-2026-12-02")
    folder = write(root, entry)
    (folder / "footprints.nc").unlink()
    with pytest.raises(ValueError, match="does not exist"):
        read_campaign(folder)
    entry = campaign(project, "missing-2026-12-02")
    del entry["raw"]
    with pytest.raises(ValueError, match="missing"):
        read_campaign(write(root, entry))


def test_check_finds_uncatalogued_folders_and_a_stale_index(root, tmp_path_factory):
    out = tmp_path_factory.mktemp("repo")
    index, table = out / "catalogue.yaml", out / "runs.md"
    assert update(root, index, table) == []
    assert check(root, index, table) == []
    entries = yaml.safe_load(index.read_text())["campaigns"]
    assert [c["id"] for c in entries] == ["first-2026-12-01"]
    assert "`first-2026-12-01`" in table.read_text()

    project = list(PROJECTS)[-1]
    (root / project / "stray").mkdir()
    write(root, campaign(project, "second-2026-12-03"))
    problems = check(root, index, table)
    assert any("Not catalogued" in p and "stray" in p for p in problems)
    assert any("out of date" in p for p in problems)
    campaigns, uncatalogued = scan(root)
    assert [c["id"] for c in campaigns] == ["first-2026-12-01", "second-2026-12-03"]
    assert uncatalogued == [f"{project}/stray"]


def test_new_campaign_writes_a_template_with_the_code_version(root):
    project = next(iter(PROJECTS))
    folder = run_catalogue.new_campaign(project, "next-2026-12-04", root)
    entry = yaml.safe_load((folder / "campaign.yaml").read_text())
    assert entry["code"]["commit"] == code_version()["commit"]
    assert entry["prepared"] == "2026-12-04"
    with pytest.raises(ValueError, match="Unknown project"):
        run_catalogue.new_campaign("unknown-project", "x-2026-12-04", root)
