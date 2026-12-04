"""UKV met nested inside the global met (D32): declarations, archive paths, run settings."""

from pathlib import Path

import pandas as pd
import pytest

from name_satellite.domains import SITES
from name_satellite.met import (
    DEMO_UTILITIES,
    MET_ARCHIVE,
    NAME_DIR,
    UKV_VERSIONS,
    archive_path,
    missing_met_files,
    required_met_files,
    ukv_version_for_period,
)
from name_satellite.name_input import files_and_coordinates_block, met_declarations_block
from name_satellite.prepare import run_settings

pytestmark = pytest.mark.skipif(
    not DEMO_UTILITIES.exists(), reason="NAME GWS (demo declarations, archive) not readable"
)
UKV = UKV_VERSIONS[0]


def settings_for(day="2025-05-12", ukv=True):
    return run_settings(SITES["EM27-WEY"], Path("/tmp/run"), pd.Timestamp(day), 4, False, ukv)


def block(text, title):
    lines = text.splitlines()
    start = lines.index(title) + 2
    end = next(i for i in range(start, len(lines)) if not lines[i].strip())
    return lines[start:end]


def test_ukv_is_nested_first_in_every_flow_order():
    text = met_declarations_block(settings_for())
    for title in ("Flow Order: Update", "Flow Order: Convert", "Flow Order: Flow",
                  "Flow Order: Cloud", "Flow Order: Rain"):  # fmt: skip
        flows = [row.split(",")[1].strip() for row in block(text, title)]
        assert flows[:16] == [f"UKV_Mk4_PT{n} Flow" for n in range(1, 17)]
        # Only the global partitions the EUROPE domain needs (NAME's limit of 20 definitions).
        assert flows[16:] == [f"Global_Mk11_PT{n} Flow" for n in (2, 5, 6, 9)]
    instances = block(text, "NWP Met Module Instances:")
    assert len(instances) == 20
    # Minimum boundary-layer depth set on every instance (legacy 40 m; demo 100 m).
    assert {row.split(",")[1].strip() for row in instances} == {"40.0"}
    assert "/UM1p5km_Mk4PT," in instances[0].replace(" ", "")
    assert "/UMG_Mk11PT," in instances[-1].replace(" ", "")
    assert text.count("Flow Attributes:") == 1
    files = files_and_coordinates_block(settings_for())
    assert "MetDefnUM1p5km_Mk4_L57PTpp.txt" in files
    assert "/tmp/run/MetDefnUMG_Mk11_L59PT2569pp.txt" in files  # reduced, beside the input


def test_global_only_runs_are_unchanged():
    text = met_declarations_block(settings_for(ukv=False))
    assert "UKV" not in text
    assert "UM1p5km" not in files_and_coordinates_block(settings_for(ukv=False))


def test_ukv_only_in_europe_and_while_archived():
    with pytest.raises(ValueError, match="EUROPE"):
        run_settings(SITES["GOSAT-BRAZIL"], Path("/tmp/run"), pd.Timestamp("2025-05-12"), 4,
                     False, True)  # fmt: skip
    with pytest.raises(ValueError, match="No UKV"):
        ukv_version_for_period("2017-06-01", "2017-07-02")
    assert ukv_version_for_period("2017-07-01", "2025-05-13") is UKV


def test_ukv_files_are_hourly_in_partition_folders():
    files = required_met_files(UKV, "2025-05-12T06:00", "2025-05-12T07:00", NAME_DIR)
    # 06:00 to 07:00 plus one hour each side: 4 times x 16 partitions x (I, M) files.
    assert len(files) == 4 * 16 * 2
    assert "MO202505120600.UM1p5km_Mk4_I_L57PT12.pp" in files
    path = archive_path(UKV, "MO202505120600.UM1p5km_Mk4_I_L57PT12.pp")
    assert (
        path
        == MET_ARCHIVE / "LimitedArea/UM1p5km_Mk4PT/PT12/MO202505120600.UM1p5km_Mk4_I_L57PT12.pp"
    )
    assert missing_met_files(UKV, files) == []


def test_reduced_global_definition_keeps_the_partitions_the_domain_needs(tmp_path):
    from name_satellite.domains import EUROPE, SOUTHAMERICA
    from name_satellite.met import (
        MET_VERSIONS,
        partitions_for_domain,
        read_met_file_patterns,
        reduced_definition_text,
    )

    mk11 = next(v for v in MET_VERSIONS if v.name == "UMG_Mk11PT")
    source = NAME_DIR / "Resources" / "Defns" / mk11.definition_file
    assert partitions_for_domain(source, EUROPE.dispersion) == [2, 5, 6, 9]
    assert partitions_for_domain(source, SOUTHAMERICA.dispersion) == [2, 5, 6, 9, 10, 13]
    reduced = tmp_path / "defn.txt"
    reduced.write_text(reduced_definition_text(source, [2, 5, 6, 9]))
    names = list(read_met_file_patterns(reduced)["met_name"])
    assert names == [f"UMG_Mk11_L59PT{n}pp" for n in (2, 5, 6, 9)]
    text = reduced.read_text()
    assert "UMG_Mk10_L59PT2pp Whole" in text
    assert "UMG_Mk10_L59PT3pp Whole" not in text
    assert "UMG_Mk10_PT9 HGridV" in text


def test_met_description_names_the_nested_ukv():
    from name_satellite.name_input import met_description

    assert met_description(settings_for(ukv=False)) == "UMG_Mk11PT"
    assert met_description(settings_for()) == (
        "UM1p5km_Mk4PT nested in UMG_Mk11PT (partitions 2, 5, 6, 9)"
    )
