import io
from pathlib import Path

import pandas as pd
import pytest

from conftest import load_script

ss = load_script("sample_sheet")

REPO = Path(__file__).resolve().parents[2]


def rows_of(text):
    return ss.sheet_rows(ss.read_sheet(io.StringIO(text)))


CLEAN = """sample_id,donor_id,capture_id
S01,D01,capA
S02,D02,capA
S03,D03,capA
S11,D11,capB
S12,D12,capB
"""


def test_clean_sheet_passes():
    rows = rows_of(CLEAN)
    assert ss.repeated_donors(rows) == []
    assert ss.check_distinct_donors(rows) is None
    assert ss.roster_donors(rows, "capA") == ["D01", "D02", "D03"]
    assert ss.roster_donors(rows, "capB") == ["D11", "D12"]


# Donor D07 is listed under two samples in capA, and an unrelated donor follows.
REPEATED = """sample_id,donor_id,capture_id
S01,D01,capA
S07a,D07,capA
S02,D02,capA
S07b,D07,capA
S11,D11,capB
"""


def test_repeated_donor_stops_and_names_the_rows():
    rows = rows_of(REPEATED)
    assert ss.repeated_donors(rows) == [("capA", "D07", [(2, "S07a"), (4, "S07b")])]
    with pytest.raises(ValueError) as err:
        ss.check_distinct_donors(rows, "config/samples.csv")
    message = str(err.value)
    assert message.startswith("config/samples.csv lists a donor in more than one row")
    assert (
        "capture_id 'capA', donor_id 'D07': "
        "row 2 (sample_id 'S07a'), row 4 (sample_id 'S07b')" in message
    )
    assert "Fix the sheet" in message
    # Only the repeated pair is named.
    assert "D01" not in message and "capB" not in message


def test_identical_rows_stop():
    rows = rows_of("sample_id,donor_id,capture_id\nS01,D01,capA\nS01,D01,capA\n")
    with pytest.raises(ValueError, match="row 1 \\(sample_id 'S01'\\), row 2"):
        ss.check_distinct_donors(rows)


def test_every_repeated_pair_is_named():
    text = """sample_id,donor_id,capture_id
S1a,D1,capA
S1b,D1,capA
S2a,D2,capB
S2b,D2,capB
S2c,D2,capB
"""
    with pytest.raises(ValueError) as err:
        ss.check_distinct_donors(rows_of(text))
    message = str(err.value)
    assert "capture_id 'capA', donor_id 'D1': row 1" in message
    assert "capture_id 'capB', donor_id 'D2': row 3 (sample_id 'S2a'), row 4" in message
    assert "row 5 (sample_id 'S2c')" in message


def test_ids_with_leading_zeroes_stay_text():
    # 0042, 042 and 42 are three donors; 9021 stays the text "9021".
    text = """sample_id,donor_id,capture_id
007,0042,0001
07,042,0001
7,42,0001
9021,9021,0001
"""
    samples = ss.read_sheet(io.StringIO(text))
    assert list(samples.index) == ["007", "07", "7", "9021"]
    assert list(samples["donor_id"]) == ["0042", "042", "42", "9021"]
    rows = ss.sheet_rows(samples)
    assert ss.check_distinct_donors(rows) is None
    assert ss.roster_donors(rows, "0001") == ["0042", "042", "42", "9021"]
    assert ss.roster_donors(rows, "1") == []
    assert [r["sample_id"] for r in rows] == ["007", "07", "7", "9021"]


def test_repeated_id_with_leading_zeroes_is_named_as_written():
    text = "sample_id,donor_id,capture_id\n007a,0042,0001\n007b,0042,0001\n"
    with pytest.raises(ValueError) as err:
        ss.check_distinct_donors(rows_of(text))
    assert (
        "capture_id '0001', donor_id '0042': "
        "row 1 (sample_id '007a'), row 2 (sample_id '007b')" in str(err.value)
    )


def test_donor_may_repeat_across_captures():
    # One donor in two captures (for example two tissues pooled apart) is fine.
    text = """sample_id,donor_id,capture_id
S07a,D07,capA
S01,D01,capA
S07b,D07,capB
S02,D02,capB
"""
    rows = rows_of(text)
    assert ss.check_distinct_donors(rows) is None
    assert ss.roster_donors(rows, "capA") == ["D07", "D01"]
    assert ss.roster_donors(rows, "capB") == ["D07", "D02"]


def test_cluster_count_includes_an_ungenotyped_donor():
    # The panel of capA holds genotypes for D01 and D02 only; D03 has none.
    # The count reads the sheet alone, so D03 keeps its cluster.
    rows = rows_of(CLEAN)
    panel_donors = {"D01", "D02"}
    roster = ss.roster_donors(rows, "capA")
    assert len(roster) == 3
    assert set(roster) - panel_donors == {"D03"}


@pytest.mark.parametrize(
    "sheet", ["config/samples.csv", "config/samples.full.csv", ".tests/ci/samples.csv"]
)
def test_repo_sheets_pass_and_count_one_cluster_per_row(sheet):
    samples = ss.read_sheet(REPO / sheet)
    rows = ss.sheet_rows(samples)
    assert ss.check_distinct_donors(rows, sheet) is None
    for capture_id, n_rows in samples["capture_id"].value_counts().items():
        assert len(ss.roster_donors(rows, capture_id)) == n_rows
