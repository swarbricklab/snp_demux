"""Tests of workflow/scripts/qc_tables.py: the writer, the column dictionary and the
table check. Every negative control must fail its check. The tables, columns and
ids are made up; the tracked dictionary is only loaded, never extended here."""
import gzip
import hashlib
import subprocess
import sys
from pathlib import Path

import pytest

import qc_tables
from conftest import SCRIPTS

CELLS = [  # (column, key_position, type, values)
    ("capture_id", "1", "id", ""),
    ("barcode", "2", "id", ""),
    ("status", "", "category", "singlet|doublet|unassigned"),
    ("status_raw", "", "id", ""),
    ("in_vireo", "", "bool", ""),
    ("n_sites", "", "int", ""),
    ("share_foreign", "", "float", ""),
    ("prob_best", "", "float", ""),
    ("pair_donor_id_1", "", "id", ""),
    ("pair_donor_id_2", "", "id", ""),
]
CLUSTERS = [
    ("capture_id", "1", "id", ""),
    ("demux_method", "2", "category", "vireo|souporcell"),
    ("solve", "3", "category", "known_genotypes|de_novo"),
    ("cluster_id", "4", "id", ""),
    ("n_singlets", "", "int", ""),
]
SITES = [("capture_id", "1", "id", ""), ("cellsnp_row", "2", "int", ""), ("n_umi", "", "int", "")]
CAPTURES = [("capture_id", "1", "id", ""), ("n_cells", "", "int", "")]
TABLES = [
    ("cells.demux", "capture", "required", CELLS),
    ("clusters.demux", "capture|cohort", "required", CLUSTERS),
    ("sites.demux.by_row", "capture", "optional", SITES),
    ("captures.demux", "cohort", "required", CAPTURES),
]
HEADER = [c[0] for c in CELLS]


def dictionary_text(tables):
    lines = ["\t".join(qc_tables.DICTIONARY_HEADER)]
    for table, location, presence, columns in tables:
        for column, key, kind, values in columns:
            fields = [table, column, key, kind, "cell", "", "", "", "collect_test"]
            lines.append("\t".join(fields + ["A test column.", values, location, presence]))
    return "\n".join(lines) + "\n"


def load(tmp_path, tables=TABLES, name="qc_columns.tsv"):
    path = tmp_path / name
    path.write_text(dictionary_text(tables), encoding="utf-8")
    return qc_tables.load_dictionary(path)


@pytest.fixture
def dictionary(tmp_path):
    return load(tmp_path)


def write_lines(path, lines):
    data = "".join(line + "\n" for line in lines).encode("utf-8")
    if str(path).endswith(".gz"):
        data = gzip.compress(data)
    Path(path).write_bytes(data)
    return path


def cell(**override):
    """One clean cells.demux line; keyword arguments replace cells."""
    row = dict(zip(HEADER, ["cap1", "AAAC-1", "singlet", "singlet", "true", "12", "0.05", "0.99", "", ""]))
    row.update(override)
    return "\t".join(row[c] for c in HEADER)


def check_lines(tmp_path, dictionary, lines, table="cells.demux"):
    path = write_lines(tmp_path / (table + ".tsv"), lines)
    return qc_tables.check_table(path, table, dictionary)


# --- the tracked dictionary and the import path --------------------------------


def test_tracked_dictionary_loads_and_scripts_are_importable():
    first = qc_tables.DEFAULT_DICTIONARY.read_text(encoding="utf-8").split("\n")[0]
    assert first.split("\t") == list(qc_tables.DICTIONARY_HEADER)
    qc_tables.load_dictionary()  # raises on any broken rule
    assert Path(qc_tables.__file__).resolve().parent == SCRIPTS


# --- fmt and sort_rows ---------------------------------------------------------


@pytest.mark.parametrize(
    "value, cell",
    [
        (None, ""),
        (float("nan"), ""),
        (True, "true"),
        (False, "false"),
        (0, "0"),
        (12345678901, "12345678901"),
        (0.123456789, "0.123457"),
        (2.0, "2"),
        (1e-7, "1e-07"),
        ("007", "007"),
        ("0.123456789", "0.123456789"),
        ("NA", "NA"),
    ],
)
def test_fmt(value, cell):
    assert qc_tables.fmt(value) == cell


def test_fmt_reads_numpy_and_pandas_values():
    np = pytest.importorskip("numpy")
    pd = pytest.importorskip("pandas")
    assert [qc_tables.fmt(v) for v in (np.int64(3), np.float64("nan"), np.bool_(True))] == ["3", "", "true"]
    assert [qc_tables.fmt(v) for v in (np.float32(0.5), pd.NA, np.str_("x"))] == ["0.5", "", "x"]
    for value in (object(), pd.Series([0.25]), np.array([0.25])):
        with pytest.raises(TypeError):
            qc_tables.fmt(value)


def test_sort_rows_text_by_code_point_and_int_by_number():
    rows = [{"k": "2"}, {"k": "10"}, {"k": "1"}]
    assert [r["k"] for r in qc_tables.sort_rows(rows, ["k"], {"k": "id"})] == ["1", "10", "2"]
    assert [r["k"] for r in qc_tables.sort_rows(rows, ["k"], {"k": "int"})] == ["1", "2", "10"]
    lists = [["b", 2], ["a", 10], ["a", 2]]
    assert qc_tables.sort_rows(lists, [0, 1], {0: "id", 1: "int"}) == [["a", 2], ["a", 10], ["b", 2]]


# --- the writers ---------------------------------------------------------------

ROWS = [
    {"capture_id": "cap1", "barcode": "B-1", "status": "doublet", "status_raw": "doublet",
     "in_vireo": False, "n_sites": 3, "share_foreign": None, "prob_best": 0.123456789,
     "pair_donor_id_1": "0093", "pair_donor_id_2": "93"},
    ["cap1", "A-1", "singlet", "NA", True, 12, 0.05, float("nan"), "", ""],
]
EXPECTED = (
    "\t".join(HEADER) + "\n"
    "cap1\tA-1\tsinglet\tNA\ttrue\t12\t0.05\t\t\t\n"
    "cap1\tB-1\tdoublet\tdoublet\tfalse\t3\t\t0.123457\t0093\t93\n"
)


def test_write_tsv_formats_sorts_and_passes_the_check(tmp_path, dictionary):
    header, key, types = qc_tables.table_spec(dictionary, "cells.demux")
    path = tmp_path / "cells.demux.tsv"
    assert qc_tables.write_tsv(path, header, ROWS, key, types) == 2
    assert path.read_bytes() == EXPECTED.encode("utf-8")
    assert qc_tables.check_table(path, "cells.demux", dictionary) == []
    assert sorted(p.name for p in tmp_path.iterdir()) == ["cells.demux.tsv", "qc_columns.tsv"]


def test_write_table_takes_the_header_from_the_dictionary(tmp_path, dictionary):
    path = tmp_path / "cap1" / "cells.demux.tsv.gz"
    assert qc_tables.write_table(path, "cells.demux", ROWS, dictionary) == 2
    assert gzip.decompress(path.read_bytes()) == EXPECTED.encode("utf-8")
    with pytest.raises(ValueError, match="is cells.demux.tsv or"):
        qc_tables.write_table(tmp_path / "cells.tsv", "cells.demux", ROWS, dictionary)


def test_gzip_rerun_is_byte_identical_and_digest_is_of_content(tmp_path, dictionary):
    header, key, types = qc_tables.table_spec(dictionary, "cells.demux")
    first, second = tmp_path / "a" / "cells.demux.tsv.gz", tmp_path / "b" / "cells.demux.tsv.gz"
    qc_tables.write_tsv_gz(first, header, ROWS, key, types)
    qc_tables.write_tsv_gz(second, header, list(reversed(ROWS)), key, types)
    data = first.read_bytes()
    assert data == second.read_bytes()
    assert data[4:8] == b"\x00\x00\x00\x00"  # mtime 0
    assert data[3] & 0x08 == 0  # no file name
    qc_tables.write_tsv_gz(first, header, ROWS, key, types)
    assert first.read_bytes() == data
    plain = tmp_path / "cells.demux.tsv"
    qc_tables.write_tsv(plain, header, ROWS, key, types)
    digest = hashlib.sha256(EXPECTED.encode("utf-8")).hexdigest()
    assert qc_tables.content_sha256(first) == qc_tables.content_sha256(plain) == digest


def test_leading_zeroes_survive_a_write_and_a_read(tmp_path):
    ids = ["007", "0093", "93", "0"]
    path = tmp_path / "t.tsv"
    qc_tables.write_tsv(path, ["donor_id"], [[i] for i in ids], key=["donor_id"])
    read = path.read_text(encoding="utf-8").split("\n")[1:-1]
    assert read == sorted(ids)
    assert qc_tables.join_counts(read, ids, unique="both") == (4, 4, 0)


@pytest.mark.parametrize(
    "change, message",
    [
        ({"barcode": ""}, "empty key part"),
        ({"status": "NA"}, "missing value written as a word"),
        ({"prob_best": "nan"}, "missing value written as a word"),
        ({"status": "sing\tlet"}, "tab, line break or other control character"),
        ({"status_raw": "a\nb"}, "tab, line break or other control character"),
    ],
)
def test_writer_refuses_a_bad_cell(tmp_path, dictionary, change, message):
    row = dict(ROWS[0], **change)
    with pytest.raises(ValueError, match=message):
        qc_tables.write_table(tmp_path / "cells.demux.tsv", "cells.demux", [row], dictionary)
    assert list(tmp_path.glob("*cells*")) == []  # nothing left behind


def test_writer_refuses_a_repeated_key_and_a_bad_row(tmp_path, dictionary):
    path = tmp_path / "cells.demux.tsv"
    with pytest.raises(ValueError, match="written twice"):
        qc_tables.write_table(path, "cells.demux", [ROWS[0], dict(ROWS[0])], dictionary)
    with pytest.raises(ValueError, match="not in both row and header"):
        qc_tables.write_table(path, "cells.demux", [dict(ROWS[0], extra=1)], dictionary)
    with pytest.raises(ValueError, match="values for 10 columns"):
        qc_tables.write_table(path, "cells.demux", [ROWS[1][:-1]], dictionary)
    assert not path.exists()


CONTROL_CHARACTERS = ["\x00", "\x0b", "\x0c", "\r", "\x1f", "\x85", "\u2028", "\u2029"]


@pytest.mark.parametrize(
    "change, column, rule",
    [
        ({"barcode": " "}, "barcode", "a space at the start or end"),
        ({"barcode": "B-1 "}, "barcode", "a space at the start or end"),
        ({"in_vireo": "True"}, "in_vireo", "a bool is true, false or empty"),
        ({"n_sites": True}, "n_sites", "not an integer"),
        ({"n_sites": 1234567.0}, "n_sites", "not an integer"),
        ({"n_sites": -1}, "n_sites", "an n_ count is a non-negative integer"),
        ({"share_foreign": 1.5}, "share_foreign", "a share_ is from 0 to 1"),
        ({"prob_best": "0,5"}, "prob_best", "not a number"),
        ({"status": "Singlet"}, "status", "not one of the dictionary's values"),
        ({"pair_donor_id_1": "b", "pair_donor_id_2": "a"}, "pair_donor_id_1", "a pair is sorted"),
        ({"pair_donor_id_1": "", "pair_donor_id_2": "a"}, "pair_donor_id_1", "a pair is sorted"),
        ({"status_raw": "NaT"}, None, None),  # a _raw column keeps a tool's word
    ]
    + [({"status_raw": "a%sb" % c}, "status_raw", "a tab, line break or other control character")
       for c in CONTROL_CHARACTERS],
)
def test_a_table_that_is_written_is_a_table_that_passes(tmp_path, dictionary, change, column, rule):
    """The writer refuses what the check rejects, with the same rule: the same row,
    written by hand, gets the same problem from check_table."""
    row = dict(ROWS[0], **change)
    path = tmp_path / "cells.demux.tsv"
    if rule is None:
        qc_tables.write_table(path, "cells.demux", [row], dictionary)
        assert qc_tables.check_table(path, "cells.demux", dictionary) == []
        return
    with pytest.raises(ValueError, match="column %s: %s" % (column, rule)) as refused:
        qc_tables.write_table(path, "cells.demux", [row], dictionary)
    assert "key ('cap1', 'B-1')" in str(refused.value) or change.get("barcode")
    assert not path.exists()
    by_hand = write_lines(path, ["\t".join(HEADER), "\t".join(qc_tables.fmt(row[c]) for c in HEADER)])
    problems = qc_tables.check_table(by_hand, "cells.demux", dictionary)
    assert any(p.startswith("%s: %s" % (column, rule)) for p in problems), problems


def test_write_tsv_applies_the_rules_of_the_types_it_is_given(tmp_path):
    header, path = ["capture_id", "flag", "note"], tmp_path / "t.tsv"
    rows = [["cap1", "True", "x"]]
    assert qc_tables.write_tsv(path, header, rows, key=["capture_id"]) == 1  # flag's type unknown
    with pytest.raises(ValueError, match="column flag: a bool is true, false or empty"):
        qc_tables.write_tsv(path, header, rows, key=["capture_id"], types={"flag": "bool"})
    with pytest.raises(ValueError, match="column note: a tab, line break"):
        qc_tables.write_tsv(path, header, [["cap1", "true", "a\u2028b"]], key=["capture_id"])
    with pytest.raises(ValueError, match="column note: a missing value written as a word"):
        qc_tables.write_tsv(path, header, [["cap1", "true", "NaT"]], key=["capture_id"])


# --- the table check: negative controls ----------------------------------------


def test_clean_table_passes(tmp_path, dictionary):
    lines = ["\t".join(HEADER), cell(barcode="A-1", status_raw="NA"), cell(barcode="B-1")]
    assert check_lines(tmp_path, dictionary, lines) == []


@pytest.mark.parametrize(
    "rows, message",
    [
        ([cell(), cell()], "a key written twice"),
        ([cell(barcode="")], "an empty key part"),
        ([cell(barcode="B-1"), cell(barcode="A-1")], "rows out of key order"),
        ([cell(status="NA")], "missing value written as a word"),
        ([cell(prob_best="nan")], "missing value written as a word"),
        ([cell(pair_donor_id_1="None", pair_donor_id_2="x")], "missing value written as a word"),
        ([cell(pair_donor_id_1="D2", pair_donor_id_2="D1")], "a pair is sorted"),
        ([cell(pair_donor_id_1="", pair_donor_id_2="D1")], "a pair is sorted"),
        ([cell(in_vireo="True")], "a bool is true, false or empty"),
        ([cell(share_foreign="1.5")], "a share_ is from 0 to 1"),
        ([cell(n_sites="2.5")], "not an integer"),
        ([cell(n_sites="-1")], "an n_ count is a non-negative integer"),
        ([cell(status="Singlet")], "not one of the dictionary's values"),
        ([cell(prob_best="0,5")], "not a number"),
        ([cell(barcode=" AAAC-1")], "a space at the start or end"),
        ([cell() + "\textra"], "11 fields for 10 columns"),
    ],
)
def test_negative_control_fails(tmp_path, dictionary, rows, message):
    problems = check_lines(tmp_path, dictionary, ["\t".join(HEADER)] + rows)
    assert any(message in p for p in problems), problems


@pytest.mark.parametrize("word", ["NA", "nan", "NaN", "NaT", "None", "null"])
def test_missing_words_fail_outside_raw_and_pass_inside(tmp_path, dictionary, word):
    bad = check_lines(tmp_path, dictionary, ["\t".join(HEADER), cell(status=word)])
    assert any("missing value written as a word" in p for p in bad)
    assert check_lines(tmp_path, dictionary, ["\t".join(HEADER), cell(status_raw=word)]) == []


def test_byte_order_of_an_id_key_and_number_order_of_an_int_key(tmp_path, dictionary):
    head = "\t".join(HEADER)
    assert check_lines(tmp_path, dictionary, [head, cell(barcode="10"), cell(barcode="2")]) == []
    assert "rows out of key order" in check_lines(
        tmp_path, dictionary, [head, cell(barcode="2"), cell(barcode="10")]
    )[0]
    head = "capture_id\tcellsnp_row\tn_umi"
    good = [head, "cap1\t2\t5", "cap1\t10\t5"]
    assert check_lines(tmp_path, dictionary, good, "sites.demux.by_row") == []
    bad = [head, "cap1\t10\t5", "cap1\t2\t5"]
    assert "rows out of key order" in check_lines(tmp_path, dictionary, bad, "sites.demux.by_row")[0]


def test_two_solves_stacked_under_a_key_without_solve_repeat_a_key(tmp_path, dictionary):
    without_solve = [
        ("capture_id", "1", "id", ""),
        ("demux_method", "2", "category", "vireo|souporcell"),
        ("cluster_id", "3", "id", ""),
        ("solve", "", "category", "known_genotypes|de_novo"),
        ("n_singlets", "", "int", ""),
    ]
    narrow = load(tmp_path, [("clusters.demux", "capture", "required", without_solve)], "narrow.tsv")
    rows = ["cap1\tsouporcell\t0\tknown_genotypes\t40", "cap1\tsouporcell\t0\tde_novo\t38"]
    head = "capture_id\tdemux_method\tcluster_id\tsolve\tn_singlets"
    problems = check_lines(tmp_path, narrow, [head] + rows, "clusters.demux")
    assert problems and "a key written twice" in problems[0]
    head = "capture_id\tdemux_method\tsolve\tcluster_id\tn_singlets"
    rows = ["cap1\tsouporcell\tde_novo\t0\t38", "cap1\tsouporcell\tknown_genotypes\t0\t40"]
    assert check_lines(tmp_path, dictionary, [head] + rows, "clusters.demux") == []


def test_header_out_of_dictionary_order_fails(tmp_path, dictionary):
    swapped = [HEADER[1], HEADER[0]] + HEADER[2:]
    problems = check_lines(tmp_path, dictionary, ["\t".join(swapped)])
    assert len(problems) == 1 and problems[0].startswith("the header is")


def test_file_level_problems(tmp_path, dictionary):
    path = tmp_path / "cells.demux.tsv"
    path.write_bytes(("\t".join(HEADER) + "\r\n" + cell()).encode("utf-8"))
    assert any("ends in \\n" in p for p in qc_tables.check_table(path, "cells.demux", dictionary))
    assert qc_tables.check_table(path, "cells.pileup", dictionary)[0].endswith("not in the dictionary")
    broken = tmp_path / "cells.demux.tsv.gz"
    broken.write_bytes(b"not gzip")
    assert "cannot read" in qc_tables.check_table(broken, "cells.demux", dictionary)[0]


@pytest.mark.parametrize("character", CONTROL_CHARACTERS)
def test_control_characters_fail_the_check_in_any_column(tmp_path, dictionary, character):
    for change in ({"status_raw": "a%sb" % character}, {"barcode": "A%s-1" % character}):
        problems = check_lines(tmp_path, dictionary, ["\t".join(HEADER), cell(**change)])
        column = list(change)[0]
        assert any(p.startswith(column + ": a tab, line break or other control character") for p in problems)


def test_gzip_header_must_hold_no_time_stamp_and_no_file_name(tmp_path, dictionary):
    data = ("\t".join(HEADER) + "\n" + cell() + "\n").encode("utf-8")
    path = tmp_path / "cells.demux.tsv.gz"
    with open(str(path), "wb") as raw:
        with gzip.GzipFile("cells.demux.tsv", "wb", fileobj=raw, mtime=1700000000) as gz:
            gz.write(data)
    problems = qc_tables.check_table(path, "cells.demux", dictionary)
    assert problems == [
        "file: the gzip header holds a time stamp (write it with mtime 0)",
        "file: the gzip header holds a file name (write it with none)",
    ]
    qc_tables.write_table(path, "cells.demux", [ROWS[0]], dictionary)
    assert qc_tables.check_table(path, "cells.demux", dictionary) == []


def test_problems_are_counted_not_repeated(tmp_path, dictionary):
    rows = [cell(barcode="B%03d-1" % i, share_foreign="2") for i in range(50)]
    problems = check_lines(tmp_path, dictionary, ["\t".join(HEADER)] + rows)
    assert problems == ["share_foreign: a share_ is from 0 to 1, first on line 2: '2' (50 rows)"]


# --- the dictionary's own rules -------------------------------------------------


@pytest.mark.parametrize(
    "columns, message",
    [
        ([("capture_id", "1", "id", ""), ("status", "", "id", ""), ("barcode", "2", "id", "")],
         "key columns come first"),
        ([("barcode", "1", "id", ""), ("capture_id", "2", "id", "")], "capture_id is column 1"),
        ([("capture_id", "1", "string", "")], "type 'string'"),
        ([("capture_id", "1", "id", ""), ("prob", "2", "float", "")], "type 'float'"),
        ([("capture_id", "1", "id", ""), ("n_cells", "", "float", "")], "an n_ column is an int"),
        ([("capture_id", "1", "id", ""), ("share_x", "", "int", "")], "an n_ column is an int"),
        ([("capture_id", "1", "id", ""), ("donor_id_1", "", "id", "")], "partner"),
        ([("capture_id", "1", "id", ""), ("x", "", "int", "a|b")], "only a category has values"),
        ([("capture_id", "1", "id", ""), ("capture_id", "", "id", "")], "declared twice"),
        ([("capture_id", "", "id", "")], "key columns come first"),
    ],
)
def test_dictionary_rule_breaks_fail_to_load(tmp_path, columns, message):
    with pytest.raises(ValueError, match=message):
        load(tmp_path, [("cells.demux", "capture", "required", columns)])


def test_a_category_without_values_is_refused(tmp_path):
    columns = [("capture_id", "1", "id", ""), ("status_raw", "", "category", "")]
    with pytest.raises(ValueError) as refused:
        load(tmp_path, [("cells.demux", "capture", "required", columns)])
    message = "cells.demux: column status_raw is a category with no values: declare values or type it id"
    assert message in str(refused.value)


def test_dictionary_table_level_fields(tmp_path):
    with pytest.raises(ValueError, match="a table is <unit>.demux"):
        load(tmp_path, [("cells.pileup", "capture", "required", CAPTURES)])
    with pytest.raises(ValueError, match="location is one of"):
        load(tmp_path, [("cells.demux", "per_capture", "required", CAPTURES)])
    text = dictionary_text([("cells.demux", "capture", "required", CAPTURES)])
    path = tmp_path / "d.tsv"
    path.write_text(text.replace("A test column.", "", 1), encoding="utf-8")
    with pytest.raises(ValueError, match="has no definition"):
        qc_tables.load_dictionary(path)
    path.write_text(text.replace("presence\n", "presence\textra\n"), encoding="utf-8")
    with pytest.raises(ValueError, match="the header is"):
        qc_tables.load_dictionary(path)


# --- join_counts ----------------------------------------------------------------


def test_join_counts_clean_and_negative_controls():
    assert qc_tables.join_counts(["A-1", "B-1", "C-1"], ["A-1", "B-1"]) == (3, 2, 1)
    # A barcode without its -1 suffix matches nothing; the row count alone would pass.
    assert qc_tables.join_counts(["AAAC-1", "GGGT-1"], ["AAAC", "GGGT"]) == (2, 0, 2)
    # A donor id read as a number and written back loses its form.
    assert qc_tables.join_counts(["0093"], [str(93)]).unmatched == 1
    assert qc_tables.join_counts(["93"], [str(93.0)]).unmatched == 1
    with pytest.raises(TypeError, match="ids are text"):
        qc_tables.join_counts(["0093"], [93])
    pairs = [("cap1", "A-1"), ("cap1", "B-1"), ("cap2", "A-1")]
    assert qc_tables.join_counts(pairs, pairs[:2]) == (3, 2, 1)


def test_join_counts_refuses_repeats_and_empty_parts_on_the_unique_side():
    assert qc_tables.join_counts(["A", "A", "B"], ["A"]) == (3, 2, 1)  # left may repeat
    with pytest.raises(ValueError, match="right keys are declared unique: 1 repeated"):
        qc_tables.join_counts(["A"], ["A", "A"])
    with pytest.raises(ValueError, match="left keys are declared unique"):
        qc_tables.join_counts(["A", "A"], ["A"], unique="both")
    with pytest.raises(ValueError, match="1 with an empty part"):
        qc_tables.join_counts(["A"], [("cap1", "")])
    assert qc_tables.join_counts([("cap1", "")], [("cap1", "A")]) == (1, 0, 1)
    assert qc_tables.join_counts(["A"], ["A", "A"], unique="none") == (1, 1, 0)


# --- check_dir and the command line ---------------------------------------------


def build_qc(tmp_path, dictionary):
    qc = tmp_path / "qc"
    for capture in ("cap1", "cap2"):
        rows = [dict(ROWS[0], capture_id=capture)]
        qc_tables.write_table(qc / capture / "cells.demux.tsv.gz", "cells.demux", rows, dictionary)
        clusters = [[capture, "souporcell", "known_genotypes", "0", 40]]
        qc_tables.write_table(qc / capture / "clusters.demux.tsv", "clusters.demux", clusters, dictionary)
    cohort = [["cap1", "vireo", "known_genotypes", "0", 4]]
    qc_tables.write_table(qc / "clusters.demux.tsv", "clusters.demux", cohort, dictionary)
    qc_tables.write_table(qc / "captures.demux.tsv", "captures.demux", [["cap1", 3], ["cap2", 5]], dictionary)
    (qc / "cap1" / "run.json").write_text("{}")
    (qc / "cap1" / "input_digests.tsv").write_text("a\tb\n")
    return qc


def test_check_dir_clean(tmp_path, dictionary):
    qc = build_qc(tmp_path, dictionary)
    assert qc_tables.check_dir(qc, dictionary, captures=["cap1", "cap2"]) == []


def test_check_dir_reports_missing_misplaced_and_undeclared_tables(tmp_path, dictionary):
    qc = build_qc(tmp_path, dictionary)
    (qc / "cap2" / "cells.demux.tsv.gz").unlink()
    (qc / "cap2" / "captures.demux.tsv").write_text("capture_id\tn_cells\ncap2\t5\n")
    (qc / "cap1" / "cell.demux.tsv.gz").write_bytes(b"")
    write_lines(qc / "cap1" / "clusters.demux.tsv", ["capture_id", "cap1"])
    problems = qc_tables.check_dir(qc, dictionary, captures=["cap1", "cap2", "cap3"])
    expected = [
        "no folder for capture cap3",
        "cap1/clusters.demux.tsv: the header is",
        "cap1/cell.demux.tsv.gz: the dictionary does not declare cell.demux",
        "cap2: the required table cells.demux is missing",
        "cap2/captures.demux.tsv: a cohort table is not written here",
    ]
    for text in expected:
        assert sum(text in p for p in problems) == 1, (text, problems)
    assert len(problems) == len(expected)


def test_check_dir_with_named_captures(tmp_path, dictionary):
    qc = build_qc(tmp_path, dictionary)
    (qc / "report").mkdir()
    write_lines(qc / "report" / "cells.demux.tsv", ["not a table"])
    problems = qc_tables.check_dir(qc, dictionary, captures=["cap1", "cap2"])
    assert [p.replace(str(qc), "qc") for p in problems] == ["qc/report: not a capture of this run"]
    only_cap1 = qc_tables.check_dir(qc, dictionary, captures=["cap1"])
    assert only_cap1[0].endswith("cap2: not a capture of this run")
    optional = {t: [dict(r, presence="optional") for r in rows] for t, rows in dictionary.items()}
    assert qc_tables.check_dir(qc, optional, captures=["cap1", "cap2", "cap9"]) == [
        "%s/report: not a capture of this run" % qc
    ]
    problems = qc_tables.check_dir(qc, dictionary, captures=["cap1", "cap2", "cap9"])
    assert "%s: no folder for capture cap9" % qc in problems


def test_check_dir_without_a_folder(tmp_path, dictionary):
    assert qc_tables.check_dir(tmp_path / "none", dictionary)[0].endswith("no such folder")
    optional = {t: r for t, r in dictionary.items() if r[0]["presence"] == "optional"}
    assert qc_tables.check_dir(tmp_path / "none", optional) == []
    (tmp_path / "qc").mkdir()
    assert any("no capture folder" in p for p in qc_tables.check_dir(tmp_path / "qc", dictionary))


def test_command_line(tmp_path, dictionary, capsys):
    dict_path = str(tmp_path / "qc_columns.tsv")
    good = write_lines(tmp_path / "cells.demux.tsv", ["\t".join(HEADER), cell()])
    assert qc_tables.main(["check", "--dictionary", dict_path, str(good)]) == 0
    assert capsys.readouterr().out == "no problems\n"
    bad = write_lines(tmp_path / "bad.tsv", ["\t".join(HEADER), cell(status="NA"), cell(status="NA")])
    assert qc_tables.main(["check", "--dictionary", dict_path, "--table", "cells.demux", str(bad)]) == 1
    assert "status: a missing value written as a word" in capsys.readouterr().out
    qc = build_qc(tmp_path, dictionary)
    assert qc_tables.main(["check-dir", "--dictionary", dict_path, str(qc)]) == 0
    capsys.readouterr()
    result = subprocess.run(
        [sys.executable, "-I", str(SCRIPTS / "qc_tables.py"), "check", "--dictionary", dict_path,
         "--table", "cells.demux", str(bad)],
        stdout=subprocess.PIPE, universal_newlines=True,
    )
    assert result.returncode == 1 and "(2 rows)" in result.stdout
