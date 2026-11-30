"""Tests of workflow/scripts/qc_calls.py: vireo's rows of calls.demux.tsv.gz.

Each test writes vireo's three tables to tmp_path in vireo's formats, with
made-up donor ids in an order that is neither sorted nor numeric, and checks the
written table against the tracked column dictionary."""
import gzip
import io
import itertools
from decimal import Decimal
from types import SimpleNamespace

import pytest

import qc_tables
from conftest import load_script

qc_calls = load_script("qc_calls")

# vireo's donor order: not sorted (byte order is 007, fig, lime, pear), and a
# leading zero that must survive.
DONORS = ["pear", "fig", "007", "lime"]
# Pair columns in vireo's scoring order, combinations of DONORS:
#   0 pear,fig  1 pear,007  2 pear,lime  3 fig,007  4 fig,lime  5 007,lime
CELLS = {  # barcode: (singlet posteriors, pair posteriors, n_vars)
    "AAAC-1": ([0.98, 0.01, 0, 0], [0.006, 0.004, 0, 0, 0, 0], 300),  # clear singlet
    "AAAG-1": ([0.001, 0.002, 0.001, 0], [0, 0, 0, 0.99, 0.006, 0], 250),  # one dominant pair
    "AACA-1": ([0.01, 0.03, 0.005, 0.005], [0, 0, 0, 0.55, 0.40, 0], 400),  # pair mass split
    "AACC-1": ([0.95, 0.03, 0.01, 0.01], [0, 0, 0, 0, 0, 0.0], 5),  # site rule on a singlet
    "AACG-1": ([0.02, 0.03, 0.02, 0.01], [0, 0, 0, 0.92, 0, 0], 6),  # site rule on a doublet
    "AAGA-1": ([0.5, 0.45, 0.03, 0], [0.02, 0, 0, 0, 0, 0], 80),  # two donors
    "AAGC-1": ([0.7, 0.05, 0.03, 0.02], [0.12, 0.08, 0, 0, 0, 0], 90),  # donor or its pairs, 0.9 exactly
    "AAGG-1": ([0.45, 0.4, 0, 0], [0.06, 0, 0, 0.09, 0, 0], 70),  # two donors and their pair
    "AATA-1": ([0.3, 0.25, 0.2, 0.15], [0.02, 0.02, 0.02, 0.02, 0.01, 0.01], 60),  # spread, pairs tied
    "AATC-1": ([0, 1.0, 0, 0], [0, 0, 0, 0, 0, 0], 500),  # every pair underflows
    "AATG-1": ([0.95, 0.02, 0.02, 0], [0.006, 0.004, 0, 0, 0, 0], 200),  # runner-up tied
}
EXPECTED_REASON = {
    "AACA-1": "pairs_split",
    "AACC-1": "sites_only_singlet",
    "AACG-1": "sites_only_doublet",
    "AAGA-1": "two_donors",
    "AAGC-1": "donor_or_its_pairs",
    "AAGG-1": "two_donors_and_pair",
    "AATA-1": "spread",
}


def pair_names(donors, form):
    make = itertools.permutations if form == "permutations" else itertools.combinations
    return [",".join(p) for p in make(donors, 2)]


def vireo_call(donors, s, d, n_vars):
    """vireo's call, in the order write_donor_id sets it."""
    call = donors[s.index(max(s))]
    if max(s) < 0.9:
        call = "unassigned"
    if d and max(d) >= 0.9:
        call = "doublet"
    if n_vars < 10:
        call = "unassigned"
    return call


def write_vireo(folder, donors=DONORS, cells=CELLS, form="permutations", doublet_column="prob_doublet"):
    """Write donor_ids.tsv, prob_singlet.tsv.gz and prob_doublet.tsv.gz as vireo
    does: %.2e posteriors, best_doublet named from the header's k-th name."""
    folder.mkdir(parents=True, exist_ok=True)
    names = pair_names(donors, form)
    header = ["cell", "donor_id", "prob_max", doublet_column, "n_vars", "best_singlet", "best_doublet"]
    ids = ["\t".join(header + ["doublet_logLikRatio"])]
    singlet = ["\t".join(["cell"] + donors)]
    doublet = ["\t".join(["cell"] + names)]
    for cell, (s, d, n_vars) in cells.items():
        best_doublet = names[d.index(max(d))] if d else "NA"
        ids.append(
            "\t".join(
                [cell, vireo_call(donors, s, d, n_vars), "%.2e" % max(s), "%.2e" % (max(d) if d else 0)]
                + ["%d" % n_vars, donors[s.index(max(s))], best_doublet, "%.3f" % -12.5]
            )
        )
        singlet.append("\t".join([cell] + ["%.2e" % x for x in s]))
        doublet.append("\t".join([cell] + ["%.2e" % x for x in d]))
    (folder / "donor_ids.tsv").write_text("\n".join(ids) + "\n")
    for name, lines in (("prob_singlet.tsv.gz", singlet), ("prob_doublet.tsv.gz", doublet)):
        with gzip.open(str(folder / name), "wt") as handle:
            handle.write("\n".join(lines) + "\n")
    return folder


def inputs(folder):
    return {
        "dictionary": str(qc_tables.DEFAULT_DICTIONARY),
        "vireo_donor_ids": str(folder / "donor_ids.tsv"),
        "vireo_prob_singlet": str(folder / "prob_singlet.tsv.gz"),
        "vireo_prob_doublet": str(folder / "prob_doublet.tsv.gz"),
    }


def collect(folder, out_name="calls.demux.tsv.gz", **changes):
    paths = inputs(folder)
    paths.update(changes)
    out = folder / "qc" / out_name
    log = io.StringIO()
    qc_calls.run("cap1", paths, out, log)
    problems = qc_tables.check_table(out, "calls.demux", qc_tables.load_dictionary())
    assert problems == []
    with gzip.open(str(out), "rt") as handle:
        lines = handle.read().split("\n")[:-1]
    header = lines[0].split("\t")
    rows = {}
    for line in lines[1:]:
        row = dict(zip(header, line.split("\t")))
        rows[row["barcode"]] = row
    return rows, log.getvalue(), out


@pytest.fixture
def table(tmp_path):
    rows, log, out = collect(write_vireo(tmp_path / "perm"))
    return rows


def test_clear_singlet(table):
    r = table["AAAC-1"]
    assert (r["method_status_raw"], r["method_status"], r["method_donor_id"]) == ("pear", "singlet", "pear")
    assert (r["demux_method"], r["solve"], r["capture_id"]) == ("vireo", "known_genotypes", "cap1")
    assert (r["best_donor_id"], r["runner_up_donor_id"]) == ("pear", "fig")
    assert (r["prob_best"], r["prob_runner_up"], r["prob_singlet_sum"]) == ("9.80e-01", "1.00e-02", "0.99")
    assert (r["prob_doublet_max"], r["prob_doublet_second"], r["prob_doublet_sum"]) == ("6.00e-03", "4.00e-03", "0.01")
    assert (r["pair_donor_id_1"], r["pair_donor_id_2"], r["pair_status"]) == ("fig", "pear", "ok")
    assert (r["second_pair_donor_id_1"], r["second_pair_donor_id_2"]) == ("007", "pear")
    assert r["top_pairs_share_donor"] == "true"
    assert r["prob_best_donor_any"] == "0.99"  # 0.98 + 0.006 + 0.004
    assert (r["method_unassigned_reason"], r["evidence_status"]) == ("", "ok")
    assert (r["llr_doublet"], r["n_sites_with_umi"]) == ("-12.500", "300")
    for column in ("method_cluster_id", "best_cluster_id", "pair_cluster_id_1", "llr_runner_up",
                   "clustering_cluster_id", "clustering_differs", "method_delivered_status", "delivered_recode"):
        assert r[column] == ""


def test_doublet_with_one_dominant_pair(table):
    r = table["AAAG-1"]
    assert (r["method_status_raw"], r["method_status"], r["method_donor_id"]) == ("doublet", "doublet", "")
    # Column 3 is (fig, 007); 0.5.7 names it from the third permutation, fig,pear.
    assert (r["pair_donor_id_1"], r["pair_donor_id_2"], r["pair_status"]) == ("007", "fig", "ok")
    assert r["pair_raw"] == "fig,pear"
    assert (r["second_pair_donor_id_1"], r["second_pair_donor_id_2"]) == ("fig", "lime")
    assert r["prob_doublet_max"] == "9.90e-01"


def test_split_pair_mass_is_unassigned_with_a_shared_donor(table):
    r = table["AACA-1"]
    assert (r["method_status_raw"], r["method_status"]) == ("unassigned", "unassigned")
    assert (r["prob_doublet_max"], r["prob_doublet_second"], r["prob_doublet_sum"]) == ("5.50e-01", "4.00e-01", "0.95")
    assert (r["pair_donor_id_1"], r["pair_donor_id_2"]) == ("007", "fig")
    assert (r["second_pair_donor_id_1"], r["second_pair_donor_id_2"]) == ("fig", "lime")
    assert r["top_pairs_share_donor"] == "true"
    assert r["method_unassigned_reason"] == "pairs_split"
    # fig leads the singlets; with its pairs it holds 0.03 + 0.55 + 0.40.
    assert (r["best_donor_id"], r["prob_best_donor_any"]) == ("fig", "0.98")


@pytest.mark.parametrize("cell", sorted(EXPECTED_REASON))
def test_each_unassigned_reason(table, cell):
    assert table[cell]["method_status"] == "unassigned"
    assert table[cell]["method_unassigned_reason"] == EXPECTED_REASON[cell]


def test_reason_only_for_unassigned_calls(table):
    for cell, r in table.items():
        assert (r["method_unassigned_reason"] != "") == (cell in EXPECTED_REASON)


def test_a_sum_of_exactly_0_9_reaches_the_cut(table):
    # 0.7 + 0.12 + 0.08 is 0.8999999999999999 in binary arithmetic.
    assert 0.7 + 0.12 + 0.08 < 0.9
    assert table["AAGC-1"]["method_unassigned_reason"] == "donor_or_its_pairs"


def test_tied_pairs_name_no_pair(table):
    r = table["AATA-1"]
    assert r["pair_status"] == "tied"
    assert (r["prob_doublet_max"], r["prob_doublet_second"]) == ("2.00e-02", "2.00e-02")
    for column in ("pair_donor_id_1", "pair_donor_id_2", "second_pair_donor_id_1", "top_pairs_share_donor"):
        assert r[column] == ""
    assert r["pair_raw"] == "pear,fig"  # vireo's own pick is kept raw


def test_all_zero_row_names_no_pair(table):
    r = table["AATC-1"]
    assert (r["method_status"], r["method_donor_id"], r["pair_status"]) == ("singlet", "fig", "all_zero")
    assert (r["prob_doublet_max"], r["prob_doublet_sum"]) == ("0.00e+00", "0")
    assert (r["pair_donor_id_1"], r["second_pair_donor_id_1"], r["top_pairs_share_donor"]) == ("", "", "")
    assert r["pair_raw"] == "pear,fig"


def test_tied_runner_up_is_not_named(table):
    r = table["AATG-1"]
    assert (r["best_donor_id"], r["runner_up_donor_id"], r["prob_runner_up"]) == ("pear", "", "2.00e-02")


def test_both_header_forms_give_the_same_pairs(tmp_path):
    perm, _, _ = collect(write_vireo(tmp_path / "perm", form="permutations"))
    comb, _, _ = collect(write_vireo(tmp_path / "comb", form="combinations"))
    assert perm.keys() == comb.keys()
    for cell in perm:
        a = {k: v for k, v in perm[cell].items() if k != "pair_raw"}
        b = {k: v for k, v in comb[cell].items() if k != "pair_raw"}
        assert a == b
    # The bug: 0.5.7's name differs from the rebuilt pair; 0.5.9's agrees.
    rebuilt = (perm["AAAG-1"]["pair_donor_id_1"], perm["AAAG-1"]["pair_donor_id_2"])
    assert tuple(sorted(perm["AAAG-1"]["pair_raw"].split(","))) != rebuilt
    assert tuple(sorted(comb["AAAG-1"]["pair_raw"].split(","))) == rebuilt
    assert qc_calls.vireo_pair_naming(tmp_path / "perm/prob_singlet.tsv.gz", tmp_path / "perm/prob_doublet.tsv.gz") == "permutations"
    assert qc_calls.vireo_pair_naming(tmp_path / "comb/prob_singlet.tsv.gz", tmp_path / "comb/prob_doublet.tsv.gz") == "combinations"


def test_header_form_is_logged(tmp_path):
    _, log, _ = collect(write_vireo(tmp_path / "perm"))
    assert "vireo prob_doublet.tsv.gz header form: permutations" in log


def test_sums_are_exact_decimals_cut_toward_zero():
    assert qc_calls._decimal_sum(["9.80e-01", "1.00e-02", "0.00e+00"]) == "0.99"
    assert qc_calls._decimal_sum(["5.00e-01", "4.00e-01"]) == "0.9"
    assert qc_calls._decimal_sum(["0.00e+00", "0.00e+00"]) == "0"
    # A term far below the rest is kept exactly in the sum, and the text is cut.
    assert qc_calls._decimal_sum(["9.80e-01", "1.00e-02", "1.23e-300"]) == "0.99"
    assert qc_calls._decimal_sum(["1.23e-300", "4.00e-301"]) == "1.63e-300"
    assert qc_calls._decimal_sum(["8.99e-01", "9.99e-04", "9.99e-04", "1.23e-07"]) == "0.900998123"
    # 0.899999599 prints as 0.9 with %.6g; cut toward zero it stays under 0.9.
    assert "%.6g" % 0.899999599 == "0.9"
    assert qc_calls._decimal_sum(["8.99e-01", "9.99e-04", "5.99e-07"]) == "0.899999599"
    assert qc_calls._decimal_sum(["8.99e-01", "9.99e-04", "9.99e-07", "9.99e-10", "9.99e-13", "9.99e-16"]) == "0.899999999999"


def test_a_sum_needs_more_than_28_digits_to_stay_under_the_cut():
    # Nines in digits 13 to 30 and a 9 beyond: at Python's default 28 digits the
    # sum would round up to 0.9 before the cut toward zero.
    texts = ["8.99e-01"] + ["9.99e-%02d" % e for e in range(4, 32, 3)]
    total = qc_calls._decimal_sum(texts)
    assert total == "0.899999999999"
    assert Decimal(total) < Decimal("0.9")
    assert qc_calls.EXACT_PREC >= 330  # holds a sum of %.2e values down to 4.94e-324


def test_a_pair_sum_just_under_the_cut_is_written_under_it(tmp_path):
    donors = ["pear", "fig", "007"]  # pairs: pear,fig  pear,007  fig,007
    cells = {"AAAC-1": ([0.0, 0.1, 0.0], [0.899, 0.000999, 0.000000599], 300)}
    rows, _, _ = collect(write_vireo(tmp_path / "cut", donors=donors, cells=cells))
    r = rows["AAAC-1"]
    assert (r["method_status"], r["prob_doublet_sum"]) == ("unassigned", "0.899999599")
    assert r["method_unassigned_reason"] != "pairs_split"


def test_one_donor_capture_has_no_pairs(tmp_path):
    cells = {"AAAC-1": ([1.0], [], 100), "AAAG-1": ([0.5], [], 3)}
    rows, log, _ = collect(write_vireo(tmp_path / "one", donors=["solo"], cells=cells))
    assert rows["AAAC-1"]["pair_status"] == "no_pairs"
    assert (rows["AAAC-1"]["method_status"], rows["AAAC-1"]["prob_doublet_sum"], rows["AAAC-1"]["prob_runner_up"]) == ("singlet", "", "")
    assert rows["AAAG-1"]["method_unassigned_reason"] == "spread"
    assert "header form: none" in log


def test_two_donor_capture_has_a_sole_pair(tmp_path):
    donors = ["mu", "kappa"]  # not in byte order
    cells = {"AAAC-1": ([0.03, 0.02], [0.95], 100), "AAAG-1": ([1.0, 0.0], [0.0], 100)}
    for form in ("permutations", "combinations"):
        rows, _, _ = collect(write_vireo(tmp_path / form, donors=donors, cells=cells, form=form))
        for cell in cells:
            r = rows[cell]
            assert (r["pair_status"], r["pair_donor_id_1"], r["pair_donor_id_2"]) == ("sole_pair", "kappa", "mu")
            assert (r["prob_doublet_second"], r["second_pair_donor_id_1"], r["top_pairs_share_donor"]) == ("", "", "")
        assert rows["AAAC-1"]["method_status"] == "doublet"
        assert rows["AAAG-1"]["prob_doublet_max"] == "0.00e+00"
        # The runner-up is the other donor, also at a printed posterior of 0.
        assert (rows["AAAG-1"]["best_donor_id"], rows["AAAG-1"]["runner_up_donor_id"]) == ("mu", "kappa")
        assert rows["AAAG-1"]["prob_runner_up"] == "0.00e+00"


def test_wrong_number_of_value_columns_stops(tmp_path):
    folder = write_vireo(tmp_path / "bad")
    with gzip.open(str(folder / "prob_doublet.tsv.gz"), "rt") as handle:
        lines = handle.read().split("\n")[:-1]
    lines = [lines[0]] + [line.rsplit("\t", 1)[0] for line in lines[1:]]  # 5 values for 6 pairs
    with gzip.open(str(folder / "prob_doublet.tsv.gz"), "wt") as handle:
        handle.write("\n".join(lines) + "\n")
    with pytest.raises(ValueError, match="5 value columns, but the 4 donors of prob_singlet.tsv.gz make 6 distinct pairs"):
        collect(folder)


def test_a_header_of_neither_form_stops():
    with pytest.raises(ValueError, match="names 5 pairs"):
        qc_calls.pair_header_form(DONORS, ["a,b"] * 5, 6)
    assert qc_calls.pair_header_form(DONORS, pair_names(DONORS, "permutations"), None) == "permutations"


def test_prob_max_doublet_column_of_later_releases(tmp_path):
    old, _, _ = collect(write_vireo(tmp_path / "old"))
    new, _, _ = collect(write_vireo(tmp_path / "new", form="combinations", doublet_column="prob_max_doublet"))
    for cell in old:
        assert {k: v for k, v in old[cell].items() if k != "pair_raw"} == {
            k: v for k, v in new[cell].items() if k != "pair_raw"
        }


def test_missing_probability_table_still_writes_the_call(tmp_path):
    folder = write_vireo(tmp_path / "miss")
    rows, log, _ = collect(folder, vireo_prob_doublet=str(folder / "absent.tsv.gz"))
    r = rows["AACA-1"]
    assert (r["method_status_raw"], r["method_status"], r["evidence_status"]) == ("unassigned", "unassigned", "missing_prob_doublet")
    assert (r["prob_best"], r["prob_doublet_max"], r["best_donor_id"]) == ("3.00e-02", "5.50e-01", "fig")
    for column in ("prob_doublet_sum", "prob_singlet_sum", "pair_donor_id_1", "pair_status", "method_unassigned_reason"):
        assert r[column] == ""
    assert rows["AACC-1"]["method_unassigned_reason"] == "sites_only_singlet"  # the site rule needs no table
    assert rows["AAAC-1"]["method_donor_id"] == "pear"
    both, _, _ = collect(folder, out_name="calls.demux.tsv.gz", vireo_prob_singlet=None, vireo_prob_doublet=None)
    assert {r["evidence_status"] for r in both.values()} == {"missing_prob_tables"}


def test_a_value_that_is_not_a_number(tmp_path):
    folder = write_vireo(tmp_path / "nan")
    with gzip.open(str(folder / "prob_singlet.tsv.gz"), "rt") as handle:
        text = handle.read().replace("AATG-1\t9.50e-01", "AATG-1\tnan")
    with gzip.open(str(folder / "prob_singlet.tsv.gz"), "wt") as handle:
        handle.write(text)
    rows, _, _ = collect(folder)
    r = rows["AATG-1"]
    assert (r["evidence_status"], r["prob_singlet_sum"], r["pair_status"], r["method_status"]) == ("non_finite_value", "", "", "singlet")
    assert rows["AAAC-1"]["evidence_status"] == "ok"


def test_windows_line_ends_are_read(tmp_path):
    plain, _, _ = collect(write_vireo(tmp_path / "lf"))
    folder = write_vireo(tmp_path / "crlf")
    text = (folder / "donor_ids.tsv").read_text().replace("\n", "\r\n")
    (folder / "donor_ids.tsv").write_text(text)
    for name in ("prob_singlet.tsv.gz", "prob_doublet.tsv.gz"):
        with gzip.open(str(folder / name), "rt") as handle:
            text = handle.read().replace("\n", "\r\n")
        with gzip.open(str(folder / name), "wt", newline="") as handle:
            handle.write(text)
    crlf, _, _ = collect(folder)
    assert crlf == plain


def test_tables_from_different_runs_stop(tmp_path):
    folder = write_vireo(tmp_path / "mixed")
    text = (folder / "donor_ids.tsv").read_text().replace("AAAC-1\tpear\t9.80e-01", "AAAC-1\tpear\t9.70e-01")
    (folder / "donor_ids.tsv").write_text(text)
    with pytest.raises(ValueError, match="not from one vireo run"):
        collect(folder)


def test_rows_sorted_and_reruns_byte_identical(tmp_path):
    folder = write_vireo(tmp_path / "rerun")
    _, _, first = collect(folder, out_name="calls.demux.tsv.gz")
    data = first.read_bytes()
    _, _, second = collect(folder, out_name="calls.demux.tsv.gz")
    assert second.read_bytes() == data
    with gzip.open(str(first), "rt") as handle:
        barcodes = [line.split("\t")[1] for line in handle.read().split("\n")[1:-1]]
    assert barcodes == sorted(CELLS)


def test_main_reads_the_rule_inputs(tmp_path):
    folder = write_vireo(tmp_path / "main")
    out = tmp_path / "qc" / "cap9" / "calls.demux.tsv.gz"
    sm = SimpleNamespace(
        input=SimpleNamespace(items=lambda: inputs(folder).items()),
        output=SimpleNamespace(table=str(out)),
        log=[str(tmp_path / "calls.log")],
        wildcards=SimpleNamespace(capture_id="cap9"),
    )
    qc_calls.main(sm)
    assert qc_tables.check_table(out, "calls.demux", qc_tables.load_dictionary()) == []
    assert "cap9: 11 rows written" in (tmp_path / "calls.log").read_text()
