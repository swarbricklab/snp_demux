"""Tests of workflow/scripts/qc_calls.py: calls.demux.tsv.gz.

Each test writes the tools' files to tmp_path in the tools' formats: vireo's
three tables, with made-up donor ids in an order that is neither sorted nor
numeric; troublet's clusters.tsv and souporcell's clusters_tmp.tsv for each
souporcell solve; and the delivered sample_barcode_assignments.tsv. Every
written table is checked against the tracked column dictionary."""
import gzip
import io
import itertools
import math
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


def read_table(out):
    """Every row of a written table, keyed by (demux_method, solve, barcode)."""
    with gzip.open(str(out), "rt") as handle:
        lines = handle.read().split("\n")[:-1]
    header = lines[0].split("\t")
    rows = {}
    for line in lines[1:]:
        row = dict(zip(header, line.split("\t")))
        rows[(row["demux_method"], row["solve"], row["barcode"])] = row
    return rows


def collect_all(paths, out):
    log = io.StringIO()
    qc_calls.run("cap1", paths, out, log)
    problems = qc_tables.check_table(out, "calls.demux", qc_tables.load_dictionary())
    assert problems == []
    return read_table(out), log.getvalue()


def collect(folder, out_name="calls.demux.tsv.gz", **changes):
    """vireo's rows by barcode, the log and the table, from vireo's files alone
    unless changes add inputs."""
    paths = inputs(folder)
    paths.update(changes)
    out = folder / "qc" / out_name
    rows, log = collect_all(paths, out)
    vireo = {key[2]: row for key, row in rows.items() if key[0] == "vireo"}
    return vireo, log, out


@pytest.fixture(params=["vireo_only", "with_souporcell_and_delivered"])
def table(request, tmp_path):
    """vireo's rows, from vireo's files alone (the earlier inputs of the rule)
    and from every input of the rule: every expectation on vireo's rows holds
    in both."""
    folder = write_vireo(tmp_path / "perm")
    if request.param == "vireo_only":
        rows, log, out = collect(folder)
    else:
        rows, log, out = collect(folder, **write_souporcell_and_delivered(folder))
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
                   "clustering_cluster_id", "clustering_differs"):
        assert r[column] == ""
    # The delivered table writes vireo's call as made; without it, it is missing.
    assert (r["method_delivered_status"], r["delivered_recode"]) in (("", "delivered_table_missing"), ("singlet", "as_called"))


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
    paths = inputs(folder)
    paths.update(write_souporcell_and_delivered(folder))
    out = tmp_path / "qc" / "cap9" / "calls.demux.tsv.gz"
    # As the rule passes them: clusters_tmp.tsv as params, everything else as inputs.
    params = {k: paths.pop(k) for k in list(paths) if k.endswith("_clusters_tmp")}
    params["souporcell_de_novo_clusters_tmp"] = str(folder / "never_written.tsv")
    sm = SimpleNamespace(
        input=SimpleNamespace(items=lambda: paths.items()),
        params=SimpleNamespace(items=lambda: params.items()),
        output=SimpleNamespace(table=str(out)),
        log=[str(tmp_path / "calls.log")],
        wildcards=SimpleNamespace(capture_id="cap9"),
    )
    qc_calls.main(sm)
    assert qc_tables.check_table(out, "calls.demux", qc_tables.load_dictionary()) == []
    log = (tmp_path / "calls.log").read_text()
    assert "cap9: %d rows written" % (len(CELLS) + 2 * len(TROUBLET)) in log
    rows = read_table(out)
    # A clusters_tmp.tsv that does not exist degrades the solve's rows; it never fails the rule.
    assert {r["evidence_status"] for k, r in rows.items() if k[:2] == ("souporcell", "de_novo")} == {"missing_clusters_tmp"}
    assert {r["evidence_status"] for k, r in rows.items() if k[:2] == ("souporcell", "known_genotypes")} == {"ok"}
    assert "souporcell de_novo: no clusters_tmp.tsv, so the clustering columns are empty" in log


# ---------------------------------------------------------------------------
# souporcell's rows, and the delivered columns of both methods
# ---------------------------------------------------------------------------
K = 11  # clusters of the first solve: ids 0 to 10, so byte order puts 10 before 2
LOW = -200.0  # the score of a cluster a barcode does not fit
PRIOR = math.log(0.5)  # troublet's prior term at its default, in every score


def rust_float(x):
    """A float as troublet (Rust) prints it: the shortest text that reads back
    exactly, with no exponent, and 1 for 1.0."""
    if math.isinf(x):
        return "inf" if x > 0 else "-inf"
    text = format(Decimal(repr(x)), "f")
    return text[:-2] if text.endswith(".0") else text


def log_sum_exp(values):
    top = max(values)
    return top + math.log(sum(math.exp(v - top) for v in values))


def scores_of(fit, k, low=LOW):
    """k cluster scores: the given {cluster: score}, the rest low and distinct."""
    return [fit.get(i, low - i) for i in range(k)]


def troublet_row(barcode, scores, pair, pair_score, losses, clustering):
    """One barcode as souporcell and troublet write it.

    scores: troublet's score of the barcode in each cluster; pair: troublet's
    best pair (a, b), a the better fit, with its score; losses: souporcell's
    log-probability per cluster (clusters_tmp.tsv), whose softmax gives
    singlet_posterior; clustering: souporcell's cluster. Returns the line of
    clusters.tsv and of clusters_tmp.tsv, with the status troublet's rule gives
    (thresholds 0.9)."""
    singleton = max(scores)
    best = scores.index(singleton)
    singlet_posterior = math.exp(max(losses) - log_sum_exp(losses))
    doublet_posterior = math.exp(pair_score - log_sum_exp([singleton, pair_score]))
    if singleton > pair_score:
        status = "singlet" if singlet_posterior > 0.9 else "unassigned"
        assignment = str(best)
    else:
        status = "doublet" if doublet_posterior >= 0.9 else "unassigned"
        assignment = "%d/%d" % pair
    values = [singlet_posterior, doublet_posterior, singleton, pair_score] + scores
    clusters_line = "\t".join([barcode, status, assignment] + [rust_float(v) for v in values])
    tmp_line = "\t".join([barcode, str(clustering)] + ["%.6f" % v for v in losses])  # as souporcell prints them
    return clusters_line, tmp_line


def peaked(cluster, k, top=-5.0, rest=-40.0):
    """souporcell losses that put the barcode in one cluster."""
    return [top if i == cluster else rest - i for i in range(k)]


# The first solve: barcode -> (troublet's fits, best pair, pair score, losses, clustering).
TROUBLET = {
    # A clear singlet of cluster 3.
    "AAAC-1": ({3: -10.0, 1: -14.0}, (3, 1), -13.0, peaked(3, K), None),
    # A doublet written 10/2 (cluster 10 fits better) and one written 2/10.
    "AAAG-1": ({10: -30.0, 2: -31.0}, (10, 2), -20.0, peaked(10, K), None),
    "AACA-1": ({2: -30.0, 10: -31.0}, (2, 10), -20.0, peaked(2, K), None),
    # Unassigned: the cluster fits better, but souporcell's posterior is 0.62.
    "AACC-1": ({5: -10.0, 6: -11.0}, (5, 6), -12.0, [-5.0 if i == 5 else (-5.5 if i == 6 else -60.0) for i in range(K)], None),
    # Unassigned: the pair fits better by 0.5 log units, a doublet posterior of 0.62.
    "AACG-1": ({1: -10.0, 4: -11.0}, (1, 4), -9.5, peaked(1, K), None),
    # Unassigned: no site scored, so every score is the prior term.
    "AAGA-1": ({i: PRIOR for i in range(K)}, (0, 1), PRIOR, [-1.0] * K, None),
    # A singlet of troublet's cluster 7 that souporcell's clustering put in cluster 8.
    "AAGC-1": ({7: -10.0, 8: -12.0}, (7, 8), -15.0, [-3.0 if i == 8 else (-8.0 if i == 7 else -60.0) for i in range(K)], 8),
    # A singlet whose second cluster is tied.
    "AAGG-1": ({0: -10.0, 1: -12.0, 2: -12.0}, (0, 1), -13.0, peaked(0, K), None),
    # A singlet that vireo has no row for and the delivered table leaves out.
    "AGAA-1": ({9: -10.0, 4: -14.0}, (9, 4), -13.0, peaked(9, K), None),
}
EXPECTED_SOUPORCELL = {  # barcode: status, cluster_id, best, runner-up, pair, pair_status, reason, clustering, differs
    "AAAC-1": ("singlet", "3", "3", "1", ("", ""), "not_reported", "", "3", "false"),
    "AAAG-1": ("doublet", "", "10", "2", ("10", "2"), "ok", "", "10", "false"),
    "AACA-1": ("doublet", "", "2", "10", ("10", "2"), "ok", "", "2", "false"),
    "AACC-1": ("unassigned", "", "5", "6", ("", ""), "not_reported", "singlet_below_threshold", "5", "false"),
    "AACG-1": ("unassigned", "", "1", "4", ("1", "4"), "ok", "doublet_below_threshold", "1", "false"),
    "AAGA-1": ("unassigned", "", "", "", ("", ""), "scores_equal", "scores_equal", "0", ""),
    "AAGC-1": ("singlet", "7", "7", "8", ("", ""), "not_reported", "", "8", "true"),
    "AAGG-1": ("singlet", "0", "0", "", ("", ""), "not_reported", "", "0", "false"),
    "AGAA-1": ("singlet", "9", "9", "4", ("", ""), "not_reported", "", "9", "false"),
}
# The de novo solve: three clusters numbered on their own.
DE_NOVO_K = 3
DE_NOVO = {
    "AAAC-1": ({0: -10.0, 2: -15.0}, (0, 2), -14.0, peaked(0, DE_NOVO_K), None),
    "AAAG-1": ({1: -30.0, 2: -31.0}, (1, 2), -20.0, peaked(1, DE_NOVO_K), None),
    "AACA-1": ({2: -30.0, 1: -31.0}, (2, 1), -20.0, peaked(2, DE_NOVO_K), None),
    "AACC-1": ({2: -10.0, 0: -11.0}, (2, 0), -12.0, [-5.0, -60.0, -5.5], None),
    "AACG-1": ({1: -10.0, 0: -11.0}, (1, 0), -9.5, peaked(1, DE_NOVO_K), None),
    "AAGA-1": ({0: PRIOR, 1: PRIOR, 2: PRIOR}, (0, 1), PRIOR, [-1.0] * DE_NOVO_K, None),
    "AAGC-1": ({2: -10.0, 1: -12.0}, (2, 1), -15.0, peaked(2, DE_NOVO_K), None),
    "AAGG-1": ({0: -10.0, 1: -12.0}, (0, 1), -13.0, peaked(0, DE_NOVO_K), None),
    "AGAA-1": ({1: -10.0, 2: -14.0}, (1, 2), -13.0, peaked(1, DE_NOVO_K), None),
}
# What the delivered table writes for souporcell's first solve (vireo's column
# always copies vireo's own call). AGAA-1 has no row there.
DELIVERED_SOUPORCELL = {
    "AAAC-1": "singlet",  # as called
    "AAAG-1": "doublet",  # as called
    "AACA-1": "doublet",  # as called
    "AACC-1": "doublet",  # troublet unassigned, written doublet
    "AACG-1": "unassigned",  # as called
    "AAGA-1": "singlet",  # unassigned written singlet: not foreseen
    "AAGC-1": "doublet",  # troublet singlet of a cluster the combine step left unmatched
    "AAGG-1": "singlet",  # as called
}
EXPECTED_RECODE = {
    "AAAC-1": ("singlet", "as_called"),
    "AAAG-1": ("doublet", "as_called"),
    "AACA-1": ("doublet", "as_called"),
    "AACC-1": ("doublet", "unassigned_written_doublet"),
    "AACG-1": ("unassigned", "as_called"),
    "AAGA-1": ("singlet", "other"),
    "AAGC-1": ("doublet", "singlet_written_doublet"),
    "AAGG-1": ("singlet", "as_called"),
    "AGAA-1": ("", "not_delivered"),
}


def write_troublet(folder, cells, k, permutation=None):
    """Write clusters.tsv and clusters_tmp.tsv. permutation renumbers the
    clusters (cluster i becomes permutation[i]) and moves each score, loss and
    pair with its cluster."""
    folder.mkdir(parents=True, exist_ok=True)
    move = permutation or {i: i for i in range(k)}
    header = list(qc_calls.TROUBLET_COLUMNS) + ["cluster%d" % i for i in range(k)]
    clusters, tmp = ["\t".join(header)], []
    for barcode, (fit, pair, pair_score, losses, clustering) in cells.items():
        if clustering is None:
            clustering = losses.index(max(losses))
        scores, moved_losses = [0.0] * k, [0.0] * k
        for i, (score, loss) in enumerate(zip(scores_of(fit, k), losses)):
            scores[move[i]], moved_losses[move[i]] = score, loss
        line, tmp_line = troublet_row(
            barcode, scores, (move[pair[0]], move[pair[1]]), pair_score, moved_losses, move[clustering]
        )
        clusters.append(line)
        tmp.append(tmp_line)
    (folder / "clusters.tsv").write_text("\n".join(clusters) + "\n")
    (folder / "clusters_tmp.tsv").write_text("\n".join(tmp) + "\n")
    return folder


DELIVERED_HEADER = ["Souporcell_Cluster", "Souporcell_Individual_Assignment", "Barcode", "Souporcell_DropletType",
                    "Vireo_Individual_Assignment", "Vireo_DropletType", "AtLeastHalfSinglet_DropletType"]
# The individual the delivered table gives souporcell's call: a sample, or
# Demuxafy's word. AAGG-1 is a singlet delivered as a singlet of no sample, and
# AACG-1 an unassigned call delivered under a sample's name.
DELIVERED_INDIVIDUAL = {
    "AAAC-1": "S_A",
    "AAAG-1": "doublet",
    "AACA-1": "doublet",
    "AACC-1": "doublet",
    "AACG-1": "S_B",
    "AAGA-1": "S_C",
    "AAGC-1": "doublet",
    "AAGG-1": "unassigned",
}


def write_delivered(folder, vireo_calls, souporcell_calls, drop=(), individuals=DELIVERED_INDIVIDUAL, extra=()):
    """sample_barcode_assignments.tsv with some of Demuxafy's columns in its
    order, one row per barcode of either call set; drop leaves columns out, and
    extra lines are added as written."""
    header = [c for c in DELIVERED_HEADER if c not in drop]
    lines = ["\t".join(header)]
    for barcode in sorted(set(vireo_calls) | set(souporcell_calls)):
        row = {
            "Souporcell_Cluster": "NA",
            "Souporcell_Individual_Assignment": individuals.get(barcode, "unassigned"),
            "Barcode": barcode,
            "Souporcell_DropletType": souporcell_calls.get(barcode, "unassigned"),
            "Vireo_Individual_Assignment": "NA",
            "Vireo_DropletType": vireo_calls.get(barcode, "unassigned"),
            "AtLeastHalfSinglet_DropletType": "doublet",
        }
        lines.append("\t".join(row[c] for c in header))
    lines.extend(extra)
    path = folder / "sample_barcode_assignments.tsv"
    path.write_text("\n".join(lines) + "\n")
    return path


def vireo_status(cells=CELLS, donors=DONORS):
    calls = {c: vireo_call(donors, s, d, n) for c, (s, d, n) in cells.items()}
    return {c: (v if v in ("doublet", "unassigned") else "singlet") for c, v in calls.items()}


def write_souporcell_and_delivered(folder, de_novo=True, delivered=DELIVERED_SOUPORCELL):
    """Both solves' files and the delivered table beside vireo's files, as the
    rule's input names."""
    first = write_troublet(folder / "souporcell", TROUBLET, K)
    paths = {
        "souporcell_known_genotypes_clusters": str(first / "clusters.tsv"),
        "souporcell_known_genotypes_clusters_tmp": str(first / "clusters_tmp.tsv"),
        "delivered": str(write_delivered(folder, vireo_status(), delivered)),
    }
    if de_novo:
        second = write_troublet(folder / "souporcell" / "known", DE_NOVO, DE_NOVO_K)
        paths["souporcell_de_novo_clusters"] = str(second / "clusters.tsv")
        paths["souporcell_de_novo_clusters_tmp"] = str(second / "clusters_tmp.tsv")
    return paths


def full_table(tmp_path, name="full", **changes):
    folder = write_vireo(tmp_path / name)
    paths = inputs(folder)
    paths.update(write_souporcell_and_delivered(folder))
    paths.update(changes)
    rows, log = collect_all(paths, folder / "qc" / "calls.demux.tsv.gz")
    return rows, log, folder


def solve_rows(rows, solve, method="souporcell"):
    return {k[2]: r for k, r in rows.items() if k[:2] == (method, solve)}


@pytest.fixture
def full(tmp_path):
    rows, log, _ = full_table(tmp_path)
    return rows, log


def test_souporcell_rows_of_the_first_solve(full):
    rows = solve_rows(full[0], "known_genotypes")
    assert sorted(rows) == sorted(TROUBLET)
    for barcode, (status, cluster, best, runner_up, pair, pair_status, reason, clustering, differs) in EXPECTED_SOUPORCELL.items():
        r = rows[barcode]
        assert (r["capture_id"], r["demux_method"], r["solve"]) == ("cap1", "souporcell", "known_genotypes")
        assert (r["method_status_raw"], r["method_status"], r["method_cluster_id"]) == (status, status, cluster), barcode
        assert (r["best_cluster_id"], r["runner_up_cluster_id"]) == (best, runner_up), barcode
        assert (r["pair_cluster_id_1"], r["pair_cluster_id_2"], r["pair_status"]) == pair + (pair_status,), barcode
        assert r["method_unassigned_reason"] == reason, barcode
        assert (r["clustering_cluster_id"], r["clustering_differs"]) == (clustering, differs), barcode
        assert r["evidence_status"] == "ok"
        # vireo's columns stay empty on a souporcell row, and no donor is named.
        for column in ("method_donor_id", "best_donor_id", "runner_up_donor_id", "prob_runner_up", "prob_singlet_sum",
                       "prob_doublet_sum", "prob_doublet_second", "prob_best_donor_any",
                       "pair_donor_id_1", "second_pair_donor_id_1", "top_pairs_share_donor", "n_sites_with_umi"):
            assert r[column] == "", (barcode, column)


def test_posteriors_are_copied_and_margins_computed(tmp_path):
    rows, _, folder = full_table(tmp_path)
    written = {}
    for line in (folder / "souporcell" / "clusters.tsv").read_text().split("\n")[1:-1]:
        f = line.split("\t")
        written[f[0]] = f
    for barcode, r in solve_rows(rows, "known_genotypes").items():
        f = written[barcode]
        assert (r["prob_best"], r["prob_doublet_max"]) == (f[3], f[4])  # as troublet printed them
        assert r["llr_doublet"] == "%.6g" % (float(f[6]) - float(f[5]))
    r = solve_rows(rows, "known_genotypes")
    assert (r["AAAC-1"]["llr_doublet"], r["AAAC-1"]["llr_runner_up"]) == ("-3", "4")
    assert (r["AACG-1"]["llr_doublet"], r["AACG-1"]["llr_runner_up"]) == ("0.5", "1")
    assert (r["AAGA-1"]["llr_doublet"], r["AAGA-1"]["llr_runner_up"]) == ("0", "0")
    assert r["AAGG-1"]["llr_runner_up"] == "2"


def test_pair_raw_keeps_troublet_text(full):
    rows = solve_rows(full[0], "known_genotypes")
    assert {b: rows[b]["pair_raw"] for b in ("AAAG-1", "AACA-1", "AACG-1", "AAGA-1")} == {
        "AAAG-1": "10/2", "AACA-1": "2/10", "AACG-1": "1/4", "AAGA-1": "0/1"}
    assert {rows[b]["pair_raw"] for b in ("AAAC-1", "AACC-1", "AAGC-1", "AAGG-1", "AGAA-1")} == {""}


def test_a_pair_in_either_order_is_written_in_byte_order(full):
    rows = solve_rows(full[0], "known_genotypes")
    a, b = rows["AAAG-1"], rows["AACA-1"]
    assert (a["pair_cluster_id_1"], a["pair_cluster_id_2"]) == (b["pair_cluster_id_1"], b["pair_cluster_id_2"]) == ("10", "2")


def test_the_de_novo_solve_has_its_own_clusters(full):
    rows, log = full
    first, second = solve_rows(rows, "known_genotypes"), solve_rows(rows, "de_novo")
    assert sorted(second) == sorted(DE_NOVO)
    assert (second["AAAC-1"]["method_cluster_id"], first["AAAC-1"]["method_cluster_id"]) == ("0", "3")
    assert (second["AAAG-1"]["pair_cluster_id_1"], second["AAAG-1"]["pair_cluster_id_2"]) == ("1", "2")
    assert second["AACC-1"]["method_unassigned_reason"] == "singlet_below_threshold"
    assert "cap1 souporcell de_novo: 9 barcodes, 3 clusters" in log
    # Only the first solve feeds the delivered table.
    assert {(r["method_delivered_status"], r["delivered_recode"]) for r in second.values()} == {("", "not_applicable")}


def test_renumbering_the_de_novo_clusters_changes_nothing_on_the_first_solve(tmp_path):
    rows, _, _ = full_table(tmp_path, name="base")
    folder = tmp_path / "renumbered"
    permutation = {0: 2, 1: 0, 2: 1}
    write_troublet(folder, DE_NOVO, DE_NOVO_K, permutation=permutation)
    moved, _, _ = full_table(
        tmp_path,
        name="moved",
        souporcell_de_novo_clusters=str(folder / "clusters.tsv"),
        souporcell_de_novo_clusters_tmp=str(folder / "clusters_tmp.tsv"),
    )
    assert solve_rows(moved, "known_genotypes") == solve_rows(rows, "known_genotypes")
    assert solve_rows(moved, "known_genotypes", method="vireo") == solve_rows(rows, "known_genotypes", method="vireo")
    # The de novo rows hold the same partition under the new numbers.
    renumber = {str(k): str(v) for k, v in permutation.items()}
    id_columns = ("method_cluster_id", "best_cluster_id", "runner_up_cluster_id", "clustering_cluster_id")
    for barcode, r in solve_rows(rows, "de_novo").items():
        m = solve_rows(moved, "de_novo")[barcode]
        for column in id_columns:
            assert m[column] == renumber.get(r[column], ""), (barcode, column)
        pair = tuple(sorted(renumber[c] for c in (r["pair_cluster_id_1"], r["pair_cluster_id_2"]) if c))
        assert tuple(c for c in (m["pair_cluster_id_1"], m["pair_cluster_id_2"]) if c) == pair
        raw = "/".join(renumber[c] for c in r["pair_raw"].split("/")) if r["pair_raw"] else ""
        assert m["pair_raw"] == raw, barcode
        same = [c for c in r if c not in id_columns + ("pair_cluster_id_1", "pair_cluster_id_2", "pair_raw")]
        assert {c: m[c] for c in same} == {c: r[c] for c in same}, barcode
    assert solve_rows(moved, "de_novo")["AAAC-1"]["method_cluster_id"] != solve_rows(rows, "de_novo")["AAAC-1"]["method_cluster_id"]


def test_an_absent_de_novo_solve_gives_no_rows(tmp_path):
    folder = write_vireo(tmp_path / "one")
    paths = inputs(folder)
    paths.update(write_souporcell_and_delivered(folder, de_novo=False))
    rows, log = collect_all(paths, folder / "qc" / "calls.demux.tsv.gz")
    assert solve_rows(rows, "de_novo") == {}
    assert "cap1 souporcell de_novo: no clusters.tsv, so no rows" in log
    base, _, _ = full_table(tmp_path)
    assert solve_rows(rows, "known_genotypes") == solve_rows(base, "known_genotypes")
    # A path to a file that does not exist reads the same as no path.
    paths["souporcell_de_novo_clusters"] = str(folder / "absent.tsv")
    again, _ = collect_all(paths, folder / "qc" / "calls.demux.tsv.gz")
    assert again == rows


def test_without_clusters_tmp_troublet_call_is_still_written(tmp_path):
    base, _, _ = full_table(tmp_path)
    rows, log, folder = full_table(tmp_path, name="no_tmp", souporcell_known_genotypes_clusters_tmp=str(tmp_path / "absent.tsv"))
    first = solve_rows(rows, "known_genotypes")
    assert {r["evidence_status"] for r in first.values()} == {"missing_clusters_tmp"}
    assert {(r["clustering_cluster_id"], r["clustering_differs"]) for r in first.values()} == {("", "")}
    for barcode, r in solve_rows(base, "known_genotypes").items():
        changed = {"clustering_cluster_id", "clustering_differs", "evidence_status"}
        assert {c: v for c, v in first[barcode].items() if c not in changed} == {
            c: v for c, v in r.items() if c not in changed}
    assert {r["evidence_status"] for r in solve_rows(rows, "de_novo").values()} == {"ok"}
    assert "souporcell known_genotypes: no clusters_tmp.tsv, so the clustering columns are empty" in log


def test_delivered_recode_of_each_pair(full):
    rows, log = full
    first = solve_rows(rows, "known_genotypes")
    for barcode, expected in EXPECTED_RECODE.items():
        assert (first[barcode]["method_delivered_status"], first[barcode]["delivered_recode"]) == expected, barcode
    assert "souporcell delivered_recode other: own unassigned, delivered 'singlet': 1" in log
    # vireo's column copies vireo's own call; every vireo barcode is delivered as called.
    vireo = solve_rows(rows, "known_genotypes", method="vireo")
    assert {r["delivered_recode"] for r in vireo.values()} == {"as_called"}
    assert all(r["method_delivered_status"] == r["method_status"] for r in vireo.values())


def test_the_delivered_individual_is_copied(full):
    rows, _ = full
    first = solve_rows(rows, "known_genotypes")
    got = {b: (r["method_status"], r["method_delivered_status"], r["method_delivered_individual_raw"], r["delivered_recode"])
           for b, r in first.items()}
    # Both rewrites of the donor are as_called on droplet type; the individual shows them.
    assert got["AAGG-1"] == ("singlet", "singlet", "unassigned", "as_called")
    assert got["AACG-1"] == ("unassigned", "unassigned", "S_B", "as_called")
    assert got["AAAC-1"] == ("singlet", "singlet", "S_A", "as_called")
    assert got["AGAA-1"] == ("singlet", "", "", "not_delivered")
    assert {r["method_delivered_individual_raw"] for r in solve_rows(rows, "de_novo").values()} == {""}
    assert {r["method_delivered_individual_raw"] for r in solve_rows(rows, "known_genotypes", method="vireo").values()} == {"NA"}


def test_a_delivered_table_with_none_of_the_barcodes_stops(tmp_path):
    folder = write_vireo(tmp_path / "keys")
    paths = inputs(folder)
    paths.update(write_souporcell_and_delivered(folder))
    calls = {b.replace("-1", ""): v for b, v in vireo_status().items()}
    souporcell = {b.replace("-1", ""): v for b, v in DELIVERED_SOUPORCELL.items()}
    paths["delivered"] = str(write_delivered(folder, calls, souporcell))
    with pytest.raises(ValueError, match="holds none of the capture's 12 barcodes: its first barcode is AAAC, the methods' first is AAAC-1"):
        collect_all(paths, folder / "qc" / "calls.demux.tsv.gz")


def test_a_barcode_twice_in_the_delivered_table_stops(tmp_path):
    folder = write_vireo(tmp_path / "twice")
    paths = inputs(folder)
    paths.update(write_souporcell_and_delivered(folder))
    line = "NA\tS_A\tAAAC-1\tsinglet\tNA\tsinglet\tsinglet"
    paths["delivered"] = str(write_delivered(folder, vireo_status(), DELIVERED_SOUPORCELL, extra=[line]))
    with pytest.raises(ValueError, match="barcode AAAC-1 is written twice"):
        collect_all(paths, folder / "qc" / "calls.demux.tsv.gz")


def test_a_barcode_absent_from_the_delivered_table(tmp_path):
    folder = write_vireo(tmp_path / "absent")
    paths = inputs(folder)
    paths.update(write_souporcell_and_delivered(folder))
    calls = vireo_status()
    del calls["AATC-1"]
    paths["delivered"] = str(write_delivered(folder, calls, DELIVERED_SOUPORCELL))
    rows, log = collect_all(paths, folder / "qc" / "calls.demux.tsv.gz")
    r = rows[("vireo", "known_genotypes", "AATC-1")]
    assert (r["method_status"], r["method_delivered_status"], r["delivered_recode"]) == ("singlet", "", "not_delivered")
    assert rows[("souporcell", "known_genotypes", "AGAA-1")]["delivered_recode"] == "not_delivered"
    assert "souporcell: 2 delivered barcodes with no row of the method" in log  # vireo-only barcodes
    assert "vireo: 0 delivered barcodes with no row of the method" in log


def test_an_unknown_delivered_word_is_other(tmp_path):
    words = dict(DELIVERED_SOUPORCELL)
    words["AAAC-1"] = "NA"
    folder = write_vireo(tmp_path / "word")
    paths = inputs(folder)
    paths.update(write_souporcell_and_delivered(folder, delivered=words))
    rows, log = collect_all(paths, folder / "qc" / "calls.demux.tsv.gz")
    r = rows[("souporcell", "known_genotypes", "AAAC-1")]
    assert (r["method_delivered_status"], r["delivered_recode"]) == ("", "other")
    assert "souporcell delivered_recode other: own singlet, delivered 'NA': 1" in log


def test_a_method_left_out_of_the_delivered_table(tmp_path):
    folder = write_vireo(tmp_path / "tools")
    paths = inputs(folder)
    paths.update(write_souporcell_and_delivered(folder))
    paths["delivered"] = str(write_delivered(folder, vireo_status(), DELIVERED_SOUPORCELL, drop=("Souporcell_DropletType",)))
    rows, log = collect_all(paths, folder / "qc" / "calls.demux.tsv.gz")
    first = solve_rows(rows, "known_genotypes")
    assert {(r["method_delivered_status"], r["delivered_recode"]) for r in first.values()} == {("", "method_not_delivered")}
    assert {r["delivered_recode"] for r in solve_rows(rows, "de_novo").values()} == {"not_applicable"}
    assert {r["delivered_recode"] for r in solve_rows(rows, "known_genotypes", method="vireo").values()} == {"as_called"}
    assert "columns for vireo; none for souporcell" in log


def test_vireo_rows_change_only_in_the_delivered_columns(tmp_path):
    before, _, _ = collect(write_vireo(tmp_path / "before"))
    folder = write_vireo(tmp_path / "after")
    after, _, _ = collect(folder, **write_souporcell_and_delivered(folder))
    assert before.keys() == after.keys() == CELLS.keys()
    delivered = ("method_delivered_status", "method_delivered_individual_raw", "delivered_recode")
    for barcode in CELLS:
        assert {c: v for c, v in before[barcode].items() if c not in delivered} == {
            c: v for c, v in after[barcode].items() if c not in delivered}
        assert (before[barcode]["method_delivered_status"], before[barcode]["delivered_recode"]) == ("", "delivered_table_missing")
        assert after[barcode]["delivered_recode"] == "as_called"


def test_one_cluster(tmp_path):
    folder = write_troublet(tmp_path / "one", {"AAAC-1": ({0: -10.0}, (0, 0), -math.inf, [-5.0], None)}, 1)
    log = io.StringIO()
    rows = qc_calls.souporcell_rows("cap1", "known_genotypes", folder / "clusters.tsv", folder / "clusters_tmp.tsv", log)
    r = rows[0]
    assert (r["method_status"], r["method_cluster_id"], r["best_cluster_id"], r["pair_status"]) == ("singlet", "0", "0", "not_reported")
    assert (qc_tables.fmt(r["llr_doublet"]), r.get("llr_runner_up", ""), r.get("runner_up_cluster_id", "")) == ("-inf", "", "")


def test_files_of_two_runs_stop(tmp_path):
    first = write_troublet(tmp_path / "first", TROUBLET, K)
    other = dict(TROUBLET)
    other["AAAC-1"] = ({3: -10.0, 1: -14.0}, (3, 1), -13.0, peaked(3, K, top=-35.0), None)
    second = write_troublet(tmp_path / "second", other, K)
    with pytest.raises(ValueError, match="not from one souporcell run"):
        qc_calls.souporcell_rows("cap1", "known_genotypes", first / "clusters.tsv", second / "clusters_tmp.tsv", io.StringIO())
    reordered = (first / "clusters_tmp.tsv").read_text().split("\n")
    (tmp_path / "reordered.tsv").write_text("\n".join([reordered[1], reordered[0]] + reordered[2:]))
    with pytest.raises(ValueError, match="not from one souporcell run"):
        qc_calls.souporcell_rows("cap1", "known_genotypes", first / "clusters.tsv", tmp_path / "reordered.tsv", io.StringIO())


def test_a_row_that_breaks_troublet_rule_stops(tmp_path):
    folder = write_troublet(tmp_path / "bad", TROUBLET, K)
    text = (folder / "clusters.tsv").read_text()
    (folder / "clusters.tsv").write_text(text.replace("AAAG-1\tdoublet\t10/2", "AAAG-1\tsinglet\t10/2"))
    with pytest.raises(ValueError, match="does not follow troublet's rule"):
        qc_calls.souporcell_rows("cap1", "known_genotypes", folder / "clusters.tsv", None, io.StringIO())
    (folder / "clusters.tsv").write_text(text.replace("AAAC-1\tsinglet\t3", "AAAC-1\tsinglet\t12"))
    with pytest.raises(ValueError, match="is none of the clusters"):
        qc_calls.souporcell_rows("cap1", "known_genotypes", folder / "clusters.tsv", None, io.StringIO())


def souporcell_files(tmp_path, name="files"):
    folder = write_troublet(tmp_path / name, TROUBLET, K)
    return folder, (folder / "clusters.tsv").read_text(), (folder / "clusters_tmp.tsv").read_text()


def first_solve(folder):
    return {r["barcode"]: r for r in qc_calls.souporcell_rows(
        "cap1", "known_genotypes", folder / "clusters.tsv", folder / "clusters_tmp.tsv", io.StringIO())}


def test_a_clusters_tmp_with_a_row_more_stops(tmp_path):
    folder, _, tmp = souporcell_files(tmp_path)
    extra = "TTTT-1\t0\t" + "\t".join(["-1.000000"] * K)
    (folder / "clusters_tmp.tsv").write_text(tmp + extra + "\n")
    with pytest.raises(ValueError, match="has more rows than the 9 of clusters.tsv"):
        first_solve(folder)


def test_a_value_that_is_not_a_number_in_either_file(tmp_path):
    folder, clusters, tmp = souporcell_files(tmp_path)
    line = [l for l in clusters.split("\n") if l.startswith("AAAC-1")][0]
    fields = line.split("\t")
    fields[3] = "NaN"  # singlet_posterior, as Rust prints it
    (folder / "clusters.tsv").write_text(clusters.replace(line, "\t".join(fields)))
    rows = first_solve(folder)
    assert (rows["AAAC-1"]["evidence_status"], rows["AAAC-1"]["prob_best"]) == ("non_finite_value", "")
    assert rows["AAAG-1"]["evidence_status"] == "ok"
    (folder / "clusters.tsv").write_text(clusters)
    line = [l for l in tmp.split("\n") if l.startswith("AAAG-1")][0]
    (folder / "clusters_tmp.tsv").write_text(tmp.replace(line, line.rsplit("\t", 1)[0] + "\tNaN"))
    rows = first_solve(folder)
    assert (rows["AAAG-1"]["evidence_status"], rows["AAAC-1"]["evidence_status"]) == ("non_finite_value", "ok")


def test_a_posterior_off_by_a_millionth_stops(tmp_path):
    folder, _, tmp = souporcell_files(tmp_path)
    line = [l for l in tmp.split("\n") if l.startswith("AACC-1")][0]
    assert "\t-5.500000\t" in line
    (folder / "clusters_tmp.tsv").write_text(tmp.replace(line, line.replace("\t-5.500000\t", "\t-5.500010\t")))
    with pytest.raises(ValueError, match="1 barcodes of .* have a singlet_posterior that is not the softmax"):
        first_solve(folder)


def test_a_clustering_cluster_outside_the_header_stops(tmp_path):
    folder, _, tmp = souporcell_files(tmp_path)
    line = [l for l in tmp.split("\n") if l.startswith("AAAC-1")][0]
    (folder / "clusters_tmp.tsv").write_text(tmp.replace(line, line.replace("AAAC-1\t3\t", "AAAC-1\t99\t")))
    with pytest.raises(ValueError, match="souporcell's cluster '99' of AAAC-1 is none of the clusters"):
        first_solve(folder)


def test_a_singlet_not_on_its_best_cluster_stops(tmp_path):
    folder, clusters, _ = souporcell_files(tmp_path)
    (folder / "clusters.tsv").write_text(clusters.replace("AAAC-1\tsinglet\t3\t", "AAAC-1\tsinglet\t1\t"))
    with pytest.raises(ValueError, match="troublet's best cluster score or assignment is not the largest"):
        first_solve(folder)


def test_windows_line_ends_in_troublet_and_delivered_files(tmp_path):
    base, _, _ = full_table(tmp_path, name="lf")
    folder = write_vireo(tmp_path / "crlf")
    paths = inputs(folder)
    paths.update(write_souporcell_and_delivered(folder))
    for key in ("souporcell_known_genotypes_clusters", "souporcell_known_genotypes_clusters_tmp",
                "souporcell_de_novo_clusters", "souporcell_de_novo_clusters_tmp", "delivered"):
        text = open(paths[key]).read()
        with open(paths[key], "w", newline="") as handle:
            handle.write(text.replace("\n", "\r\n"))
    rows, _ = collect_all(paths, folder / "qc" / "calls.demux.tsv.gz")
    assert rows == base


def test_full_table_reruns_byte_identical(tmp_path):
    _, _, folder = full_table(tmp_path)
    data = (folder / "qc" / "calls.demux.tsv.gz").read_bytes()
    paths = inputs(folder)
    paths.update(write_souporcell_and_delivered(folder))
    collect_all(paths, folder / "qc" / "calls.demux.tsv.gz")
    assert (folder / "qc" / "calls.demux.tsv.gz").read_bytes() == data
    keys = list(read_table(folder / "qc" / "calls.demux.tsv.gz"))
    assert len(keys) == len(CELLS) + 2 * len(TROUBLET)
