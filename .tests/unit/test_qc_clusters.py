"""Tests of workflow/scripts/qc_clusters.py on a made-up capture of seven donors.

Clusters of the first (known_genotypes) solve:
  0  clean: ten singlets, all of donor D2 to vireo
  1  two donors: six singlets of 0042 and four of D3 by vireo's best donor; two
     of the D3 cells are consensus singlets of D3 and two are recovered under
     the cluster's name 0042; Demuxafy writes the cluster's rows as doublets
  2  D4, one half of a donor split over two clusters
  3  D4 again, and three different names: the consensus D4, annotate.py D5,
     Demuxafy D3; two of its singlets are vireo doublets
  4  by elimination: the map names it D7 (vireo majority), and its cells get
     D6, the donor without genotypes
  5  empty: no singlet, one doublet, no delivered row
  6  annotate.py's drop-out check renamed it from D7 to D5
The de novo solve holds the same cells under other labels.
"""
import io

from conftest import load_script

import qc_tables

qc = load_script("qc_clusters")

CAPTURE = "0007"
DONOR_SAMPLE = {"0042": "S01", "D2": "S02", "D3": "S03", "D4": "S04", "D5": "S05", "D6": "S06", "D7": "S07"}
K = 7

# (barcode, cluster, vireo donor_id, vireo best_singlet, consensus status, consensus donor, recovery_rule)
SINGLETS = (
    [("c0_%d" % i, "0", "D2", "D2", "singlet", "D2", "") for i in range(10)]
    + [("c1_%d" % i, "1", "0042", "0042", "singlet", "0042", "") for i in range(3)]
    + [("c1_%d" % i, "1", "unassigned", "0042", "recovered", "0042", "cluster") for i in range(3, 6)]
    + [("c1_%d" % i, "1", "D3", "D3", "singlet", "D3", "") for i in range(6, 8)]
    + [("c1_%d" % i, "1", "unassigned", "D3", "recovered", "0042", "cluster") for i in range(8, 10)]
    + [("c2_%d" % i, "2", "D4", "D4", "singlet", "D4", "") for i in range(8)]
    + [("c3_%d" % i, "3", "D4", "D4", "singlet", "D4", "") for i in range(4)]
    + [("c3_%d" % i, "3", "doublet", "D4", "doublet", "doublet", "") for i in range(4, 6)]
    + [("c4_%d" % i, "4", "D7", "D7", "recovered", "D6", "by_elimination") for i in range(4)]
    + [("c4_4", "4", "unassigned", "D2", "recovered", "D6", "by_elimination")]
    + [("c6_%d" % i, "6", "D5", "D5", "singlet", "D5", "") for i in range(4)]
)
# troublet doublets and unassigned rows, with pair labels in both orders
OTHERS = [
    ("d1", "doublet", "0/1"), ("d2", "doublet", "1/0"), ("d3", "doublet", "5/0"),
    ("u1", "unassigned", "2/3"), ("u2", "unassigned", "3/2"), ("u3", "unassigned", "1"),
]
# The de novo solve: a first-solve label and its de novo label (cluster 6 is empty there).
TO_DE_NOVO = {"0": "3", "1": "5", "2": "0", "3": "0", "4": "2", "5": "1", "6": "4"}

MAP = [  # cluster, n_members, recovery_donor, confidence, source, annotate_label, cluster_sex
    ("0", 10, "D2", "0.95", "vireo_majority", "D2", "female"),
    ("1", 10, "0042", "0.5", "vireo_majority", "0042", "female"),
    ("2", 8, "D4", "0.95", "vireo_majority", "D4", "male"),
    ("3", 6, "D4", "0.6667", "vireo_majority", "D5", "male"),
    ("4", 5, "D7", "0.8", "vireo_majority", "D6", "female"),
    ("5", 0, "", "", "", "", ""),
    ("6", 4, "D5", "0.95", "vireo_majority", "D5", "unknown"),
]
GENOTYPED = ["0042", "D2", "D3", "D4", "D5", "D7"]
MATCHED = [("D2", "0"), ("0042", "1"), ("D4", "2"), ("D5", "3"), ("D3", "5"), ("D7", "6")]
FINAL = [("D2", "0"), ("0042", "1"), ("D4", "2"), ("D5", "3"), ("D6", "4"), ("D3", "5"), ("D5", "6")]
DEMUXAFY = {"0": "D2", "2": "D4", "3": "D3", "4": "D7", "6": "D5"}  # cluster 1 unmatched


def gpb(donor, cluster):
    """A made-up GPb_diff: the matched donor fits best; cluster 1 has a close second."""
    if (donor, cluster) in set(MATCHED):
        return "0.1"
    if cluster == "1" and donor == "D3":
        return "0.125"
    return "0.4"


def tsv(header, rows):
    return "\t".join(header) + "\n" + "".join("\t".join(str(c) for c in r) + "\n" for r in rows)


def troublet(assign):
    """clusters.tsv of a solve; assign maps a primary cluster to this solve's label."""
    header = ["barcode", "status", "assignment", "singlet_posterior", "doublet_posterior",
              "log_prob_singleton", "log_prob_doublet"] + ["cluster%d" % i for i in range(K)]
    rows = [[b, "singlet", assign(c), "1", "0", "-1", "-9"] + ["-5"] * K for b, c, *_ in SINGLETS]
    for b, status, label in OTHERS:
        parts = label.split("/")
        rows.append([b, status, "/".join(assign(p) for p in parts), "0.5", "0.9", "-9", "-1"] + ["-5"] * K)
    return tsv(header, rows)


def write_inputs(tmp_path, de_novo_map=TO_DE_NOVO, override=None):
    """The capture's input files. override, cluster -> True, False or "", adds the
    cluster map's by_elimination_override column, which a newer map writes."""
    files = {}

    def put(name, text):
        files[name] = tmp_path / name
        files[name].write_text(text, encoding="utf-8")

    put("known_genotypes.tsv", troublet(lambda c: c))
    # de novo: the same cells under other labels
    put("de_novo.tsv", troublet(lambda c: de_novo_map[c]))
    vireo = [[b, d, "0.99", "0.001", "50", best, best + ",D2", "-9"] for b, _, d, best, *_ in SINGLETS]
    vireo += [[b, "doublet", "0.01", "0.99", "40", "D2", "D2,D3", "9"] for b, *_ in OTHERS]
    put("donor_ids.tsv", tsv(["cell", "donor_id", "prob_max", "prob_doublet", "n_vars", "best_singlet",
                              "best_doublet", "doublet_logLikRatio"], vireo))
    cons_header = ["barcode", "cluster", "donor", "recovery_confidence", "label_confidence", "doublet_flag",
                   "sex_call", "cluster_sex", "sex_concordant", "denovo_known_agree", "status", "backbone",
                   "recovery_rule", "path_donor", "doublet_sig_vireo", "doublet_sig_vireo_ignored",
                   "doublet_sig_souporcell", "doublet_sig_sex", "donor_sex"]
    cons = []
    for b, c, vd, best, status, donor, rule in SINGLETS:
        path_donor = "D6" if rule == "by_elimination" else ("" if donor == "doublet" else donor)
        cons.append([b, c, donor, "1.0", "0.9", "False", "", "", "", "True", status, "", rule, path_donor,
                     "False", "False", "False", "False", "unknown"])
    for b, *_ in OTHERS:
        cons.append([b, "", "doublet", "0.5", "0.0", "True", "", "unknown", "", "", "doublet", "vireo_doublet",
                     "", "", "True", "False", "True", "False", "unknown"])
    put("hierarchical_consensus.tsv", tsv(cons_header, cons))
    map_header = ["cluster", "n_members", "recovery_donor", "recovery_label_confidence", "recovery_source",
                  "n_votes_donor", "n_votes", "gpb_label", "gpb_margin", "annotate_label", "cluster_sex",
                  "cluster_sex_resolved", "second_run_majority_cluster", "gpb_label_before_sex"]
    map_rows = [[c, n, d, conf, src, "", "", "", "", ann, sex, "", "", ""] for c, n, d, conf, src, ann, sex in MAP]
    if override is not None:
        map_header.append("by_elimination_override")
        for r in map_rows:
            r.append(override[r[0]])
    put("hierarchical_clusters.tsv", tsv(map_header, map_rows))
    put("matched.tsv", tsv(["known genotype"] + ["snp_cluster_" + c for _, c in MATCHED],
                           [[d] + [gpb(d, c) for _, c in MATCHED] for d, _ in MATCHED]))
    put("full.tsv", tsv(["known genotype"] + ["snp_cluster_%d" % i for i in range(K)],
                        [[d] + [gpb(d, str(i)) for i in range(K)] for d in GENOTYPED]))
    put("final.tsv", tsv(["SAMPLE_ID", "SNP_CLUSTER", "GPb_diff_score"],
                         [[d, c, "" if d == "D6" else gpb(d, c)] for d, c in FINAL]))
    delivered = []
    for b, c, *_ in SINGLETS:
        name = DEMUXAFY.get(c)
        delivered.append([c, DONOR_SAMPLE[name] if name else "doublet", b, "singlet" if name else "doublet"])
    delivered += [["doublet", "doublet", b, "doublet"] for b, *_ in OTHERS]
    put("sample_barcode_assignments.tsv", tsv(
        ["Souporcell_Cluster", "Souporcell_Individual_Assignment", "Barcode", "Souporcell_DropletType"], delivered))
    sheet = "sample_id,donor_id,capture_id\n" + "".join(
        "%s,%s,%s\n" % (s, d, CAPTURE) for d, s in DONOR_SAMPLE.items()) + "X01,D9,other\n"
    put("samples.csv", sheet)
    return files


def run(tmp_path, files, drop=(), k=K, name="clusters.demux.tsv"):
    solves = [("known_genotypes", files["known_genotypes.tsv"]),
              ("de_novo", None if "de_novo" in drop else files["de_novo.tsv"])]
    inputs = {
        "vireo": files["donor_ids.tsv"],
        "consensus": files["hierarchical_consensus.tsv"],
        "cluster_map": files["hierarchical_clusters.tsv"],
        "annotate_matched": files["matched.tsv"],
        "annotate_full": files["full.tsv"],
        "annotate_final": files["final.tsv"],
        "delivered": files["sample_barcode_assignments.tsv"],
        "samples": files["samples.csv"],
        "dictionary": qc_tables.DEFAULT_DICTIONARY,
    }
    for key in drop:
        if key in inputs:
            inputs[key] = None
    out = tmp_path / "out" / name
    log = io.StringIO()
    qc.run(CAPTURE, solves, k, inputs, out, log)
    return out, log.getvalue()


def table(path):
    lines = path.read_text(encoding="utf-8").split("\n")[:-1]
    header = lines[0].split("\t")
    rows = [dict(zip(header, line.split("\t"))) for line in lines[1:]]
    return {(r["solve"], r["cluster_id"]): r for r in rows}


def first(t, cluster):
    return t[("known_genotypes", cluster)]


def test_passes_the_table_check_and_reruns_byte_identical(tmp_path):
    files = write_inputs(tmp_path)
    a, _ = run(tmp_path, files)
    first_bytes = a.read_bytes()
    b, _ = run(tmp_path, files)
    assert b.read_bytes() == first_bytes
    assert qc_tables.check_table(a, "clusters.demux", qc_tables.load_dictionary()) == []
    t = table(a)
    assert len(t) == 2 * K
    assert {s for s, _ in t} == {"known_genotypes", "de_novo"}


def test_clean_cluster(tmp_path):
    r = first(table(run(tmp_path, write_inputs(tmp_path))[0]), "0")
    assert (r["n_singlets"], r["share_singlets_vireo_called"], r["vireo_best_donor_id"]) == ("10", "1", "D2")
    assert (r["share_singlets_vireo_best"], r["vireo_runner_up_donor_id"]) == ("1", "")
    for name in ("consensus", "annotate", "demuxafy"):
        assert r[name + "_donor_id"] == "D2"
        assert r["share_singlets_vireo_%s_name" % name] == "1"
    assert (r["consensus_name_source"], r["annotate_name_source"]) == ("vireo_majority", "match")
    assert (r["n_consensus_singlets"], r["n_recovered"], r["n_recovered_vireo_best_differs"]) == ("10", "0", "0")
    assert r["n_consensus_singlets_other_donor"] == "0"
    assert r["consensus_label_confidence"] == "0.95" and r["cluster_sex"] == "female"
    assert (r["demuxafy_individual_raw"], r["share_demuxafy_rows_individual_raw"]) == ("S02", "1")


def test_cluster_holding_two_donors(tmp_path):
    r = first(table(run(tmp_path, write_inputs(tmp_path))[0]), "1")
    assert r["share_singlets_vireo_called"] == "0.5"
    assert (r["vireo_best_donor_id"], r["share_singlets_vireo_best"]) == ("0042", "0.6")
    assert (r["vireo_runner_up_donor_id"], r["share_singlets_vireo_runner_up"]) == ("D3", "0.4")
    assert (r["consensus_donor_id"], r["share_singlets_vireo_consensus_name"]) == ("0042", "0.6")
    assert (r["n_consensus_singlets"], r["n_recovered"], r["n_recovered_vireo_best_differs"]) == ("5", "5", "2")
    # two confident vireo singlets of D3 keep vireo's donor in the consensus
    assert r["n_consensus_singlets_other_donor"] == "2"
    assert (r["demuxafy_donor_id"], r["demuxafy_name_status"]) == ("", "written_doublet")
    assert (r["demuxafy_individual_raw"], r["share_demuxafy_rows_individual_raw"]) == ("doublet", "1")
    assert r["share_singlets_vireo_demuxafy_name"] == ""
    assert (r["gpb_diff_annotate"], r["gpb_diff_margin"]) == ("0.1", "0.025")


def test_donor_split_over_two_clusters(tmp_path):
    t = table(run(tmp_path, write_inputs(tmp_path))[0])
    for c in ("2", "3"):
        assert first(t, c)["vireo_best_donor_id"] == "D4"
        assert first(t, c)["n_clusters_same_vireo_best"] == "2"
    assert first(t, "0")["n_clusters_same_vireo_best"] == "1"
    # in the de novo solve the two halves are one cluster
    assert t[("de_novo", "0")]["n_singlets"] == "14"
    assert t[("de_novo", "0")]["n_clusters_same_vireo_best"] == "1"


def test_cluster_with_three_different_names(tmp_path):
    r = first(table(run(tmp_path, write_inputs(tmp_path))[0]), "3")
    names = (r["consensus_donor_id"], r["annotate_donor_id"], r["demuxafy_donor_id"])
    assert names == ("D4", "D5", "D3")
    purity = (r["share_singlets_vireo_consensus_name"], r["share_singlets_vireo_annotate_name"],
              r["share_singlets_vireo_demuxafy_name"])
    assert purity == ("1", "0", "0")
    # pure by vireo's best donor, and a third of its singlets are vireo doublets
    assert r["share_singlets_vireo_doublet"] == "0.333333"


def test_by_elimination_cluster_takes_the_donor_its_cells_get(tmp_path):
    r = first(table(run(tmp_path, write_inputs(tmp_path))[0]), "4")
    assert (r["consensus_donor_id"], r["consensus_name_source"]) == ("D6", "by_elimination")
    assert (r["consensus_map_donor_id"], r["consensus_map_name_source"]) == ("D7", "vireo_majority")
    assert r["consensus_label_confidence"] == "0.8"
    assert (r["annotate_donor_id"], r["annotate_name_source"], r["gpb_diff_annotate"]) == ("D6", "by_elimination", "")
    assert r["share_singlets_vireo_consensus_name"] == "0"
    assert (r["n_recovered"], r["n_recovered_vireo_best_differs"]) == ("5", "5")
    assert (r["vireo_best_donor_id"], r["share_singlets_vireo_best"]) == ("D7", "0.8")
    # every troublet singlet takes the by-elimination donor, confident vireo calls too
    assert (r["n_consensus_singlets"], r["n_consensus_singlets_other_donor"]) == ("0", "0")
    assert r["demuxafy_donor_id"] == "D7"


def test_by_elimination_from_the_map_when_cells_lack_the_rule(tmp_path):
    files = write_inputs(tmp_path)
    path = files["hierarchical_consensus.tsv"]
    lines = path.read_text().split("\n")
    path.write_text("\n".join("\t".join(line.split("\t")[:11]) for line in lines))  # an older consensus
    r = first(table(run(tmp_path, files)[0]), "4")
    assert (r["consensus_donor_id"], r["consensus_name_source"]) == ("D6", "by_elimination")
    assert first(table(run(tmp_path, files)[0]), "0")["consensus_donor_id"] == "D2"


OVERRIDE = {"0": "False", "1": "False", "2": "False", "3": "False", "4": "True", "5": "", "6": "False"}


def test_by_elimination_read_from_the_cells_before_the_matrix(tmp_path):
    # The consensus reads the GPb_diff matrix through pandas, so an all-numeric donor
    # set loses its leading zeroes there and an annotated cluster can go down the
    # by-elimination path although its donor has genotypes. The cells record it.
    files = write_inputs(tmp_path)
    path = files["hierarchical_consensus.tsv"]
    lines = path.read_text().split("\n")
    out = [lines[0]]
    for line in lines[1:]:
        f = line.split("\t")
        if len(f) > 13 and f[1] == "1":
            f[2], f[10], f[12], f[13] = "0042", "recovered", "by_elimination", "0042"
        out.append("\t".join(f))
    path.write_text("\n".join(out))
    out_path, log = run(tmp_path, files)
    r = first(table(out_path), "1")
    assert (r["consensus_donor_id"], r["consensus_name_source"]) == ("0042", "by_elimination")
    assert (r["consensus_map_donor_id"], r["consensus_map_name_source"]) == ("0042", "vireo_majority")
    assert "cluster 1: by-elimination donor differs between sources" in log


def test_by_elimination_from_the_map_column_when_present(tmp_path):
    without = table(run(tmp_path, write_inputs(tmp_path))[0])
    other = tmp_path / "with_column"
    other.mkdir()
    out, log = run(other, write_inputs(other, override=OVERRIDE))
    assert table(out) == without
    assert "differs between sources" not in log
    # the cells come first: a column that disagrees with them is logged, not written
    third = tmp_path / "column_disagrees"
    third.mkdir()
    out, log = run(third, write_inputs(third, override=dict(OVERRIDE, **{"6": "True"})))
    r = first(table(out), "6")
    assert (r["consensus_donor_id"], r["consensus_name_source"]) == ("D5", "vireo_majority")
    assert "cluster 6: by-elimination donor differs between sources" in log
    # without the cells' recovery_rule (an older consensus beside a newer map) the column is read
    files = write_inputs(third, override=dict(OVERRIDE, **{"6": "True"}))
    path = files["hierarchical_consensus.tsv"]
    path.write_text("\n".join("\t".join(line.split("\t")[:11]) for line in path.read_text().split("\n")))
    r = first(table(run(third, files)[0]), "6")
    assert (r["consensus_donor_id"], r["consensus_name_source"]) == ("D5", "by_elimination")


def test_empty_requested_cluster_has_a_row(tmp_path):
    r = first(table(run(tmp_path, write_inputs(tmp_path))[0]), "5")
    assert (r["n_singlets"], r["n_doublets"], r["n_unassigned"]) == ("0", "1", "0")
    for col in ("share_singlets_vireo_called", "share_singlets_vireo_best", "vireo_best_donor_id",
                "share_singlets_other_solve_majority", "share_singlets_vireo_annotate_name"):
        assert r[col] == ""
    assert (r["vireo_status"], r["other_solve_status"]) == ("no_singlets", "no_singlets")
    assert (r["consensus_name_status"], r["n_recovered"]) == ("no_name", "0")
    assert (r["annotate_donor_id"], r["annotate_name_status"]) == ("D3", "ok")
    assert (r["demuxafy_name_status"], r["demuxafy_individual_raw"]) == ("no_rows", "")
    assert r["n_consensus_singlets_other_donor"] == ""


def test_pair_labels_in_either_order(tmp_path):
    t = table(run(tmp_path, write_inputs(tmp_path))[0])
    doublets = {c: first(t, c)["n_doublets"] for c in "0123456"}
    unassigned = {c: first(t, c)["n_unassigned"] for c in "0123456"}
    assert doublets == {"0": "3", "1": "2", "2": "0", "3": "0", "4": "0", "5": "1", "6": "0"}
    assert unassigned == {"0": "0", "1": "1", "2": "2", "3": "2", "4": "0", "5": "0", "6": "0"}


def test_annotate_drop_out_rename(tmp_path):
    r = first(table(run(tmp_path, write_inputs(tmp_path))[0]), "6")
    assert (r["annotate_donor_id"], r["annotate_name_source"]) == ("D5", "replaced")
    assert r["gpb_diff_annotate"] == "0.4"


def test_de_novo_rows_carry_no_first_solve_name(tmp_path):
    t = table(run(tmp_path, write_inputs(tmp_path))[0])
    name_cols = [c for c in next(iter(t.values())) if c.startswith(("consensus_", "annotate_", "demuxafy_"))
                 or c in ("gpb_diff_annotate", "gpb_diff_margin", "cluster_sex", "n_consensus_singlets",
                          "n_recovered", "n_recovered_vireo_best_differs")
                 or c.endswith("_name")]
    for (solve, _), r in t.items():
        if solve != "de_novo":
            continue
        for col in name_cols:
            assert r[col] == ("not_applicable" if col.endswith("_status") else ""), col
    r = t[("de_novo", "5")]  # cluster 1's cells
    assert (r["vireo_best_donor_id"], r["share_singlets_vireo_best"]) == ("0042", "0.6")
    assert (r["other_solve_majority_cluster_id"], r["share_singlets_other_solve_majority"]) == ("1", "1")
    assert first(t, "1")["other_solve_majority_cluster_id"] == "5"


def test_permuting_the_de_novo_labels_moves_only_the_ids(tmp_path):
    files = write_inputs(tmp_path)
    before = table(run(tmp_path, files)[0])
    perm = {"0": "6", "1": "0", "2": "1", "3": "2", "4": "3", "5": "4", "6": "5"}
    after_dir = tmp_path / "permuted"
    after_dir.mkdir()
    files2 = write_inputs(after_dir, {c: perm[d] for c, d in TO_DE_NOVO.items()})
    after = table(run(after_dir, files2)[0])
    for c in "0123456":
        b, a = first(before, c), first(after, c)
        for col in b:
            if col == "other_solve_majority_cluster_id":
                assert a[col] == (perm[b[col]] if b[col] else ""), c
            else:
                assert a[col] == b[col], (c, col)
    for d, p in perm.items():
        b, a = before[("de_novo", d)], after[("de_novo", p)]
        for col in b:
            if col != "cluster_id":
                assert a[col] == b[col], (d, col)
        for col in b:
            if col.startswith(("consensus_", "annotate_", "demuxafy_")) and not col.endswith("_status"):
                assert a[col] == "", (p, col)


def test_missing_second_solve_keeps_its_rows(tmp_path):
    out, log = run(tmp_path, write_inputs(tmp_path), drop=("de_novo",))
    t = table(out)
    assert qc_tables.check_table(out, "clusters.demux", qc_tables.load_dictionary()) == []
    for c in "0123456":
        r = t[("de_novo", c)]
        assert (r["solve_status"], r["n_singlets"], r["vireo_status"]) == ("unavailable_in_source_run", "", "unavailable_in_source_run")
        assert first(t, c)["other_solve_status"] == "unavailable_in_source_run"
        assert first(t, c)["other_solve_majority_cluster_id"] == ""
    assert first(t, "1")["consensus_donor_id"] == "0042"
    assert "de_novo: no clusters.tsv" in log


def test_no_cluster_map_when_run_outside_the_workflow(tmp_path):
    # Snakemake rebuilds a missing map first; a direct run on an older run's files has none.
    out, _ = run(tmp_path, write_inputs(tmp_path), drop=("cluster_map",))
    t = table(out)
    r = first(t, "1")
    assert r["consensus_name_status"] == "no_cluster_map"
    assert (r["consensus_donor_id"], r["consensus_map_donor_id"], r["share_singlets_vireo_consensus_name"]) == ("", "", "")
    assert (r["n_consensus_singlets"], r["n_recovered"]) == ("5", "5")
    assert (r["annotate_name_status"], r["demuxafy_name_status"]) == ("ok", "written_doublet")
    assert r["n_consensus_singlets_other_donor"] == ""


def test_other_missing_inputs_give_statuses(tmp_path):
    files = write_inputs(tmp_path)
    t = table(run(tmp_path, files, drop=("consensus", "annotate_full", "vireo", "delivered"))[0])
    r = first(t, "0")
    assert (r["consensus_name_status"], r["annotate_name_status"]) == ("unavailable_in_source_run",) * 2
    assert (r["vireo_status"], r["demuxafy_name_status"]) == ("unavailable_in_source_run",) * 2
    assert (r["n_singlets"], r["n_recovered"], r["vireo_best_donor_id"]) == ("10", "", "")
    # a 0-byte input reads as missing
    files["final.tsv"].write_text("")
    r = first(table(run(tmp_path, files)[0]), "0")
    assert (r["annotate_name_status"], r["annotate_donor_id"]) == ("unavailable_in_source_run", "")


def test_demuxafy_without_souporcell_or_with_two_names(tmp_path):
    files = write_inputs(tmp_path)
    path = files["sample_barcode_assignments.tsv"]
    text = path.read_text()
    path.write_text(text.replace("Souporcell_Cluster", "Vireo_Cluster", 1))
    assert first(table(run(tmp_path, files)[0]), "0")["demuxafy_name_status"] == "method_disabled"
    path.write_text(text + "0\tS05\textra-1\tsinglet\n")
    r = first(table(run(tmp_path, files)[0]), "0")
    assert (r["demuxafy_donor_id"], r["demuxafy_name_status"]) == ("", "ambiguous")
    assert (r["demuxafy_individual_raw"], r["share_demuxafy_rows_individual_raw"]) == ("S02", "0.909091")


def test_demuxafy_words_for_a_cluster_are_kept_raw(tmp_path):
    # vireo's word unassigned can hold pct_agreement of a cluster's rows: Demuxafy
    # then delivers them as souporcell singlets of individual unassigned
    files = write_inputs(tmp_path)
    path = files["sample_barcode_assignments.tsv"]
    lines = path.read_text().split("\n")
    for i, line in enumerate(lines):
        f = line.split("\t")
        if f[0] == "6":
            lines[i] = "\t".join(["6", "unassigned", f[2], "singlet"])
        elif f[0] == "2":
            lines[i] = "\t".join(["2", "X01", f[2], "singlet"])  # a sample of another capture
    path.write_text("\n".join(lines))
    t = table(run(tmp_path, files)[0])
    r = first(t, "6")
    assert (r["demuxafy_name_status"], r["demuxafy_individual_raw"], r["demuxafy_donor_id"]) == (
        "written_unassigned", "unassigned", "")
    assert r["share_singlets_vireo_demuxafy_name"] == ""
    r = first(t, "2")
    assert (r["demuxafy_name_status"], r["demuxafy_individual_raw"]) == ("unmapped", "X01")


def test_k_from_the_sheet_and_the_cluster_columns_both_give_rows(tmp_path):
    out, log = run(tmp_path, write_inputs(tmp_path), k=8)
    t = table(out)
    r = first(t, "7")
    assert (r["n_singlets"], r["n_doublets"], r["vireo_status"]) == ("0", "0", "no_singlets")
    assert len(t) == 16
    assert "k is 8 from the sample sheet" in log


def test_ids_keep_their_leading_zeroes(tmp_path):
    out, _ = run(tmp_path, write_inputs(tmp_path))
    text = out.read_text()
    assert "\n0007\tsouporcell\tknown_genotypes\t1\t" in text
    assert first(table(out), "1")["consensus_donor_id"] == "0042"
