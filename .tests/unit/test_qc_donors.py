"""Tests of workflow/scripts/qc_donors.py on a made-up capture of six roster donors.

Roster (sheet rows of capture 0007):
  D01   present everywhere: in the panel, called by vireo, consensus singlets,
        delivered singlets, one cluster under every name
  D02   leads two clusters (1 and 2), both under its consensus name
  0042  an id with leading zeroes, sample label 007
  D04   no genotype column: not in the panel, nothing from vireo, every cell
        recovered by elimination under cluster 4, no delivered singlet
  D05   an older sheet's donor under two sample labels, S05 and S05b
  D06   60 vireo calls and no cluster under its consensus name
Not on the roster:
  D07   a sample column of the panel only
  D08   named only by the call sets (vireo and the consensus)

The last test reads a clusters table that qc_clusters itself writes, on the
made-up capture of test_qc_clusters.py.
"""
import gzip
import io

import pytest
import test_qc_clusters as clusters_case
from conftest import load_script

import qc_tables

qc = load_script("qc_donors")
qc_clusters = load_script("qc_clusters")

CAPTURE = "0007"
SHEET = [("S01", "D01"), ("S02", "D02"), ("007", "0042"), ("S04", "D04"), ("S05", "D05"),
         ("S05b", "D05"), ("S06", "D06")]
PANEL = ["D01", "D02", "0042", "D05", "D06", "D07"]

# (n, vireo donor_id, vireo best_singlet, consensus status, consensus donor, path_donor,
#  delivered assignment, delivered status)
CELLS = [
    (10, "D01", "D01", "singlet", "D01", "D01", "S01", "singlet"),
    (1, "D01", "D01", "low_conf", "D01", "D01", "S01", "singlet"),
    (1, "D01", "D01", "low_conf", "D01", "D01", "NA", "unassigned"),
    (1, "doublet", "D01", "doublet", "doublet", "", "NA", "doublet"),
    (1, "D01", "D01", "doublet", "doublet", "D01", "NA", "doublet"),  # troublet's doublet
    (8, "D02", "D02", "singlet", "D02", "D02", "S02", "singlet"),
    (4, "unassigned", "D02", "recovered", "D02", "D02", "NA", "unassigned"),
    (5, "0042", "0042", "singlet", "0042", "0042", "007", "singlet"),
    (6, "unassigned", "D06", "recovered", "D04", "D04", "NA", "doublet"),  # by elimination
    (1, "unassigned", "D06", "low_cell", "D04", "D04", "NA", "doublet"),
    (4, "D05", "D05", "singlet", "D05", "D05", "S05", "singlet"),
    (3, "D05", "D05", "singlet", "D05", "D05", "S05b", "singlet"),
    (30, "D06", "D06", "singlet", "D06", "D06", "S06", "singlet"),
    (28, "D06", "D06", "singlet", "D06", "D06", "NA", "doublet"),
    (2, "D06", "D06", "unassigned", "", "D06", "NA", "unassigned"),
    (3, "D08", "D08", "singlet", "D08", "D08", "NA", "unassigned"),
    (2, "unassigned", "D01", "unassigned", "", "", "NA", "unassigned"),
]

# clusters.demux rows of the known_genotypes solve: cluster, n_singlets, consensus,
# annotate, Demuxafy and vireo-best names ("" for none), and Demuxafy's status
# where it gives no name
CLUSTERS = [
    ("0", 100, "D01", "D01", "D01", "D01", ""),
    ("1", 80, "D02", "D02", "D02", "D02", ""),
    ("2", 40, "D02", "D06", "", "D02", "written_doublet"),
    ("3", 50, "0042", "0042", "0042", "0042", ""),
    ("4", 30, "D04", "D04", "", "D06", "written_unassigned"),
    ("5", 70, "D05", "D05", "D05", "D05", ""),
]


def tsv(header, rows):
    return "\t".join(header) + "\n" + "".join("\t".join(str(c) for c in r) + "\n" for r in rows)


def barcodes():
    out = []
    for i, cell in enumerate(CELLS):
        out.extend(("b%02d_%02d-1" % (i, j),) + cell[1:] for j in range(cell[0]))
    return out


def clusters_table(path, consensus_status="ok"):
    """A clusters.demux.tsv written through qc_tables, with a de novo solve that
    must not be counted (its cluster 0 is led by D06)."""
    dictionary = qc_tables.load_dictionary()
    header = qc_tables.table_spec(dictionary, "clusters.demux")[0]
    rows = []
    for cluster, n, cons, ann, dmx, best, dmx_status in CLUSTERS:
        row = dict.fromkeys(header)
        row.update(capture_id=CAPTURE, demux_method="souporcell", solve="known_genotypes",
                   cluster_id=cluster, n_singlets=n, n_doublets=0, n_unassigned=0, solve_status="ok",
                   vireo_best_donor_id=best or None, vireo_status="ok",
                   consensus_donor_id=(cons or None) if consensus_status == "ok" else None,
                   consensus_name_status=consensus_status if cons or consensus_status != "ok" else "no_name",
                   annotate_donor_id=ann or None, annotate_name_status="ok",
                   demuxafy_donor_id=dmx or None, demuxafy_name_status=dmx_status or "ok",
                   other_solve_status="ok")
        rows.append(row)
    for cluster in "012345":
        row = dict.fromkeys(header)
        row.update(capture_id=CAPTURE, demux_method="souporcell", solve="de_novo", cluster_id=cluster,
                   n_singlets=10, n_doublets=0, n_unassigned=0, solve_status="ok",
                   vireo_best_donor_id="D06", vireo_status="ok", consensus_name_status="not_applicable",
                   annotate_name_status="not_applicable", demuxafy_name_status="not_applicable",
                   other_solve_status="ok")
        rows.append(row)
    qc_tables.write_table(path, "clusters.demux", rows, dictionary=dictionary)


def write_inputs(tmp_path, sheet=SHEET, path_columns=True, panel_gzip=True, cluster_map=True):
    files = {}

    def put(name, text):
        files[name] = tmp_path / name
        files[name].write_text(text, encoding="utf-8")

    put("samples.csv", "sample_id,donor_id,capture_id,tissue_id\n"
        + "".join("%s,%s,%s,x\n" % (s, d, CAPTURE) for s, d in sheet)
        + "X01,D09,other,x\nX02,D01,other,x\n")
    vcf = ("##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
           + "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + PANEL)
           + "\nchr1\t100\t.\tA\tG\t.\tPASS\t.\tGT" + "\t0/1" * len(PANEL) + "\n")
    files["panel"] = tmp_path / ("informative.vcf.gz" if panel_gzip else "informative.vcf")
    if panel_gzip:
        with gzip.open(str(files["panel"]), "wt") as fh:
            fh.write(vcf)
    else:
        files["panel"].write_text(vcf)
    cells = barcodes()
    put("donor_ids.tsv", tsv(["cell", "donor_id", "prob_max", "prob_doublet", "n_vars", "best_singlet",
                              "best_doublet", "doublet_logLikRatio"],
                             [[b, vd, "0.99", "0.01", "40", best, best + ",D02", "-3"]
                              for b, vd, best, *_ in cells]))
    head = ["barcode", "cluster", "donor", "recovery_confidence", "label_confidence", "doublet_flag",
            "sex_call", "cluster_sex", "sex_concordant", "denovo_known_agree", "status"]
    rows = [[b, "0", donor, "", "0.9", "False", "", "unknown", "", "", status]
            for b, _, _, status, donor, *_ in cells]
    if path_columns:
        head += ["backbone", "recovery_rule", "path_donor"]
        rows = [r + ["vireo", "", path] for r, (_, _, _, _, _, path, *_) in zip(rows, cells)]
    put("hierarchical_consensus.tsv", tsv(head, rows))
    put("cell_assignment.tsv", tsv(["barcode", "assignment", "status"],
                                   [[b, label, status] for b, *_, label, status in cells]))
    files["clusters"] = tmp_path / "clusters.demux.tsv"
    clusters_table(files["clusters"], "ok" if cluster_map else "no_cluster_map")
    return files


def run(tmp_path, files, drop=(), name="donors.demux.tsv", solve="known_genotypes"):
    inputs = {k: files[k] for k in ("panel", "clusters")}
    inputs.update(samples=files["samples.csv"], vireo=files["donor_ids.tsv"],
                  consensus=files["hierarchical_consensus.tsv"], delivered=files["cell_assignment.tsv"],
                  dictionary=qc_tables.DEFAULT_DICTIONARY)
    for key in drop:
        inputs[key] = None
    out = tmp_path / "out" / name
    log = io.StringIO()
    qc.run(CAPTURE, inputs, solve, out, log)
    return out, log.getvalue()


def table(path):
    lines = path.read_text(encoding="utf-8").split("\n")[:-1]
    header = lines[0].split("\t")
    return {r["donor_id"]: r for r in (dict(zip(header, line.split("\t"))) for line in lines[1:])}


def pick(row, *columns):
    return tuple(row[c] for c in columns)


@pytest.fixture
def donors(tmp_path):
    return table(run(tmp_path, write_inputs(tmp_path))[0])


def test_passes_the_table_check_and_reruns_byte_identical(tmp_path):
    files = write_inputs(tmp_path)
    a, _ = run(tmp_path, files)
    first = a.read_bytes()
    b, _ = run(tmp_path, files)
    assert b.read_bytes() == first
    assert qc_tables.check_table(a, "donors.demux", qc_tables.load_dictionary()) == []
    assert sorted(table(a)) == ["0042", "D01", "D02", "D04", "D05", "D06", "D07", "D08"]


def test_roster_donor_present_everywhere(donors):
    r = donors["D01"]
    assert pick(r, "in_roster", "n_samples_of_donor", "in_panel", "panel_status") == ("true", "1", "true", "ok")
    assert pick(r, "n_singlets_vireo", "n_best_vireo", "vireo_calls_status") == ("13", "16", "ok")
    # low_conf twice and a doublet whose path chose D01; vireo's own doublet call has no path donor
    assert pick(r, "n_singlets_consensus", "n_recovered_consensus", "n_other_consensus") == ("10", "0", "3")
    assert r["share_singlets_consensus"] == "%.6g" % (10 / 91)
    assert pick(r, "n_singlets_delivered", "delivered_calls_status") == ("11", "ok")
    names = ("n_clusters_consensus_name", "n_clusters_annotate_name", "n_clusters_demuxafy_name",
             "n_clusters_vireo_best", "n_singlets_clusters_consensus_name")
    assert pick(r, *names) == ("1", "1", "1", "1", "100")
    for status in ("consensus_calls_status", "clusters_consensus_name_status", "clusters_annotate_name_status",
                   "clusters_demuxafy_name_status", "clusters_vireo_best_status"):
        assert r[status] == "ok", status


def test_roster_donor_without_genotype_column(donors):
    r = donors["D04"]
    assert pick(r, "in_roster", "in_panel") == ("true", "false")
    assert pick(r, "n_singlets_vireo", "n_best_vireo") == ("0", "0")
    assert pick(r, "n_singlets_consensus", "n_recovered_consensus", "n_other_consensus") == ("0", "6", "1")
    assert pick(r, "share_singlets_consensus", "n_singlets_delivered") == ("0", "0")
    # named by elimination: the consensus and annotate.py name its cluster, Demuxafy and vireo do not
    assert pick(r, "n_clusters_consensus_name", "n_clusters_annotate_name", "n_clusters_demuxafy_name",
                "n_clusters_vireo_best", "n_singlets_clusters_consensus_name") == ("1", "1", "0", "0", "30")


def test_donor_with_calls_and_no_cluster_under_its_name(donors):
    r = donors["D06"]
    assert pick(r, "n_singlets_vireo", "n_singlets_consensus", "n_other_consensus") == ("60", "58", "2")
    # vireo's best donor for the cells of D04's cluster: D06 leads it, the name is D04's
    assert pick(r, "n_best_vireo", "n_clusters_vireo_best") == ("67", "1")
    assert pick(r, "n_clusters_consensus_name", "n_clusters_demuxafy_name", "n_singlets_clusters_consensus_name") \
        == ("0", "0", "0")
    assert r["n_clusters_annotate_name"] == "1"
    assert r["n_singlets_delivered"] == "30"


def test_donor_leading_two_clusters(donors):
    r = donors["D02"]
    assert pick(r, "n_clusters_consensus_name", "n_clusters_vireo_best", "n_clusters_annotate_name",
                "n_clusters_demuxafy_name", "n_singlets_clusters_consensus_name") == ("2", "2", "1", "1", "120")
    assert pick(r, "n_singlets_consensus", "n_recovered_consensus", "n_singlets_delivered") == ("8", "4", "8")


def test_panel_donor_not_on_the_roster(donors):
    r = donors["D07"]
    assert pick(r, "in_roster", "n_samples_of_donor", "in_panel") == ("false", "0", "true")
    for col in ("n_singlets_vireo", "n_best_vireo", "n_singlets_consensus", "n_recovered_consensus",
                "n_other_consensus", "n_singlets_delivered", "n_clusters_consensus_name", "n_clusters_vireo_best"):
        assert r[col] == "0", col


def test_donor_only_a_call_set_names(tmp_path):
    out, log = run(tmp_path, write_inputs(tmp_path))
    r = table(out)["D08"]
    assert pick(r, "in_roster", "in_panel", "n_samples_of_donor") == ("false", "false", "0")
    assert pick(r, "n_singlets_vireo", "n_singlets_consensus", "n_singlets_delivered") == ("3", "3", "0")
    assert pick(r, "delivered_calls_status", "n_clusters_consensus_name") == ("ok", "0")
    assert "donor D08 is not on the roster; named by vireo, consensus" in log
    assert "donor D07 is not on the roster; named by panel" in log


def test_donor_under_two_sample_labels(tmp_path):
    out, log = run(tmp_path, write_inputs(tmp_path))
    r = table(out)["D05"]
    assert pick(r, "n_samples_of_donor", "n_singlets_delivered", "delivered_calls_status") == ("2", "7", "ok")
    assert pick(r, "n_singlets_vireo", "n_singlets_consensus", "n_clusters_consensus_name") == ("7", "7", "1")
    assert "donor D05 has 2 rows in this capture" in log


def test_sample_label_under_two_donors_leaves_the_delivered_count_open(tmp_path):
    files = write_inputs(tmp_path, sheet=SHEET + [("S06", "D09")])
    out, _ = run(tmp_path, files)
    t = table(out)
    assert qc_tables.check_table(out, "donors.demux", qc_tables.load_dictionary()) == []
    for d in ("D06", "D09"):
        assert pick(t[d], "n_singlets_delivered", "delivered_calls_status") == ("", "sample_in_several_sheet_rows")
    assert pick(t["D09"], "in_roster", "in_panel", "n_singlets_vireo") == ("true", "false", "0")
    assert pick(t["D01"], "n_singlets_delivered", "delivered_calls_status") == ("11", "ok")


def test_delivered_label_the_sheet_does_not_list(tmp_path):
    # a stale roster: the delivered file names a sample that no sheet row lists
    files = write_inputs(tmp_path)
    with open(str(files["cell_assignment.tsv"]), "a") as fh:
        fh.write("extra-1\tS08\tsinglet\n")
    out, log = run(tmp_path, files)
    t = table(out)
    assert qc_tables.check_table(out, "donors.demux", qc_tables.load_dictionary()) == []
    for d in ("D07", "D08"):
        assert pick(t[d], "n_singlets_delivered", "delivered_calls_status") == ("", "sample_not_in_sheet")
    # the label may be a roster donor's too, so its count is a lower bound
    assert pick(t["D01"], "n_singlets_delivered", "delivered_calls_status") == \
        ("11", "lower_bound_sample_not_in_sheet")
    assert "1 singlets carry sample label 'S08', which no sheet row of the capture lists" in log


def test_sheet_renamed_after_the_run_gives_roster_donors_a_lower_bound(tmp_path):
    # D06's sample was relabelled in the sheet after the run, so its 30 delivered
    # singlets carry a label no sheet row lists; its count is 0 and not firm
    sheet = [row if row[1] != "D06" else ("S06_new", "D06") for row in SHEET]
    out, log = run(tmp_path, write_inputs(tmp_path, sheet=sheet))
    t = table(out)
    assert qc_tables.check_table(out, "donors.demux", qc_tables.load_dictionary()) == []
    assert pick(t["D06"], "n_singlets_delivered", "delivered_calls_status") == \
        ("0", "lower_bound_sample_not_in_sheet")
    for d in ("D01", "D04", "0042"):
        assert t[d]["delivered_calls_status"] == "lower_bound_sample_not_in_sheet", d
    assert t["D01"]["n_singlets_delivered"] == "11"
    assert pick(t["D08"], "n_singlets_delivered", "delivered_calls_status") == ("", "sample_not_in_sheet")
    assert "30 singlets in all carry a label no sheet row lists" in log


def test_a_donor_written_as_na_names_no_donor(tmp_path):
    # vireo and the consensus write NA for a donor: no row, a status, and the rule goes on
    files = write_inputs(tmp_path)
    with open(str(files["donor_ids.tsv"]), "a") as fh:
        fh.write("na1-1\tNA\t0.99\t0.01\t40\tNA\tNA,D02\t-3\n")
    with open(str(files["hierarchical_consensus.tsv"]), "a") as fh:
        fh.write("na1-1\t0\tNA\t\t0.9\tFalse\t\tunknown\t\t\tsinglet\tvireo\t\tNA\n")
    out, log = run(tmp_path, files)
    t = table(out)
    assert qc_tables.check_table(out, "donors.demux", qc_tables.load_dictionary()) == []
    assert "NA" not in t
    for r in t.values():
        assert pick(r, "vireo_calls_status", "consensus_calls_status") == ("donor_written_as_na", "donor_written_as_na")
    assert pick(t["D01"], "n_singlets_vireo", "n_best_vireo", "n_singlets_consensus") == ("13", "16", "10")
    # the NA singlet stays in the capture's consensus singlets
    assert t["D01"]["share_singlets_consensus"] == "%.6g" % (10 / 92)
    assert "vireo: 1 barcodes carry a missing-value word" in log
    assert "consensus: 1 barcodes carry a missing-value word" in log


def test_capture_without_consensus_singlets(tmp_path):
    files = write_inputs(tmp_path)
    text = files["hierarchical_consensus.tsv"].read_text().split("\n")
    kept = [text[0]] + [line for line in text[1:] if line and "\tsinglet\t" not in line]
    files["hierarchical_consensus.tsv"].write_text("\n".join(kept) + "\n")
    out, _ = run(tmp_path, files)
    t = table(out)
    assert qc_tables.check_table(out, "donors.demux", qc_tables.load_dictionary()) == []
    for r in t.values():
        assert pick(r, "share_singlets_consensus", "consensus_calls_status") == ("", "no_singlets")
    assert pick(t["D01"], "n_singlets_consensus", "n_other_consensus") == ("0", "3")
    assert t["D04"]["n_recovered_consensus"] == "6"


def test_missing_vireo_file(tmp_path):
    out, log = run(tmp_path, write_inputs(tmp_path), drop=("vireo",))
    t = table(out)
    assert qc_tables.check_table(out, "donors.demux", qc_tables.load_dictionary()) == []
    for r in t.values():
        assert pick(r, "n_singlets_vireo", "n_best_vireo", "vireo_calls_status") == ("", "", "unavailable_in_source_run")
    assert t["D01"]["n_singlets_consensus"] == "10"
    assert "D08" in t  # the consensus still names it
    assert "vireo missing or unreadable" in log


def test_consensus_without_path_columns(tmp_path):
    out, _ = run(tmp_path, write_inputs(tmp_path, path_columns=False))
    t = table(out)
    assert qc_tables.check_table(out, "donors.demux", qc_tables.load_dictionary()) == []
    for r in t.values():
        assert pick(r, "n_other_consensus", "consensus_calls_status") == ("", "no_path_columns")
    assert pick(t["D01"], "n_singlets_consensus", "n_recovered_consensus") == ("10", "0")
    assert pick(t["D04"], "n_recovered_consensus", "share_singlets_consensus") == ("6", "0")


def test_missing_consensus_and_delivered(tmp_path):
    out, _ = run(tmp_path, write_inputs(tmp_path), drop=("consensus", "delivered"))
    r = table(out)["D01"]
    assert pick(r, "n_singlets_consensus", "share_singlets_consensus", "consensus_calls_status") == \
        ("", "", "unavailable_in_source_run")
    assert pick(r, "n_singlets_delivered", "delivered_calls_status") == ("", "unavailable_in_source_run")
    assert r["n_singlets_vireo"] == "13"


def test_missing_clusters_table(tmp_path):
    out, log = run(tmp_path, write_inputs(tmp_path), drop=("clusters",))
    t = table(out)
    assert qc_tables.check_table(out, "donors.demux", qc_tables.load_dictionary()) == []
    assert sorted(t) == ["0042", "D01", "D02", "D04", "D05", "D06", "D07", "D08"]
    for r in t.values():
        for col in ("n_clusters_consensus_name", "n_singlets_clusters_consensus_name", "n_clusters_annotate_name",
                    "n_clusters_demuxafy_name", "n_clusters_vireo_best"):
            assert r[col] == "", col
        for status in ("clusters_consensus_name_status", "clusters_annotate_name_status",
                       "clusters_demuxafy_name_status", "clusters_vireo_best_status"):
            assert r[status] == "unavailable_in_source_run", status
    assert "clusters.demux.tsv missing" in log


def test_clusters_table_of_a_run_without_cluster_map(tmp_path):
    out, _ = run(tmp_path, write_inputs(tmp_path, cluster_map=False))
    r = table(out)["D02"]
    assert pick(r, "n_clusters_consensus_name", "n_singlets_clusters_consensus_name",
                "clusters_consensus_name_status") == ("", "", "no_cluster_map")
    assert pick(r, "n_clusters_vireo_best", "clusters_vireo_best_status") == ("2", "ok")


def test_a_solve_absent_from_the_clusters_table(tmp_path):
    out, log = run(tmp_path, write_inputs(tmp_path), solve="no_such_solve")
    r = table(out)["D01"]
    assert pick(r, "n_clusters_vireo_best", "clusters_vireo_best_status") == ("", "unavailable_in_source_run")
    assert "has no row of solve no_such_solve" in log


def test_panel_as_plain_text_or_missing(tmp_path):
    plain = tmp_path / "plain"
    plain.mkdir()
    assert table(run(plain, write_inputs(plain, panel_gzip=False))[0])["D04"]["in_panel"] == "false"
    out, _ = run(tmp_path, write_inputs(tmp_path), drop=("panel",))
    t = table(out)
    assert "D07" not in t  # only the panel named it
    assert pick(t["D01"], "in_panel", "panel_status") == ("", "unavailable_in_source_run")


def test_ids_keep_their_leading_zeroes(tmp_path):
    out, _ = run(tmp_path, write_inputs(tmp_path))
    text = out.read_text()
    assert "\n0007\t0042\ttrue\t1\ttrue\tok\t5\t5\t" in text
    # code-point order: digits before letters
    assert [line.split("\t")[1] for line in text.split("\n")[1:-1]][:2] == ["0042", "D01"]


def test_a_missing_sheet_stops(tmp_path):
    files = write_inputs(tmp_path)
    files["samples.csv"] = tmp_path / "absent.csv"
    with pytest.raises(ValueError):
        run(tmp_path, files)


def test_reads_the_clusters_table_as_qc_clusters_writes_it(tmp_path):
    # test_qc_clusters.py's capture: cluster 4 is named D7 by the map and its cells
    # take D6 (no genotype column) by elimination; Demuxafy writes cluster 1's rows
    # as doublets and has no row for the empty cluster 5
    case = clusters_case.write_inputs(tmp_path)
    clusters, _ = clusters_case.run(tmp_path, case)
    panel = tmp_path / "panel.vcf"
    panel.write_text("##fileformat=VCFv4.2\n" + "\t".join(
        ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + clusters_case.GENOTYPED) + "\n")
    delivered = []
    for b, c, *_ in clusters_case.SINGLETS:
        name = clusters_case.DEMUXAFY.get(c)
        delivered.append([b, clusters_case.DONOR_SAMPLE[name], "singlet"] if name else [b, "NA", "doublet"])
    delivered += [[b, "NA", "doublet"] for b, *_ in clusters_case.OTHERS]
    (tmp_path / "cell_assignment.tsv").write_text(tsv(["barcode", "assignment", "status"], delivered))
    inputs = dict(samples=case["samples.csv"], panel=panel, vireo=case["donor_ids.tsv"],
                  consensus=case["hierarchical_consensus.tsv"], delivered=tmp_path / "cell_assignment.tsv",
                  clusters=clusters, dictionary=qc_tables.DEFAULT_DICTIONARY)
    out = tmp_path / "out" / "donors.demux.tsv"
    qc.run(clusters_case.CAPTURE, inputs, "known_genotypes", out, io.StringIO())
    t = table(out)
    assert qc_tables.check_table(out, "donors.demux", qc_tables.load_dictionary()) == []
    assert sorted(t) == ["0042", "D2", "D3", "D4", "D5", "D6", "D7"]
    for r in t.values():
        assert all(r[c] == "ok" for c in r if c.endswith("_status")), r["donor_id"]
    names = ("n_clusters_consensus_name", "n_clusters_annotate_name", "n_clusters_demuxafy_name",
             "n_clusters_vireo_best", "n_singlets_clusters_consensus_name")
    assert pick(t["D6"], "in_panel", "n_singlets_vireo", "n_recovered_consensus", "n_singlets_delivered") == \
        ("false", "0", "5", "0")
    assert pick(t["D6"], *names) == ("1", "1", "0", "0", "5")
    assert pick(t["D7"], *names) == ("0", "0", "1", "1", "0")
    assert pick(t["D7"], "n_singlets_vireo", "n_singlets_delivered") == ("4", "5")
    assert pick(t["D4"], *names) == ("2", "1", "1", "2", "14")
    assert pick(t["D5"], "n_clusters_annotate_name", "n_clusters_consensus_name") == ("2", "1")
    assert pick(t["0042"], "n_singlets_consensus", "n_recovered_consensus", "n_clusters_demuxafy_name") == \
        ("3", "5", "0")
