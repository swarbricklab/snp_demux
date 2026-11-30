"""qc_cells.py on a synthetic capture whose consensus table is written by the real
hierarchical_consensus.py, so each hierarchy column is read from what the script
writes for that branch.

Ids are made up and opaque: donors 007, 012 and D03 have genotypes, 0X9 has
none (the by-elimination donor), and one sample label holds a space. One barcode
carries the GEM-group suffix -2. min_cells_floor is 3, so cluster 4 (two
members) is a low-cell cluster, and cluster 6 has no name at all. Cluster 1 is
annotated as 0X9, so its singlets are named by elimination, while a confident
vireo vote names the cluster's recovery_donor 012.

The delivered rows follow what wrangle_assignments.R writes (status is the
droplet type, and a singlet without a sample is unassigned), apart from two rows
marked as an older writer's.

Two branches cannot be reached with real vireo output and are built on purpose:
vireo names a donor only at prob_max 0.9 or more, so a weak vireo donor (B13,
B15, B23) is synthetic, as in the consensus's own test.
"""
import ast
import csv
import gzip
import runpy
from pathlib import Path

import pytest

import qc_tables
from conftest import SCRIPTS, load_script

qc_cells = load_script("qc_cells")
CONSENSUS = SCRIPTS / "hierarchical_consensus.py"
CAPTURE = "cap01"

# Clusters of souporcell's first solve:
#   0  vireo_majority 007          3  annotate_majority D03 (no GPb column)
#   1  annotated 0X9 (by elimination); recovery_donor 012 by one vireo vote
#                                  4  vireo_majority D03, two members (low cell)
#   2  gpb_best, re-ranked by sex  5  a GPb column, no member
#   6  no vote, no annotation and no GPb column: no name
# barcode: (troublet status, assignment, cluster in the second solve, annotation)
SOUPORCELL = {
    "B01-1": ("singlet", "0", "7"),
    "B02-1": ("singlet", "0", "7"),
    "B03-1": ("singlet", "0", "7"),
    "B04-1": ("doublet", "0/2", "7"),
    "B05-2": ("singlet", "0", "8"),
    "B06-1": ("singlet", "1", "8"),
    "B07-1": ("singlet", "1", "8"),
    "B08-1": ("singlet", "4", "5"),
    "B09-1": ("singlet", "4", "5"),
    "B10-1": ("unassigned", "2", "9"),
    "B12-1": ("singlet", "2", "9"),
    "B13-1": ("singlet", "2", "9"),
    "B14-1": ("singlet", "3", "6"),
    "B15-1": ("singlet", "3", "6"),
    "B16-1": ("singlet", "0", "7"),
    "B17-1": ("singlet", "1", "8"),
    "B18-1": ("singlet", "2", "9"),
    "B19-1": ("singlet", "3", "6"),
    "B20-1": ("singlet", "0", "7"),
    "B21-1": ("singlet", "0", "7"),
    "B22-1": ("singlet", "6", "6"),
    "B23-1": ("singlet", "6", "6"),
    "B25-1": ("unassigned", "1", "8"),
    "B26-1": ("unassigned", "3", "6"),
    "B27-1": ("doublet", "1/3", "8"),
    "B28-1": ("doublet", "0/1", "7"),
    "B29-1": ("singlet", "1", "8"),
}
ANNOTATION = {"0": "007", "1": "0X9", "2": "007", "3": "D03", "4": "D03", "6": ""}

# barcode: (donor_id, prob_max, prob_doublet). B11-1 and B24-1 are in vireo only.
VIREO = {
    "B01-1": ("007", "9.90e-01", "1.00e-03"),
    "B02-1": ("doublet", "5.00e-02", "9.50e-01"),
    "B03-1": ("007", "9.50e-01", "9.30e-01"),
    "B04-1": ("007", "9.90e-01", "1.00e-03"),
    "B05-2": ("unassigned", "5.00e-01", "1.00e-01"),
    "B06-1": ("012", "8.50e-01", "1.00e-01"),
    "B07-1": ("doublet", "4.00e-02", "9.60e-01"),
    "B08-1": ("unassigned", "5.00e-01", "1.00e-01"),
    "B09-1": ("D03", "9.90e-01", "1.00e-03"),
    "B10-1": ("unassigned", "4.00e-01", "1.00e-01"),
    "B11-1": ("012", "9.80e-01", "1.00e-03"),
    "B12-1": ("unassigned", "5.00e-01", "1.00e-01"),
    "B13-1": ("012", "8.50e-01", "1.00e-01"),
    "B14-1": ("unassigned", "5.00e-01", "1.00e-01"),
    "B15-1": ("007", "8.00e-01", "1.00e-01"),
    "B16-1": ("007", "9.90e-01", "1.00e-03"),
    "B17-1": ("unassigned", "5.00e-01", "1.00e-01"),
    "B18-1": ("unassigned", "5.00e-01", "1.00e-01"),
    "B19-1": ("unassigned", "5.00e-01", "1.00e-01"),
    "B20-1": ("unassigned", "5.00e-01", "9.20e-01"),
    "B21-1": ("012", "9.70e-01", "1.00e-03"),
    "B22-1": ("unassigned", "5.00e-01", "1.00e-01"),
    "B23-1": ("012", "8.50e-01", "1.00e-01"),
    "B24-1": ("unassigned", "5.00e-01", "1.00e-01"),
    "B25-1": ("doublet", "5.00e-02", "9.50e-01"),
    "B26-1": ("012", "9.90e-01", "1.00e-03"),
    "B27-1": ("unassigned", "5.00e-01", "1.00e-01"),
    "B28-1": ("doublet", "5.00e-02", "9.50e-01"),
    "B29-1": ("012", "9.90e-01", "1.00e-03"),  # a confident vote inside the by-elimination cluster
}

GPB = """known genotype\tsnp_cluster_0\tsnp_cluster_1\tsnp_cluster_2\tsnp_cluster_4\tsnp_cluster_5
007\t0.05\t0.30\t0.10\t0.3\t0.2
012\t0.30\t0.25\t0.15\t0.3\t0.4
D03\t0.35\t0.33\t0.40\t0.1\t0.4
"""

# barcode: (sex call, confidence). Panel sex: 007 and D03 female, 012 male, 0X9 unknown.
SEX = {"B01-1": ("female", "0.9"), "B05-2": ("female", "0.9"), "B16-1": ("male", "0.9"),
       "B12-1": ("male", "0.9"), "B13-1": ("male", "0.9"), "B18-1": ("male", "0.9"),
       "B21-1": ("female", "0.2"), "B17-1": ("female", "0.9"), "B10-1": ("female", "0.9")}

SHEET = [("cap01", "S_007", "007"), ("cap01", "S_012", "012"), ("cap01", "S_D03", "D03"),
         ("cap01", "0X9 tumour", "0X9"), ("cap02", "S_D03 extra", "D03")]

# barcode: (assignment, status) of cell_assignment.tsv, as the writer writes NA.
DELIVERED = {
    "B01-1": ("S_007", "singlet"),        # resolved singlet
    "B09-1": ("S_D03 extra", "singlet"),  # a label that is not a sample of this capture (older writer)
    "B04-1": ("NA", "doublet"),
    "B05-2": ("NA", "doublet"),           # recovered for 007 by the hierarchy
    "B12-1": ("S_012", "singlet"),        # recovered, delivered with the same donor
    "B10-1": ("NA", "unassigned"),        # a singlet the writer could not resolve
    "B16-1": ("S_007", "singlet"),        # a hierarchy doublet delivered as a singlet
    "B21-1": ("S_012", "singlet"),
    "B26-1": ("NA", "singlet"),           # a singlet without a sample (older writer)
    "B11-1": ("0X9 tumour", "singlet"),   # a label with a space
    "B22-1": ("NA", "NA"),                # an older writer's NA status
    "B23-1": ("NA", "doublet"),           # missing from sample_barcode_assignments.tsv
    "B40-1": ("S_012", "singlet"),        # delivered only
}
# barcode: AtLeastHalfSinglet_DropletType of sample_barcode_assignments.tsv.
DROPLET_TYPE = {"B01-1": "singlet", "B09-1": "singlet", "B04-1": "doublet", "B05-2": "doublet",
                "B12-1": "singlet", "B10-1": "singlet", "B16-1": "singlet", "B21-1": "singlet",
                "B26-1": "singlet", "B11-1": "singlet", "B40-1": "singlet", "B22-1": "singlet",
                "B02-1": "doublet"}  # in this file only
AXIS_ONLY = "B30-1"  # in both pileup axes, in no call set


def write(path, header, rows):
    with open(str(path), "w", newline="") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return str(path)


class StandIn:
    def __init__(self, inp, out, log, params):
        self.input, self.output, self.log, self.params = inp, out, [log], params


def consensus(tmp_path, low_conf_keep=True, sex=SEX):
    """Run hierarchical_consensus.py on the synthetic tool files; return its inputs."""
    cl_cols = ["cluster%d" % i for i in range(7)]
    header = ["barcode", "status", "assignment", "singlet_posterior", "doublet_posterior",
              "log_prob_singleton", "log_prob_doublet"] + cl_cols
    first = [[bc, st, a, "1", "0", "-10", "-12" if st == "singlet" else "-8"] + ["-50"] * 7
             for bc, (st, a, _k) in SOUPORCELL.items()]
    second = [[bc, st, k if st == "singlet" else "0/1", "1", "0", "-10", "-12"] + ["-50"] * 7
              for bc, (st, _a, k) in SOUPORCELL.items()]
    annotated = [[bc, st, ANNOTATION[a] if st == "singlet" else st] for bc, (st, a, _k) in SOUPORCELL.items()]
    vireo = [[bc, d, pm, pd_, "50", d, "007,012", "0"] for bc, (d, pm, pd_) in VIREO.items()]
    vcf = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t007\t012\tD03"]
    vcf += ["chrX\t%d\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\t0|1" % (1000 + i) for i in range(12)]
    (tmp_path / "known_genotypes.vcf").write_text("\n".join(vcf) + "\n")
    (tmp_path / "gpb.tsv").write_text(GPB)
    inp = {
        "denovo_clusters": write(tmp_path / "clusters.tsv", header, first),
        "known_clusters": write(tmp_path / "known_clusters.tsv", header, second),
        "vireosnp_annotated": write(tmp_path / "clusters_annotated.tsv", ["barcode", "status", "assignment"],
                                    annotated),
        "scores_full": str(tmp_path / "gpb.tsv"),
        "vireo_donor_ids": write(tmp_path / "donor_ids.tsv",
                                 ["cell", "donor_id", "prob_max", "prob_doublet", "n_vars", "best_singlet",
                                  "best_doublet", "doublet_logLikRatio"], vireo),
        "known_genotypes_vcf": str(tmp_path / "known_genotypes.vcf"),
        "sex_joined": write(tmp_path / "sex_calls.joined.tsv", ["barcode", "sex_call", "sex_confidence"],
                            [[bc] + list(sex.get(bc, ("", ""))) for bc in SOUPORCELL]),
    }
    out = {"hier": str(tmp_path / "hierarchical_consensus.tsv"),
           "clusters": str(tmp_path / "hierarchical_clusters.tsv")}
    params = {"margin_min": 0.15, "sex_weight": 1.0, "min_cells_floor": 3, "low_conf_keep": low_conf_keep}
    runpy.run_path(str(CONSENSUS), init_globals={"snakemake": StandIn(inp, out, str(tmp_path / "c.log"), params)})
    return inp, out


def capture(tmp_path, sheet=SHEET, delivered=DELIVERED, droplet_type=DROPLET_TYPE, **kw):
    """Every input of qc_cells for the synthetic capture, as the rule names them."""
    inp, out = consensus(tmp_path, **kw)
    cellsnp = sorted(VIREO) + [AXIS_ONLY, "B31-1"]
    vartrix = sorted(SOUPORCELL) + [AXIS_ONLY]
    (tmp_path / "cellSNP.samples.tsv").write_text("".join(b + "\n" for b in cellsnp))
    (tmp_path / "barcodes.tsv").write_text("".join(b + "\n" for b in vartrix))
    with open(str(tmp_path / "samples.csv"), "w", newline="") as fh:
        fh.write("capture_id,sample_id,donor_id,tissue_id\n")
        fh.writelines("%s,%s,%s,T1\n" % r for r in sheet)
    call = ["AtLeastHalfSinglet_Individual_Assignment", "AtLeastHalfSinglet_DropletType"]
    return {
        "hier": out["hier"], "clusters": out["clusters"],
        "vireo": inp["vireo_donor_ids"], "souporcell": inp["denovo_clusters"],
        "cellsnp_barcodes": str(tmp_path / "cellSNP.samples.tsv"),
        "vartrix_barcodes": str(tmp_path / "barcodes.tsv"),
        "cell_assignment": write(tmp_path / "cell_assignment.tsv", ["barcode", "assignment", "status"],
                                 [[bc, a, s] for bc, (a, s) in delivered.items()]),
        "sample_barcode_assignments": write(
            tmp_path / "sample_barcode_assignments.tsv", ["Souporcell_Cluster", "Barcode"] + call,
            [["0", bc, delivered.get(bc, ("NA", ""))[0], t] for bc, t in droplet_type.items()]),
        "samples": str(tmp_path / "samples.csv"),
    }


def collect(tmp_path, inputs, name="out"):
    """Run the collector; return ({barcode: row}, the table's path, the log's text)."""
    folder = tmp_path / name
    folder.mkdir()
    table = folder / "cells.demux.tsv.gz"
    with open(str(folder / "qc_cells.log"), "w") as log:
        qc_cells.run(CAPTURE, inputs, str(table), log=log)
    with gzip.open(str(table), "rt", newline="") as fh:
        rows = {r["barcode"]: r for r in csv.DictReader(fh, delimiter="\t")}
    return rows, table, (folder / "qc_cells.log").read_text()


def rewrite(path, change):
    """Rewrite a tab-separated file: change(header, rows) returns (header, rows)."""
    with open(path, newline="") as fh:
        table = list(csv.reader(fh, delimiter="\t"))
    header, rows = change(table[0], table[1:])
    write(path, header, rows)


@pytest.fixture
def cells(tmp_path):
    return collect(tmp_path, capture(tmp_path))


def column(rows, name):
    return {bc: r[name] for bc, r in rows.items()}


def subset(rows, name, barcodes):
    return {bc: rows[bc][name] for bc in barcodes}


# --- rows and membership ------------------------------------------------------


def test_rows_are_the_union_with_a_flag_per_set(cells):
    rows = cells[0]
    assert set(rows) == set(SOUPORCELL) | set(VIREO) | set(DELIVERED) | {AXIS_ONLY, "B31-1"}
    assert all(r["capture_id"] == CAPTURE for r in rows.values())
    flags = ["in_hierarchy", "in_cellsnp_axis", "in_vartrix_axis", "in_vireo", "in_souporcell", "in_delivered"]
    got = {bc: [rows[bc][f] for f in flags] for bc in ("B01-1", "B11-1", "B24-1", AXIS_ONLY, "B31-1", "B40-1")}
    assert got == {
        "B01-1": ["true", "true", "true", "true", "true", "true"],
        "B11-1": ["true", "true", "false", "true", "false", "true"],
        "B24-1": ["true", "true", "false", "true", "false", "false"],
        AXIS_ONLY: ["false", "true", "true", "false", "false", "false"],
        "B31-1": ["false", "true", "false", "false", "false", "false"],
        "B40-1": ["false", "false", "false", "false", "false", "true"],
    }
    # A barcode outside the hierarchy has an empty hierarchy side, status columns included.
    for bc in (AXIS_ONLY, "B40-1"):
        assert {rows[bc][c] for c in qc_cells.EMPTY_HIERARCHY} == {""}
        assert rows[bc]["method_state"] == "absent"


def test_gem_group_suffix_and_leading_zeroes_survive(cells):
    rows = cells[0]
    assert "B05-2" in rows and "B05-1" not in rows
    assert rows["B05-2"]["donor_id"] == "007" and rows["B05-2"]["cluster_id"] == "0"
    assert rows["B26-1"]["donor_id"] == "012" and rows["B01-1"]["delivered_donor_id"] == "007"


# --- the hierarchy -------------------------------------------------------------


def test_every_status_raw_maps_to_a_call_and_tier(cells):
    rows = cells[0]
    want = {  # barcode: (status_raw, status, tier, donor_id)
        "B01-1": ("singlet", "singlet", "vireo", "007"),
        "B05-2": ("recovered", "singlet", "recovered", "007"),
        "B15-1": ("low_conf", "unassigned", "low_conf", ""),
        "B08-1": ("low_cell", "unassigned", "low_cell", ""),
        "B16-1": ("doublet", "doublet", "", ""),
        "B10-1": ("unassigned", "unassigned", "", ""),
    }
    got = {bc: tuple(rows[bc][c] for c in ("status_raw", "status", "tier", "donor_id")) for bc in want}
    assert got == want
    # The donor a low_conf or low_cell path chose stays in path_donor_id.
    assert subset(rows, "path_donor_id", ["B15-1", "B08-1"]) == {"B15-1": "007", "B08-1": "D03"}


def test_every_path(cells):
    rows = cells[0]
    assert subset(rows, "path", ["B01-1", "B02-1", "B06-1", "B05-2", "B13-1", "B10-1", "B27-1"]) == {
        "B01-1": "vireo", "B02-1": "vireo_doublet", "B06-1": "by_elimination", "B05-2": "cluster",
        "B13-1": "weak_vireo_confirmed", "B10-1": "none", "B27-1": "none"}
    assert {r["path_status"] for r in rows.values() if r["in_hierarchy"] == "true"} == {"ok"}
    # by elimination: vireo's own donor (012) is overridden by the annotated one.
    assert rows["B06-1"]["path_donor_id"] == "0X9" and rows["B06-1"]["donor_id"] == "0X9"


def test_doublet_signals(cells):
    rows = cells[0]
    signals = ["doublet_signal_vireo", "doublet_signal_vireo_ignored", "doublet_signal_souporcell",
               "doublet_signal_sex"]
    got = {bc: [rows[bc][s] for s in signals] for bc in ("B03-1", "B07-1", "B04-1", "B16-1", "B01-1")}
    assert got == {
        "B03-1": ["true", "false", "false", "false"],   # prob_doublet above 0.9 on a named donor
        "B07-1": ["true", "true", "false", "false"],    # set aside on a by-elimination path
        "B04-1": ["false", "false", "true", "false"],   # troublet alone
        "B16-1": ["false", "false", "false", "true"],   # a confident sex conflict
        "B01-1": ["false", "false", "false", "false"],
    }
    assert rows["B04-1"]["path_donor_id"] == "007" and rows["B04-1"]["path"] == "vireo"


def test_confidences_are_copied_as_written(cells):
    rows = cells[0]
    assert subset(rows, "label_confidence", ["B01-1", "B10-1"]) == {"B01-1": "0.99", "B10-1": "0.0"}
    assert rows["B01-1"]["recovery_confidence"] == "0.8808"
    assert rows["B11-1"]["recovery_confidence"] == ""  # not in troublet's table


def test_sex_status_says_why_sex_concordant_is_empty(cells):
    rows = cells[0]
    got = {bc: (rows[bc]["sex_concordant"], rows[bc]["sex_status"])
           for bc in ("B01-1", "B16-1", "B09-1", "B10-1", "B17-1", "B21-1")}
    assert got == {
        "B01-1": ("true", "ok"),
        "B16-1": ("false", "ok"),
        "B09-1": ("", "no_cell_call"),
        "B10-1": ("", "no_donor"),
        "B17-1": ("", "donor_sex_unknown"),  # 0X9 has no panel genotype
        "B21-1": ("", "low_confidence"),
    }


def test_no_sex_calls_in_the_capture(tmp_path):
    rows = collect(tmp_path, capture(tmp_path, sex={}))[0]
    assert {r["sex_status"] for r in rows.values() if r["in_hierarchy"] == "true"} == {"no_sex_calls"}


def test_solves_agree_renames_denovo_known_agree(cells):
    rows = cells[0]
    assert subset(rows, "solves_agree", ["B01-1", "B05-2", "B04-1"]) == {"B01-1": "true", "B05-2": "false",
                                                                         "B04-1": ""}


def test_each_method_state(cells):
    rows = cells[0]
    want = {
        "B01-1": "singlet_singlet_same", "B21-1": "singlet_singlet_differ", "B23-1": "singlet_singlet_unnamed",
        "B04-1": "singlet_doublet", "B26-1": "singlet_unassigned", "B02-1": "doublet_singlet",
        "B28-1": "doublet_doublet", "B25-1": "doublet_unassigned", "B05-2": "unassigned_singlet",
        "B27-1": "unassigned_doublet", "B10-1": "unassigned_unassigned", "B11-1": "absent", "B24-1": "absent",
    }
    assert subset(rows, "method_state", want) == want
    assert {r["method_state_status"] for r in rows.values()} == {"ok"}
    # A weak vireo call its cluster confirms is the same donor.
    assert rows["B13-1"]["method_state"] == "singlet_singlet_same"


BY_ELIMINATION = ["B06-1", "B29-1"]  # cluster 1: vireo names 012, the cells take 0X9


def test_a_by_elimination_cluster_is_named_by_what_its_cells_receive(cells):
    rows, _t, log = cells
    # The cluster map names cluster 1 by vireo's one confident vote; its cells take 0X9.
    clusters = dict((r[0], r) for r in csv.reader(open(str(Path(cells[1]).parents[1] / "hierarchical_clusters.tsv")),
                                                   delimiter="\t"))
    assert clusters["1"][2] == "012" and clusters["1"][9] == "0X9"
    assert subset(rows, "donor_id", BY_ELIMINATION) == {"B06-1": "0X9", "B29-1": "0X9"}
    assert subset(rows, "path", BY_ELIMINATION) == {"B06-1": "by_elimination", "B29-1": "by_elimination"}
    assert subset(rows, "method_state", BY_ELIMINATION) == {"B06-1": "singlet_singlet_differ",
                                                             "B29-1": "singlet_singlet_differ"}
    assert "cluster names from: the cells' recovery_rule" in log


def drop_override(path):
    """Take by_elimination_override out of a cluster map, as a map written before
    the consensus had the column."""

    def change(header, rows):
        keep = [i for i, c in enumerate(header) if c != qc_cells.OVERRIDE_COLUMN]
        return [header[i] for i in keep], [[r[i] for i in keep] for r in rows]

    rewrite(path, change)


def set_override(path, values):
    """Write by_elimination_override in a cluster map, in place of the column the
    consensus wrote: values maps cluster -> word."""
    drop_override(path)
    rewrite(path, lambda h, rows: (h + [qc_cells.OVERRIDE_COLUMN], [r + [values.get(r[0], "False")] for r in rows]))


def test_the_cells_recovery_rule_is_read_before_the_maps_override_column(tmp_path):
    inputs = capture(tmp_path)
    set_override(inputs["clusters"], {"1": "True", "5": "", "6": ""})
    rows, _t, log = collect(tmp_path, inputs)
    assert subset(rows, "method_state", BY_ELIMINATION) == {"B06-1": "singlet_singlet_differ",
                                                             "B29-1": "singlet_singlet_differ"}
    assert "cluster names from: the cells' recovery_rule" in log
    assert "disagree on the override: 0" in log
    # Where the map and the cells contradict each other, the cells are read and the
    # difference is logged. The map leaves out cluster 1, whose cells take 0X9 by
    # elimination, and claims cluster 2 (annotated 007), whose cells take its
    # recovery_donor 012.
    other = tmp_path / "map_contradicts"
    other.mkdir()
    inputs = capture(other)
    set_override(inputs["clusters"], {"2": "True", "5": "", "6": ""})
    rows, _t, log = collect(other, inputs)
    assert subset(rows, "method_state", BY_ELIMINATION) == {"B06-1": "singlet_singlet_differ",
                                                             "B29-1": "singlet_singlet_differ"}
    assert rows["B13-1"]["method_state"] == "singlet_singlet_same"
    assert "cluster names from: the cells' recovery_rule" in log
    assert "disagree on the override: 2" in log


def test_the_map_the_consensus_writes_agrees_with_its_cells_on_the_override(cells):
    # Through the workflow one script writes the map's column and the cells'
    # recovery_rule, so the two name the same clusters.
    log = cells[2]
    assert "cluster names from: the cells' recovery_rule" in log
    assert "disagree on the override: 0" in log


def test_a_tie_among_by_elimination_donors_goes_to_the_first_in_code_point_order(tmp_path):
    # The consensus gives every by-elimination cell of a cluster its one annotated
    # donor, so a tie comes only from a file made by hand and read from Python.
    clusters = write(tmp_path / "map.tsv", ["cluster", "recovery_donor"], [["1", "012"]])
    cells = {bc: {"recovery_rule": "by_elimination", "cluster": "1", "path_donor": donor}
             for bc, donor in (("B01-1", "0X9"), ("B02-1", "0X8"))}
    assert qc_cells.cluster_names(clusters, cells, True) == ({"1": "0X8"}, "the cells' recovery_rule", 0)


def drop_path_columns(inputs, tmp_path):
    keep = lambda h: [i for i, c in enumerate(h) if c not in qc_cells.PATH_COLUMNS]  # noqa: E731
    with open(inputs["hier"], newline="") as fh:
        table = list(csv.reader(fh, delimiter="\t"))
    k = keep(table[0])
    assert len(k) == 11
    write(tmp_path / "old.tsv", [table[0][i] for i in k], [[r[i] for i in k] for r in table[1:]])
    inputs["hier"] = str(tmp_path / "old.tsv")


def test_each_unassigned_reason(tmp_path):
    rows = collect(tmp_path, capture(tmp_path))[0]
    reasons = {bc: r["unassigned_reason"] for bc, r in rows.items() if r["unassigned_reason"]}
    assert reasons == {"B08-1": "low_cell", "B10-1": "troublet_unassigned", "B15-1": "low_conf",
                       "B22-1": "cluster_unnamed", "B23-1": "low_conf", "B24-1": "troublet_absent"}
    assert all(rows[bc]["status"] == "unassigned" for bc in reasons)
    assert all(r["unassigned_reason"] == "" for r in rows.values() if r["status"] != "unassigned")
    other = tmp_path / "low_conf_keep_off"
    other.mkdir()
    dropped = collect(other, capture(other, low_conf_keep=False))[0]
    assert subset(dropped, "status_raw", ["B15-1", "B23-1"]) == {"B15-1": "unassigned", "B23-1": "unassigned"}
    assert subset(dropped, "unassigned_reason", ["B15-1", "B23-1"]) == {"B15-1": "weak_vireo_dropped",
                                                                         "B23-1": "weak_vireo_dropped"}


def test_unassigned_reason_branches():
    f = qc_cells.unassigned_reason
    assert f("low_cell", "unassigned", "4", "singlet") == "low_cell"
    assert f("unassigned", "singlet", "3", "singlet") == "weak_vireo_dropped"
    assert f("unassigned", "unassigned", "6", "singlet") == "cluster_unnamed"
    assert f("unassigned", "absent", "", "absent") == "troublet_absent"
    assert f("unassigned", "unassigned", "", "unassigned") == "troublet_unassigned"
    assert f("unassigned", "unassigned", "", "singlet") == "unexplained"


def test_an_older_consensus_file_read_from_python(tmp_path):
    inputs = capture(tmp_path)
    drop_path_columns(inputs, tmp_path)
    inputs["clusters"] = None
    rows, table_path, _log = collect(tmp_path, inputs)
    inside = [r for r in rows.values() if r["in_hierarchy"] == "true"]
    assert {r["path_status"] for r in inside} == {"unavailable_in_source_run"}
    for name in ("path", "path_donor_id", "doublet_signal_vireo", "doublet_signal_vireo_ignored",
                 "doublet_signal_souporcell", "doublet_signal_sex"):
        assert {r[name] for r in rows.values()} == {""}
    assert rows["B01-1"]["method_state"] == "singlet_singlet"  # no cluster map to name the cluster
    assert subset(rows, "sex_status", ["B01-1", "B21-1"]) == {"B01-1": "ok",
                                                               "B21-1": "unavailable_in_source_run"}
    assert rows["B22-1"]["unassigned_reason"] == "cluster_unnamed"
    assert qc_tables.check_table(str(table_path), "cells.demux", qc_tables.load_dictionary()) == []


def test_an_older_consensus_file_with_a_map(tmp_path):
    # Without the path columns, the map's override column names the cluster; without
    # either, the name the cells receive cannot be read.
    inputs = capture(tmp_path)
    drop_path_columns(inputs, tmp_path)
    drop_override(inputs["clusters"])
    rows = collect(tmp_path, inputs, "no_override")[0]
    assert subset(rows, "method_state", ["B01-1", "B29-1"]) == {"B01-1": "singlet_singlet",
                                                                 "B29-1": "singlet_singlet"}
    set_override(inputs["clusters"], {"1": "True", "5": "", "6": ""})
    rows, _t, log = collect(tmp_path, inputs, "override")
    assert subset(rows, "method_state", ["B01-1", "B29-1"]) == {"B01-1": "singlet_singlet_same",
                                                                 "B29-1": "singlet_singlet_differ"}
    assert "cluster names from: the map's by_elimination_override" in log


def test_an_empty_vireo_table_leaves_the_vireo_columns_empty(tmp_path):
    inputs = capture(tmp_path)
    Path(inputs["vireo"]).write_text("")
    rows, table_path, log = collect(tmp_path, inputs)
    assert {r["method_state_status"] for r in rows.values()} == {"vireo_not_read"}
    assert {r["in_vireo"] for r in rows.values()} == {""}
    assert {r["method_state"] for r in rows.values()} == {""}
    assert "not read" in log
    assert qc_tables.check_table(str(table_path), "cells.demux", qc_tables.load_dictionary()) == []
    # A header without rows is read: every barcode is absent from vireo.
    other = tmp_path / "header_only"
    other.mkdir()
    inputs = capture(other)
    Path(inputs["vireo"]).write_text("cell\tdonor_id\tprob_max\n")
    rows = collect(other, inputs)[0]
    assert {r["in_vireo"] for r in rows.values()} == {"false"}
    assert {r["method_state"] for r in rows.values()} == {"absent"}


def test_partial_path_columns_are_refused(tmp_path):
    inputs = capture(tmp_path)
    rewrite(inputs["hier"], lambda h, rows: (h[:-1], [r[:-1] for r in rows]))
    with pytest.raises(ValueError, match="some path columns"):
        collect(tmp_path, inputs)


def corrupt(name, change):
    def apply(inputs):
        rewrite(inputs[name], change)
    return apply


@pytest.mark.parametrize("damage, message", [
    (corrupt("souporcell", lambda h, rows: (h, [[r[0], "maybe"] + r[2:] for r in rows])), "troublet status"),
    (corrupt("souporcell", lambda h, rows: (h, rows + rows[:1])), "written more than once"),
    (corrupt("hier", lambda h, rows: (h, [r[:10] + ["kept"] + r[11:] for r in rows])), "status 'kept'"),
    (corrupt("hier", lambda h, rows: (h, [r[:8] + ["yes"] + r[9:] for r in rows])), "not True, False"),
    (corrupt("hier", lambda h, rows: (h, rows + rows[:1])), "written twice"),
    (corrupt("cell_assignment", lambda h, rows: (["barcode", "assignment"], [r[:2] for r in rows])),
     "no status column"),
])
def test_malformed_inputs_are_refused(tmp_path, damage, message):
    inputs = capture(tmp_path)
    damage(inputs)
    with pytest.raises(ValueError, match=message):
        collect(tmp_path, inputs)


def test_a_sheet_without_a_column_is_refused(tmp_path):
    inputs = capture(tmp_path)
    Path(inputs["samples"]).write_text("capture_id,sample_id\ncap01,S_007\n")
    with pytest.raises(ValueError, match="no donor_id column"):
        collect(tmp_path, inputs)


def test_path_of():
    assert qc_cells.path_of("recovered", "cluster") == "cluster"
    assert qc_cells.path_of("vireo", "") == "vireo"
    for backbone, rule in (("recovered", ""), ("guess", ""), ("vireo", "nearest")):
        with pytest.raises(ValueError):
            qc_cells.path_of(backbone, rule)


# --- the delivered files ---------------------------------------------------------


def test_delivered_reading(cells):
    rows = cells[0]
    cols = ["delivered_assignment_raw", "delivered_status_raw", "delivered_droplet_type_raw", "delivered_status",
            "delivered_sample_id", "delivered_donor_id", "delivered_source_status"]
    got = {bc: [rows[bc][c] for c in cols] for bc in
           ("B01-1", "B09-1", "B04-1", "B05-2", "B10-1", "B26-1", "B11-1", "B22-1", "B23-1", "B24-1", "B02-1")}
    assert got == {
        "B01-1": ["S_007", "singlet", "singlet", "singlet", "S_007", "007", "ok"],
        "B09-1": ["S_D03 extra", "singlet", "singlet", "singlet", "", "", "sample_not_in_sheet"],
        "B04-1": ["NA", "doublet", "doublet", "doublet", "", "", "ok"],
        "B05-2": ["NA", "doublet", "doublet", "doublet", "", "", "ok"],
        "B10-1": ["NA", "unassigned", "singlet", "unassigned", "", "", "ok"],
        "B26-1": ["NA", "singlet", "singlet", "singlet", "", "", "no_sample_label"],
        "B11-1": ["0X9 tumour", "singlet", "singlet", "singlet", "0X9 tumour", "0X9", "ok"],
        "B22-1": ["NA", "NA", "singlet", "unassigned", "", "", "ok"],
        "B23-1": ["NA", "doublet", "", "unassigned", "", "", "ok"],  # as the reader reads it
        "B24-1": ["", "", "", "", "", "", "barcode_not_in_file"],
        "B02-1": ["", "", "doublet", "", "", "", "barcode_not_in_file"],
    }
    # The two outcomes of one barcode, side by side.
    assert [rows["B05-2"][c] for c in ("status_raw", "donor_id", "path", "delivered_status")] == [
        "recovered", "007", "cluster", "doublet"]
    assert [rows["B16-1"][c] for c in ("status", "delivered_status", "delivered_donor_id")] == [
        "doublet", "singlet", "007"]


def test_reader_status_follows_the_contract():
    f = qc_cells.reader_status
    assert f("singlet", "doublet", True) == "singlet"
    assert f("NA", "doublet", True) == "doublet"
    assert f("doublet", "singlet", True) == "unassigned"  # the droplet type decides a non-singlet
    assert f("unassigned", "NA", True) == "unassigned"
    assert f("doublet", "doublet", False) == "unassigned"  # without the droplet-type file
    assert qc_cells.READER_CONTRACT["function"] == "load_assignments"
    assert len(qc_cells.READER_CONTRACT["commit"]) == 40


def test_without_the_droplet_type_file_every_non_singlet_is_unassigned(tmp_path):
    inputs = capture(tmp_path)
    inputs["sample_barcode_assignments"] = None
    rows = collect(tmp_path, inputs)[0]
    assert subset(rows, "delivered_status", ["B01-1", "B04-1"]) == {"B01-1": "singlet", "B04-1": "unassigned"}


def test_one_donor_under_two_sample_labels_keeps_the_donor(tmp_path):
    # An older sheet read from Python: the workflow itself stops on a donor listed twice.
    sheet = [("cap01", "S_012a", "012"), ("cap01", "S_012b", "012"), ("cap01", "S_007", "007"),
             ("cap01", "S_mix", "D03"), ("cap01", "S_mix", "0X9"), ("cap01", "S_dup", "007"),
             ("cap01", "S_dup", "007")]
    delivered = {"B21-1": ("S_012a", "singlet"), "B09-1": ("S_mix", "singlet"), "B01-1": ("S_dup", "singlet")}
    rows = collect(tmp_path, capture(tmp_path, sheet=sheet, delivered=delivered,
                                     droplet_type={bc: "singlet" for bc in delivered}))[0]
    cols = ["delivered_sample_id", "delivered_donor_id", "delivered_source_status"]
    assert {bc: [rows[bc][c] for c in cols] for bc in delivered} == {
        "B21-1": ["", "012", "donor_has_several_samples"],
        "B09-1": ["S_mix", "", "sample_in_several_sheet_rows"],
        "B01-1": ["S_dup", "007", "sample_in_several_sheet_rows"],
    }
    assert rows["B21-1"]["delivered_status"] == "singlet"


def test_a_barcode_repeated_in_a_delivered_file(tmp_path):
    inputs = capture(tmp_path)
    with open(inputs["cell_assignment"], "a") as fh:
        fh.write("B01-1\tS_012\tsinglet\n")
    with open(inputs["sample_barcode_assignments"], "a") as fh:
        fh.write("0\tB04-1\tNA\tsinglet\n")
    rows = collect(tmp_path, inputs)[0]
    cols = ("delivered_assignment_raw", "delivered_status", "delivered_source_status")
    assert [rows["B01-1"][c] for c in cols] == ["S_007", "", "barcode_repeated_in_file"]
    assert [rows["B04-1"][c] for c in cols] == ["NA", "", "barcode_repeated_in_file"]


# --- the file -------------------------------------------------------------------


def test_the_table_passes_the_check_and_a_rerun_is_byte_identical(tmp_path):
    inputs = capture(tmp_path)
    _r, table, _l = collect(tmp_path, inputs, "first")
    # Rewrite the inputs with their rows reversed: the output must not follow input order.
    for name in ("vireo", "souporcell", "cell_assignment", "sample_barcode_assignments"):
        with open(inputs[name]) as fh:
            lines = fh.read().splitlines()
        Path(inputs[name]).write_text("\n".join(lines[:1] + lines[:0:-1]) + "\n")
    _r, table2, _l = collect(tmp_path, inputs, "second")
    dictionary = qc_tables.load_dictionary()
    assert qc_tables.check_table(str(table), "cells.demux", dictionary) == []
    assert table.read_bytes() == table2.read_bytes()
    with gzip.open(str(table), "rb") as fh:
        assert fh.read().split(b"\n")[0].split(b"\t") == [
            c.encode() for c in qc_tables.table_spec(dictionary, "cells.demux")[0]]


class Named(dict):
    """Stands in for Snakemake's named lists: items by name or as attributes."""
    __getattr__ = dict.__getitem__


def test_main_writes_the_table(tmp_path):
    inputs = capture(tmp_path)
    out = tmp_path / "cells.demux.tsv.gz"
    sm = Named(rule="qc_cells", input=Named(inputs, dictionary=str(qc_tables.DEFAULT_DICTIONARY)),
               output=Named(table=str(out)), log=[str(tmp_path / "qc_cells.log")],
               wildcards=Named(capture_id=CAPTURE))
    qc_cells.main(sm)
    assert qc_tables.check_table(str(out), "cells.demux", qc_tables.load_dictionary()) == []


def test_every_category_value_is_declared(cells):
    rows = cells[0]
    dictionary = qc_tables.load_dictionary()
    declared = {r["column"]: set(r["values"].split("|")) for r in dictionary["cells.demux"] if r["values"]}
    for name, values in declared.items():
        assert {r[name] for r in rows.values()} - {""} <= values, name
    assert all(r["values"] for r in dictionary["cells.demux"] if r["type"] == "category")


def test_python_37_syntax():
    ast.parse((SCRIPTS / "qc_cells.py").read_text(), feature_version=(3, 7))


def test_the_registry_entry_names_the_same_reader_contract():
    # run.json copies reader_contract from the table's registry entry in
    # rules/qc.smk, which repeats the script's constant.
    import ast
    from pathlib import Path

    text = (Path(qc_cells.__file__).resolve().parents[1] / "rules" / "qc.smk").read_text()
    entries = []
    for start in [i for i in range(len(text)) if text.startswith("QC_TABLES.append(", i)]:
        depth, at = 0, start + len("QC_TABLES.append")
        for end in range(at, len(text)):
            depth += {"(": 1, ")": -1}.get(text[end], 0)
            if depth == 0:
                break
        entries.append(ast.literal_eval(text[at + 1:end].strip()))
    cells = [e for e in entries if e["name"] == "cells.demux.tsv.gz"]
    assert len(cells) == 1
    assert cells[0]["reader_contract"] == dict(qc_cells.READER_CONTRACT)
