"""hierarchical_consensus.py on a tiny synthetic capture, one barcode per branch.

The script reads the `snakemake` object at module level, so it is run with
runpy and a stand-in object. Ids are made up. min_cells_floor is 3 so that a
two-member cluster is a low-cell cluster.

Every barcode's eleven original columns are asserted, which pins today's
behaviour, and so are the appended diagnostic columns and the cluster map. Two
cases move real outputs and are pinned on purpose: a by-elimination cell starts
from its cluster's vireo vote share for a genotyped donor (B06, B07, B17 in
cluster 1, the shape of every by-elimination cluster in real runs), and the map
caps a cluster's confidence at 0.95 (cluster 7, whose only member B25 is a
confident vireo singlet).

Two branches cannot be reached with real vireo output and are built here on
purpose. vireo names a donor only where prob_max is 0.9 or more, and a cell's
singlet and pair posteriors sum to one, so a named donor never has prob_max under
VIREO_SINGLET_MIN (the weak-vireo branches: B13, B15) or prob_doublet above
VIREO_DOUBLET_MAX (B03). A vireo-unassigned cell with prob_doublet above the cut
(B20) needs a pair at 0.9 or more under 10 sites, which vireo allows and the
historical run never produced.
"""
import csv
import runpy
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "workflow" / "scripts" / "hierarchical_consensus.py"

ORIGINAL = ["barcode", "cluster", "donor", "recovery_confidence", "label_confidence", "doublet_flag",
            "sex_call", "cluster_sex", "sex_concordant", "denovo_known_agree", "status"]
APPENDED = ["backbone", "recovery_rule", "path_donor", "doublet_sig_vireo", "doublet_sig_vireo_ignored",
            "doublet_sig_souporcell", "doublet_sig_sex", "donor_sex"]
CLUSTER_COLUMNS = ["cluster", "n_members", "recovery_donor", "recovery_label_confidence", "recovery_source",
                   "n_votes_donor", "n_votes", "gpb_label", "gpb_margin", "annotate_label", "cluster_sex",
                   "cluster_sex_resolved", "second_run_majority_cluster", "gpb_label_before_sex",
                   "by_elimination_override"]

# Donors: DA, DB, DC are genotyped (rows of the GPb matrix); DX, DY and DZ are
# not (by-elimination donors). Panel sex from chrX: DA and DC female, DB male.
# First souporcell solve, clusters 0-7:
#   0  vireo_majority (DA 3 votes, DB 1)
#   1  annotated DX, so its cells go by elimination; the map says vireo_majority
#      (DB 1 vote of 3 members), and the cells start from 0.3333
#   2  gpb_best, re-ranked by sex DA -> DB
#   3  annotate_majority (no GPb column)
#   4  vireo_majority, two members (low cell)
#   5  a column but no singlet member
#   6  by_elimination (annotated DY, no confident vote)
#   7  annotated DZ; one member, a confident vireo singlet of DC: the map's 0.95 cap
SING = ("singlet", "-10", "-12")  # status, log_prob_singleton, log_prob_doublet

# barcode: (souporcell status, assignment, lps, lpd, second-run cluster) or None
SOUPORCELL = {
    "B01": ("singlet", "0", "-10", "-12", "7"),
    "B02": ("singlet", "0", "-10", "-12", "7"),
    "B03": ("singlet", "0", "-10", "-12", "7"),
    "B04": ("doublet", "0/2", "-20", "-10", "7"),
    "B05": ("singlet", "0", "-10", "-12", "8"),
    "B06": ("singlet", "1", "-10", "-12", "8"),
    "B07": ("singlet", "1", "-10", "-12", "8"),
    "B08": ("singlet", "4", "-10", "-12", "5"),
    "B09": ("singlet", "4", "-10", "-12", "5"),
    "B10": ("unassigned", "2", "-10", "-10", "9"),
    "B12": ("singlet", "2", "-10", "-12", "9"),
    "B13": ("singlet", "2", "-10", "-12", "9"),
    "B14": ("singlet", "3", "-10", "-12", "6"),
    "B15": ("singlet", "3", "-10", "-12", "6"),
    "B16": ("singlet", "0", "-10", "-12", "7"),
    "B17": ("singlet", "1", "-10", "-12", "8"),
    "B18": ("singlet", "2", "-10", "-12", "9"),
    "B19": ("singlet", "3", "-10", "-12", "6"),
    "B20": ("singlet", "0", "-10", "-12", "7"),
    "B21": ("singlet", "0", "-10", "-12", "7"),
    "B22": ("singlet", "6", "-10", "-12", "4"),
    "B23": ("singlet", "6", "-10", "-12", "4"),
    "B24": ("singlet", "6", "-10", "-12", "4"),
    "B25": ("singlet", "7", "-10", "-12", "3"),
}

# barcode: (donor_id, prob_max, prob_doublet). B11 is in vireo only.
VIREO = {
    "B01": ("DA", "9.90e-01", "1.00e-03"),   # confident vireo singlet
    "B02": ("doublet", "5.00e-02", "9.50e-01"),  # vireo doublet
    "B03": ("DA", "9.50e-01", "9.30e-01"),   # prob_doublet above the cut on a named donor (synthetic)
    "B04": ("DA", "9.90e-01", "1.00e-03"),   # troublet doublet over a confident vireo singlet
    "B05": ("unassigned", "5.00e-01", "1.00e-01"),  # recovered from its cluster
    "B06": ("DB", "8.50e-01", "1.00e-01"),   # by elimination (vireo names its nearest genotyped donor)
    "B07": ("doublet", "4.00e-02", "9.60e-01"),  # by elimination, vireo doublet signal ignored
    "B08": ("unassigned", "5.00e-01", "1.00e-01"),  # recovered into a low-cell cluster
    "B09": ("DC", "9.90e-01", "1.00e-03"),
    "B10": ("unassigned", "4.00e-01", "1.00e-01"),  # no cluster, no vireo donor
    "B11": ("DB", "9.80e-01", "1.00e-03"),   # vireo only, absent from souporcell
    "B12": ("unassigned", "5.00e-01", "1.00e-01"),  # recovered via gpb_best
    "B13": ("DB", "8.50e-01", "1.00e-01"),   # weak vireo call confirmed by its cluster (synthetic)
    "B14": ("unassigned", "5.00e-01", "1.00e-01"),  # recovered via annotate_majority
    "B15": ("DA", "8.00e-01", "1.00e-01"),   # weak vireo call not confirmed: low_conf (synthetic)
    "B16": ("DA", "9.90e-01", "1.00e-03"),   # confident sex conflict
    "B17": ("DB", "9.50e-01", "1.00e-03"),   # by elimination over a confident vireo singlet: cluster 1's vote
    "B18": ("unassigned", "5.00e-01", "1.00e-01"),
    "B19": ("unassigned", "5.00e-01", "1.00e-01"),
    "B20": ("unassigned", "5.00e-01", "9.20e-01"),  # recovered from its cluster, vireo signal ignored
    "B21": ("DB", "9.70e-01", "1.00e-03"),
    "B22": ("unassigned", "5.00e-01", "1.00e-01"),  # by elimination, cluster with no confident vote
    "B23": ("unassigned", "5.00e-01", "1.00e-01"),
    "B24": ("unassigned", "5.00e-01", "1.00e-01"),
    "B25": ("DC", "9.90e-01", "1.00e-03"),   # sole member of a by-elimination cluster: 0.95 cap, low cell
}

ANNOTATION = {"0": "DA", "1": "DX", "2": "DA", "3": "DC", "4": "DC", "6": "DY", "7": "DZ"}

GPB = """known genotype\tsnp_cluster_0\tsnp_cluster_1\tsnp_cluster_2\tsnp_cluster_4\tsnp_cluster_5
DA\t0.05\t0.30\t0.10\t0.3\t0.2
DB\t0.30\t0.25\t0.15\t0.3\t0.4
DC\t0.35\t0.33\t0.40\t0.1\t0.4
"""

SEX = {"B01": ("female", "0.9"), "B05": ("female", "0.9"), "B16": ("male", "0.9"),
       "B12": ("male", "0.9"), "B13": ("male", "0.9"), "B18": ("male", "0.9")}


def _vcf():
    lines = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDA\tDB\tDC",
             "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0\t1/1"]
    for i in range(12):
        lines.append("chrX\t%d\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\t0|1" % (1000 + i))
    return "\n".join(lines) + "\n"


def _write(path, header, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return str(path)


class _StandIn:
    def __init__(self, inp, out, log, params):
        self.input, self.output, self.log, self.params = inp, out, [log], params


def _capture(tmp_path, known=True):
    cl_cols = ["cluster%d" % i for i in range(8)]
    header = ["barcode", "status", "assignment", "singlet_posterior", "doublet_posterior",
              "log_prob_singleton", "log_prob_doublet"] + cl_cols
    denovo = [[bc, st, a, "1", "0", lps, lpd] + ["-50"] * 8
              for bc, (st, a, lps, lpd, _k) in SOUPORCELL.items()]
    second = [[bc, st if st != "singlet" else "singlet", k if st == "singlet" else "0/1", "1", "0", lps, lpd]
              + ["-50"] * 8 for bc, (st, a, lps, lpd, k) in SOUPORCELL.items()]
    annotated = [[bc, st, ANNOTATION[a] if st == "singlet" else st]
                 for bc, (st, a, _l, _d, _k) in SOUPORCELL.items()]
    vireo = [[bc, d, pm, pd_, "50", d, "DA,DB", "0"] for bc, (d, pm, pd_) in VIREO.items()]
    sex = [[bc] + list(SEX.get(bc, ("", ""))) for bc in SOUPORCELL]
    inp = {
        "denovo_clusters": _write(tmp_path / "clusters.tsv", header, denovo),
        "known_clusters": (_write(tmp_path / "known_clusters.tsv", header, second) if known
                           else str(tmp_path / "absent_known_clusters.tsv")),
        "vireosnp_annotated": _write(tmp_path / "clusters_annotated.tsv", ["barcode", "status", "assignment"],
                                     annotated),
        "scores_full": str(tmp_path / "gpb.tsv"),
        "vireo_donor_ids": _write(tmp_path / "donor_ids.tsv",
                                  ["cell", "donor_id", "prob_max", "prob_doublet", "n_vars", "best_singlet",
                                   "best_doublet", "doublet_logLikRatio"], vireo),
        "known_genotypes_vcf": str(tmp_path / "known_genotypes.vcf"),
        "sex_joined": _write(tmp_path / "sex_calls.joined.tsv", ["barcode", "sex_call", "sex_confidence"], sex),
    }
    (tmp_path / "gpb.tsv").write_text(GPB)
    (tmp_path / "known_genotypes.vcf").write_text(_vcf())
    return inp


def run(tmp_path, low_conf_keep=True, known=True):
    inp = _capture(tmp_path, known=known)
    out = {"hier": str(tmp_path / "hierarchical_consensus.tsv"),
           "clusters": str(tmp_path / "hierarchical_clusters.tsv")}
    params = {"margin_min": 0.15, "sex_weight": 1.0, "min_cells_floor": 3, "low_conf_keep": low_conf_keep}
    sm = _StandIn(inp, out, str(tmp_path / "hierarchical_consensus.log"), params)
    runpy.run_path(str(SCRIPT), init_globals={"snakemake": sm})
    with open(out["hier"], newline="") as fh:
        cells = list(csv.reader(fh, delimiter="\t"))
    with open(out["clusters"], newline="") as fh:
        clusters = list(csv.reader(fh, delimiter="\t"))
    return cells, clusters


# The eleven original columns, as the script at the base writes them.
# barcode: cluster, donor, recovery_confidence, label_confidence, doublet_flag,
#          sex_call, cluster_sex, sex_concordant, denovo_known_agree, status
R = "0.8808"
EXPECTED_ORIGINAL = {
    "B01": ["0", "DA", R, "0.99", "False", "female", "female", "True", "True", "singlet"],
    "B02": ["0", "doublet", R, "0.0", "True", "", "female", "", "True", "doublet"],
    "B03": ["0", "doublet", R, "0.95", "True", "", "female", "", "True", "doublet"],
    "B04": ["", "doublet", "0.0", "0.99", "True", "", "unknown", "", "", "doublet"],
    "B05": ["0", "DA", R, "0.4286", "False", "female", "female", "True", "False", "recovered"],
    "B06": ["1", "DX", R, "0.3333", "False", "", "unknown", "", "True", "recovered"],
    "B07": ["1", "DX", R, "0.3333", "False", "", "unknown", "", "True", "recovered"],
    "B08": ["4", "DC", R, "0.5", "False", "", "unknown", "", "True", "low_cell"],
    "B09": ["4", "DC", R, "0.99", "False", "", "unknown", "", "True", "singlet"],
    "B10": ["", "", "0.5", "0.0", "False", "", "unknown", "", "", "unassigned"],
    "B12": ["2", "DB", R, "0.0833", "False", "male", "male", "True", "True", "recovered"],
    "B13": ["2", "DB", R, "0.85", "False", "male", "male", "True", "True", "recovered"],
    "B14": ["3", "DC", R, "0.3", "False", "", "unknown", "", "True", "recovered"],
    "B15": ["3", "DA", R, "0.8", "False", "", "unknown", "", "True", "low_conf"],
    "B16": ["0", "doublet", R, "0.0", "True", "male", "female", "False", "True", "doublet"],
    "B17": ["1", "DX", R, "0.3333", "False", "", "unknown", "", "True", "recovered"],
    "B18": ["2", "DB", R, "0.0833", "False", "male", "male", "True", "True", "recovered"],
    "B19": ["3", "DC", R, "0.3", "False", "", "unknown", "", "True", "recovered"],
    "B20": ["0", "DA", R, "0.4286", "False", "", "female", "", "True", "recovered"],
    "B21": ["0", "DB", R, "0.97", "False", "", "female", "", "True", "singlet"],
    "B22": ["6", "DY", R, "0.4", "False", "", "unknown", "", "True", "recovered"],
    "B23": ["6", "DY", R, "0.4", "False", "", "unknown", "", "True", "recovered"],
    "B24": ["6", "DY", R, "0.4", "False", "", "unknown", "", "True", "recovered"],
    "B25": ["7", "DZ", R, "0.95", "False", "", "unknown", "", "True", "low_cell"],
    "B11": ["", "DB", "", "0.98", "False", "", "unknown", "", "", "singlet"],
}

# backbone, recovery_rule, path_donor, doublet_sig_vireo, doublet_sig_vireo_ignored,
# doublet_sig_souporcell, doublet_sig_sex, donor_sex
F, T = "False", "True"
EXPECTED_APPENDED = {
    "B01": ["vireo", "", "DA", F, F, F, F, "female"],
    "B02": ["vireo_doublet", "", "", T, F, F, F, "unknown"],
    "B03": ["vireo", "", "DA", T, F, F, F, "female"],
    "B04": ["vireo", "", "DA", F, F, T, F, "female"],
    "B05": ["recovered", "cluster", "DA", F, F, F, F, "female"],
    "B06": ["recovered", "by_elimination", "DX", F, F, F, F, "unknown"],
    "B07": ["recovered", "by_elimination", "DX", T, T, F, F, "unknown"],
    "B08": ["recovered", "cluster", "DC", F, F, F, F, "female"],
    "B09": ["vireo", "", "DC", F, F, F, F, "female"],
    "B10": ["none", "", "", F, F, F, F, "unknown"],
    "B12": ["recovered", "cluster", "DB", F, F, F, F, "male"],
    "B13": ["vireo", "weak_vireo_confirmed", "DB", F, F, F, F, "male"],
    "B14": ["recovered", "cluster", "DC", F, F, F, F, "female"],
    "B15": ["vireo", "", "DA", F, F, F, F, "female"],
    "B16": ["vireo", "", "DA", F, F, F, T, "female"],
    "B17": ["recovered", "by_elimination", "DX", F, F, F, F, "unknown"],
    "B18": ["recovered", "cluster", "DB", F, F, F, F, "male"],
    "B19": ["recovered", "cluster", "DC", F, F, F, F, "female"],
    "B20": ["recovered", "cluster", "DA", T, T, F, F, "female"],
    "B21": ["vireo", "", "DB", F, F, F, F, "male"],
    "B22": ["recovered", "by_elimination", "DY", F, F, F, F, "unknown"],
    "B23": ["recovered", "by_elimination", "DY", F, F, F, F, "unknown"],
    "B24": ["recovered", "by_elimination", "DY", F, F, F, F, "unknown"],
    "B25": ["recovered", "by_elimination", "DZ", F, F, F, F, "unknown"],
    "B11": ["vireo", "", "DB", F, F, F, F, "male"],
}

EXPECTED_CLUSTERS = [
    ["0", "7", "DA", "0.4286", "vireo_majority", "3", "4", "DA", "0.25", "DA", "female", "True", "7", "DA", "False"],
    ["1", "3", "DB", "0.3333", "vireo_majority", "1", "1", "DB", "0.05", "DX", "unknown", "False", "8", "DB", "True"],
    ["2", "3", "DB", "0.0833", "gpb_best", "0", "0", "DB", "0.05", "DA", "male", "True", "9", "DA", "False"],
    ["3", "3", "DC", "0.3", "annotate_majority", "0", "0", "", "", "DC", "unknown", "", "6", "", "False"],
    ["4", "2", "DC", "0.5", "vireo_majority", "1", "1", "DC", "0.2", "DC", "unknown", "False", "5", "DC", "False"],
    ["5", "0", "", "", "", "", "0", "DA", "0.2", "", "", "False", "", "DA", ""],
    ["6", "3", "DY", "0.4", "by_elimination", "0", "0", "", "", "DY", "unknown", "", "4", "", "True"],
    ["7", "1", "DC", "0.95", "vireo_majority", "1", "1", "", "", "DZ", "unknown", "", "3", "", "True"],
]


@pytest.fixture
def result(tmp_path):
    return run(tmp_path)


def test_header_keeps_the_eleven_columns_and_appends_eight(result):
    cells, _ = result
    assert cells[0] == ORIGINAL + APPENDED


def test_row_order_is_souporcell_then_vireo_only(result):
    cells, _ = result
    assert [r[0] for r in cells[1:]] == list(SOUPORCELL) + ["B11"]


@pytest.mark.parametrize("bc", list(EXPECTED_ORIGINAL))
def test_original_columns(result, bc):
    cells, _ = result
    row = {r[0]: r for r in cells[1:]}[bc]
    assert row[1:11] == EXPECTED_ORIGINAL[bc]


@pytest.mark.parametrize("bc", list(EXPECTED_APPENDED))
def test_appended_columns(result, bc):
    cells, _ = result
    row = {r[0]: r for r in cells[1:]}[bc]
    assert row[11:] == EXPECTED_APPENDED[bc]


def test_doublet_flag_is_the_or_of_the_signals(result):
    cells, _ = result
    h = cells[0]
    for r in cells[1:]:
        v = dict(zip(h, r))
        sig = ((v["doublet_sig_vireo"] == T and v["doublet_sig_vireo_ignored"] == F)
               or v["doublet_sig_souporcell"] == T or v["doublet_sig_sex"] == T)
        assert (v["doublet_flag"] == T) == sig, v["barcode"]


def test_path_donor_equals_donor_unless_overwritten(result):
    cells, _ = result
    h = cells[0]
    for r in cells[1:]:
        v = dict(zip(h, r))
        if v["status"] not in ("doublet", "unassigned"):
            assert v["path_donor"] == v["donor"], v["barcode"]


def test_cluster_map(result):
    _, clusters = result
    assert clusters[0] == CLUSTER_COLUMNS
    assert clusters[1:] == EXPECTED_CLUSTERS


def test_low_conf_keep_false_drops_the_weak_call_but_keeps_its_path(tmp_path):
    cells, _ = run(tmp_path, low_conf_keep=False)
    row = {r[0]: r for r in cells[1:]}["B15"]
    assert row[1:11] == ["3", "", R, "0.8", "False", "", "unknown", "", "True", "unassigned"]
    assert row[11:] == ["vireo", "", "DA", F, F, F, F, "female"]


def test_without_a_second_run_the_majority_column_is_empty(tmp_path):
    cells, clusters = run(tmp_path, known=False)
    assert {r[9] for r in cells[1:]} == {""}
    assert {r[12] for r in clusters[1:]} == {""}
    # nothing else in the cluster map depends on the second run
    assert [r[:12] + r[13:] for r in clusters[1:]] == [r[:12] + r[13:] for r in EXPECTED_CLUSTERS]
