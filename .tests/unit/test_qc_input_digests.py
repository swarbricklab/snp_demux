"""The identity facts and checks of rule qc_input_digests (workflow/scripts/qc_input_digests.sh).

Each test runs the script itself under bash, with the bash arrays Snakemake
sets for a script rule, on tiny made-up files. bcftools is replaced by a small
stand-in that reads plain VCF text and prints what the bcftools calls of the
script and of rule subset_vcf print; the digest recipes are checked against
hashes of that text. Every negative control must fail its comparison and stop
the rule.
"""
import ast
import gzip
import hashlib
import os
import shlex
import subprocess
from types import SimpleNamespace

import pytest

from conftest import SCRIPTS

SCRIPT = SCRIPTS / "qc_input_digests.sh"

BCFTOOLS = r"""#!/usr/bin/env bash
# What the bcftools calls of qc_input_digests.sh and subset_vcf print, read from
# plain VCF text. Each call is logged to $BCFTOOLS_CALLS when it is set.
# STANDIN_REPEAT_REGION=1 writes a record twice when two regions share its
# position, as the bcftools manual warns overlapping regions can.
[ -z "${BCFTOOLS_CALLS:-}" ] || echo "$*" >>"$BCFTOOLS_CALLS"
case "$1 $2" in
"--version ") printf 'bcftools 1.13 (test stand-in)\nUsing htslib 1.13\n' ;;
"query -l") awk -F '\t' '/^#CHROM/ { for (i = 10; i <= NF; i++) print $i }' "$3" ;;
"query -f")
    case "$3" in *GT*) gt=1 ;; *) gt=0 ;; esac
    awk -F '\t' -v OFS='\t' -v gt=$gt '!/^#/ {
        line = $1 OFS $2 OFS $4 OFS $5
        if (gt && NF > 9) {
            n = split($9, keys, ":")
            for (j = 1; j <= n; j++) if (keys[j] == "GT") g = j
            for (i = 10; i <= NF; i++) { split($i, f, ":"); line = line OFS f[g] }
        }
        print line
    }' "$4" ;;
"view -H") awk '!/^#/' "$3" ;;
view*)
    vcf=$2
    shift 2
    out=/dev/stdout
    while [ $# -gt 0 ]; do
        case $1 in
        --regions-file) regions=$2; shift 2 ;;
        --samples) samples=$2; shift 2 ;;
        -Ov) shift ;;
        -o) out=$2; shift 2 ;;
        *) echo "unexpected argument: $1" >&2; exit 1 ;;
        esac
    done
    awk -F '	' -v OFS='	' -v samples="$samples" -v repeat="${STANDIN_REPEAT_REGION:-}" '
        FILENAME == ARGV[1] { if (!/^#/) at[$1 FS $2]++; next }
        /^##/ { print; next }
        {
            if (!/^#CHROM/ && !(($1 FS $2) in at)) next
            line = $1
            for (i = 2; i <= 9; i++) line = line OFS $i
        }
        /^#CHROM/ {
            n = split(samples, s, ",")
            for (i = 10; i <= NF; i++) col[$i] = i
            for (i = 1; i <= n; i++) line = line OFS s[i]
            print line
            next
        }
        {
            for (i = 1; i <= n; i++) line = line OFS $(col[s[i]])
            print line
            if (repeat && at[$1 FS $2] > 1) print line
        }' "$regions" "$vcf" >"$out"
    ;;
*) echo "unexpected arguments: $*" >&2; exit 1 ;;
esac
"""

SAMPLES = ["D1", "D2", "D3"]
# CHROM, POS, REF, ALT and the GT of D1, D2, D3. Position chr1:200 holds two
# records, and chr1:300 G>A is written twice with other carriers.
PANEL = [
    ("chr1", "100", "A", "G", "0/1", "0/0", "1/1"),
    ("chr1", "200", "C", "T", "0/0", "0/1", "0/0"),
    ("chr1", "200", "C", "A", "0/1", "0/0", "0/0"),
    ("chr1", "300", "G", "A", "0/1", "0/0", "1/1"),
    ("chr1", "300", "G", "A", "0/0", "0/1", "0/0"),
    ("chr2", "50", "T", "C", "1/1", "0/1", "0/0"),
    ("chr2", "80", "A", "C", "0/0", "0/0", "0/1"),
]
# cellsnp-lite writes chr1:200 in its own order and keeps one copy of chr1:300.
CELLSNP = [PANEL[0], PANEL[2], PANEL[1], PANEL[3], PANEL[6]]
# vartrix's variants.vcf: the second copy of chr1:300, with its genotypes.
VARTRIX = [PANEL[1], PANEL[4], PANEL[5]]
# The sheet's donors of the capture. D9 has no column in the panel, so the donor
# file subset_vcf writes holds D3 and D1, in that order, at cellsnp's positions.
DONOR_IDS = "D3,D9,D1"
DONOR_SAMPLES = ["D3", "D1"]
DONOR = [r for r in PANEL if (r[0], r[1]) in {(c[0], c[1]) for c in CELLSNP}]
BARCODES = ["BC%02d-1" % i for i in range(1, 26)]


def vcf(rows, samples=SAMPLES, columns=None):
    """VCF text: rows of CHROM POS REF ALT and one GT per panel sample, with the
    given samples (columns: their panel columns, in order)."""
    columns = columns if columns is not None else [SAMPLES.index(s) for s in samples]
    head = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
    lines = ["##fileformat=VCFv4.2", "\t".join(head + (["FORMAT"] + samples if samples else []))]
    for r in rows:
        gts = ["%s:0.5" % r[4 + c] for c in columns]
        lines.append("\t".join(list(r[:2]) + [".", r[2], r[3], ".", "PASS", "."] + (["GT:DS"] + gts if gts else [])))
    return "\n".join(lines) + "\n"


def sites(rows):
    return vcf(rows, samples=[])


def mtx(n_rows, n_cols, entries, kind="integer", comment="%"):
    lines = ["%%%%MatrixMarket matrix coordinate %s general" % kind, comment]
    lines.append("%d %d %d" % (n_rows, n_cols, len(entries)))
    lines += ["%d %d %d" % e for e in entries]
    return "\n".join(lines) + "\n"


def vartrix_entries():
    """ref and alt entries. Row 1: 20 lines with a count. Row 2: 22 lines, five
    of them with no count. Row 3: 3 lines."""
    ref, alt = [], []
    for j in range(1, 21):
        ref.append((1, j, 1))
        alt.append((1, j, 0))
    for j in range(1, 23):
        ref.append((2, j, 0 if j <= 5 else 2))
        alt.append((2, j, 0))
    for j in range(1, 4):
        ref.append((3, j, 0))
        alt.append((3, j, 1))
    return ref, alt


def inputs(tmp_path, **override):
    """Write the inputs of a capture whose files all belong together; a keyword
    replaces one file's text. subset_vcf's panel and sites are the panel and
    cellsnp-lite's list unless a keyword gives them their own text."""
    ref, alt = vartrix_entries()
    texts = {
        "panel": vcf(PANEL),
        "cellsnp_base": sites(CELLSNP),
        "cellsnp_barcodes": "".join(b + "\n" for b in BARCODES),
        "cellsnp_ad": mtx(len(CELLSNP), len(BARCODES), [(1, 1, 1)]),
        "cellsnp_dp": mtx(len(CELLSNP), len(BARCODES), [(1, 1, 2)]),
        "souporcell_barcodes": "".join(b + "\n" for b in reversed(BARCODES)),
        "souporcell_variants": vcf(VARTRIX),
        "souporcell_ref": mtx(len(VARTRIX), len(BARCODES), ref, "real", "% written by sprs"),
        "souporcell_alt": mtx(len(VARTRIX), len(BARCODES), alt, "real", "% written by sprs"),
        "panel_index": "",
    }
    texts.update(override)
    files = {}
    for name, text in texts.items():
        path = tmp_path / "in" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        files[name] = str(path)
    files.setdefault("donor_panel", files["panel"])
    files.setdefault("donor_panel_index", files["panel_index"])
    files.setdefault("donor_sites", files["cellsnp_base"])
    return files


def stand_in_env(tmp_path, **extra):
    """The environment with the bcftools stand-in first on PATH."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    stand_in = bin_dir / "bcftools"
    stand_in.write_text(BCFTOOLS)
    stand_in.chmod(0o755)
    return dict(os.environ, PATH="%s:%s" % (bin_dir, os.environ["PATH"]), **extra)


def run(tmp_path, files, on_mismatch="stop", donor_ids=DONOR_IDS, **env):
    """Run the script as Snakemake runs a bash script rule; return (result, facts)."""
    out = tmp_path / "qc" / "cap1" / "input_digests.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    log = tmp_path / "logs" / "input_digests.log"
    log.parent.mkdir(exist_ok=True)
    arrays = {
        "snakemake_input": files,
        "snakemake_output": {"digests": str(out)},
        "snakemake_log": {"0": str(log)},
        "snakemake_params": {"donor_ids": donor_ids, "on_mismatch": on_mismatch},
    }
    preamble = "".join(
        "declare -A %s=(%s)\n"
        % (name, " ".join("[%s]=%s" % (k, shlex.quote(v)) for k, v in values.items()))
        for name, values in arrays.items()
    )
    script = preamble + "source %s\n" % shlex.quote(str(SCRIPT))
    result = subprocess.run(["bash", "-c", script], env=stand_in_env(tmp_path, **env), capture_output=True, text=True)
    facts = {}
    if out.exists():
        lines = out.read_text().split("\n")
        assert lines[0] == "key\tvalue"
        for line in lines[1:-1]:
            key, value = line.split("\t", 1)
            facts.setdefault(key, []).append(value)
    assert not list(out.parent.glob(".input_digests.*")), "the work folder is left behind"
    return result, facts


def one(facts, key):
    assert len(facts[key]) == 1, key
    return facts[key][0]


def result_of(facts, name):
    return one(facts, "identity.%s.result" % name)


def sha(text):
    return hashlib.sha256(text.encode()).hexdigest()


COMPARISONS = [
    "pileup_cellsnp.rows_equal_matrix_rows",
    "pileup_cellsnp.barcodes_equal_matrix_columns",
    "pileup_cellsnp.matrix_lines_equal_header_entries",
    "pileup_souporcell.rows_equal_matrix_rows",
    "pileup_souporcell.barcodes_equal_matrix_columns",
    "pileup_souporcell.matrix_lines_equal_header_entries",
    "pileup_souporcell.matrix_lines_paired",
    "pileup_cellsnp.rows_ordered_subset_of_panel",
    "pileup_souporcell.rows_ordered_subset_of_panel",
    "barcode_axes_equal_as_sets",
    "pileup_souporcell.samples_ordered_subset_of_panel",
    "pileup_souporcell.genotypes_equal_panel",
    "donor_file.records_positional_selection_of_panel",
]


def test_inputs_that_belong_together_pass(tmp_path):
    res, facts = run(tmp_path, inputs(tmp_path))
    assert res.returncode == 0, res.stderr
    assert sorted(k[len("identity.") : -len(".result")] for k in facts if k.endswith(".result")) == sorted(COMPARISONS)
    for name in COMPARISONS:
        assert result_of(facts, name) == "pass", (name, facts["identity.%s.detail" % name])
    assert one(facts, "identity.pileup_cellsnp.rows_ordered_subset_of_panel.status") == "reconstructed"
    assert one(facts, "identity.barcode_axes_equal_as_sets.status") == "compared"
    assert facts["panel.samples"] == SAMPLES
    assert facts["donor_file.samples"] == DONOR_SAMPLES
    assert one(facts, "donor_file.source") == "recomputed"
    assert one(facts, "donor_file.n_rows_genotype_differs") == "0"
    assert one(facts, "tool.bcftools_version") == "bcftools 1.13 (test stand-in)"
    counts = {
        "panel.n_records": "7",
        "panel.n_records_repeated_allele": "1",
        "pileup_cellsnp.n_rows": "5",
        "pileup_cellsnp.n_rows_found_in_panel_order": "5",
        "pileup_cellsnp.n_rows_reordered_at_position": "1",
        "pileup_cellsnp.n_rows_at_repeated_allele": "1",
        "pileup_cellsnp.n_panel_records_at_row_positions": "6",
        "pileup_souporcell.n_rows_genotype_differs": "0",
        "donor_file.n_rows": "6",
        # Both copies of chr1:300 G>A carry cellsnp's one allele.
        "donor_file.n_records_allele_in_cellsnp": "6",
        "donor_file.n_cellsnp_rows_matched_by_allele": "5",
        "pileup_souporcell.n_rows_20_lines": "2",
        "pileup_souporcell.n_rows_20_lines_with_count": "1",
        "pileup_souporcell.n_lines_unpaired": "0",
        "pileup_souporcell.ref_n_lines": "45",
        "pileup_souporcell.ref_n_entries": "45",
        "pileup_cellsnp.ad_n_lines": "1",
        "pileup_popscle.status": "not_read",
        "donor_file.n_panel_records_at_site_positions": "6",
    }
    assert {k: one(facts, k) for k in counts} == counts


def test_digests_follow_their_recipes(tmp_path):
    files = inputs(tmp_path)
    res, facts = run(tmp_path, files)
    assert res.returncode == 0, res.stderr
    allele_lines = lambda rows: "".join("\t".join(r[:4]) + "\n" for r in rows)  # noqa: E731
    assert one(facts, "panel.site_axis_sha256") == sha(allele_lines(PANEL))
    assert one(facts, "panel.panel_samples_sha256") == sha("D1\nD2\nD3\n")
    records = [line for line in vcf(PANEL).split("\n")[2:] if line]
    assert one(facts, "panel.panel_records_sha256") == sha("".join(r + "\n" for r in records))
    assert one(facts, "pileup_cellsnp.row_axis_sha256") == sha(allele_lines(CELLSNP))
    assert one(facts, "pileup_souporcell.row_axis_sha256") == sha(allele_lines(VARTRIX))
    for name, key in (
        ("souporcell_barcodes", "pileup_souporcell.barcode_axis_sha256"),
        ("cellsnp_ad", "pileup_cellsnp.ad_sha256"),
        ("cellsnp_dp", "pileup_cellsnp.dp_sha256"),
        ("souporcell_ref", "pileup_souporcell.ref_sha256"),
        ("souporcell_alt", "pileup_souporcell.alt_sha256"),
    ):
        with open(files[name], "rb") as handle:
            assert one(facts, key) == hashlib.sha256(handle.read()).hexdigest(), name


def test_popscle_files_are_digested_when_given(tmp_path):
    files = inputs(tmp_path)
    paths = []
    for part in ("var", "cel", "plp", "umi"):
        path = tmp_path / "in" / ("pileup.%s.gz" % part)
        with gzip.open(str(path), "wt") as handle:
            handle.write("made up %s\n" % part)
        paths.append(str(path))
    files["popscle"] = " ".join(paths)
    res, facts = run(tmp_path, files)
    assert res.returncode == 0, res.stderr
    assert one(facts, "pileup_popscle.status") == "read"
    assert one(facts, "pileup_popscle.var_sha256") == sha("made up var\n")
    assert one(facts, "pileup_popscle.umi_sha256") == sha("made up umi\n")


def test_an_axis_in_another_order_changes_its_digest_only(tmp_path):
    _, before = run(tmp_path / "a", inputs(tmp_path / "a"))
    reordered = "".join(b + "\n" for b in BARCODES[1:] + BARCODES[:1])
    res, after = run(tmp_path / "b", inputs(tmp_path / "b", cellsnp_barcodes=reordered))
    assert res.returncode == 0, res.stderr
    key = "pileup_cellsnp.barcode_axis_sha256"
    assert one(before, key) != one(after, key)
    assert result_of(after, "barcode_axes_equal_as_sets") == "pass"


def test_repeated_allele_and_repeated_emission_do_not_break_the_walk(tmp_path):
    # The scan writes chr2:80 twice; the matrices have a row for each.
    rows = CELLSNP + [PANEL[6]]
    files = inputs(
        tmp_path,
        cellsnp_base=sites(rows),
        cellsnp_ad=mtx(len(rows), len(BARCODES), [(1, 1, 1)]),
        cellsnp_dp=mtx(len(rows), len(BARCODES), [(1, 1, 2)]),
    )
    res, facts = run(tmp_path, files)
    assert res.returncode == 0, res.stderr
    assert result_of(facts, "pileup_cellsnp.rows_ordered_subset_of_panel") == "pass"
    assert one(facts, "pileup_cellsnp.n_rows_repeated_emission") == "1"
    assert one(facts, "pileup_cellsnp.n_rows_found_in_panel_order") == "6"
    # The second copy of chr1:300 in variants.vcf is matched by its genotypes.
    assert one(facts, "pileup_souporcell.n_rows_at_repeated_allele") == "1"
    assert result_of(facts, "pileup_souporcell.genotypes_equal_panel") == "pass"


def failed(tmp_path, comparison, env=None, **override):
    env = env or {}
    res, facts = run(tmp_path, inputs(tmp_path, **override), "stop", **env)
    assert res.returncode != 0
    assert comparison in res.stderr
    assert not facts
    res, facts = run(tmp_path, inputs(tmp_path, **override), "record", **env)
    assert res.returncode == 0, res.stderr
    assert result_of(facts, comparison) == "fail"
    assert comparison in res.stderr and "record" in res.stderr
    return facts


def test_exchanged_donor_genotypes_fail(tmp_path):
    # D1's and D2's genotypes exchanged at the same sites, the header unchanged.
    exchanged = vcf(VARTRIX, SAMPLES, columns=[1, 0, 2])
    facts = failed(tmp_path, "pileup_souporcell.genotypes_equal_panel", souporcell_variants=exchanged)
    assert result_of(facts, "pileup_souporcell.rows_ordered_subset_of_panel") == "pass"
    assert one(facts, "pileup_souporcell.n_rows_genotype_differs") == "3"
    assert one(facts, "pileup_souporcell.first_genotype_difference") == (
        "row 1 chr1 200 C T 0/1 0/0 0/0; panel chr1 200 C T 0/0 0/1 0/0"
    )


def test_reordered_donor_columns_fail(tmp_path):
    # The same genotypes under each name, with the columns in another order.
    reordered = vcf(VARTRIX, ["D2", "D1", "D3"])
    facts = failed(tmp_path, "pileup_souporcell.samples_ordered_subset_of_panel", souporcell_variants=reordered)
    assert result_of(facts, "pileup_souporcell.genotypes_equal_panel") == "pass"


def test_a_matrix_that_disagrees_with_its_axis_fails(tmp_path):
    ad = mtx(len(CELLSNP) + 1, len(BARCODES), [(1, 1, 1)])
    facts = failed(tmp_path, "pileup_cellsnp.rows_equal_matrix_rows", cellsnp_ad=ad)
    assert "AD has 6 rows" in one(facts, "identity.pileup_cellsnp.rows_equal_matrix_rows.detail")
    # DP alone with a row more.
    dp = mtx(len(CELLSNP) + 1, len(BARCODES), [(1, 1, 2)])
    failed(tmp_path / "dp", "pileup_cellsnp.rows_equal_matrix_rows", cellsnp_dp=dp)
    ref, _ = vartrix_entries()
    narrow = mtx(len(VARTRIX), len(BARCODES) - 1, ref, "real", "% written by sprs")
    failed(tmp_path / "b", "pileup_souporcell.barcodes_equal_matrix_columns", souporcell_ref=narrow)


def test_a_matrix_short_of_its_header_entries_fails(tmp_path):
    text = mtx(len(CELLSNP), len(BARCODES), [(1, 1, 1), (2, 1, 1)])
    short = "".join(text.splitlines(True)[:-1])
    facts = failed(tmp_path, "pileup_cellsnp.matrix_lines_equal_header_entries", cellsnp_ad=short)
    assert "AD has 1 entry lines and its header says 2" in one(
        facts, "identity.pileup_cellsnp.matrix_lines_equal_header_entries.detail"
    )


def test_ref_and_alt_lines_that_do_not_pair_fail(tmp_path):
    # One line of alt.mtx names another barcode in the same row.
    ref, alt = vartrix_entries()
    alt[0] = (1, 25, 0)
    facts = failed(
        tmp_path,
        "pileup_souporcell.matrix_lines_paired",
        souporcell_alt=mtx(len(VARTRIX), len(BARCODES), alt, "real", "% written by sprs"),
    )
    assert one(facts, "pileup_souporcell.n_lines_unpaired") == "1"


def test_phased_genotypes_equal_unphased_ones(tmp_path):
    phased = vcf(VARTRIX).replace("0/1:", "0|1:")
    assert "0|1" in phased
    res, facts = run(tmp_path, inputs(tmp_path, souporcell_variants=phased))
    assert res.returncode == 0, res.stderr
    assert result_of(facts, "pileup_souporcell.genotypes_equal_panel") == "pass"


def test_a_phased_panel_equals_unphased_rows(tmp_path):
    phased = vcf(PANEL).replace("0/1:", "0|1:")
    assert "0|1" in phased
    res, facts = run(tmp_path, inputs(tmp_path, panel=phased))
    assert res.returncode == 0, res.stderr
    assert result_of(facts, "pileup_souporcell.genotypes_equal_panel") == "pass"
    assert result_of(facts, "donor_file.records_positional_selection_of_panel") == "pass"


def test_a_donor_record_longer_than_one_base_is_not_matchable(tmp_path):
    # chr2:90 AT>A: vireo reads only records with a one-base REF and ALT.
    indel = ("chr2", "90", "AT", "A", "0/1", "0/0", "0/0")
    panel = PANEL + [indel]
    rows = CELLSNP + [indel]
    files = inputs(
        tmp_path,
        panel=vcf(panel),
        cellsnp_base=sites(rows),
        cellsnp_ad=mtx(len(rows), len(BARCODES), [(1, 1, 1)]),
        cellsnp_dp=mtx(len(rows), len(BARCODES), [(1, 1, 2)]),
    )
    res, facts = run(tmp_path, files)
    assert res.returncode == 0, res.stderr
    assert one(facts, "donor_file.n_rows") == "7"
    assert one(facts, "donor_file.n_records_allele_in_cellsnp") == "7"
    assert one(facts, "donor_file.n_cellsnp_rows_matched_by_allele") == "5"


def test_rows_out_of_panel_order_fail(tmp_path):
    rows = [PANEL[0], PANEL[2], PANEL[1], PANEL[6], PANEL[3]]
    facts = failed(tmp_path, "pileup_cellsnp.rows_ordered_subset_of_panel", cellsnp_base=sites(rows))
    assert one(facts, "pileup_cellsnp.first_row_not_found") == "row 5 chr1 300 G A"


def test_a_row_not_in_the_panel_fails(tmp_path):
    rows = VARTRIX[:1] + [("chr1", "250", "A", "T", "0/0", "0/0", "0/0")] + VARTRIX[1:]
    variants = vcf(rows)
    ref, alt = vartrix_entries()
    facts = failed(
        tmp_path,
        "pileup_souporcell.rows_ordered_subset_of_panel",
        souporcell_variants=variants,
        souporcell_ref=mtx(4, len(BARCODES), ref, "real", "% written by sprs"),
        souporcell_alt=mtx(4, len(BARCODES), alt, "real", "% written by sprs"),
    )
    assert one(facts, "pileup_souporcell.n_rows_found_in_panel_order") == "1"


def test_a_selection_that_repeats_records_fails(tmp_path):
    # Two of cellsnp's rows share chr1:200; a selection that writes each record
    # there twice no longer matches the panel's records at cellsnp's positions.
    facts = failed(tmp_path, "donor_file.records_positional_selection_of_panel", env={"STANDIN_REPEAT_REGION": "1"})
    assert one(facts, "donor_file.n_rows") == "8"
    assert one(facts, "donor_file.n_rows_repeated_emission") == "2"


def subset_vcf_shell():
    """The shell block of rule subset_vcf, as written in workflow/rules/vireo.smk."""
    text = (SCRIPTS.parent / "rules" / "vireo.smk").read_text()
    rule = text.split("\nrule subset_vcf:\n", 1)[1].split("\nrule ", 1)[0]
    return rule.split('shell:\n        """', 1)[1].split('"""', 1)[0]


def test_the_donor_file_is_recomputed_with_subset_vcfs_own_calls(tmp_path):
    # subset_vcf's panel is another file than the panel digested here: a filtered
    # panel without chr1:100. The recomputation must cut from subset_vcf's.
    files = inputs(tmp_path, donor_panel=vcf(PANEL[1:]), donor_panel_index="")
    donor_subset = tmp_path / "donor_subset.vcf"
    # Rule subset_vcf, rendered as Snakemake renders a shell block.
    shell = ast.literal_eval('"""' + subset_vcf_shell() + '"""').format(
        input=SimpleNamespace(vcf=files["donor_panel"], idx=files["donor_panel_index"], base=files["donor_sites"]),
        output=SimpleNamespace(donor_subset=donor_subset),
        params=SimpleNamespace(donor_ids=DONOR_IDS),
        log=tmp_path / "subset_vcf.log",
        wildcards=SimpleNamespace(capture_id="cap1"),
    )
    subset_calls = tmp_path / "subset_vcf.calls"
    env = stand_in_env(tmp_path, BCFTOOLS_CALLS=str(subset_calls))
    done = subprocess.run(["bash", "-c", "set -euo pipefail\n" + shell], env=env, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    our_calls = tmp_path / "qc_input_digests.calls"
    res, facts = run(tmp_path, files, BCFTOOLS_CALLS=str(our_calls))
    assert res.returncode == 0, res.stderr

    # The same bcftools calls, but that subset_vcf writes its output to a file.
    selection = "view %s --regions-file %s --samples D3,D1 -Ov" % (files["donor_panel"], files["donor_sites"])
    subset = subset_calls.read_text().splitlines()
    ours = our_calls.read_text().splitlines()
    assert subset == ["query -l %s" % files["donor_panel"], "%s -o %s" % (selection, donor_subset)]
    assert subset[0] in ours and selection in ours

    # The same records and samples as the file subset_vcf wrote, walked against
    # subset_vcf's panel.
    records = [line for line in donor_subset.read_text().splitlines(True) if not line.startswith("#")]
    assert len(records) == 5
    assert one(facts, "donor_file.records_sha256") == sha("".join(records))
    assert facts["donor_file.samples"] == DONOR_SAMPLES
    assert result_of(facts, "donor_file.records_positional_selection_of_panel") == "pass"
    assert one(facts, "donor_panel.n_records") == "6"
    assert one(facts, "panel.n_records") == "7"


def test_the_rule_takes_subset_vcfs_own_inputs():
    rules = (SCRIPTS.parent / "rules" / "qc.smk").read_text()
    rule = rules.split("\nrule qc_input_digests:\n", 1)[1].split("\nrule ", 1)[0]
    for line in (
        "donor_panel=rules.subset_vcf.input.vcf,",
        "donor_panel_index=rules.subset_vcf.input.idx,",
        "donor_sites=rules.subset_vcf.input.base,",
        "donor_ids=rules.subset_vcf.params.donor_ids,",
    ):
        assert line in rule, line


def test_donors_are_looked_up_without_a_pipe():
    # grep -q leaving a pipe early can kill printf with SIGPIPE under pipefail,
    # and a present donor is then read as absent.
    assert "grep -q" not in SCRIPT.read_text()


def test_barcode_axes_with_other_members_fail(tmp_path):
    other = "".join(b + "\n" for b in BARCODES[:-1] + ["BC99-1"])
    failed(tmp_path, "barcode_axes_equal_as_sets", souporcell_barcodes=other)


def test_a_barcode_only_vartrix_lists_fails(tmp_path):
    # vartrix's list is cellsnp-lite's and one more, with a column for it.
    more = "".join(b + "\n" for b in BARCODES + ["BC99-1"])
    ref, alt = vartrix_entries()
    facts = failed(
        tmp_path,
        "barcode_axes_equal_as_sets",
        souporcell_barcodes=more,
        souporcell_ref=mtx(len(VARTRIX), len(BARCODES) + 1, ref, "real", "% written by sprs"),
        souporcell_alt=mtx(len(VARTRIX), len(BARCODES) + 1, alt, "real", "% written by sprs"),
    )
    assert one(facts, "identity.barcode_axes_equal_as_sets.detail").startswith("0 cellsnp barcodes")


def test_the_script_is_the_rules_script():
    rules = (SCRIPTS.parent / "rules" / "qc.smk").read_text()
    assert 'script:\n        "../scripts/qc_input_digests.sh"' in rules
