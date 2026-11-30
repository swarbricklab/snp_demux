"""The donor count that rule `vireo` passes as --nDonor (workflow/rules/vireo.smk).

The rule counts the sample columns of the donor file's #CHROM line. The test
takes that line from the rule file, renders it as Snakemake does (Python string
escapes, then `{}` formatting) and runs it under bash in Snakemake's strict mode.
"""
import ast
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

RULES = Path(__file__).resolve().parents[2] / "workflow" / "rules" / "vireo.smk"

FIXED = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]


def count_line():
    """The one `n=$(...)` line of rule vireo's shell, as written in the rule file."""
    rule = RULES.read_text().split("\nrule vireo:\n", 1)[1].split("\nrule ", 1)[0]
    lines = [s.strip() for s in rule.splitlines() if s.strip().startswith("n=$(")]
    assert len(lines) == 1, lines
    return lines[0]


def run_count(tmp_path, text):
    vcf = tmp_path / "donor_subset.vcf"
    vcf.write_text(text)
    line = ast.literal_eval('"""' + count_line() + '"""')
    cmd = line.format(input=SimpleNamespace(donor_vcf=vcf))
    script = "set -euo pipefail\n" + cmd + '\nprintf "%s" "$n"\n'
    return subprocess.run(["bash", "-c", script], capture_output=True, text=True)


def donor_vcf(samples, format_column=True):
    """A tiny VCF whose #CHROM line names `samples` (made-up ids)."""
    header = FIXED + (["FORMAT"] + samples if format_column else [])
    record = ["chr1", "100", ".", "A", "G", ".", ".", "."]
    if format_column:
        record += ["GT"] + ["0/1"] * len(samples)
    return "".join(
        [
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr1>\n",
            # A meta line that names the header line: only the line whose first
            # field is #CHROM may be counted.
            '##INFO=<ID=XC,Number=1,Type=String,Description="Copied from #CHROM">\n',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
            "\t".join(header) + "\n",
            "\t".join(record) + "\n",
        ]
    )


def test_counts_the_header_samples(tmp_path):
    res = run_count(tmp_path, donor_vcf(["D1", "D2", "D3"]))
    assert res.returncode == 0, res.stderr
    assert res.stdout == "3"


def test_declared_donor_absent_from_the_file_is_not_counted(tmp_path):
    # The sheet declares three donors; D2 has no genotype, so subset_vcf
    # writes two columns and vireo is told two donors, not the roster's three.
    roster = ["D1", "D2", "D3"]
    res = run_count(tmp_path, donor_vcf(["D1", "D3"]))
    assert res.returncode == 0, res.stderr
    assert res.stdout == "2"
    assert int(res.stdout) != len(roster)


def test_ids_are_counted_as_opaque_tab_separated_columns(tmp_path):
    res = run_count(tmp_path, donor_vcf(["007", "donor one", "D-3_x"]))
    assert res.returncode == 0, res.stderr
    assert res.stdout == "3"


@pytest.mark.parametrize("format_column", [True, False])
def test_no_sample_counts_zero(tmp_path, format_column):
    # bcftools writes no FORMAT column when it removes every sample.
    res = run_count(tmp_path, donor_vcf([], format_column=format_column))
    assert res.returncode == 0, res.stderr
    assert res.stdout == "0"


def test_reads_no_further_than_the_chrom_line(tmp_path):
    # awk stops at the #CHROM line, so nothing after it is read: a later line
    # that also starts with #CHROM does not change the count.
    later = "\t".join(FIXED + ["FORMAT", "E1"]) + "\n"
    res = run_count(tmp_path, donor_vcf(["D1", "D2", "D3"]) + later)
    assert res.returncode == 0, res.stderr
    assert res.stdout == "3"


def test_no_chrom_line_fails(tmp_path):
    res = run_count(tmp_path, "##fileformat=VCFv4.2\n")
    assert res.returncode != 0
    assert res.stdout == ""
