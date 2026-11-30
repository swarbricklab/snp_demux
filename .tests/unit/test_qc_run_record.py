"""Tests of workflow/scripts/qc_run_record.py, which writes qc/<capture_id>/run.json.

The digests, ids and git objects are made up. Every negative control must fail:
a table that fails the column dictionary, an axis swapped for another of the
same length, which only a recorded digest can show, and a tool's donor list
that lost a donor."""
import ast
import gzip
import json
import re
from types import SimpleNamespace

import pytest

from conftest import SCRIPTS, load_script

qrr = load_script("qc_run_record")

D = {name: (name[0] * 64) for name in "abcdefghijk"}  # made-up SHA-256 digests
COMMIT = "1" * 40
OTHER_COMMIT = "2" * 40
BARCODES = ["AAAC-1", "AAAG-1", "AAAT-1"]
SHELL_COMPARISONS = [
    "pileup_cellsnp.rows_ordered_subset_of_panel",
    "pileup_souporcell.rows_ordered_subset_of_panel",
    "pileup_souporcell.samples_ordered_subset_of_panel",
    "pileup_souporcell.genotypes_equal_panel",
]


def digests_text(**change):
    """input_digests.tsv of a capture whose files belong together; a keyword
    (group__field) replaces one value."""
    facts = [
        ("tool.bcftools_version", "bcftools 1.13"),
        ("panel.site_axis_sha256", D["a"]),
        ("panel.panel_samples_sha256", D["b"]),
        ("panel.panel_records_sha256", D["c"]),
        ("panel.n_samples", "2"),
        ("panel.samples", "007"),
        ("panel.samples", "D2"),
        ("panel.n_records", "9"),
        ("pileup_cellsnp.n_rows", "5"),
        ("pileup_cellsnp.row_axis_sha256", D["d"]),
        ("pileup_cellsnp.barcode_axis_sha256", D["e"]),
        ("pileup_souporcell.n_rows", "3"),
        ("pileup_souporcell.row_axis_sha256", D["f"]),
        ("pileup_souporcell.barcode_axis_sha256", D["g"]),
        ("pileup_cellsnp.ad_sha256", D["h"]),
        ("pileup_cellsnp.dp_sha256", D["i"]),
        ("pileup_cellsnp.ad_n_rows", "5"),
        ("pileup_souporcell.ref_sha256", D["j"]),
        ("pileup_souporcell.alt_sha256", D["k"]),
        ("pileup_souporcell.samples", "007"),
        ("pileup_souporcell.samples", "D2"),
        ("donor_file.n_rows", "6"),
        ("donor_file.samples", "D2"),
    ]
    facts = [(k, change.pop(k.replace(".", "__"), v)) for k, v in facts]
    assert not change, change
    for name in SHELL_COMPARISONS:
        facts += [
            ("identity.%s.status" % name, "reconstructed"),
            ("identity.%s.result" % name, "pass"),
            ("identity.%s.detail" % name, "made up"),
        ]
    return "key\tvalue\n" + "".join("%s\t%s\n" % f for f in facts)


def clusters_text(assignments):
    lines = ["barcode\tstatus\tassignment\tlog_prob_singleton"]
    lines += ["%s\tsinglet\t%s\t-1.5" % (b, a) for b, a in zip(BARCODES, assignments)]
    return "\n".join(lines) + "\n"


def git_checkout(root, commit=COMMIT):
    (root / ".git" / "refs" / "heads").mkdir(parents=True)
    (root / ".git" / "HEAD").write_text("ref: refs/heads/main\n")
    (root / ".git" / "refs" / "heads" / "main").write_text(commit + "\n")
    return root


def known_genotypes_text(samples):
    head = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + samples
    record = ["chr1", "100", ".", "A", "G", ".", ".", ".", "GT"] + ["0/1"] * len(samples)
    return "##fileformat=VCFv4.2\n" + "\t".join(head) + "\n" + "\t".join(record) + "\n"


def write_vireo_donors(path, donors):
    with gzip.open(str(path), "wt") as handle:
        handle.write("\t".join(["cell"] + donors) + "\n" + "\t".join(["AAAC-1"] + ["0.5"] * len(donors)) + "\n")


# The sheet lists 007, D2 and D3; the panel has columns for 007 and D2.
EXPECTED = ["007", "D2"]


def capture(tmp_path, digests=None, de_novo=("0", "1", "1"), tables=(), record=None, kg=None, vireo=None):
    """The keyword arguments of qc_run_record.run for a made-up capture."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    write_vireo_donors(tmp_path / "prob_singlet.tsv.gz", EXPECTED if vireo is None else vireo)
    files = {
        "known_genotypes.vcf": known_genotypes_text(EXPECTED if kg is None else kg),
        "digests": digests or digests_text(),
        "known.tsv": clusters_text(["0", "1", "0"]),
        "de_novo.tsv": clusters_text(de_novo),
        "cellsnp_barcodes": "".join(b + "\n" for b in BARCODES),
        "souporcell_barcodes": "".join(b + "\n" for b in reversed(BARCODES)),
        "qc_columns.tsv": DICTIONARY,
    }
    for name, text in files.items():
        (tmp_path / name).write_text(text)
    if record is not None:
        (tmp_path / "pileup_run.json").write_text(json.dumps(record))
    root = tmp_path / "workflow_root"
    if not root.exists():
        git_checkout(root)
    return dict(
        capture_id="cap1",
        digests=str(tmp_path / "digests"),
        clusters={"known_genotypes": str(tmp_path / "known.tsv"), "de_novo": str(tmp_path / "de_novo.tsv")},
        barcodes={
            "pileup_cellsnp": str(tmp_path / "cellsnp_barcodes"),
            "pileup_souporcell": str(tmp_path / "souporcell_barcodes"),
        },
        known_genotypes=str(tmp_path / "known_genotypes.vcf"),
        vireo_donors=str(tmp_path / "prob_singlet.tsv.gz"),
        dictionary=str(tmp_path / "qc_columns.tsv"),
        tables=list(tables),
        pileup_record=str(tmp_path / "pileup_run.json") if record is not None else "",
        parameters={"genotype_field": "GT", "souporcell": {"min_ref": 10, "restarts": 100}},
        containers={"bcftools": "docker://example/bcftools:1"},
        solves={"souporcell": {"known_genotypes": {"rule": "first"}, "de_novo": {"rule": "second", "seed": 4}}},
        sheet_rows=[["cap1", "S1", "007"], ["cap1", "S2", "D2"], ["cap1", "S3", "D3"]],
        capture_row={"columns": ["capture_id", "platform", "chip"], "values": ["cap1", "short", ""]},
        sex_calls="",
        consumer_commit="",
        on_mismatch="stop",
        workflow_root=str(root),
    )


HEADER = "table column key_position type unit numerator denominator blind_to written_by definition values location presence"
DICTIONARY = (
    "\t".join(HEADER.split())
    + "\n"
    + "".join(
        "\t".join(["cells.demux", c, k, t, "cell", "", "", "", "qc_cells", "made up", "", "capture", "required"]) + "\n"
        for c, k, t in [("capture_id", "1", "id"), ("barcode", "2", "id"), ("n_sites", "", "int")]
    )
)
TABLE_ENTRY = {"name": "cells.demux.tsv", "rule": "qc_cells", "domain": "predemux_cells"}


def build(tmp_path, de_novo=("0", "1", "1"), **change):
    kwargs = capture(tmp_path, de_novo=de_novo)
    kwargs.update(change)
    return qrr.build(**kwargs)[0]


def test_run_id_ignores_the_commits_and_the_tables(tmp_path):
    base = build(tmp_path / "a")
    other_root = git_checkout(tmp_path / "other_root", OTHER_COMMIT)
    table = tmp_path / "cells.demux.tsv"
    table.write_text("capture_id\tbarcode\tn_sites\ncap1\tAAAC-1\t3\n")
    changed = build(
        tmp_path / "a",
        workflow_root=str(other_root),
        consumer_commit="abc1234",
        tables=[(TABLE_ENTRY, str(table))],
        de_novo=("1", "0", "0"),
    )
    assert changed["git_commit"] == OTHER_COMMIT != base["git_commit"]
    assert changed["tables"] and not base["tables"]
    assert changed["run_id"] == base["run_id"]
    assert re.match(r"^[0-9a-f]{16}$", base["run_id"])


def test_run_id_changes_with_a_parameter_or_an_input_digest(tmp_path):
    base = build(tmp_path / "a")
    parameter = build(tmp_path / "a", parameters={"genotype_field": "GT", "souporcell": {"min_ref": 5, "restarts": 100}})
    kwargs = capture(tmp_path / "b", digests=digests_text(panel__panel_records_sha256=D["g"]))
    kwargs["on_mismatch"] = "record"
    digest = qrr.build(**kwargs)[0]
    assert len({base["run_id"], parameter["run_id"], digest["run_id"]}) == 3


def test_two_runs_write_the_same_bytes_and_no_time_host_or_path(tmp_path):
    kwargs = capture(tmp_path)
    qrr.run(str(tmp_path / "one.json"), **kwargs)
    qrr.run(str(tmp_path / "two.json"), **kwargs)
    one = (tmp_path / "one.json").read_bytes()
    assert one == (tmp_path / "two.json").read_bytes()
    text = one.decode()
    assert str(tmp_path) not in text
    record = json.loads(text)
    assert not re.search(r"time|date|host", " ".join(record))
    assert text == json.dumps(record, sort_keys=True, indent=1) + "\n"
    assert record["module"] == "snp_demux" and record["units_version"] == 1
    assert record["tool_versions"] == {"bcftools": "bcftools 1.13"}
    assert "tool" not in record["inputs"]
    assert record["inputs"]["panel"]["samples"] == ["007", "D2"]
    assert record["inputs"]["sex_calls"] == {"status": "not_configured", "sha256": ""}
    assert record["identity"]["pileup_record"] == "not_configured"
    # A count is an int in the JSON, a matrix dimension too.
    assert record["inputs"]["pileup_cellsnp"]["ad_n_rows"] == 5
    assert record["inputs"]["sample_sheet"]["panel_donors"] == EXPECTED
    assert record["inputs"]["captures_sheet"] == {
        "columns": ["capture_id", "platform", "chip"],
        "row_sha256": qrr.sha256_text("cap1\tshort\t\n"),
    }


def test_git_commit_from_a_folder_a_gitfile_a_detached_head_and_a_packed_ref(tmp_path):
    plain = git_checkout(tmp_path / "plain")
    assert qrr.git_commit(plain) == (COMMIT, "read")

    # A worktree: .git is a file naming its folder, whose commondir holds the refs.
    common = git_checkout(tmp_path / "main") / ".git"
    (common / "refs" / "heads" / "branch").write_text(OTHER_COMMIT + "\n")
    worktree_dir = common / "worktrees" / "wt"
    worktree_dir.mkdir(parents=True)
    (worktree_dir / "HEAD").write_text("ref: refs/heads/branch\n")
    (worktree_dir / "commondir").write_text("../..\n")
    worktree = tmp_path / "wt"
    worktree.mkdir()
    (worktree / ".git").write_text("gitdir: %s\n" % worktree_dir)
    assert qrr.git_commit(worktree) == (OTHER_COMMIT, "read")

    # A submodule: a relative gitdir.
    module_dir = tmp_path / "super" / ".git" / "modules" / "sub"
    module_dir.mkdir(parents=True)
    (module_dir / "HEAD").write_text(COMMIT + "\n")
    sub = tmp_path / "super" / "sub"
    sub.mkdir()
    (sub / ".git").write_text("gitdir: ../.git/modules/sub\n")
    assert qrr.git_commit(sub) == (COMMIT, "read")

    packed = tmp_path / "packed"
    (packed / ".git").mkdir(parents=True)
    (packed / ".git" / "HEAD").write_text("ref: refs/heads/main\n")
    (packed / ".git" / "packed-refs").write_text(
        "# pack-refs with: peeled fully-peeled sorted\n%s refs/heads/main\n^%s\n" % (OTHER_COMMIT, COMMIT)
    )
    assert qrr.git_commit(packed) == (OTHER_COMMIT, "read")

    assert qrr.git_commit(tmp_path / "nowhere") == ("", "no_checkout")
    broken = tmp_path / "broken"
    (broken / ".git").mkdir(parents=True)
    (broken / ".git" / "HEAD").write_text("ref: refs/heads/missing\n")
    assert qrr.git_commit(broken) == ("", "unreadable")


def pileup_record(**change):
    record = {
        "tool_versions": {"bcftools": "bcftools 1.13"},
        "inputs": {"panel": {"site_axis_sha256": D["a"], "panel_samples_sha256": D["b"], "panel_records_sha256": D["c"]}},
        "engines": {
            "cellsnp": {"row_axis_sha256": D["d"], "barcode_axis_sha256": D["e"], "ad_sha256": D["h"], "dp_sha256": D["i"]},
            "souporcell": {
                "row_axis_sha256": D["f"],
                "barcode_axis_sha256": D["g"],
                "ref_sha256": D["j"],
                "alt_sha256": D["k"],
            },
        },
    }
    for path, value in change.items():
        *parents, last = path.split("__")
        target = record
        for part in parents:
            target = target[part]
        target[last] = value
    return record


def test_every_digest_is_compared_with_the_pileup_record(tmp_path):
    record = qrr.run(str(tmp_path / "run.json"), **capture(tmp_path, record=pileup_record()))
    comparisons = record["identity"]["comparisons"]
    names = [c[0] for c in qrr.PILEUP_RECORD_COMPARISONS]
    assert len(names) == 11
    for name in names:
        assert comparisons[name]["status"] == "compared"
        assert comparisons[name]["result"] == "pass"
    assert record["identity"]["pileup_record"] == "given"


def test_without_a_pileup_record_every_record_comparison_is_not_verifiable(tmp_path):
    record = qrr.run(str(tmp_path / "run.json"), **capture(tmp_path))
    comparisons = record["identity"]["comparisons"]
    for name, _, _, _ in qrr.PILEUP_RECORD_COMPARISONS:
        assert comparisons[name]["status"] == "not_verifiable", name
        assert comparisons[name]["result"] == ""
    detail = comparisons["pileup_record.panel_site_axis"]["detail"]
    assert "pileup_cellsnp.rows_ordered_subset_of_panel pass" in detail


def test_the_detail_names_each_rebuilt_check_and_its_result(tmp_path):
    # One walk fails and the other passes: the detail says so, and no result
    # stands in for the panel digest.
    text = digests_text().replace(
        "identity.pileup_souporcell.rows_ordered_subset_of_panel.result\tpass",
        "identity.pileup_souporcell.rows_ordered_subset_of_panel.result\tfail",
    )
    kwargs = capture(tmp_path, digests=text)
    kwargs["on_mismatch"] = "record"
    record = qrr.run(str(tmp_path / "run.json"), **kwargs)
    comparison = record["identity"]["comparisons"]["pileup_record.panel_site_axis"]
    assert comparison["result"] == ""
    assert "pileup_cellsnp.rows_ordered_subset_of_panel pass" in comparison["detail"]
    assert "pileup_souporcell.rows_ordered_subset_of_panel fail" in comparison["detail"]


def test_a_record_with_none_of_the_fields_is_not_read_as_agreeing(tmp_path):
    record = qrr.run(str(tmp_path / "run.json"), **capture(tmp_path, record={"products": {}}))
    assert record["identity"]["pileup_record"] == "given_without_fields"
    for name, _, _, _ in qrr.PILEUP_RECORD_COMPARISONS:
        assert record["identity"]["comparisons"][name]["status"] == "not_verifiable"


def test_panel_records_are_compared_only_under_the_same_bcftools(tmp_path):
    other = pileup_record(tool_versions__bcftools="bcftools 1.20")
    record = qrr.run(str(tmp_path / "run.json"), **capture(tmp_path, record=other))
    comparison = record["identity"]["comparisons"]["pileup_record.panel_records"]
    assert comparison["status"] == "not_verifiable"
    assert "bcftools 1.20" in comparison["detail"]
    assert record["identity"]["comparisons"]["pileup_record.panel_site_axis"]["status"] == "compared"


def test_a_matrix_in_another_row_order_fails_against_the_recorded_digest(tmp_path):
    # The same shape and the same axes; only the matrix's digest differs.
    reordered = digests_text(pileup_souporcell__ref_sha256=D["a"])
    kwargs = capture(tmp_path, digests=reordered, record=pileup_record())
    with pytest.raises(ValueError, match="pileup_record.souporcell_ref"):
        qrr.run(str(tmp_path / "run.json"), **kwargs)


def test_two_same_length_axes_swapped_fail_against_the_recorded_digests(tmp_path):
    # The two engines' barcode files exchanged: each has the same length and
    # members as before, so only the recorded digests can tell.
    swapped = digests_text(pileup_cellsnp__barcode_axis_sha256=D["g"], pileup_souporcell__barcode_axis_sha256=D["e"])
    kwargs = capture(tmp_path, digests=swapped, record=pileup_record())
    with pytest.raises(ValueError) as error:
        qrr.run(str(tmp_path / "run.json"), **kwargs)
    message = str(error.value)
    assert "pileup_record.cellsnp_barcode_axis: %s here; %s in the pileup run record" % (D["g"], D["e"]) in message
    assert "pileup_record.souporcell_barcode_axis" in message
    assert not (tmp_path / "run.json").exists()

    # Without the record the swap passes every check: the axes are not verifiable.
    record = qrr.run(str(tmp_path / "run.json"), **capture(tmp_path / "b", digests=swapped))
    assert record["identity"]["comparisons"]["pileup_record.cellsnp_barcode_axis"]["status"] == "not_verifiable"


def test_a_failure_is_recorded_when_on_mismatch_is_record(tmp_path):
    other_panel = pileup_record(inputs__panel__panel_records_sha256=D["f"])
    kwargs = capture(tmp_path, record=other_panel)
    kwargs["on_mismatch"] = "record"
    record = qrr.run(str(tmp_path / "run.json"), **kwargs)
    comparison = record["identity"]["comparisons"]["pileup_record.panel_records"]
    assert comparison["result"] == "fail"
    assert D["f"] in comparison["detail"] and D["c"] in comparison["detail"]
    assert record["identity"]["on_mismatch"] == "record"


def test_a_field_the_pileup_record_lacks_is_not_verifiable(tmp_path):
    record = pileup_record()
    del record["engines"]["souporcell"]
    out = qrr.run(str(tmp_path / "run.json"), **capture(tmp_path, record=record))
    comparison = out["identity"]["comparisons"]["pileup_record.souporcell_row_axis"]
    assert comparison["status"] == "not_verifiable"
    assert "engines.souporcell.row_axis_sha256" in comparison["detail"]


def test_tables_are_checked_recorded_and_joined(tmp_path):
    table = tmp_path / "cells.demux.tsv"
    table.write_text("capture_id\tbarcode\tn_sites\ncap1\tAAAC-1\t3\ncap1\tAAAX-1\t0\n")
    record = qrr.run(str(tmp_path / "run.json"), **capture(tmp_path, tables=[(TABLE_ENTRY, str(table))]))
    entry = record["tables"]["cells.demux.tsv"]
    assert entry["n_rows"] == 2
    assert entry["domain"] == "predemux_cells" and entry["rule"] == "qc_cells"
    assert entry["content_sha256"] == qrr.sha256_text(table.read_text())
    joins = record["joins"]
    assert joins["cells.demux.tsv.barcode -> pileup_cellsnp.barcodes"] == {"left_rows": 2, "unmatched": 1}
    assert joins["pileup_cellsnp.barcodes -> pileup_souporcell.barcodes"] == {"left_rows": 3, "unmatched": 0}
    # D3 has no column in the panel.
    assert joins["sample_sheet.donor_id -> panel.samples"] == {"left_rows": 3, "unmatched": 1}


def test_a_table_that_fails_the_dictionary_fails_the_record(tmp_path):
    table = tmp_path / "cells.demux.tsv"
    table.write_text("capture_id\tbarcode\tn_sites\ncap1\tAAAC-1\t3\ncap1\tAAAC-1\tNA\n")
    with pytest.raises(ValueError, match="cells.demux.tsv fails the column dictionary"):
        qrr.run(str(tmp_path / "run.json"), **capture(tmp_path, tables=[(TABLE_ENTRY, str(table))]))
    assert not (tmp_path / "run.json").exists()


def test_membership_digest_follows_the_partition_and_its_numbers(tmp_path):
    path = tmp_path / "clusters.tsv"
    path.write_text(clusters_text(["0", "1", "1"]))
    base = qrr.membership(path)
    assert base["n_barcodes"] == 3
    # The same rows in another order: the same digest.
    lines = path.read_text().split("\n")
    path.write_text("\n".join([lines[0], lines[3], lines[1], lines[2]]) + "\n")
    assert qrr.membership(path) == base
    # The cluster numbers permuted: the same partition, another digest.
    path.write_text(clusters_text(["1", "0", "0"]))
    assert qrr.membership(path)["membership_sha256"] != base["membership_sha256"]
    # The recipe: tail -n +2 clusters.tsv | cut -f 1,3 | LC_ALL=C sort | sha256sum
    expected = qrr.sha256_text("AAAC-1\t1\nAAAG-1\t0\nAAAT-1\t0\n")
    assert qrr.membership(path)["membership_sha256"] == expected


def test_solves_take_their_role_from_the_rule(tmp_path):
    record = build(tmp_path)
    solves = record["solves"]["souporcell"]
    assert solves["known_genotypes"]["rule"] == "first"
    assert solves["de_novo"]["seed"] == 4
    assert solves["known_genotypes"]["membership_sha256"] != solves["de_novo"]["membership_sha256"]


def test_sheet_digest_and_sex_file_status(tmp_path):
    rows = [["cap1", "S2", "D2"], ["cap1", "S1", "007"]]
    sheet = qrr.sheet_record(rows)
    assert sheet == {"n_rows": 2, "n_donors": 2, "rows_sha256": qrr.sha256_text("cap1\tS1\t007\ncap1\tS2\tD2\n")}
    present = tmp_path / "sex_calls.csv"
    present.write_text("barcode,sex_call,confidence\n")
    assert qrr.sex_calls_record(str(present)) == {
        "status": "present",
        "sha256": qrr.sha256_text("barcode,sex_call,confidence\n"),
    }
    assert qrr.sex_calls_record(str(tmp_path / "absent.csv")) == {"status": "absent", "sha256": ""}
    assert qrr.sex_calls_record("") == {"status": "not_configured", "sha256": ""}
    # The sex-call file enters run_id.
    base = build(tmp_path / "a")
    with_sex = build(tmp_path / "b", sex_calls=str(present))
    assert base["run_id"] != with_sex["run_id"]


def test_each_tools_donor_list_against_the_expected_donors(tmp_path):
    record = qrr.run(str(tmp_path / "run.json"), **capture(tmp_path))
    comparisons = record["identity"]["comparisons"]
    for name in ("known_genotypes.samples_equal_expected_donors", "vireo.donors_equal_expected_donors"):
        assert comparisons[name]["status"] == "compared"
        assert comparisons[name]["result"] == "pass"
    souporcell = comparisons["souporcell.known_genotype_names_equal_expected_donors"]
    assert souporcell["status"] == "not_verifiable"


@pytest.mark.parametrize(
    "which, name",
    [("kg", "known_genotypes.samples_equal_expected_donors"), ("vireo", "vireo.donors_equal_expected_donors")],
)
def test_a_tool_that_lost_a_donor_fails_naming_it(tmp_path, which, name):
    kwargs = capture(tmp_path, **{which: ["D2"]})
    with pytest.raises(ValueError) as error:
        qrr.run(str(tmp_path / "run.json"), **kwargs)
    assert name in str(error.value)
    assert "missing: 007" in str(error.value)
    kwargs["on_mismatch"] = "record"
    record = qrr.run(str(tmp_path / "run.json"), **kwargs)
    assert record["identity"]["comparisons"][name]["result"] == "fail"


def test_a_donor_list_in_another_order_fails(tmp_path):
    kwargs = capture(tmp_path, kg=["D2", "007"])
    kwargs["on_mismatch"] = "record"
    record = qrr.run(str(tmp_path / "run.json"), **kwargs)
    comparison = record["identity"]["comparisons"]["known_genotypes.samples_equal_expected_donors"]
    assert comparison["result"] == "fail"
    assert "another order" in comparison["detail"]


def test_extra_registry_keys_are_copied_into_the_table_entry(tmp_path):
    table = tmp_path / "cells.demux.tsv"
    table.write_text("capture_id\tbarcode\tn_sites\ncap1\tAAAC-1\t3\n")
    entry = dict(TABLE_ENTRY, reader_contract="a reader at a commit")
    record = qrr.run(str(tmp_path / "run.json"), **capture(tmp_path, tables=[(entry, str(table))]))
    assert record["tables"]["cells.demux.tsv"]["reader_contract"] == "a reader at a commit"
    clash = dict(TABLE_ENTRY, n_rows=5)
    with pytest.raises(ValueError, match="clash"):
        qrr.run(str(tmp_path / "run2.json"), **capture(tmp_path, tables=[(clash, str(table))]))


def test_script_is_python_3_7():
    ast.parse((SCRIPTS / "qc_run_record.py").read_text(), feature_version=(3, 7))


def test_main_reads_the_commit_of_the_checkout_that_holds_the_script(tmp_path):
    # Snakemake passes the scripts folder as <rules folder>/../scripts.
    kwargs = capture(tmp_path)
    root = git_checkout(tmp_path / "checkout")
    (root / "workflow" / "rules").mkdir(parents=True)
    (root / "workflow" / "scripts").mkdir()
    sm = SimpleNamespace(
        input=SimpleNamespace(
            digests=kwargs["digests"],
            clusters_known_genotypes=kwargs["clusters"]["known_genotypes"],
            clusters_de_novo=kwargs["clusters"]["de_novo"],
            cellsnp_barcodes=kwargs["barcodes"]["pileup_cellsnp"],
            souporcell_barcodes=kwargs["barcodes"]["pileup_souporcell"],
            known_genotypes=kwargs["known_genotypes"],
            vireo_donors=kwargs["vireo_donors"],
            dictionary=kwargs["dictionary"],
            tables=[],
            pileup_record=[],
        ),
        params=SimpleNamespace(
            tables=[],
            parameters=kwargs["parameters"],
            containers=kwargs["containers"],
            solves=kwargs["solves"],
            sheet_rows=kwargs["sheet_rows"],
            capture_row=kwargs["capture_row"],
            sex_calls="",
            consumer_commit="abc1234",
            on_mismatch="stop",
        ),
        output=SimpleNamespace(record=str(tmp_path / "run.json")),
        log=[str(tmp_path / "run_record.log")],
        wildcards=SimpleNamespace(capture_id="cap1"),
        scriptdir=str(root / "workflow" / "rules" / ".." / "scripts"),
    )
    qrr.main(sm)
    record = json.loads((tmp_path / "run.json").read_text())
    assert (record["git_commit"], record["git_commit_status"]) == (COMMIT, "read")
    assert record["consumer_commit"] == "abc1234"
    assert record["identity"]["pileup_record"] == "not_configured"

