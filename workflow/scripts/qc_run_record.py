"""Write qc/<capture_id>/run.json, the record of one capture's run.

Rule qc_run_record (workflow/rules/qc.smk) runs this in the vireosnp image. The
record holds what the run read (the facts of qc_input_digests.sh), how it ran
(containers, tool versions, parameters, the souporcell solves), the identity
comparisons, each tool's donor list against the donors it should have, and
what it wrote (each table under qc/ with its digest), with the joins it can
count. docs/data_dictionary.md ("run.json") defines every field.

Standard library only, in Python 3.7 syntax. The record has no time stamp, host
name or absolute path, so a rerun on the same inputs writes the same bytes.
"""
import gzip
import hashlib
import json
import os
import re
from pathlib import Path

import qc_tables

MODULE = "snp_demux"
UNITS_VERSION = 1
# Keys of input_digests.tsv written on several lines, one item per line in order.
LIST_KEYS = ("panel.samples", "pileup_souporcell.samples", "donor_file.samples")
# The parts of the record known before any output is written; run_id digests them.
RUN_ID_PARTS = ("module", "units_version", "containers", "tool_versions", "parameters", "inputs")
COMMIT = re.compile(r"^[0-9a-f]{40}([0-9a-f]{24})?$")
# Comparisons with sc_pileup's run record: the name, the fact compared (group and
# field of input_digests.tsv), where the pileup record holds it, and the checks of
# qc_input_digests.sh that rebuild part of it when there is no pileup record.
# Without the record each is not verifiable: an axis or a matrix swapped for
# another of the same shape passes every other comparison, and the checks that
# rebuild part of a panel digest see only the records the pileups hold.
PILEUP_RECORD_COMPARISONS = (
    (
        "pileup_record.panel_site_axis",
        ("panel", "site_axis_sha256"),
        ("inputs", "panel", "site_axis_sha256"),
        ("pileup_cellsnp.rows_ordered_subset_of_panel", "pileup_souporcell.rows_ordered_subset_of_panel"),
    ),
    (
        "pileup_record.panel_samples",
        ("panel", "panel_samples_sha256"),
        ("inputs", "panel", "panel_samples_sha256"),
        ("pileup_souporcell.samples_ordered_subset_of_panel",),
    ),
    (
        "pileup_record.panel_records",
        ("panel", "panel_records_sha256"),
        ("inputs", "panel", "panel_records_sha256"),
        ("pileup_souporcell.genotypes_equal_panel",),
    ),
    (
        "pileup_record.cellsnp_row_axis",
        ("pileup_cellsnp", "row_axis_sha256"),
        ("engines", "cellsnp", "row_axis_sha256"),
        (),
    ),
    (
        "pileup_record.cellsnp_barcode_axis",
        ("pileup_cellsnp", "barcode_axis_sha256"),
        ("engines", "cellsnp", "barcode_axis_sha256"),
        (),
    ),
    (
        "pileup_record.souporcell_row_axis",
        ("pileup_souporcell", "row_axis_sha256"),
        ("engines", "souporcell", "row_axis_sha256"),
        (),
    ),
    (
        "pileup_record.souporcell_barcode_axis",
        ("pileup_souporcell", "barcode_axis_sha256"),
        ("engines", "souporcell", "barcode_axis_sha256"),
        (),
    ),
    ("pileup_record.cellsnp_ad", ("pileup_cellsnp", "ad_sha256"), ("engines", "cellsnp", "ad_sha256"), ()),
    ("pileup_record.cellsnp_dp", ("pileup_cellsnp", "dp_sha256"), ("engines", "cellsnp", "dp_sha256"), ()),
    ("pileup_record.souporcell_ref", ("pileup_souporcell", "ref_sha256"), ("engines", "souporcell", "ref_sha256"), ()),
    ("pileup_record.souporcell_alt", ("pileup_souporcell", "alt_sha256"), ("engines", "souporcell", "alt_sha256"), ()),
)
# The comparison that needs the same bcftools on both sides: bcftools view -H
# rewrites the records it digests.
SAME_BCFTOOLS = ("pileup_record.panel_records",)
# The keys of a QC_TABLES entry that run.json writes in its own form.
TABLE_KEYS = ("name", "rule", "domain")
SOUPORCELL_NAMES = (
    "souporcell records no names given to --known_genotypes_sample_names in a kept file, "
    "and its cluster count is the sheet's donor count whatever names it is given"
)


def sha256_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_lines(lines):
    """SHA-256 of lines sorted by code point, each ending in \\n: the digest of
    `LC_ALL=C sort | sha256sum` on the same lines."""
    return sha256_text("".join(line + "\n" for line in sorted(lines)))


def read_lines(path):
    """A text file's lines without their \\n, decompressed for a .gz file."""
    with (gzip.open if str(path).endswith(".gz") else open)(str(path), "rb") as handle:
        text = handle.read().decode("utf-8")
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    return lines


def read_digests(path):
    """input_digests.tsv as (facts, comparisons).

    facts maps a group (panel, tool, pileup_cellsnp, ...) to its fields: a list
    for the keys of LIST_KEYS, an int for a count (a field named n_... or
    <name>_n_...), else the text.
    comparisons maps a comparison's name to its status, result and detail."""
    lines = read_lines(path)
    if not lines or lines[0] != "key\tvalue":
        raise ValueError("%s: the header is key, value" % path)
    facts, comparisons = {}, {}
    for key in LIST_KEYS:
        group, field = key.split(".", 1)
        facts.setdefault(group, {})[field] = []
    for line in lines[1:]:
        key, value = line.split("\t", 1)
        if key.startswith("identity."):
            name, field = key[len("identity.") :].rsplit(".", 1)
            comparisons.setdefault(name, {})[field] = value
            continue
        group, field = key.split(".", 1)
        fields = facts.setdefault(group, {})
        if key in LIST_KEYS:
            fields[field].append(value)
        elif field in fields:
            raise ValueError("%s: %s is written twice" % (path, key))
        else:
            fields[field] = int(value) if re.search(r"(^|_)n_", field) else value
    return facts, comparisons


def git_commit(root):
    """(commit, status) of the git checkout at root, read from its files.

    .git is a folder, or a file naming the folder (a worktree or a submodule);
    HEAD holds a commit or names a ref, read as a file or from packed-refs, in
    the folder or in the one its commondir names. status is read, no_checkout
    (no .git at root) or unreadable; the commit is empty unless it is read."""
    root = Path(root)
    dot_git = root / ".git"
    try:
        if dot_git.is_file():
            text = dot_git.read_text().strip()
            if not text.startswith("gitdir:"):
                return "", "unreadable"
            git_dir = root / text[len("gitdir:") :].strip()
        elif dot_git.is_dir():
            git_dir = dot_git
        else:
            return "", "no_checkout"
        common = git_dir
        if (git_dir / "commondir").is_file():
            common = git_dir / (git_dir / "commondir").read_text().strip()
        head = (git_dir / "HEAD").read_text().strip()
        if not head.startswith("ref:"):
            return (head, "read") if COMMIT.match(head) else ("", "unreadable")
        ref = head[len("ref:") :].strip()
        for folder in (git_dir, common):
            if (folder / ref).is_file():
                commit = (folder / ref).read_text().strip()
                return (commit, "read") if COMMIT.match(commit) else ("", "unreadable")
        if (common / "packed-refs").is_file():
            for line in (common / "packed-refs").read_text().splitlines():
                parts = line.split(" ", 1)
                if len(parts) == 2 and parts[1] == ref and COMMIT.match(parts[0]):
                    return parts[0], "read"
    except OSError:
        pass
    return "", "unreadable"


def membership(path):
    """A solve's membership in clusters.tsv: SHA-256 over its barcode<TAB>assignment
    lines, sorted by code point, each ending in \\n, and the number of lines.
    Cluster numbers are arbitrary, so renumbering the clusters changes the digest."""
    lines = read_lines(path)
    header = lines[0].split("\t")
    b, a = header.index("barcode"), header.index("assignment")
    rows = []
    for line in lines[1:]:
        cells = line.split("\t")
        rows.append(cells[b] + "\t" + cells[a])
    return {"membership_sha256": sha256_lines(rows), "n_barcodes": len(rows)}


def sheet_record(rows):
    """The sample sheet's rows of the capture, as (capture_id, sample_id, donor_id):
    their number, the distinct donors and SHA-256 over capture_id<TAB>sample_id<TAB>
    donor_id lines sorted by code point, each ending in \\n."""
    return {
        "n_rows": len(rows),
        "n_donors": len(set(row[2] for row in rows)),
        "rows_sha256": sha256_lines("\t".join(row) for row in rows),
    }


def sex_calls_status(path):
    """not_configured (no deps.sex_calls), present or absent."""
    if not path:
        return "not_configured"
    return "present" if os.path.isfile(path) else "absent"


def sex_calls_record(path):
    """The sex-call file's status and, when present, SHA-256 of its decompressed
    content ("" otherwise)."""
    status = sex_calls_status(path)
    digest = ""
    if status == "present":
        with (gzip.open if str(path).endswith(".gz") else open)(str(path), "rb") as handle:
            digest = hashlib.sha256(handle.read()).hexdigest()
    return {"status": status, "sha256": digest}


def capture_row_record(row):
    """The capture's row of captures.csv: its column names, capture_id first, and
    SHA-256 of its values tab-separated in that order, ending in \n."""
    return {
        "columns": list(row["columns"]),
        "row_sha256": sha256_text("\t".join(row["values"]) + "\n"),
    }


def vcf_samples(path):
    """The sample columns of a VCF's #CHROM line, read up to that line."""
    with (gzip.open if str(path).endswith(".gz") else open)(str(path), "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
            if not line.startswith("#"):
                break
    raise ValueError("%s: no #CHROM line" % path)


def table_header(path):
    """The header fields of a tab-separated file, decompressed for a .gz file."""
    with (gzip.open if str(path).endswith(".gz") else open)(str(path), "rt", encoding="utf-8") as handle:
        return handle.readline().rstrip("\n").split("\t")


def donor_list(name, expected, found):
    """A compared donor list: it passes when its members and order are the expected
    donors'; the detail names the donors missing and those not expected."""
    if found == expected:
        return comparison("compared", "pass", "%d donors, as expected: %s" % (len(found), " ".join(found)))
    missing = [d for d in expected if d not in found]
    extra = [d for d in found if d not in expected]
    parts = ["%s lists %s; expected %s" % (name, " ".join(found), " ".join(expected))]
    if missing:
        parts.append("missing: %s" % " ".join(missing))
    if extra:
        parts.append("not expected: %s" % " ".join(extra))
    if not missing and not extra:
        parts.append("the same donors in another order")
    return comparison("compared", "fail", "; ".join(parts))


def donor_list_comparisons(expected, known_genotypes, vireo_donors):
    """Each tool's donor list against the expected donors (the sheet's donors of
    the capture that are panel samples, in sheet order): the samples of the
    known-genotypes file, vireo's donor columns as its singlet probabilities list
    them, and the names souporcell was given, which no kept file records."""
    return {
        "known_genotypes.samples_equal_expected_donors": donor_list(
            "known_genotypes.vcf", expected, vcf_samples(known_genotypes)
        ),
        "vireo.donors_equal_expected_donors": donor_list(
            "prob_singlet.tsv.gz", expected, table_header(vireo_donors)[1:]
        ),
        "souporcell.known_genotype_names_equal_expected_donors": comparison(
            "not_verifiable", "", SOUPORCELL_NAMES
        ),
    }


def comparison(status, result, detail):
    return {"status": status, "result": result, "detail": detail}


def lookup(record, where):
    value = record
    for part in where:
        value = value.get(part) if isinstance(value, dict) else None
    return value


def pileup_record_comparisons(facts, comparisons, record, bcftools):
    """The comparisons with sc_pileup's run record (a dict), or without it (None),
    and the record's status: not_configured, given or given_without_fields (a
    record that holds none of the fields read here)."""
    out = {}
    if record is None:
        for name, _, _, stand_ins in PILEUP_RECORD_COMPARISONS:
            rebuilt = "; ".join(
                "%s %s (%s)" % (s, comparisons[s]["result"], comparisons[s]["detail"]) for s in stand_ins
            )
            detail = "no pileup run record" + ("; rebuilt here in part: " + rebuilt if rebuilt else "")
            out[name] = comparison("not_verifiable", "", detail)
        return out, "not_configured"
    found = [lookup(record, where) is not None for _, _, where, _ in PILEUP_RECORD_COMPARISONS]
    if not any(found):
        detail = "the pileup run record holds none of the fields read here"
        return dict((c[0], comparison("not_verifiable", "", detail)) for c in PILEUP_RECORD_COMPARISONS), (
            "given_without_fields"
        )
    theirs_bcftools = lookup(record, ("tool_versions", "bcftools"))
    for name, (group, field), where, _ in PILEUP_RECORD_COMPARISONS:
        ours = facts[group][field]
        theirs = lookup(record, where)
        if theirs is None:
            detail = "the pileup run record has no %s" % ".".join(where)
            out[name] = comparison("not_verifiable", "", detail)
        elif name in SAME_BCFTOOLS and theirs_bcftools != bcftools:
            detail = "bcftools rewrites the records it digests: %s here, %s in the pileup run record" % (
                bcftools,
                theirs_bcftools,
            )
            out[name] = comparison("not_verifiable", "", detail)
        else:
            result = "pass" if theirs == ours else "fail"
            detail = "%s here; %s in the pileup run record" % (ours, theirs)
            out[name] = comparison("compared", result, detail)
    return out, "given"


def table_entry(path, entry, dictionary):
    """The record of one registered table, after its check against the column
    dictionary, and the values of its barcode column (None without one)."""
    table = re.sub(r"\.tsv(\.gz)?$", "", entry["name"])
    problems = qc_tables.check_table(path, table, dictionary)
    if problems:
        raise ValueError(
            "%s fails the column dictionary:\n  %s" % (entry["name"], "\n  ".join(problems))
        )
    lines = read_lines(path)
    header = lines[0].split("\t")
    barcodes = None
    if "barcode" in header:
        i = header.index("barcode")
        barcodes = [line.split("\t")[i] for line in lines[1:]]
    record = {
        "n_rows": len(lines) - 1,
        "content_sha256": qc_tables.content_sha256(path),
        "domain": entry["domain"],
        "rule": entry["rule"],
    }
    # Any other key of the registry entry (a table's reader contract, say) is
    # copied as it is.
    extra = dict((k, v) for k, v in entry.items() if k not in TABLE_KEYS)
    clash = sorted(set(extra) & set(record))
    if clash:
        raise ValueError("%s: registry keys %s clash with run.json's own" % (entry["name"], clash))
    record.update(extra)
    return record, barcodes


def join_entry(left, right, unique):
    counts = qc_tables.join_counts(left, right, unique=unique)
    return {"left_rows": counts.left_rows, "unmatched": counts.unmatched}


def run_id(record):
    """16 hex digits of SHA-256 over the parts of the record named in RUN_ID_PARTS,
    as JSON with sorted keys. The commits, the tables, the joins and the identity
    comparisons are left out, so equal ids do not prove equal products."""
    parts = {key: record[key] for key in RUN_ID_PARTS}
    text = json.dumps(parts, sort_keys=True, separators=(",", ":"))
    return sha256_text(text)[:16]


def build(
    capture_id,
    digests,
    clusters,
    barcodes,
    known_genotypes,
    vireo_donors,
    dictionary,
    tables,
    pileup_record,
    parameters,
    containers,
    solves,
    sheet_rows,
    capture_row,
    sex_calls,
    consumer_commit,
    on_mismatch,
    workflow_root,
):
    """The record as a dict, and the names of the failed comparisons. Raises
    ValueError when a registered table fails the column dictionary.

    clusters maps a solve to its clusters.tsv, barcodes an engine group to its
    barcode file, known_genotypes and vireo_donors are the known-genotypes file
    and vireo's singlet probabilities, tables is [(registry entry, path)],
    capture_row the capture's row of captures.csv (columns and values), and
    pileup_record the path of sc_pileup's run record or ""."""
    facts, comparisons = read_digests(digests)
    tool = facts.pop("tool")
    inputs = dict(facts)
    in_panel = set(facts["panel"]["samples"])
    expected = []
    for row in sheet_rows:
        if row[2] in in_panel and row[2] not in expected:
            expected.append(row[2])
    inputs["sample_sheet"] = sheet_record(sheet_rows)
    inputs["sample_sheet"]["panel_donors"] = expected
    inputs["captures_sheet"] = capture_row_record(capture_row)
    inputs["sex_calls"] = sex_calls_record(sex_calls)

    given = None
    if pileup_record:
        with open(pileup_record, encoding="utf-8") as handle:
            given = json.load(handle)
    comparisons = dict(comparisons)
    by_record, record_status = pileup_record_comparisons(facts, comparisons, given, tool["bcftools_version"])
    comparisons.update(by_record)
    comparisons.update(donor_list_comparisons(expected, known_genotypes, vireo_donors))

    solved = {}
    for method, roles in solves.items():
        solved[method] = {}
        for solve, fields in roles.items():
            solved[method][solve] = dict(fields)
            solved[method][solve].update(membership(clusters[solve]))

    axes = dict((group, read_lines(path)) for group, path in barcodes.items())
    joins = {
        "pileup_cellsnp.barcodes -> pileup_souporcell.barcodes": join_entry(
            axes["pileup_cellsnp"], axes["pileup_souporcell"], "both"
        ),
        "pileup_souporcell.barcodes -> pileup_cellsnp.barcodes": join_entry(
            axes["pileup_souporcell"], axes["pileup_cellsnp"], "both"
        ),
        "sample_sheet.donor_id -> panel.samples": join_entry(
            [row[2] for row in sheet_rows], facts["panel"]["samples"], "both"
        ),
    }
    loaded = qc_tables.load_dictionary(dictionary)
    written = {}
    for entry, path in tables:
        written[entry["name"]], table_barcodes = table_entry(path, entry, loaded)
        if table_barcodes is not None:
            name = "%s.barcode -> pileup_cellsnp.barcodes" % entry["name"]
            joins[name] = join_entry(table_barcodes, axes["pileup_cellsnp"], "right")

    commit, commit_status = git_commit(workflow_root)
    record = {
        "module": MODULE,
        "units_version": UNITS_VERSION,
        "capture_id": capture_id,
        "git_commit": commit,
        "git_commit_status": commit_status,
        "consumer_commit": consumer_commit,
        "containers": containers,
        "tool_versions": {"bcftools": tool["bcftools_version"]},
        "parameters": parameters,
        "solves": solved,
        "inputs": inputs,
        "identity": {
            "on_mismatch": on_mismatch,
            "pileup_record": record_status,
            "comparisons": comparisons,
        },
        "tables": written,
        "joins": joins,
    }
    record["run_id"] = run_id(record)
    failed = sorted(name for name, c in comparisons.items() if c["result"] == "fail")
    return record, failed


def write_json(path, record):
    """json.dumps with sorted keys and an indent of 1, to a temporary file then a rename."""
    path = Path(path)
    tmp = path.with_name(".%s.%d.tmp" % (path.name, os.getpid()))
    try:
        with open(str(tmp), "w", encoding="utf-8", newline="\n") as handle:
            handle.write(json.dumps(record, sort_keys=True, indent=1) + "\n")
        os.replace(str(tmp), str(path))
    finally:
        if tmp.exists():
            tmp.unlink()


def run(out, log=None, **inputs):
    """Build the record (see build), fail on a failed comparison unless on_mismatch
    is record, and write it to out."""
    record, failed = build(**inputs)
    if failed:
        comparisons = record["identity"]["comparisons"]
        lines = ["%s: %s" % (name, comparisons[name]["detail"]) for name in failed]
        message = "the input files disagree:\n  " + "\n  ".join(lines)
        if inputs["on_mismatch"] != "record":
            raise ValueError(message + "\nThe rule fails (params.qc.on_identity_mismatch: stop).")
        if log is not None:
            print(message, file=log)
            print("params.qc.on_identity_mismatch is record: the failure is recorded.", file=log)
    write_json(out, record)
    return record


def workflow_root(scriptdir):
    """The checkout that holds the workflow, two folders above its scripts folder.
    Snakemake gives that folder as the rule file's folder joined with ../scripts,
    so the path is resolved before its parents are taken."""
    return Path(scriptdir).resolve().parents[1]


def as_list(value):
    """A Snakemake input name given one file is a string, and given none an empty list."""
    return [value] if isinstance(value, str) else list(value)


def main(sm):
    pileup_record = as_list(sm.input.pileup_record)
    with open(sm.log[0], "w") as log:
        run(
            sm.output.record,
            log,
            capture_id=sm.wildcards.capture_id,
            digests=sm.input.digests,
            clusters={
                "known_genotypes": sm.input.clusters_known_genotypes,
                "de_novo": sm.input.clusters_de_novo,
            },
            barcodes={
                "pileup_cellsnp": sm.input.cellsnp_barcodes,
                "pileup_souporcell": sm.input.souporcell_barcodes,
            },
            known_genotypes=sm.input.known_genotypes,
            vireo_donors=sm.input.vireo_donors,
            dictionary=sm.input.dictionary,
            tables=list(zip(sm.params.tables, as_list(sm.input.tables))),
            pileup_record=pileup_record[0] if pileup_record else "",
            parameters=sm.params.parameters,
            containers=dict(sm.params.containers),
            solves=sm.params.solves,
            sheet_rows=[list(row) for row in sm.params.sheet_rows],
            capture_row=dict(sm.params.capture_row),
            sex_calls=sm.params.sex_calls,
            consumer_commit=sm.params.consumer_commit,
            on_mismatch=sm.params.on_mismatch,
            workflow_root=workflow_root(sm.scriptdir),
        )


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
