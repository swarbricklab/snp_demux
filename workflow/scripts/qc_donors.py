"""Write qc/<capture_id>/donors.demux.tsv: every donor of a capture and where it
shows up, counted in each call set with its source named.

One row per donor the capture's sheet rows list, whether or not the panel has a
genotype column for it, and one per donor that the panel or a call set names
without a sheet row (a stale roster: the row exists, with in_roster false).
Membership is a true or false column per set, so an absent row means only that
no source names the donor.

For each donor, from the inputs named in main(), each count named
n_<what>_<call set>:

- the roster: in_roster and n_samples_of_donor (the capture's sheet rows that
  list the donor; more than 1 only on a sheet older than the module's check);
- the panel: in_panel, the donor is a sample column of the capture's panel VCF.
  The tools read the panel's donors that the roster lists, so for a roster
  donor in_panel says whether vireo and annotate.py had its genotypes;
- vireo's calls (donor_ids.tsv): barcodes vireo calls the donor, and barcodes
  whose best_singlet is the donor whatever the call;
- the hierarchical consensus (hierarchical_consensus.tsv): its singlets and
  recovered cells under the donor, the barcodes whose path chose the donor and
  ended in another status (read from path_donor, so empty for a file written
  before that column), and the donor's share of the capture's consensus
  singlets;
- the delivered cell_assignment.tsv: singlets whose sample label is one of the
  donor's samples through the capture's sheet rows. Where delivered singlets
  carry a label that no sheet row lists, a roster donor's count is kept as a
  lower bound and a donor without a sheet row is left open;
- the clusters table of one souporcell solve (clusters.demux.tsv, the rule sets
  which): clusters under each of the three names, clusters the donor leads by
  vireo's best donor, and the troublet singlets of the clusters under its
  consensus name.

A missing input leaves its columns empty with a status that says why, and never
removes a row; a count that is truly zero is written 0. A donor written as NA
or another missing-value word names no donor: it makes no row, the barcodes
that carry it count under no donor, and the status says the counts are lower
bounds. Counts only: no cut point and no class label. Every id is text.
Standard library and Python 3.7 syntax; written through qc_tables, which sorts
rows by key and checks the cells.
"""
import csv
import gzip
import os
from collections import Counter, OrderedDict

import qc_tables

TABLE = "donors.demux"
UNAVAILABLE = "unavailable_in_source_run"
NOT_A_DONOR = ("", "doublet", "unassigned")  # vireo's and the consensus's words for no donor
CONSENSUS_NAMED = ("singlet", "recovered")  # statuses counted under their donor
# Per name a cluster can carry, keyed by this table's count column: the clusters
# table's name column, its status column, this table's status column, and the
# clusters table's status words that this table copies. A word in CAPTURE_WIDE
# holds for every cluster of a capture, so the name is not available at all; any
# other word (no_name, not_in_map, written_doublet, written_unassigned, no_rows,
# unmapped, ambiguous, no_singlets) means that one cluster has none.
CLUSTER_NAMES = OrderedDict([
    ("n_clusters_consensus_name", ("consensus_donor_id", "consensus_name_status",
                                   "clusters_consensus_name_status", ("no_cluster_map",))),
    ("n_clusters_annotate_name", ("annotate_donor_id", "annotate_name_status",
                                  "clusters_annotate_name_status", ())),
    ("n_clusters_demuxafy_name", ("demuxafy_donor_id", "demuxafy_name_status",
                                  "clusters_demuxafy_name_status", ("method_disabled",))),
    ("n_clusters_vireo_best", ("vireo_best_donor_id", "vireo_status", "clusters_vireo_best_status", ())),
])
CONSENSUS_NAME = "n_clusters_consensus_name"
CAPTURE_WIDE = (UNAVAILABLE, "no_cluster_map", "method_disabled", "not_applicable")
NA_DONOR = "donor_written_as_na"  # a source names a donor with a missing-value word
LOWER_BOUND = "lower_bound_sample_not_in_sheet"


def missing_word(name):
    """True for NA and the other words qc_tables refuses as a value."""
    return name in qc_tables.MISSING_WORDS


def read_table(path, delimiter="\t"):
    """(header, rows) of a delimited file, every cell as text; None when the path
    is empty, missing or a 0-byte file."""
    if not path or not os.path.exists(str(path)) or os.path.getsize(str(path)) == 0:
        return None
    with open(str(path), newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        header = next(reader, None)
        if header is None:
            return None
        rows = [dict(zip(header, r)) for r in reader if r]
    return header, rows


def first_rows(rows, column):
    """The rows in file order, the first row of a repeated barcode kept."""
    seen = set()
    for r in rows:
        barcode = r.get(column, "")
        if barcode in seen:
            continue
        seen.add(barcode)
        yield r


def read_roster(path, capture_id, log):
    """The capture's sheet rows as (donors, samples_of): donors in sheet order with
    their row count, and sample_id -> the distinct donors listed under it."""
    table = read_table(path, delimiter=",")
    if table is None:
        raise ValueError("%s: the sample sheet is missing or empty" % path)
    header, rows = table
    for name in ("capture_id", "sample_id", "donor_id"):
        if name not in header:
            raise ValueError("%s: no %s column" % (path, name))
    donors = OrderedDict()
    samples_of = OrderedDict()
    for r in rows:
        if r["capture_id"] != capture_id:
            continue
        if r["donor_id"] == "" or missing_word(r["donor_id"]):
            log.write("sheet: a row of sample %r has no donor_id (%r); not counted\n"
                      % (r["sample_id"], r["donor_id"]))
            continue
        donors[r["donor_id"]] = donors.get(r["donor_id"], 0) + 1
        listed = samples_of.setdefault(r["sample_id"], [])
        if r["donor_id"] not in listed:
            listed.append(r["donor_id"])
    for donor, n in donors.items():
        if n > 1:
            log.write("sheet: donor %s has %d rows in this capture\n" % (donor, n))
    return donors, samples_of


def read_panel_donors(path):
    """The sample columns of a VCF's #CHROM line, gzipped or not; None when the
    file is missing, empty or has no #CHROM line before its first record."""
    if not path or not os.path.exists(str(path)) or os.path.getsize(str(path)) == 0:
        return None
    with open(str(path), "rb") as raw:
        magic = raw.read(2)
    opener = gzip.open if magic == b"\x1f\x8b" else open
    with opener(str(path), "rt", encoding="utf-8", newline="") as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                return line.rstrip("\r\n").split("\t")[9:]
            if not line.startswith("#"):
                return None
    return None


def read_vireo(path, log):
    """(calls, best, n_na) of vireo's donor_ids.tsv: Counters of the barcodes vireo
    calls each donor and of those whose best_singlet is each donor, and the
    barcodes that name a donor with a missing-value word; None without the file."""
    table = read_table(path)
    if table is None:
        return None
    header, rows = table
    barcode = "cell" if "cell" in header else header[0]
    calls, best, n_na = Counter(), Counter(), 0
    for r in first_rows(rows, barcode):
        call, top = r.get("donor_id", ""), r.get("best_singlet", "")
        if missing_word(call) or missing_word(top):
            n_na += 1
        if call not in NOT_A_DONOR and not missing_word(call):
            calls[call] += 1
        if top not in NOT_A_DONOR and not missing_word(top):
            best[top] += 1
    if n_na:
        log.write("vireo: %d barcodes carry a missing-value word as donor_id or best_singlet;"
                  " counted under no donor\n" % n_na)
    return calls, best, n_na


def read_consensus(path, log):
    """Counts of hierarchical_consensus.tsv: {"singlet": Counter, "recovered":
    Counter, "other": Counter or None, "n_singlets": int, "named": set, "n_na":
    int}, or None without the file. "other" counts the barcodes whose path_donor
    is the donor and whose status is neither singlet nor recovered; it is None
    for a file without the path_donor column. "named" holds every donor the file
    names, and "n_na" the barcodes that name one with a missing-value word."""
    table = read_table(path)
    if table is None:
        return None
    header, rows = table
    has_path = "path_donor" in header
    out = {"singlet": Counter(), "recovered": Counter(), "other": Counter() if has_path else None,
           "n_singlets": 0, "named": set(), "n_na": 0}
    for r in first_rows(rows, "barcode"):
        status, donor, path_donor = r.get("status", ""), r.get("donor", ""), r.get("path_donor", "")
        if missing_word(donor) or missing_word(path_donor):
            out["n_na"] += 1
        if status == "singlet":
            out["n_singlets"] += 1
        if status in CONSENSUS_NAMED:
            if donor not in NOT_A_DONOR and not missing_word(donor):
                out[status][donor] += 1
        elif has_path and path_donor not in NOT_A_DONOR and not missing_word(path_donor):
            out["other"][path_donor] += 1
        for name in (donor, path_donor):
            if name not in NOT_A_DONOR and not missing_word(name):
                out["named"].add(name)
    if out["n_na"]:
        log.write("consensus: %d barcodes carry a missing-value word as donor or path_donor;"
                  " counted under no donor\n" % out["n_na"])
    return out


def read_delivered(path, samples_of, log):
    """({donor: delivered singlets}, singlets under a label no sheet row lists) of
    cell_assignment.tsv, through the capture's sheet rows; None without the file.
    A sample label listed under two donors is not counted for either
    (delivered_calls_status says so)."""
    table = read_table(path)
    if table is None:
        return None
    header, rows = table
    counts, unmatched = Counter(), Counter()
    for r in first_rows(rows, "barcode" if "barcode" in header else header[0]):
        if r.get("status", "") != "singlet":
            continue
        donors = samples_of.get(r.get("assignment", ""), [])
        if len(donors) == 1:
            counts[donors[0]] += 1
        elif not donors:
            unmatched[r.get("assignment", "")] += 1
    for label, n in sorted(unmatched.items()):
        log.write("delivered: %d singlets carry sample label %r, which no sheet row of the capture"
                  " lists; not counted\n" % (n, label))
    if unmatched:
        log.write("delivered: %d singlets in all carry a label no sheet row lists; a roster donor's count"
                  " is a lower bound and a donor without a sheet row is left open\n" % sum(unmatched.values()))
    return counts, sum(unmatched.values())


def read_clusters(path, solve, log):
    """Over the rows of one solve of clusters.demux.tsv: per count column of
    CLUSTER_NAMES, (Counter of clusters per donor or None, status); and the
    troublet singlets of the clusters under each consensus name, or None."""
    table = read_table(path)
    rows = [] if table is None else [r for r in table[1] if r.get("solve") == solve]
    if table is None:
        log.write("clusters.demux.tsv missing: %r\n" % path)
    elif not rows:
        log.write("clusters.demux.tsv has no row of solve %s\n" % solve)
    out = OrderedDict()
    for count_column, (column, status_column, _, words) in CLUSTER_NAMES.items():
        status = "ok" if rows else UNAVAILABLE
        for r in rows:
            if r.get(status_column, "") in CAPTURE_WIDE:
                status = r[status_column] if r[status_column] in words else UNAVAILABLE
                break
        if count_column == CONSENSUS_NAME and status == "ok" and any(r.get("solve_status") != "ok" for r in rows):
            status = UNAVAILABLE  # the singlets of a cluster need the solve's clusters.tsv
        named = [r for r in rows if r.get(column, "") not in NOT_A_DONOR]
        out[count_column] = (Counter(r[column] for r in named) if status == "ok" else None, status)
        if count_column == CONSENSUS_NAME:
            singlets = None
            if status == "ok":
                singlets = Counter()
                for r in named:
                    singlets[r[column]] += int(r["n_singlets"])
    return out, singlets


def build_rows(capture_id, inputs, solve, log):
    """The table's rows. inputs maps the named inputs to paths (a missing one may be
    None) and "dictionary" to the loaded column dictionary; solve is the
    clusters.demux solve whose clusters are counted."""
    header = qc_tables.table_spec(inputs["dictionary"], TABLE)[0]
    roster, samples_of = read_roster(inputs["samples"], capture_id, log)
    panel = read_panel_donors(inputs.get("panel"))
    vireo = read_vireo(inputs.get("vireo"), log)
    consensus = read_consensus(inputs.get("consensus"), log)
    delivered = read_delivered(inputs.get("delivered"), samples_of, log)
    clusters, cluster_singlets = read_clusters(inputs.get("clusters"), solve, log)
    for name, value in (("panel", panel), ("vireo", vireo), ("consensus", consensus),
                        ("delivered", delivered)):
        if value is None:
            log.write("%s missing or unreadable: %r\n" % (name, inputs.get(name)))
    if panel and any(missing_word(d) for d in panel):
        log.write("panel: a sample column is named with a missing-value word; it makes no row\n")

    # Every donor named anywhere: the roster first, then what the others add.
    sources = OrderedDict((d, ["roster"]) for d in roster)
    named = [("panel", [d for d in panel or [] if not missing_word(d)]),
             ("vireo", sorted(set(vireo[0]) | set(vireo[1])) if vireo else []),
             ("consensus", sorted(consensus["named"]) if consensus else [])]
    named += [("clusters.demux " + CLUSTER_NAMES[c][0], sorted(counts))
              for c, (counts, _) in clusters.items() if counts]
    for source, donors in named:
        for d in donors:
            sources.setdefault(d, []).append(source)
    for d, found in sources.items():
        if "roster" not in found:
            log.write("donor %s is not on the roster; named by %s\n" % (d, ", ".join(found)))

    # A sample label under two donors cannot be read back to one donor.
    shared = set(d for donors in samples_of.values() if len(donors) > 1 for d in donors)
    in_panel = None if panel is None else set(panel)
    rows = []
    for d in sources:
        row = dict.fromkeys(header)
        row.update(capture_id=capture_id, donor_id=d, in_roster=d in roster,
                   n_samples_of_donor=roster.get(d, 0))
        if in_panel is None:
            row["panel_status"] = UNAVAILABLE
        else:
            row.update(in_panel=d in in_panel, panel_status="ok")

        if vireo is None:
            row["vireo_calls_status"] = UNAVAILABLE
        else:
            row.update(n_singlets_vireo=vireo[0][d], n_best_vireo=vireo[1][d],
                       vireo_calls_status=NA_DONOR if vireo[2] else "ok")

        if consensus is None:
            row["consensus_calls_status"] = UNAVAILABLE
        else:
            n = consensus["n_singlets"]
            row.update(n_singlets_consensus=consensus["singlet"][d],
                       n_recovered_consensus=consensus["recovered"][d],
                       share_singlets_consensus=consensus["singlet"][d] / n if n else None)
            if consensus["other"] is None:
                row["consensus_calls_status"] = "no_path_columns"
            else:
                row["n_other_consensus"] = consensus["other"][d]
                row["consensus_calls_status"] = ("no_singlets" if not n else
                                                 NA_DONOR if consensus["n_na"] else "ok")

        if delivered is None:
            row["delivered_calls_status"] = UNAVAILABLE
        elif d in shared:
            row["delivered_calls_status"] = "sample_in_several_sheet_rows"
        elif delivered[1] and d not in roster:
            # singlets under a label the sheet does not list may be this donor's
            row["delivered_calls_status"] = "sample_not_in_sheet"
        else:
            # a roster donor's own singlets may also carry such a label
            row.update(n_singlets_delivered=delivered[0][d],
                       delivered_calls_status=LOWER_BOUND if delivered[1] else "ok")

        for count_column, (counts, status) in clusters.items():
            row[CLUSTER_NAMES[count_column][2]] = status
            if counts is not None:
                row[count_column] = counts[d]
        if cluster_singlets is not None:
            row["n_singlets_clusters_consensus_name"] = cluster_singlets[d]
        rows.append(row)
    return rows


def run(capture_id, inputs, solve, out, log):
    """Write the table to out; return its number of rows. inputs["dictionary"] is
    the column dictionary's path."""
    inputs = dict(inputs)
    inputs["dictionary"] = qc_tables.load_dictionary(inputs["dictionary"])
    rows = build_rows(capture_id, inputs, solve, log)
    n = qc_tables.write_table(out, TABLE, rows, dictionary=inputs["dictionary"])
    log.write("%s: %d rows written to %s\n" % (capture_id, n, out))
    return n


NAMED_INPUTS = ("samples", "panel", "vireo", "consensus", "delivered", "clusters", "dictionary")


def main(sm):
    inputs = {name: sm.input[name] for name in NAMED_INPUTS}
    with open(sm.log[0], "w") as log:
        run(sm.wildcards.capture_id, inputs, sm.params.solve, sm.output.table, log)


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
