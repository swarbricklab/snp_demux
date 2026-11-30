"""Write qc/<capture_id>/clusters.demux.tsv: every souporcell cluster of each
solve, the names it has been given and how often vireo's best donor agrees with
each name.

One row per cluster the solve was asked for (0 to k-1), an empty cluster
included, for each souporcell solve. The rule names the solves through its
named inputs and lists them in params.solves. The first is the solve that
Demuxafy's vote and the cluster names read (known_genotypes). A cluster of
another solve (de_novo) has its own identity: cluster 0 there is not cluster 0
of the first solve, so its name columns are empty with the status
not_applicable, and nothing is carried across solves by matching the label.

For each cluster, from the inputs named in main():

- troublet's counts: rows whose assignment is the cluster, or a pair a/b that
  holds it in either order, by status (singlet, doublet, unassigned);
- vireo's calls of the cluster's troublet singlets (donor_ids.tsv): the share
  it calls a donor or a doublet, and the two commonest best_singlet donors;
- for the first solve only, three names and the share of the cluster's
  singlets whose vireo best_singlet is each name (agreement between two
  methods, not a measure of truth):
  - the consensus name, the donor hierarchical_consensus.py gives the
    cluster's recovered cells. Where the cluster's annotate_label is a donor
    absent from the GPb_diff matrix, the consensus names every troublet
    singlet of the cluster after that donor by elimination, before vireo is
    read; otherwise a recovered cell takes the cluster map's recovery_donor,
    and a confident vireo singlet keeps vireo's own donor. The override is
    read from the cells' recovery_rule, or from the map's
    by_elimination_override column, or derived from the map and the matrix,
    whichever the run wrote first in that order. The map's own entry is
    written too;
  - the annotate.py name (final_sample_to_snpcluster_mappings.tsv), with how
    it was given (the one-to-one genotype match, the cluster left over, or a
    rename by its drop-out check) and the GPb_diff values behind it;
  - Demuxafy's name, read from the delivered sample_barcode_assignments.tsv
    and mapped from sample to donor through the capture's sheet rows, with
    Demuxafy's own word for the cluster beside it;
- the consensus's own cells of the cluster: singlets, singlets under another
  donor than the name, recovered cells, and recovered cells whose vireo
  best_singlet is another donor;
- the other solve's cluster that holds most of the cluster's singlets.

A missing or empty input leaves its columns empty with a status that says
why, and never removes a row. Through Snakemake a missing input is rebuilt
before the rule runs, so those statuses mark a 0-byte input or a table built
from an older run's files outside the workflow. Values only: no cut point and no class label is applied.
Every id is text. Standard library and Python 3.7 syntax; written through
qc_tables, which sorts rows by key and checks the cells.
"""
import csv
import os
from collections import Counter, OrderedDict, defaultdict

import qc_tables

TABLE = "clusters.demux"
METHOD = "souporcell"
TROUBLET_STATUSES = ("singlet", "doublet", "unassigned")
VIREO_WORDS = ("doublet", "unassigned")  # vireo's donor_id when it names no donor
CLUSTER_PREFIX = "cluster"  # troublet's per-cluster columns: cluster0 ... cluster<k-1>
SNP_CLUSTER_PREFIX = "snp_cluster_"  # annotate.py's GPb_diff columns
KNOWN_GENOTYPE = "known genotype"  # annotate.py's donor column
# hierarchical_consensus.py: the label_confidence a by-elimination cell takes
# when the cluster map holds none for its cluster (recovery_label_conf.get(cl, 0.4)).
BY_ELIMINATION_CONFIDENCE = 0.4
UNAVAILABLE = "unavailable_in_source_run"
# demuxafy_name_status for Demuxafy's own words in Souporcell_Individual_Assignment
DEMUXAFY_WORDS = {"doublet": "written_doublet", "unassigned": "written_unassigned"}
# The cluster map's statement of the by-elimination condition (True, False, or
# empty without an annotation); a map written before it existed lacks it.
OVERRIDE_COLUMN = "by_elimination_override"


def read_table(path, delimiter="\t"):
    """(header, rows) of a delimited file, every cell as text; None when the path
    is empty, missing or a 0-byte file, as the consensus treats its inputs."""
    if not path or not os.path.exists(str(path)) or os.path.getsize(str(path)) == 0:
        return None
    with open(str(path), newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        header = next(reader, None)
        if header is None:
            return None
        rows = [dict(zip(header, r)) for r in reader if r]
    return header, rows


def pair_parts(label):
    """The clusters of a troublet assignment: "3" or "3/5" in either order."""
    return sorted(set(p for p in label.split("/") if p != ""))


def ranked(counter):
    """(id, count) pairs by count, a tie going to the id first in code-point order."""
    return sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))


class Solve(object):
    """One souporcell solve read from troublet's clusters.tsv."""

    def __init__(self, label, path, k, log):
        self.label = label
        self.table = read_table(path)
        self.available = self.table is not None
        self.counts = {s: Counter() for s in TROUBLET_STATUSES}
        self.singlets = defaultdict(list)  # cluster -> barcodes, file order
        self.singlet_of = {}  # barcode -> cluster
        requested = [str(i) for i in range(k)]
        found = []
        if self.available:
            header, rows = self.table
            found = [c[len(CLUSTER_PREFIX):] for c in header
                     if c.startswith(CLUSTER_PREFIX) and len(c) > len(CLUSTER_PREFIX)]
            barcode_col = header[0]
            seen = set()
            for r in rows:
                barcode = r[barcode_col]
                if barcode in seen:
                    continue
                seen.add(barcode)
                status = r.get("status", "")
                if status not in self.counts:
                    log.write("%s: %s has status %r; not counted\n" % (label, barcode, status))
                    continue
                assignment = r.get("assignment", "")
                for part in pair_parts(assignment):
                    self.counts[status][part] += 1
                if status == "singlet":
                    self.singlets[assignment].append(barcode)
                    self.singlet_of[barcode] = assignment
            if set(found) != set(requested):
                log.write("%s: k is %d from the sample sheet, and clusters.tsv has columns for %s;"
                          " rows are written for both\n" % (label, k, ",".join(found)))
        else:
            log.write("%s: no clusters.tsv at %r; its rows have empty values\n" % (label, path))
        clusters = OrderedDict((c, None) for c in requested + found)
        for status in TROUBLET_STATUSES:
            extra = sorted(set(self.counts[status]) - set(clusters))
            if extra:
                log.write("%s: %s labels name clusters outside k and the columns: %s\n"
                          % (label, status, ",".join(extra)))
            for c in extra:
                clusters[c] = None
        self.clusters = list(clusters)


def read_vireo(path):
    """barcode -> (donor_id, best_singlet) of vireo's donor_ids.tsv, first row kept."""
    table = read_table(path)
    if table is None:
        return None
    header, rows = table
    barcode_col = "cell" if "cell" in header else header[0]
    out = {}
    for r in rows:
        if r[barcode_col] not in out:
            out[r[barcode_col]] = (r.get("donor_id", ""), r.get("best_singlet", ""))
    return out


def vireo_columns(barcodes, vireo):
    """The vireo columns of one cluster from its troublet singlets."""
    n = len(barcodes)
    calls = [vireo[b] for b in barcodes if b in vireo]
    best = Counter(c[1] for c in calls if c[1] != "")
    top = ranked(best)
    return {
        "share_singlets_vireo_called": sum(1 for c in calls if c[0] not in VIREO_WORDS and c[0] != "") / n,
        "share_singlets_vireo_doublet": sum(1 for c in calls if c[0] == "doublet") / n,
        "vireo_best_donor_id": top[0][0] if top else None,
        "share_singlets_vireo_best": top[0][1] / n if top else None,
        "vireo_runner_up_donor_id": top[1][0] if len(top) > 1 else None,
        "share_singlets_vireo_runner_up": top[1][1] / n if len(top) > 1 else None,
    }


def purity(barcodes, vireo, name):
    """Share of the barcodes whose vireo best_singlet is name; None without one."""
    if not barcodes or vireo is None or not name:
        return None
    return sum(1 for b in barcodes if b in vireo and vireo[b][1] == name) / len(barcodes)


def new_cells():
    return {"singlet": 0, "recovered": 0, "differs": 0, "donors": Counter(),
            "singlet_donors": Counter(), "rows": 0, "by_elimination": Counter()}


def read_consensus(path, vireo):
    """Per cluster of the first solve, from hierarchical_consensus.tsv: consensus
    singlets and their donors; recovered cells, their donors and those whose
    vireo best_singlet is another donor; the donors the by-elimination override
    gave (path_donor of rows with recovery_rule by_elimination). Cells with
    status low_cell also take the cluster's name and are not counted. Returns
    (cells, has_recovery_rule)."""
    table = read_table(path)
    if table is None:
        return None, False
    header, rows = table
    out = defaultdict(new_cells)
    for r in rows:
        cluster = r.get("cluster", "")
        if cluster == "":
            continue
        cells = out[cluster]
        cells["rows"] += 1
        if r.get("recovery_rule") == "by_elimination":
            cells["by_elimination"][r.get("path_donor", "")] += 1
        status = r.get("status", "")
        if status == "singlet":
            cells["singlet"] += 1
            cells["singlet_donors"][r.get("donor", "")] += 1
        elif status == "recovered":
            donor = r.get("donor", "")
            cells["recovered"] += 1
            cells["donors"][donor] += 1
            best = vireo[r["barcode"]][1] if vireo is not None and r["barcode"] in vireo else ""
            if best != "" and best != donor:
                cells["differs"] += 1
    return out, "recovery_rule" in header


def read_annotation(matched_path, full_path, final_path):
    """annotate.py's three tables as (final, matched, full, gpb_donors), or None.
    final and matched map cluster -> donor; full maps cluster -> {donor: text}."""
    tables = [read_table(p) for p in (matched_path, full_path, final_path)]
    if any(t is None for t in tables):
        return None
    (m_header, m_rows), (f_header, f_rows), (_, final_rows) = tables
    final = {r["SNP_CLUSTER"]: r["SAMPLE_ID"] for r in final_rows}
    # The matched table holds the one-to-one match as its diagonal: row i is the
    # donor matched to the cluster of column i.
    m_clusters = [c[len(SNP_CLUSTER_PREFIX):] for c in m_header if c.startswith(SNP_CLUSTER_PREFIX)]
    matched = {c: r[KNOWN_GENOTYPE] for c, r in zip(m_clusters, m_rows)}
    full = defaultdict(dict)
    for r in f_rows:
        for col in f_header:
            if col.startswith(SNP_CLUSTER_PREFIX):
                full[col[len(SNP_CLUSTER_PREFIX):]][r[KNOWN_GENOTYPE]] = r[col]
    return final, matched, full, gpb_donors_of(table=(f_header, f_rows))


def gpb_donors_of(path=None, table=None):
    """The donors of the GPb_diff matrix: the rows of
    full_GPb_diff_scores_cluster_genotype.tsv as text, none when it is missing.
    The consensus reads the same rows through pandas, which turns an all-numeric
    id such as 0042 into 42, so the map's column and the cells come first."""
    table = read_table(path) if table is None else table
    if table is None or KNOWN_GENOTYPE not in table[0]:
        return set()
    return set(r[KNOWN_GENOTYPE] for r in table[1])


def annotate_columns(cluster, annotation):
    final, matched, full, _ = annotation
    donor = final.get(cluster)
    if donor is None:
        return {}, "no_name"
    if cluster not in matched:
        source = "by_elimination"
    elif matched[cluster] == donor:
        source = "match"
    else:
        source = "replaced"
    scores = []
    for text in full.get(cluster, {}).values():
        try:
            value = float(text)
        except ValueError:
            continue
        if value == value:
            scores.append(value)
    scores.sort()
    return {
        "annotate_donor_id": donor,
        "annotate_name_source": source,
        "gpb_diff_annotate": full.get(cluster, {}).get(donor) or None,
        "gpb_diff_margin": scores[1] - scores[0] if len(scores) > 1 else None,
    }, "ok"


def demuxafy_names(path, sheet_rows, capture_id):
    """How Demuxafy's delivered table names the first solve's clusters, as
    ({cluster: Counter of Souporcell_Individual_Assignment over the rows whose
    Souporcell_Cluster is the cluster}, {sample_id: donor_id} of the capture,
    status of the whole table), or (None, None, status).

    Demuxafy names a souporcell cluster after the reference's call (vireo's
    Individual_Assignment) that holds at least pct_agreement of the cluster's
    rows, which can be vireo's own word unassigned or doublet; a cluster no
    call reaches is written doublet. The word is kept as written."""
    table = read_table(path)
    if table is None or sheet_rows is None:
        return None, None, UNAVAILABLE
    header, rows = table
    if "Souporcell_Cluster" not in header or "Souporcell_Individual_Assignment" not in header:
        return None, None, "method_disabled"
    to_donor = {r["sample_id"]: r["donor_id"] for r in sheet_rows if r["capture_id"] == capture_id}
    words = defaultdict(Counter)
    for r in rows:
        words[r["Souporcell_Cluster"]][r["Souporcell_Individual_Assignment"]] += 1
    return words, to_donor, "ok"


def demuxafy_columns(words, to_donor):
    """The Demuxafy columns of one cluster from the Counter of its rows' words."""
    if not words:
        return {}, "no_rows"
    raw, n = ranked(words)[0]
    out = {"demuxafy_individual_raw": raw, "share_demuxafy_rows_individual_raw": n / sum(words.values())}
    donors = set(to_donor[w] for w in words if w in to_donor)
    if len(donors) > 1:
        return out, "ambiguous"
    if raw in to_donor:
        out["demuxafy_donor_id"] = to_donor[raw]
        return out, "ok"
    return out, DEMUXAFY_WORDS.get(raw, "unmapped")


def consensus_name(cluster, map_row, cells, has_recovery_rule, gpb_donors, log):
    """(donor, source, confidence) the consensus gives the cluster's cells.

    hierarchical_consensus.py sends every troublet singlet of a cluster whose
    annotate_label is a donor absent from the GPb_diff matrix down its
    by-elimination path, before vireo is read and whatever the map says; the
    cells record it as recovery_rule by_elimination with that donor as
    path_donor. Other recovered cells take the map's recovery_donor. The
    condition is read, in this order, from the cells where they carry
    recovery_rule (the direct record of what they took), from the map's
    by_elimination_override column, and otherwise from annotate_label and the
    GPb_diff matrix's donors; a difference between the sources at hand is
    logged."""
    annotate_label = map_row.get("annotate_label", "")
    found = OrderedDict()
    if has_recovery_rule:
        found["cells' recovery_rule"] = (ranked(cells["by_elimination"])[0][0]
                                         if cells["by_elimination"] else None)
    override = map_row.get(OVERRIDE_COLUMN)
    if override is not None:
        found["map's " + OVERRIDE_COLUMN] = annotate_label if override == "True" and annotate_label else None
    found["annotate_label against the GPb_diff donors"] = (
        annotate_label if annotate_label != "" and annotate_label not in gpb_donors else None)
    if len(set(found.values())) > 1:
        log.write("cluster %s: by-elimination donor differs between sources %s; the first is written\n"
                  % (cluster, dict(found)))
    if len(cells["by_elimination"]) > 1:
        log.write("cluster %s: by-elimination cells carry %s\n"
                  % (cluster, ",".join(sorted(cells["by_elimination"]))))
    donor = next(iter(found.values()))
    if donor:
        confidence = map_row.get("recovery_label_confidence", "")
        return donor, "by_elimination", confidence or BY_ELIMINATION_CONFIDENCE
    return (map_row.get("recovery_donor", "") or None, map_row.get("recovery_source", "") or None,
            map_row.get("recovery_label_confidence", "") or None)


def other_solve_columns(barcodes, other):
    """The other solve's cluster holding most of these singlets as its singlets."""
    hits = Counter(other.singlet_of[b] for b in barcodes if b in other.singlet_of)
    top = ranked(hits)
    return {
        "other_solve_majority_cluster_id": top[0][0] if top else None,
        "share_singlets_other_solve_majority": (top[0][1] if top else 0) / len(barcodes),
    }


def build_rows(capture_id, solves, k, inputs, log):
    """The table's rows. solves is [(label, clusters.tsv path), ...], the first
    being the solve that feeds the vote and the names; inputs maps the other
    named inputs to paths (a missing one may be None)."""
    header = qc_tables.table_spec(inputs["dictionary"], TABLE)[0]
    sheet = read_table(inputs.get("samples"), delimiter=",")
    sheet_rows = sheet[1] if sheet else None
    vireo = read_vireo(inputs.get("vireo"))
    if vireo is None:
        log.write("vireo donor_ids.tsv missing: %r\n" % inputs.get("vireo"))
    parsed = [Solve(label, path, k, log) for label, path in solves]

    # First-solve sources.
    consensus = read_consensus(inputs.get("consensus"), vireo)
    map_table = read_table(inputs.get("cluster_map"))
    cluster_map = None if map_table is None else {r["cluster"]: r for r in map_table[1]}
    annotation = read_annotation(inputs.get("annotate_matched"), inputs.get("annotate_full"),
                                 inputs.get("annotate_final"))
    gpb_donors = annotation[3] if annotation else gpb_donors_of(inputs.get("annotate_full"))
    demuxafy = demuxafy_names(inputs.get("delivered"), sheet_rows, capture_id)

    rows = []
    for i, solve in enumerate(parsed):
        primary = i == 0
        other = parsed[1] if primary and len(parsed) > 1 else (parsed[0] if not primary else None)
        solve_rows = []
        for cluster in solve.clusters:
            row = dict.fromkeys(header)
            row.update(capture_id=capture_id, demux_method=METHOD, solve=solve.label, cluster_id=cluster)
            barcodes = solve.singlets.get(cluster, [])
            if solve.available:
                row.update(n_singlets=solve.counts["singlet"][cluster],
                           n_doublets=solve.counts["doublet"][cluster],
                           n_unassigned=solve.counts["unassigned"][cluster], solve_status="ok")
            else:
                row["solve_status"] = UNAVAILABLE

            if not solve.available or vireo is None:
                row["vireo_status"] = UNAVAILABLE
            elif not barcodes:
                row["vireo_status"] = "no_singlets"
            else:
                row.update(vireo_columns(barcodes, vireo), vireo_status="ok")

            if not primary:
                for status in ("consensus_name_status", "annotate_name_status", "demuxafy_name_status"):
                    row[status] = "not_applicable"
            else:
                fill_names(row, cluster, barcodes, vireo, consensus, cluster_map, gpb_donors,
                           annotation, demuxafy, log)

            if other is None or not other.available or not solve.available:
                row["other_solve_status"] = UNAVAILABLE
            elif not barcodes:
                row["other_solve_status"] = "no_singlets"
            else:
                row.update(other_solve_columns(barcodes, other), other_solve_status="ok")
            solve_rows.append(row)
        leads = Counter(r["vireo_best_donor_id"] for r in solve_rows if r["vireo_best_donor_id"])
        for r in solve_rows:
            if r["vireo_best_donor_id"]:
                r["n_clusters_same_vireo_best"] = leads[r["vireo_best_donor_id"]]
        rows.extend(solve_rows)
    return rows


def fill_names(row, cluster, barcodes, vireo, consensus, cluster_map, gpb_donors,
               annotation, demuxafy, log):
    """The first solve's name columns of one row, in place."""
    # The consensus: its cells of the cluster, and the name they take.
    consensus, has_recovery_rule = consensus
    if consensus is None:
        row["consensus_name_status"] = UNAVAILABLE
    else:
        cells = consensus.get(cluster) or new_cells()
        row.update(n_consensus_singlets=cells["singlet"], n_recovered=cells["recovered"],
                   n_recovered_vireo_best_differs=cells["differs"] if vireo is not None else None)
        if cluster_map is None:
            row["consensus_name_status"] = "no_cluster_map"
        elif cluster not in cluster_map:
            row["consensus_name_status"] = "not_in_map"
        else:
            map_row = cluster_map[cluster]
            donor, source, confidence = consensus_name(cluster, map_row, cells, has_recovery_rule,
                                                       gpb_donors, log)
            row.update(consensus_map_donor_id=map_row.get("recovery_donor", "") or None,
                       consensus_map_name_source=map_row.get("recovery_source", "") or None,
                       cluster_sex=map_row.get("cluster_sex", "") or None)
            if donor:
                row.update(consensus_donor_id=donor, consensus_name_source=source,
                           consensus_label_confidence=confidence, consensus_name_status="ok",
                           share_singlets_vireo_consensus_name=purity(barcodes, vireo, donor),
                           n_consensus_singlets_other_donor=sum(
                               n for d, n in cells["singlet_donors"].items() if d != donor))
                other = set(cells["donors"]) - {donor}
                if other:
                    log.write("cluster %s: %d recovered cells carry %s, not the consensus name %s\n"
                              % (cluster, sum(cells["donors"][d] for d in other),
                                 ",".join(sorted(other)), donor))
            else:
                row["consensus_name_status"] = "no_name"

    # annotate.py's name.
    if annotation is None:
        row["annotate_name_status"] = UNAVAILABLE
    else:
        values, status = annotate_columns(cluster, annotation)
        row.update(values, annotate_name_status=status)
        if status == "ok":
            row["share_singlets_vireo_annotate_name"] = purity(barcodes, vireo, values["annotate_donor_id"])

    # Demuxafy's name, and its own word for the cluster.
    words, to_donor, table_status = demuxafy
    if words is None:
        row["demuxafy_name_status"] = table_status
    else:
        values, status = demuxafy_columns(words.get(cluster), to_donor)
        row.update(values, demuxafy_name_status=status)
        if status == "ok":
            row["share_singlets_vireo_demuxafy_name"] = purity(barcodes, vireo, values["demuxafy_donor_id"])


def run(capture_id, solves, k, inputs, out, log):
    """Write the table to out; return its number of rows. inputs["dictionary"] is
    the column dictionary's path."""
    inputs = dict(inputs)
    inputs["dictionary"] = qc_tables.load_dictionary(inputs["dictionary"])
    rows = build_rows(capture_id, solves, int(k), inputs, log)
    n = qc_tables.write_table(out, TABLE, rows, dictionary=inputs["dictionary"])
    log.write("%s: %d rows written to %s\n" % (capture_id, n, out))
    return n


NAMED_INPUTS = ("vireo", "consensus", "cluster_map", "annotate_matched", "annotate_full",
                "annotate_final", "delivered", "samples", "dictionary")


def main(sm):
    solves = [(label, sm.input[label]) for label in sm.params.solves]
    inputs = {name: sm.input[name] for name in NAMED_INPUTS}
    with open(sm.log[0], "w") as log:
        run(sm.wildcards.capture_id, solves, sm.params.k, inputs, sm.output.table, log)


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
