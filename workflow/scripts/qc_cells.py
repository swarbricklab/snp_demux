"""Write qc/<capture_id>/cells.demux.tsv.gz: one row per barcode, with the
hierarchy's call and what the delivered files say, side by side.

For one barcode a reader can compare two outcomes and trace both to the method
calls:

- the hierarchy's decision, from ``hierarchical_consensus.tsv`` and its cluster
  map ``hierarchical_clusters.tsv``: its call, the tier that reached it, the path
  it took, the donor that path chose before any override, and each doublet
  signal on its own;
- what the module delivered from Demuxafy's vote: the raw cells of
  ``cell_assignment.tsv`` and ``sample_barcode_assignments.tsv``, and their
  reading under the reader contract named in READER_CONTRACT.

Rows are every barcode in any of the consensus table, either pileup engine's
barcode axis (``cellSNP.samples.tsv``, souporcell's ``barcodes.tsv``) or
``cell_assignment.tsv``, with one flag per set, so a barcode missing from one
set is a row of its own. Barcodes are copied as the files write them, GEM-group
suffix included, and every id is text.

The rule passes every input. Called from Python, run() also reads an older
run: a consensus file without its path columns, no cluster map, or no
sample_barcode_assignments.tsv; each is then reported with a status.

The columns, their values and what each is blind to are declared in
``workflow/schemas/qc_columns.tsv``; ``docs/data_dictionary.md`` describes the
table. Standard library only, in Python 3.7 syntax.
"""
import csv
import gzip
import sys
from collections import Counter, OrderedDict

import qc_tables

TABLE = "cells.demux"

# How delivered_status reads the delivered files: mkobj's capture_io.load_assignments
# at this commit. A barcode whose status in cell_assignment.tsv is "singlet" is a
# singlet; any other barcode of the file is a doublet where
# sample_barcode_assignments.tsv's AtLeastHalfSinglet_DropletType is "doublet", and
# unassigned otherwise (also where that file has no row for it, or does not exist).
# This states what was delivered and the contract used to read it; what a consumer
# read depends on its own pin.
READER_CONTRACT = OrderedDict([
    ("repository", "swarbricklab/mkobj"),
    ("path", "workflow/scripts/capture_io.py"),
    ("function", "load_assignments"),
    ("commit", "c581988d000950844f751bae266777a4128e57be"),
])
READER_DROPLET_TYPE_COLUMN = "AtLeastHalfSinglet_DropletType"
# The reader passes no na_values, so pandas reads these strings as missing
# (pandas.read_csv's default list).
PANDAS_MISSING = frozenset([
    "", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND",
    "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null",
])

# The consensus's words (hierarchical_consensus.py): status -> (call, tier).
HIERARCHY_STATUS = {
    "singlet": ("singlet", "vireo"),
    "recovered": ("singlet", "recovered"),
    "low_conf": ("unassigned", "low_conf"),
    "low_cell": ("unassigned", "low_cell"),
    "doublet": ("doublet", ""),
    "unassigned": ("unassigned", ""),
}
PATH_COLUMNS = ("backbone", "recovery_rule", "path_donor", "doublet_sig_vireo",
                "doublet_sig_vireo_ignored", "doublet_sig_souporcell", "doublet_sig_sex",
                "donor_sex")
CONSENSUS_COLUMNS = ("barcode", "cluster", "donor", "recovery_confidence", "label_confidence",
                     "sex_call", "sex_concordant", "denovo_known_agree", "status")
# The cluster map's statement of the by-elimination override (True, False, or
# empty without an annotation); a map written before it lacks the column.
OVERRIDE_COLUMN = "by_elimination_override"
BACKBONES = ("vireo", "vireo_doublet", "recovered", "none")
RECOVERY_RULES = ("by_elimination", "cluster", "weak_vireo_confirmed")
# vireo donor_id values the consensus does not take as a donor (VIREO_SPECIAL there).
VIREO_NOT_A_DONOR = frozenset(["doublet", "unassigned", "", "nan", "na"])
TROUBLET_CALLS = ("singlet", "doublet", "unassigned")
SEXES = ("male", "female")
BOOLS = {"True": "true", "False": "false", "": ""}


# ---- reading ---------------------------------------------------------------
def _open(path):
    if str(path).endswith(".gz"):
        return gzip.open(str(path), "rt", encoding="utf-8", newline="")
    return open(str(path), encoding="utf-8", newline="")


def read_table(path):
    """(header, rows) of a tab-separated file with a header; every cell is text.
    An empty file gives no header and no rows."""
    with _open(path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, [])
        return header, [r for r in reader if r]


def read_axis(path):
    """The barcodes of a one-column list without a header, as a set."""
    with _open(path) as fh:
        return set(line.rstrip("\r\n") for line in fh if line.rstrip("\r\n"))


def column(header, name, path):
    if name not in header:
        raise ValueError("%s: no %s column (columns: %s)" % (path, name, ", ".join(header)))
    return header.index(name)


def by_barcode(rows, idx, path, unique=True):
    """{barcode: first row}, and {barcode: rows} for a barcode written more than once.
    With unique, a repeated barcode is an error."""
    first, repeated = OrderedDict(), {}
    for r in rows:
        bc = r[idx]
        if bc in first:
            repeated.setdefault(bc, [first[bc]]).append(r)
        else:
            first[bc] = r
    if unique and repeated:
        raise ValueError("%s: %d barcodes written more than once, such as %s"
                         % (path, len(repeated), next(iter(repeated))))
    return first, repeated


def read_sheet(path, capture_id):
    """This capture's (sample_id, donor_id) rows of samples.csv, as text."""
    with _open(path) as fh:
        reader = csv.DictReader(fh)
        missing = [n for n in ("capture_id", "sample_id", "donor_id") if n not in (reader.fieldnames or [])]
        if missing:
            raise ValueError("%s: no %s column" % (path, ", ".join(missing)))
        return [(r["sample_id"], r["donor_id"]) for r in reader if r["capture_id"] == capture_id]


# ---- the hierarchy -----------------------------------------------------------
def boolean(value, what):
    if value not in BOOLS:
        raise ValueError("%s: %r is not True, False or empty" % (what, value))
    return BOOLS[value]


def path_of(backbone, recovery_rule):
    """The path: the recovery rule where one chose the donor, else the backbone."""
    if backbone not in BACKBONES or (recovery_rule and recovery_rule not in RECOVERY_RULES):
        raise ValueError("unknown backbone %r or recovery_rule %r" % (backbone, recovery_rule))
    if recovery_rule:
        return recovery_rule
    if backbone == "recovered":
        raise ValueError("backbone recovered with no recovery_rule")
    return backbone


def sex_status(cell, has_path, capture_has_calls):
    """Why sex_concordant is empty, in the order the consensus's condition reads."""
    if cell["sex_concordant"]:
        return "ok"
    if not capture_has_calls:
        return "no_sex_calls"
    if cell["sex_call"].lower() not in SEXES:
        return "no_cell_call"
    if not has_path:
        return "unavailable_in_source_run"
    if not cell["path_donor"]:
        return "no_donor"
    if cell["donor_sex"] not in SEXES:
        return "donor_sex_unknown"
    return "low_confidence"


def cluster_names(clusters, cells, has_path):
    """(cluster -> the donor the consensus gives the cluster's troublet singlets,
    source, n_clusters where the two sources disagree), or (None, reason, 0).

    hierarchical_consensus.py sends every troublet singlet of a cluster whose
    annotate_label is a donor absent from its genotype matrix down the
    by-elimination path, whatever the map's recovery_donor says; the other
    clusters' cells take recovery_donor. Whether the override applies is read
    from the cells' recovery_rule where the path columns are present, as the
    direct record of what the cells took: a cluster takes the path_donor that
    most of its by-elimination cells carry, a tie going to the donor first in
    code-point order. Without the path columns it is read from the map's
    by_elimination_override column; with neither, the name the cells receive
    cannot be read. Where both are present, a cluster on which they differ is
    counted, and the cells' answer is used."""
    if clusters is None:
        return None, "no cluster map", 0
    header, rows = read_table(clusters)
    ci = column(header, "cluster", clusters)
    ri = column(header, "recovery_donor", clusters)
    has_override = OVERRIDE_COLUMN in header
    if not has_override and not has_path:
        return None, "no %s and no path columns" % OVERRIDE_COLUMN, 0
    from_cells = {}
    if has_path:
        for c in cells.values():
            if c["recovery_rule"] == "by_elimination" and c["cluster"]:
                from_cells.setdefault(c["cluster"], Counter())[c["path_donor"]] += 1
        from_cells = dict((k, sorted(v.items(), key=lambda kv: (-kv[1], kv[0]))[0][0])
                          for k, v in from_cells.items())
    from_map = {}
    if has_override:
        ai, oi = column(header, "annotate_label", clusters), header.index(OVERRIDE_COLUMN)
        from_map = dict((r[ci], r[ai]) for r in rows if r[oi] == "True" and r[ai])
    names, disagree = {}, 0
    for r in rows:
        cl = r[ci]
        if has_override and has_path and from_map.get(cl) != from_cells.get(cl):
            disagree += 1
        override = from_cells.get(cl) if has_path else from_map.get(cl)
        names[cl] = override or r[ri]
    source = "the cells' recovery_rule" if has_path else "the map's " + OVERRIDE_COLUMN
    return names, source, disagree


def vireo_call(row, donor_idx):
    """vireo's own call (singlet, doublet, unassigned), or "absent" without a row."""
    if row is None:
        return "absent"
    word = row[donor_idx].strip().lower()
    if word == "doublet":
        return "doublet"
    return "unassigned" if word in VIREO_NOT_A_DONOR else "singlet"


def troublet_call(row, status_idx, path):
    if row is None:
        return "absent"
    word = row[status_idx].lower()
    if word not in TROUBLET_CALLS:
        raise ValueError("%s: troublet status %r" % (path, row[status_idx]))
    return word


def method_state(v_call, v_donor, t_call, t_cluster, names):
    """vireo's call against troublet's, vireo first. Where both are singlets, whether
    vireo's donor is the donor the consensus gives the cells of troublet's cluster
    (names is None where that cannot be read)."""
    if v_call == "absent" or t_call == "absent":
        return "absent"
    state = v_call + "_" + t_call
    if state != "singlet_singlet" or names is None:
        return state
    name = names.get(t_cluster, "")
    if not name:
        return state + "_unnamed"
    return state + ("_same" if name == v_donor else "_differ")


def unassigned_reason(status_raw, v_call, cluster, t_call):
    """Which branch of the consensus left a cell unassigned (status unassigned only)."""
    if status_raw in ("low_conf", "low_cell"):
        return status_raw
    if v_call == "singlet":
        return "weak_vireo_dropped"
    if cluster:
        return "cluster_unnamed"
    if t_call == "absent":
        return "troublet_absent"
    if t_call == "unassigned":
        return "troublet_unassigned"
    return "unexplained"


# ---- the delivered files -------------------------------------------------------
def reader_status(status_raw, droplet_type_raw, has_droplet_types):
    """delivered_status under READER_CONTRACT."""
    if status_raw == "singlet":
        return "singlet"
    if has_droplet_types and droplet_type_raw == "doublet":
        return "doublet"
    return "unassigned"


def sheet_maps(sheet):
    """{sample_id: [donor_id, ...]} over the capture's sheet rows, and
    {donor_id: set of sample_ids}."""
    by_sample, by_donor = {}, {}
    for sample, donor in sheet:
        by_sample.setdefault(sample, []).append(donor)
        by_donor.setdefault(donor, set()).add(sample)
    return by_sample, by_donor


def delivered_label(label, delivered_status, by_sample, by_donor):
    """(delivered_sample_id, delivered_donor_id, delivered_source_status) of a label."""
    if label in PANDAS_MISSING:
        return "", "", ("no_sample_label" if delivered_status == "singlet" else "ok")
    donors = by_sample.get(label, [])
    if not donors:
        return "", "", "sample_not_in_sheet"
    if len(donors) > 1:
        donor = donors[0] if len(set(donors)) == 1 else ""
        return label, donor, "sample_in_several_sheet_rows"
    donor = donors[0]
    if len(by_donor[donor]) > 1:
        return "", donor, "donor_has_several_samples"
    return label, donor, "ok"


# ---- the table ---------------------------------------------------------------
EMPTY_HIERARCHY = dict.fromkeys([
    "status_raw", "status", "tier", "donor_id", "cluster_id", "label_confidence",
    "recovery_confidence", "path", "path_donor_id", "doublet_signal_vireo",
    "doublet_signal_vireo_ignored", "doublet_signal_souporcell", "doublet_signal_sex",
    "path_status", "sex_concordant", "sex_status", "solves_agree", "unassigned_reason"], "")
EMPTY_DELIVERED = dict.fromkeys([
    "delivered_assignment_raw", "delivered_status_raw", "delivered_droplet_type_raw",
    "delivered_status", "delivered_sample_id", "delivered_donor_id"], "")


def collect(capture_id, hier, vireo, souporcell, cellsnp_axis, vartrix_axis,
            cell_assignment, sample_barcode_assignments, samples, clusters=None, log=None):
    """Return the rows of cells.demux for one capture, as dicts. Each argument is a
    path; clusters (the cluster map) and sample_barcode_assignments may be None."""
    out = log or sys.stderr

    h_header, h_rows = read_table(hier)
    for name in CONSENSUS_COLUMNS:
        column(h_header, name, hier)
    present = [c for c in PATH_COLUMNS if c in h_header]
    if present and len(present) != len(PATH_COLUMNS):
        raise ValueError("%s: some path columns and not others: %s" % (hier, present))
    has_path = bool(present)
    cells = OrderedDict()
    for r in h_rows:
        cell = OrderedDict(zip(h_header, r))
        if cell["barcode"] in cells:
            raise ValueError("%s: barcode %s written twice" % (hier, cell["barcode"]))
        cells[cell["barcode"]] = cell
    capture_has_calls = any(c["sex_call"].lower() in SEXES for c in cells.values())
    names, name_source, disagree = cluster_names(clusters, cells, has_path)

    # The consensus runs without vireo when donor_ids.tsv is empty or has no
    # donor_id column; the vireo-derived columns are then empty.
    v_header, v_rows = read_table(vireo)
    vireo_read = "donor_id" in v_header
    v_first, v_donor = {}, None
    if vireo_read:
        v_donor = v_header.index("donor_id")
        v_first, _ = by_barcode(v_rows, v_header.index("cell") if "cell" in v_header else 0, vireo)

    s_header, s_rows = read_table(souporcell)
    s_status = column(s_header, "status", souporcell)
    s_assign = column(s_header, "assignment", souporcell)
    s_first, _ = by_barcode(s_rows, 0, souporcell)

    a_header, a_rows = read_table(cell_assignment)
    a_bc = column(a_header, "barcode", cell_assignment)
    a_as = column(a_header, "assignment", cell_assignment)
    a_st = column(a_header, "status", cell_assignment)
    a_first, a_repeated = by_barcode(a_rows, a_bc, cell_assignment, unique=False)

    has_droplet_types = sample_barcode_assignments is not None
    d_first, d_repeated, d_type = {}, {}, None
    if has_droplet_types:
        d_header, d_rows = read_table(sample_barcode_assignments)
        d_bc = column(d_header, "Barcode", sample_barcode_assignments)
        d_type = column(d_header, READER_DROPLET_TYPE_COLUMN, sample_barcode_assignments)
        d_first, d_repeated = by_barcode(d_rows, d_bc, sample_barcode_assignments, unique=False)

    by_sample, by_donor = sheet_maps(read_sheet(samples, capture_id))
    cellsnp, vartrix = read_axis(cellsnp_axis), read_axis(vartrix_axis)

    barcodes = set(cells) | cellsnp | vartrix | set(a_first)
    rows = []
    for bc in barcodes:
        row = OrderedDict([("capture_id", capture_id), ("barcode", bc)])
        row["in_hierarchy"] = bc in cells
        row["in_cellsnp_axis"] = bc in cellsnp
        row["in_vartrix_axis"] = bc in vartrix
        row["in_vireo"] = (bc in v_first) if vireo_read else None
        row["in_souporcell"] = bc in s_first
        row["in_delivered"] = bc in a_first

        v_row, s_row = v_first.get(bc), s_first.get(bc)
        v = vireo_call(v_row, v_donor)
        t = troublet_call(s_row, s_status, souporcell)
        t_cluster = s_row[s_assign] if t == "singlet" else ""
        row.update(EMPTY_HIERARCHY)
        cell = cells.get(bc)
        if cell is not None:
            status_raw = cell["status"]
            if status_raw not in HIERARCHY_STATUS:
                raise ValueError("%s: status %r of %s" % (hier, status_raw, bc))
            status, tier = HIERARCHY_STATUS[status_raw]
            row.update([
                ("status_raw", status_raw), ("status", status), ("tier", tier),
                ("donor_id", cell["donor"] if status == "singlet" else ""),
                ("cluster_id", cell["cluster"]),
                ("label_confidence", cell["label_confidence"]),
                ("recovery_confidence", cell["recovery_confidence"]),
                ("sex_concordant", boolean(cell["sex_concordant"], "sex_concordant")),
                ("sex_status", sex_status(cell, has_path, capture_has_calls)),
                ("solves_agree", boolean(cell["denovo_known_agree"], "denovo_known_agree")),
            ])
            if has_path:
                row.update([
                    ("path", path_of(cell["backbone"], cell["recovery_rule"])),
                    ("path_donor_id", cell["path_donor"]),
                    ("doublet_signal_vireo", boolean(cell["doublet_sig_vireo"], bc)),
                    ("doublet_signal_vireo_ignored", boolean(cell["doublet_sig_vireo_ignored"], bc)),
                    ("doublet_signal_souporcell", boolean(cell["doublet_sig_souporcell"], bc)),
                    ("doublet_signal_sex", boolean(cell["doublet_sig_sex"], bc)),
                    ("path_status", "ok"),
                ])
            else:
                row["path_status"] = "unavailable_in_source_run"
            if status == "unassigned":
                row["unassigned_reason"] = unassigned_reason(status_raw, v, cell["cluster"], t)
        if vireo_read:
            row["method_state"] = method_state(v, v_row[v_donor] if v_row else "", t, t_cluster, names)
            row["method_state_status"] = "ok"
        else:
            row["method_state"], row["method_state_status"] = "", "vireo_not_read"

        row.update(EMPTY_DELIVERED)
        a_row, d_row = a_first.get(bc), d_first.get(bc)
        row["delivered_droplet_type_raw"] = d_row[d_type] if d_row else ""
        if a_row is None:
            row["delivered_source_status"] = "barcode_not_in_file"
        else:
            row["delivered_assignment_raw"] = a_row[a_as]
            row["delivered_status_raw"] = a_row[a_st]
            if bc in a_repeated or bc in d_repeated:
                row["delivered_source_status"] = "barcode_repeated_in_file"
            else:
                status = reader_status(a_row[a_st], row["delivered_droplet_type_raw"], has_droplet_types)
                sample, donor, why = delivered_label(a_row[a_as], status, by_sample, by_donor)
                row.update([("delivered_status", status), ("delivered_sample_id", sample),
                            ("delivered_donor_id", donor), ("delivered_source_status", why)])
        rows.append(row)

    report(out, capture_id, rows, cells, cellsnp, vartrix, v_first if vireo_read else None, s_first,
           a_first, a_repeated, d_repeated, has_path, name_source, disagree)
    return rows


def report(out, capture_id, rows, cells, cellsnp, vartrix, v_first, s_first, a_first,
           a_repeated, d_repeated, has_path, name_source, disagree):
    """Join sizes and unmatched counts, to the log."""
    sets = OrderedDict([("hierarchy", set(cells)), ("cellsnp_axis", cellsnp),
                        ("vartrix_axis", vartrix), ("vireo", set(v_first or ())),
                        ("souporcell", set(s_first)), ("delivered", set(a_first))])
    print("capture %s: %d barcodes in the union" % (capture_id, len(rows)), file=out)
    print("path columns: %s; cluster names from: %s; clusters where the map and the cells "
          "disagree on the override: %d" % ("read" if has_path else "absent", name_source, disagree),
          file=out)
    if v_first is None:
        print("vireo's donor_ids.tsv has no donor_id column or is empty: not read", file=out)
    for name, s in sets.items():
        print("%-13s %7d barcodes; not in the hierarchy %d; hierarchy barcodes not here %d"
              % (name, len(s), len(s - sets["hierarchy"]), len(sets["hierarchy"] - s)), file=out)
    print("barcodes repeated in cell_assignment.tsv %d, in sample_barcode_assignments.tsv %d"
          % (len(a_repeated), len(d_repeated)), file=out)
    for col in ("status_raw", "method_state", "delivered_status", "delivered_source_status"):
        tally = Counter(r[col] for r in rows)
        print("%s: %s" % (col, ", ".join("%s %d" % (k or "(empty)", tally[k]) for k in sorted(tally))),
              file=out)


def run(capture_id, inputs, out_table, dictionary=None, log=None):
    """Write cells.demux; return its number of rows. inputs maps the rule's input
    names to paths; "clusters" and "sample_barcode_assignments" may be missing or
    None, for a run that did not keep them."""
    dictionary = dictionary or qc_tables.load_dictionary()
    rows = collect(capture_id, inputs["hier"], inputs["vireo"], inputs["souporcell"],
                   inputs["cellsnp_barcodes"], inputs["vartrix_barcodes"],
                   inputs["cell_assignment"], inputs.get("sample_barcode_assignments"),
                   inputs["samples"], clusters=inputs.get("clusters"), log=log)
    n = qc_tables.write_table(out_table, TABLE, rows, dictionary=dictionary)
    if log is not None:
        print("wrote %s (%d rows)" % (out_table, n), file=log)
    return n


INPUT_NAMES = ("hier", "clusters", "vireo", "souporcell", "cellsnp_barcodes", "vartrix_barcodes",
               "cell_assignment", "sample_barcode_assignments", "samples")


def main(sm):
    with open(sm.log[0], "w") as log:
        run(sm.wildcards.capture_id, dict((n, sm.input[n]) for n in INPUT_NAMES), sm.output.table,
            dictionary=qc_tables.load_dictionary(sm.input.dictionary), log=log)


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
