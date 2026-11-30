"""Write qc/<capture_id>/calls.demux.tsv.gz: each method's own call per barcode,
with the evidence behind it.

One row per barcode, method and solve (the key). Each method has a function
that returns its rows as dicts of the columns it fills; run() fills the other
columns with the empty string and writes the table through qc_tables, so a
method is added with one function and its inputs. The columns are declared in
workflow/schemas/qc_columns.tsv.

vireo's rows read donor_ids.tsv, prob_singlet.tsv.gz and prob_doublet.tsv.gz.
vireo writes every posterior with three significant figures (%.2e), and every
sum here is of those printed values. Each printed value is within 0.0005 (and
within 0.5 per cent) of the value vireo held, so a sum of posteriors is within
0.005 of vireo's. Sums are taken in exact decimal arithmetic and written with at
most SUM_DIGITS significant digits, cut toward zero, so a written sum sits on
the same side of 0.9 as the exact sum. vireo's own call is copied as it wrote
it and never re-derived.

The pair columns of prob_doublet.tsv.gz are read by position. vireo scores the
donor pairs in the order of itertools.combinations of its donor order, which is
the header of prob_singlet.tsv.gz, so value column k is the k-th of those
pairs. vireoSNP 0.5.7 names the pairs from itertools.permutations instead: its
prob_doublet.tsv.gz header has n(n - 1) names over n(n - 1) / 2 value columns,
and best_doublet names the k-th permutation, which is another pair for most
barcodes. 0.5.9 names them from combinations. No pair is read from a name.

souporcell's rows read, for each solve, troublet's clusters.tsv and souporcell's
own clusters_tmp.tsv. The solve comes from the input's name (the rule names the
first run's files known_genotypes and the files under known/ de_novo), never
from a path, and each solve's cluster ids are its own. One row of clusters.tsv
holds two models: singlet_posterior is a softmax over souporcell's clustering
log-probabilities (the rows of clusters_tmp.tsv), while the assignment, the two
log-probabilities and the clusterN scores are troublet's. troublet's own call is
copied as it wrote it and never re-derived. A solve whose clusters.tsv is absent
gives no rows; an absent clusters_tmp.tsv leaves the two clustering columns
empty and says so in evidence_status.

The delivered table, sample_barcode_assignments.tsv, holds one droplet type per
method it combined (Vireo_DropletType, Souporcell_DropletType). Each method's
own status is compared with that word, and the pair is named; Demuxafy's rule
is not re-implemented. Only souporcell's first solve feeds the delivered table.

Python 3.7 syntax, standard library only, so the script runs in the vireo and
vireosnp images.
"""
import decimal
import gzip
import itertools
import math
from collections import Counter
from decimal import Decimal
from pathlib import Path

import qc_tables

TABLE = "calls.demux"
CUT = Decimal("0.9")  # vireo's cut on prob_max and on the largest pair
# Decimal precision that makes any sum of printed float64 values exact (their
# exponents run down to -324, with three significant figures each).
EXACT_PREC = 1000
SUM_DIGITS = 12  # significant digits of a written sum, cut toward zero
MIN_SITES = 10  # vireo writes unassigned under this many sites (n_vars)
CALL_WORDS = ("doublet", "unassigned")
# Columns of donor_ids.tsv. The largest pair is prob_doublet up to vireoSNP 0.5.9
# and prob_max_doublet from 0.5.10.
DONOR_IDS_COLUMNS = ("cell", "donor_id", "prob_max", "n_vars", "best_singlet", "best_doublet")
DOUBLET_COLUMNS = ("prob_doublet", "prob_max_doublet")
LLR_COLUMN = "doublet_logLikRatio"
# Causes of an unassigned vireo call, tested in this order; the first that holds.
UNASSIGNED_REASONS = (
    "sites_only_singlet",
    "sites_only_doublet",
    "pairs_split",
    "two_donors",
    "donor_or_its_pairs",
    "two_donors_and_pair",
    "spread",
)

# souporcell, per solve: the solve and the prefix of its input names.
SOLVES = (("known_genotypes", "souporcell_known_genotypes"), ("de_novo", "souporcell_de_novo"))
# troublet's clusters.tsv: these columns, then cluster0, cluster1, ... (one score each).
TROUBLET_COLUMNS = (
    "barcode",
    "status",
    "assignment",
    "singlet_posterior",
    "doublet_posterior",
    "log_prob_singleton",
    "log_prob_doublet",
)
STATUS_WORDS = ("singlet", "doublet", "unassigned")
PAIR_SEPARATOR = "/"  # troublet writes a pair as a/b, the better-fitting cluster first
# troublet's singlet_posterior against the softmax of the clusters_tmp.tsv row,
# recomputed here; a larger difference means another clustering run's file.
POSTERIOR_TOLERANCE = 1e-9

# The delivered table: its barcode column and each method's droplet type column.
DELIVERED_BARCODE = "Barcode"
DELIVERED_COLUMNS = (("vireo", "Vireo_DropletType"), ("souporcell", "Souporcell_DropletType"))
# Each method's individual in the delivered table: a sample id, unassigned or doublet.
DELIVERED_INDIVIDUAL = {"vireo": "Vireo_Individual_Assignment", "souporcell": "Souporcell_Individual_Assignment"}
DELIVERED_SOLVE = "known_genotypes"  # the only solve that feeds the delivered vote
# A method's own status and the delivered word, where they differ.
RECODES = {
    ("unassigned", "doublet"): "unassigned_written_doublet",
    ("singlet", "doublet"): "singlet_written_doublet",
}


def _open_text(path):
    """Open a text file, gzipped or not (read from its first two bytes)."""
    with open(str(path), "rb") as handle:
        gzipped = handle.read(2) == b"\x1f\x8b"
    if gzipped:
        return gzip.open(str(path), "rt", encoding="utf-8", newline="")
    return open(str(path), encoding="utf-8", newline="")


def _fields(line):
    """The tab-separated fields of a line, without its line end (\n or \r\n)."""
    return line.rstrip("\r\n").split("\t")


def _header_and_width(path):
    """The names after the first column of a table's header, and the number of
    values on its first row (None when it has no row)."""
    with _open_text(path) as handle:
        names = _fields(handle.readline())[1:]
        line = handle.readline()
    return names, (len(_fields(line)) - 1 if line else None)


def _number(text):
    """A tool's number as written, or the empty string when it is not a finite
    number or infinity (vireo can print nan)."""
    if text in qc_tables.MISSING_WORDS or not qc_tables.FLOAT_CELL.match(text):
        return ""
    return text


def _byte_order(a, b):
    return (a, b) if a <= b else (b, a)


def pair_header_form(donors, pair_names, n_value_columns):
    """Classify the header of prob_doublet.tsv.gz and validate its value columns.

    donors is the donor order of prob_singlet.tsv.gz; pair_names the names after
    "cell" in prob_doublet.tsv.gz; n_value_columns the number of values on its
    rows (None when it has no row). Returns "permutations" (n(n - 1) names, as
    vireoSNP 0.5.7 writes), "combinations" (n(n - 1) / 2 names, from 0.5.9) or
    "none" (one donor, no pair). Raises ValueError on anything else."""
    n = len(donors)
    n_pairs = n * (n - 1) // 2
    if n_value_columns is not None and n_value_columns != n_pairs:
        raise ValueError(
            "prob_doublet.tsv.gz has %d value columns, but the %d donors of "
            "prob_singlet.tsv.gz make %d distinct pairs" % (n_value_columns, n, n_pairs)
        )
    if n < 2 and not pair_names:
        return "none"
    if n >= 2 and len(pair_names) == n * (n - 1):
        return "permutations"
    if n >= 2 and len(pair_names) == n_pairs:
        return "combinations"
    raise ValueError(
        "the header of prob_doublet.tsv.gz names %d pairs; for %d donors vireo writes "
        "%d names (permutations, vireoSNP 0.5.7) or %d (combinations, 0.5.9 on)"
        % (len(pair_names), n, n * (n - 1), n_pairs)
    )


def _check_prob_tables(prob_singlet, prob_doublet):
    """vireo's donor order and the header form of prob_doublet.tsv.gz, after the
    checks of both headers and of the width of their first rows."""
    donors, s_width = _header_and_width(prob_singlet)
    if len(set(donors)) != len(donors):
        raise ValueError("%s: a donor is named twice in the header" % prob_singlet)
    if set(donors) & set(CALL_WORDS):
        raise ValueError("%s: a donor is named like vireo's calls %s" % (prob_singlet, CALL_WORDS))
    if s_width is not None and s_width != len(donors):
        raise ValueError("%s: %d values on a row for %d donors" % (prob_singlet, s_width, len(donors)))
    pair_names, d_width = _header_and_width(prob_doublet)
    return donors, pair_header_form(donors, pair_names, d_width)


def vireo_pair_naming(prob_singlet, prob_doublet):
    """The header form of a vireo run's prob_doublet.tsv.gz ("permutations",
    "combinations" or "none"), as pair_header_form gives it."""
    return _check_prob_tables(prob_singlet, prob_doublet)[1]


def _read_donor_ids(path):
    """Header and rows of donor_ids.tsv, with the name of its largest-pair column."""
    with _open_text(path) as handle:
        header = _fields(handle.readline())
        rows = [_fields(line) for line in handle if line.strip("\r\n")]
    doublet = [c for c in DOUBLET_COLUMNS if c in header]
    missing = [c for c in DONOR_IDS_COLUMNS + (LLR_COLUMN,) if c not in header]
    if missing or len(doublet) != 1:
        raise ValueError(
            "%s: donor_ids.tsv needs the columns %s, %s and one of %s; its header is %s"
            % (path, ", ".join(DONOR_IDS_COLUMNS), LLR_COLUMN, " or ".join(DOUBLET_COLUMNS), header)
        )
    for n, row in enumerate(rows, start=2):
        if len(row) != len(header):
            raise ValueError("%s line %d: %d fields for %d columns" % (path, n, len(row), len(header)))
    cells = [row[header.index("cell")] for row in rows]
    repeated = [c for c, k in Counter(cells).items() if k > 1]
    if repeated:
        raise ValueError("%s: barcode %s is written twice" % (path, repeated[0]))
    return header, rows, doublet[0]


class _InStep:
    """A table read row by row, in step with another table of the same tool run
    that lists the same barcodes in the same order (partner). width is the number
    of values after the barcode; header says whether the first line is a header."""

    def __init__(self, path, width, partner, tool, header=True):
        self.path = path
        self.width = width
        self.partner = partner
        self.tool = tool
        self.handle = _open_text(path)
        self.line = 0
        if header:
            self.handle.readline()
            self.line = 1

    def next_row(self, cell):
        line = self.handle.readline()
        self.line += 1
        if not line:
            raise ValueError("%s ends before barcode %s of %s" % (self.path, cell, self.partner))
        fields = _fields(line)
        if fields[0] != cell:
            raise ValueError(
                "%s line %d holds barcode %s where %s has %s: the tables are "
                "not from one %s run" % (self.path, self.line, fields[0], self.partner, cell, self.tool)
            )
        if len(fields) != self.width + 1:
            raise ValueError(
                "%s line %d: %d values for %d columns"
                % (self.path, self.line, len(fields) - 1, self.width)
            )
        return fields[1:]

    def close(self, n_rows):
        extra = self.handle.readline()
        self.handle.close()
        if extra.strip("\r\n"):
            raise ValueError("%s has more rows than the %d of %s" % (self.path, n_rows, self.partner))


class _ProbTable(_InStep):
    """A vireo probability table read row by row, in step with donor_ids.tsv,
    which vireo writes in the same barcode order."""

    def __init__(self, path, width):
        _InStep.__init__(self, path, width, "donor_ids.tsv", "vireo")


def _rank(values):
    """Indices of values from largest to smallest; equal values keep column order."""
    return sorted(range(len(values)), key=lambda k: (-values[k], k))


def _single_leader(values, among):
    """The one index of among with the largest value, or None when it is shared."""
    top = max(values[i] for i in among)
    holders = [i for i in among if values[i] == top]
    return holders[0] if len(holders) == 1 else None


def _decimal_sum(texts):
    """The exact decimal sum of printed values, as cell text: at most SUM_DIGITS
    significant digits, cut toward zero, so the text sits on the same side as the
    exact sum of any cut with that many digits or fewer, such as 0.9."""
    with decimal.localcontext() as ctx:
        ctx.prec = EXACT_PREC
        total = sum((Decimal(t) for t in texts), Decimal(0))
        ctx.prec = SUM_DIGITS
        ctx.rounding = decimal.ROUND_DOWN
        return str((+total).normalize()).replace("E", "e")


def _reason(n_sites, prob_max, prob_doublet, s_text, d_text, lead, pairs_of, pair_index):
    """The first cause of an unassigned call that holds, on the printed values.

    Sums are taken in exact decimal arithmetic on the printed text, so a sum that
    reaches 0.9 exactly is not moved by binary rounding. lead is the leading
    donor's index, or None. Without the probability tables only the site rule
    can be tested, and a call it does not explain gets no cause."""
    with decimal.localcontext() as ctx:
        ctx.prec = EXACT_PREC
        return _first_cause(n_sites, prob_max, prob_doublet, s_text, d_text, lead, pairs_of, pair_index)


def _first_cause(n_sites, prob_max, prob_doublet, s_text, d_text, lead, pairs_of, pair_index):
    """The body of _reason, run in an exact decimal context."""
    if n_sites is not None and n_sites < MIN_SITES:
        if prob_max is not None and prob_max >= CUT:
            return "sites_only_singlet"
        if prob_doublet is not None and prob_doublet >= CUT:
            return "sites_only_doublet"
    if s_text is None or prob_doublet is None:
        return ""
    s = [Decimal(t) for t in s_text]
    d = [Decimal(t) for t in d_text]
    if d and sum(d) >= CUT and prob_doublet < CUT:
        return "pairs_split"
    if lead is None:
        return "spread"
    others = [i for i in range(len(s)) if i != lead]
    second = max(s[i] for i in others) if others else Decimal(0)
    if s[lead] + second >= CUT:
        return "two_donors"
    if s[lead] + sum(d[k] for k in pairs_of[lead]) >= CUT:
        return "donor_or_its_pairs"
    # With donors tied for second, the largest of their pairs with the leader.
    tied = [i for i in others if s[i] == second]
    if tied and s[lead] + second + max(d[pair_index[_byte_order(lead, i)]] for i in tied) >= CUT:
        return "two_donors_and_pair"
    return "spread"


def _singlet_columns(s, s_text, lead, donors):
    """The runner-up and the summed singlet posterior of one barcode."""
    r = {"prob_singlet_sum": _decimal_sum(s_text)}
    if len(s) >= 2:
        r["prob_runner_up"] = s_text[_rank(s)[1]]
        if lead is not None:
            runner_up = _single_leader(s, [i for i in range(len(s)) if i != lead])
            r["runner_up_donor_id"] = "" if runner_up is None else donors[runner_up]
    return r


def _pair_columns(d, d_text, pairs, donors):
    """The largest and second pair of one barcode, named from the pair columns."""
    if not pairs:
        return {"pair_status": "no_pairs"}
    order = _rank(d)
    r = {"prob_doublet_sum": _decimal_sum(d_text)}
    if len(pairs) >= 2:
        r["prob_doublet_second"] = d_text[order[1]]
    if len(pairs) == 1:
        status = "sole_pair"
    elif d[order[0]] == 0:
        status = "all_zero"
    elif d[order[1]] == d[order[0]]:
        status = "tied"
    else:
        status = "ok"
    r["pair_status"] = status
    if status not in ("ok", "sole_pair"):
        return r
    top = pairs[order[0]]
    r["pair_donor_id_1"], r["pair_donor_id_2"] = _byte_order(donors[top[0]], donors[top[1]])
    if len(pairs) >= 3 and d[order[2]] < d[order[1]]:
        second = pairs[order[1]]
        r["second_pair_donor_id_1"], r["second_pair_donor_id_2"] = _byte_order(
            donors[second[0]], donors[second[1]]
        )
        r["top_pairs_share_donor"] = bool(set(top) & set(second))
    return r


def vireo_rows(capture_id, donor_ids, prob_singlet, prob_doublet, log):
    """vireo's rows of the table, and the header form of prob_doublet.tsv.gz.

    prob_singlet and prob_doublet may be None or a missing path: vireo's call is
    then still written, the columns computed from the tables are empty, and
    evidence_status names the missing table."""
    header, rows, doublet_column = _read_donor_ids(donor_ids)
    col = {c: header.index(c) for c in header}
    have = (
        prob_singlet is not None and Path(str(prob_singlet)).is_file(),
        prob_doublet is not None and Path(str(prob_doublet)).is_file(),
    )
    missing = {
        (False, False): "missing_prob_tables",
        (False, True): "missing_prob_singlet",
        (True, False): "missing_prob_doublet",
    }.get(have, "")

    donors, form, tables = [], "", None
    if not missing:
        donors, form = _check_prob_tables(prob_singlet, prob_doublet)
        n = len(donors)
        tables = (_ProbTable(prob_singlet, n), _ProbTable(prob_doublet, n * (n - 1) // 2))
    # Value column k of prob_doublet.tsv.gz is the k-th combination of the donor order.
    pairs = list(itertools.combinations(range(len(donors)), 2))
    donor_index = {d: i for i, d in enumerate(donors)}
    pairs_of = [[k for k, p in enumerate(pairs) if i in p] for i in range(len(donors))]
    pair_index = {p: k for k, p in enumerate(pairs)}

    out, mismatched = [], 0
    for row in rows:
        cell = row[col["cell"]]
        raw = row[col["donor_id"]]
        if raw in CALL_WORDS:
            status = raw
        elif tables is None or raw in donor_index:
            status = "singlet"
        else:
            raise ValueError("%s: vireo's call %r for %s is no donor of %s" % (donor_ids, raw, cell, prob_singlet))
        prob_max_text = _number(row[col["prob_max"]])
        doublet_text = _number(row[col[doublet_column]])
        llr_text = _number(row[col[LLR_COLUMN]])
        n_vars_text = row[col["n_vars"]] if qc_tables.INT_CELL.match(row[col["n_vars"]]) else ""
        evidence = missing
        if not evidence and "" in (prob_max_text, doublet_text, llr_text, n_vars_text):
            evidence = "non_finite_value"
        prob_max = Decimal(prob_max_text) if prob_max_text else None
        prob_doublet_value = Decimal(doublet_text) if doublet_text else None
        # vireo names its first donor best_singlet when every singlet posterior is 0.
        lead_name = row[col["best_singlet"]] if prob_max is not None and prob_max > 0 else ""
        r = {
            "capture_id": capture_id,
            "barcode": cell,
            "demux_method": "vireo",
            "solve": "known_genotypes",
            "method_status_raw": raw,
            "method_status": status,
            "method_donor_id": raw if status == "singlet" else "",
            "best_donor_id": lead_name,
            "prob_best": prob_max_text,
            "prob_doublet_max": doublet_text,
            "pair_raw": row[col["best_doublet"]],
            "llr_doublet": llr_text,
            "n_sites_with_umi": n_vars_text,
        }
        s_text = d_text = None
        lead = None
        if tables is not None:
            s_text, d_text = tables[0].next_row(cell), tables[1].next_row(cell)
            values = s_text + d_text
            if not all(_number(t) and math.isfinite(float(t)) for t in values):
                s_text = d_text = None
                evidence = evidence or "non_finite_value"
        if s_text is not None:
            s, d = [float(t) for t in s_text], [float(t) for t in d_text]
            if lead_name and lead_name not in donor_index:
                raise ValueError("%s: best_singlet %r of %s is no donor" % (donor_ids, lead_name, cell))
            lead = donor_index[lead_name] if lead_name else None
            if (
                (prob_max is not None and float(prob_max) != max(s))
                or (lead is not None and s[lead] != max(s))
                or (d and prob_doublet_value is not None and float(prob_doublet_value) != max(d))
            ):
                mismatched += 1
            r.update(_singlet_columns(s, s_text, lead, donors))
            r.update(_pair_columns(d, d_text, pairs, donors))
            if lead is not None:
                r["prob_best_donor_any"] = _decimal_sum([s_text[lead]] + [d_text[k] for k in pairs_of[lead]])
        if status == "unassigned":
            r["method_unassigned_reason"] = _reason(
                int(n_vars_text) if n_vars_text else None,
                prob_max,
                prob_doublet_value,
                s_text,
                d_text,
                lead,
                pairs_of,
                pair_index,
            )
        r["evidence_status"] = evidence or "ok"
        out.append(r)
    if tables is not None:
        for table in tables:
            table.close(len(rows))
    if mismatched:
        raise ValueError(
            "%d barcodes of %s have a prob_max, best_singlet or largest pair that is not the "
            "largest value of their row in the probability tables: the files are not from "
            "one vireo run" % (mismatched, donor_ids)
        )
    _log_vireo(log, capture_id, out, donors, form, doublet_column, missing)
    return out, form


def _log_vireo(log, capture_id, rows, donors, form, doublet_column, missing):
    print("%s vireo: %d barcodes" % (capture_id, len(rows)), file=log)
    print("vireo largest-pair column of donor_ids.tsv: %s" % doublet_column, file=log)
    if missing:
        print("vireo probability tables: %s" % missing, file=log)
    else:
        print("vireo donors in prob_singlet.tsv.gz: %d" % len(donors), file=log)
        print("vireo prob_doublet.tsv.gz header form: %s" % form, file=log)
    for column in ("method_status", "pair_status", "method_unassigned_reason", "evidence_status"):
        counts = Counter(r.get(column, "") for r in rows)
        text = ", ".join("%s %d" % (k or "(empty)", v) for k, v in sorted(counts.items()))
        print("vireo %s: %s" % (column, text), file=log)


def _is_file(path):
    return path is not None and Path(str(path)).is_file()


def _troublet_clusters(path):
    """The cluster ids of troublet's clusters.tsv, from its header: the text after
    "cluster" in cluster0, cluster1, ..., which is how troublet writes a cluster
    in its assignment column."""
    with _open_text(path) as handle:
        header = _fields(handle.readline())
    n = len(TROUBLET_COLUMNS)
    names = header[n:]
    if tuple(header[:n]) != TROUBLET_COLUMNS or not names or names != ["cluster%d" % i for i in range(len(names))]:
        raise ValueError(
            "%s: troublet's clusters.tsv has the columns %s, then cluster0, cluster1, ...; "
            "its header is %s" % (path, ", ".join(TROUBLET_COLUMNS), header)
        )
    return [name[len("cluster"):] for name in names]


def _softmax_top(losses):
    """The largest share of a softmax over log-probabilities: troublet's
    singlet_posterior from a row of clusters_tmp.tsv."""
    top = max(losses)
    return 1.0 / math.fsum(math.exp(x - top) for x in losses)


def _side(cell, raw, assignment, pair, ls_text, ld_text, ids):
    """Which side troublet's call sat on: "cluster" (its best cluster scored above
    its best pair), "pair" (below) or "equal"; None when a score is not a number.
    Raises ValueError when the row breaks troublet's rule: a singlet is written
    as one cluster on the cluster side, a doublet as a/b on the pair side, and an
    unassigned call in the form of its side."""
    if pair is not None:
        if len(pair) != 2 or pair[0] == pair[1] or not set(pair) <= set(ids):
            raise ValueError("barcode %s: troublet's pair %r is not two of the clusters %s" % (cell, assignment, ids))
    elif assignment not in ids:
        raise ValueError("barcode %s: troublet's assignment %r is none of the clusters %s" % (cell, assignment, ids))
    side = None
    if ls_text and ld_text:
        singleton, doublet = float(ls_text), float(ld_text)
        side = "cluster" if singleton > doublet else ("equal" if singleton == doublet else "pair")
    # troublet writes one cluster on the cluster side and a/b on the pair side,
    # where an equal score falls.
    form = "cluster" if pair is None else "pair"
    if (
        (side is not None and form != ("cluster" if side == "cluster" else "pair"))
        or (raw == "singlet" and form != "cluster")
        or (raw == "doublet" and form != "pair")
    ):
        raise ValueError(
            "barcode %s: troublet's %s %r with log_prob_singleton %s and log_prob_doublet %s "
            "does not follow troublet's rule" % (cell, raw, assignment, ls_text, ld_text)
        )
    return side


def _troublet_row(capture_id, solve, fields, ids):
    """One row of troublet's clusters.tsv as a row of the table, without the
    clustering columns, and whether its values are all numbers."""
    cell, raw, assignment = fields[0], fields[1], fields[2]
    if raw not in STATUS_WORDS:
        raise ValueError("barcode %s: troublet's status %r is none of %s" % (cell, raw, STATUS_WORDS))
    sp_text, dp_text, ls_text, ld_text = [_number(t) for t in fields[3:7]]
    score_texts = [_number(t) for t in fields[7:]]
    pair = assignment.split(PAIR_SEPARATOR) if PAIR_SEPARATOR in assignment else None
    side = _side(cell, raw, assignment, pair, ls_text, ld_text, ids)
    r = {
        "capture_id": capture_id,
        "barcode": cell,
        "demux_method": "souporcell",
        "solve": solve,
        "method_status_raw": raw,
        "method_status": raw,
        "method_cluster_id": assignment if raw == "singlet" else "",
        "prob_best": sp_text,
        "prob_doublet_max": dp_text,
        "pair_status": "not_reported",
    }
    if ls_text and ld_text:
        r["llr_doublet"] = float(ld_text) - float(ls_text)
    if "" not in score_texts:
        s = [float(t) for t in score_texts]
        order = _rank(s)
        best = _single_leader(s, range(len(s)))
        if best is not None:
            r["best_cluster_id"] = ids[best]
            if len(s) >= 2:
                runner_up = _single_leader(s, [i for i in range(len(s)) if i != best])
                r["runner_up_cluster_id"] = "" if runner_up is None else ids[runner_up]
        if len(s) >= 2:
            r["llr_runner_up"] = s[order[0]] - s[order[1]]
        # troublet's best cluster: its first largest score, which is log_prob_singleton.
        if (ls_text and s[order[0]] != float(ls_text)) or (pair is None and assignment != ids[order[0]]):
            raise ValueError(
                "barcode %s: troublet's best cluster score or assignment is not the largest of "
                "its cluster columns: the columns are not in troublet's order" % cell
            )
    if pair is not None:
        r["pair_raw"] = assignment  # troublet's own pair text, the better-fitting cluster first
        if side == "equal":
            r["pair_status"] = "scores_equal"
        else:
            r["pair_status"] = "ok"
            r["pair_cluster_id_1"], r["pair_cluster_id_2"] = _byte_order(pair[0], pair[1])
    if raw == "unassigned" and side is not None:
        r["method_unassigned_reason"] = {
            "cluster": "singlet_below_threshold",
            "pair": "doublet_below_threshold",
            "equal": "scores_equal",
        }[side]
    finite = "" not in [sp_text, dp_text, ls_text, ld_text] + score_texts
    return r, finite


def souporcell_rows(capture_id, solve, clusters, clusters_tmp, log):
    """troublet's rows of one souporcell solve.

    clusters is troublet's clusters.tsv and clusters_tmp souporcell's
    clusters_tmp.tsv of the same run. An absent clusters.tsv gives no rows. An
    absent clusters_tmp.tsv leaves clustering_cluster_id and clustering_differs
    empty, with evidence_status missing_clusters_tmp; troublet's call is still
    written."""
    if not _is_file(clusters):
        print("%s souporcell %s: no clusters.tsv, so no rows" % (capture_id, solve), file=log)
        return []
    ids = _troublet_clusters(clusters)
    tmp = None
    if _is_file(clusters_tmp):
        tmp = _InStep(clusters_tmp, len(ids) + 1, "clusters.tsv", "souporcell", header=False)
    out, seen, mismatched = [], set(), 0
    width = len(TROUBLET_COLUMNS) + len(ids)
    with _open_text(clusters) as handle:
        handle.readline()
        for n, line in enumerate(handle, start=2):
            if not line.strip("\r\n"):
                continue
            fields = _fields(line)
            if len(fields) != width:
                raise ValueError("%s line %d: %d fields for %d columns" % (clusters, n, len(fields), width))
            if fields[0] in seen:
                raise ValueError("%s: barcode %s is written twice" % (clusters, fields[0]))
            seen.add(fields[0])
            r, finite = _troublet_row(capture_id, solve, fields, ids)
            evidence = "" if finite else "non_finite_value"
            if tmp is None:
                evidence = "missing_clusters_tmp"
            else:
                values = tmp.next_row(fields[0])
                clustering, loss_texts = values[0], [_number(t) for t in values[1:]]
                if clustering not in ids:
                    raise ValueError(
                        "%s: souporcell's cluster %r of %s is none of the clusters %s"
                        % (clusters_tmp, clustering, fields[0], ids)
                    )
                r["clustering_cluster_id"] = clustering
                if r.get("best_cluster_id"):
                    r["clustering_differs"] = clustering != r["best_cluster_id"]
                if "" in loss_texts:
                    evidence = "non_finite_value"
                elif r["prob_best"]:
                    losses = [float(t) for t in loss_texts]
                    if all(math.isfinite(x) for x in losses):
                        if abs(_softmax_top(losses) - float(r["prob_best"])) > POSTERIOR_TOLERANCE:
                            mismatched += 1
            r["evidence_status"] = evidence or "ok"
            out.append(r)
    if tmp is not None:
        tmp.close(len(out))
    if mismatched:
        raise ValueError(
            "%d barcodes of %s have a singlet_posterior that is not the softmax of their row in "
            "%s: the files are not from one souporcell run" % (mismatched, clusters, clusters_tmp)
        )
    _log_souporcell(log, capture_id, solve, out, ids, tmp is not None)
    return out


def _log_souporcell(log, capture_id, solve, rows, ids, have_tmp):
    print("%s souporcell %s: %d barcodes, %d clusters" % (capture_id, solve, len(rows), len(ids)), file=log)
    if not have_tmp:
        print("souporcell %s: no clusters_tmp.tsv, so the clustering columns are empty" % solve, file=log)
    for column in ("method_status", "pair_status", "method_unassigned_reason", "clustering_differs", "evidence_status"):
        counts = Counter(qc_tables.fmt(r.get(column, "")) for r in rows)
        text = ", ".join("%s %d" % (k or "(empty)", v) for k, v in sorted(counts.items()))
        print("souporcell %s %s: %s" % (solve, column, text), file=log)


def read_delivered(path, log):
    """The delivered table: (calls, barcodes), with calls {method: {barcode:
    (droplet type, individual)}} for each method whose droplet type column the
    table holds (Demuxafy writes one for each tool in params.tools) and barcodes
    the table's barcodes in file order; (None, []) when the table is absent. The
    individual is the method's Individual_Assignment word, or None without that
    column."""
    if not _is_file(path):
        print("delivered table: absent", file=log)
        return None, []
    with _open_text(path) as handle:
        header = _fields(handle.readline())
        if DELIVERED_BARCODE not in header:
            raise ValueError("%s: no %s column in the header %s" % (path, DELIVERED_BARCODE, header))
        b = header.index(DELIVERED_BARCODE)
        columns = [
            (m, header.index(c), header.index(DELIVERED_INDIVIDUAL[m]) if DELIVERED_INDIVIDUAL[m] in header else None)
            for m, c in DELIVERED_COLUMNS
            if c in header
        ]
        out, barcodes, seen = {m: {} for m, _, _ in columns}, [], set()
        for n, line in enumerate(handle, start=2):
            if not line.strip("\r\n"):
                continue
            fields = _fields(line)
            if len(fields) != len(header):
                raise ValueError("%s line %d: %d fields for %d columns" % (path, n, len(fields), len(header)))
            if fields[b] in seen:
                raise ValueError("%s: barcode %s is written twice" % (path, fields[b]))
            seen.add(fields[b])
            barcodes.append(fields[b])
            for method, i, j in columns:
                out[method][fields[b]] = (fields[i], None if j is None else fields[j])
    found = [m for m, _, _ in columns]
    absent = [m for m, _ in DELIVERED_COLUMNS if m not in found]
    found_text, absent_text = ", ".join(found) or "no method", ", ".join(absent) or "no method"
    text = "delivered table: %d barcodes; columns for %s; none for %s" % (len(barcodes), found_text, absent_text)
    print(text, file=log)
    return out, barcodes


def check_delivered_barcodes(path, delivered_barcodes, rows):
    """Stop when the delivered table has rows and holds none of the barcodes of the
    rows it is compared with: the barcodes then do not match (a suffix, another
    capture), and every row would read not_delivered."""
    mine = [r["barcode"] for r in rows if r["solve"] == DELIVERED_SOLVE]
    if delivered_barcodes and mine and set(mine).isdisjoint(delivered_barcodes):
        raise ValueError(
            "%s holds none of the capture's %d barcodes: its first barcode is %s, the methods' first is %s"
            % (path, len(set(mine)), delivered_barcodes[0], mine[0])
        )


def delivered_columns(rows, method, delivered, log):
    """Fill method_delivered_status, method_delivered_individual_raw and
    delivered_recode on one method's rows, by comparing the method's own status
    with the delivered droplet type for its barcode. delivered is the calls that
    read_delivered returns. The individual is copied, never compared."""
    calls = None if delivered is None else delivered.get(method)
    other = Counter()
    for r in rows:
        status, individual = "", ""
        if r["solve"] != DELIVERED_SOLVE:
            recode = "not_applicable"
        elif delivered is None:
            recode = "delivered_table_missing"
        elif calls is None:
            recode = "method_not_delivered"
        elif r["barcode"] not in calls:
            recode = "not_delivered"
        else:
            word, individual = calls[r["barcode"]]
            individual = "" if individual is None else individual
            status = word if word in STATUS_WORDS else ""
            if status and status == r["method_status"]:
                recode = "as_called"
            else:
                recode = RECODES.get((r["method_status"], status), "other")
            if recode == "other":
                other[(r["method_status"], word)] += 1
        r["method_delivered_status"] = status
        r["method_delivered_individual_raw"] = individual
        r["delivered_recode"] = recode
    counts = Counter(r["delivered_recode"] for r in rows)
    text = ", ".join("%s %d" % (k, v) for k, v in sorted(counts.items()))
    print("%s delivered_recode: %s" % (method, text or "no rows"), file=log)
    for (own, word), k in sorted(other.items()):
        print("%s delivered_recode other: own %s, delivered %r: %d" % (method, own, word, k), file=log)
    if calls is not None:
        mine = set(r["barcode"] for r in rows if r["solve"] == DELIVERED_SOLVE)
        print("%s: %d delivered barcodes with no row of the method" % (method, len(set(calls) - mine)), file=log)


def complete(rows, header):
    """Rows with every header column, the ones a method does not fill empty."""
    out = []
    for row in rows:
        unknown = set(row) - set(header)
        if unknown:
            raise ValueError("columns not in the dictionary: %s" % sorted(unknown))
        full = dict.fromkeys(header, "")
        full.update(row)
        out.append(full)
    return out


def run(capture_id, inputs, out, log):
    """Write the table of one capture and return its number of rows. inputs maps
    the rule's input names to paths: dictionary, vireo_donor_ids,
    vireo_prob_singlet, vireo_prob_doublet, delivered, and for each solve of
    SOLVES <prefix>_clusters and <prefix>_clusters_tmp. Every name but
    dictionary and vireo_donor_ids may be absent or name a missing file."""
    dictionary = qc_tables.load_dictionary(inputs["dictionary"])
    header = qc_tables.table_spec(dictionary, TABLE)[0]
    delivered, delivered_barcodes = read_delivered(inputs.get("delivered"), log)
    rows, _ = vireo_rows(
        capture_id,
        inputs["vireo_donor_ids"],
        inputs.get("vireo_prob_singlet"),
        inputs.get("vireo_prob_doublet"),
        log,
    )
    soup = []
    for solve, prefix in SOLVES:
        clusters, clusters_tmp = inputs.get(prefix + "_clusters"), inputs.get(prefix + "_clusters_tmp")
        soup.extend(souporcell_rows(capture_id, solve, clusters, clusters_tmp, log))
    check_delivered_barcodes(inputs.get("delivered"), delivered_barcodes, rows + soup)
    delivered_columns(rows, "vireo", delivered, log)
    delivered_columns(soup, "souporcell", delivered, log)
    rows.extend(soup)
    n = qc_tables.write_table(out, TABLE, complete(rows, header), dictionary=dictionary)
    print("%s: %d rows written to %s" % (capture_id, n, out), file=log)
    return n


def main(sm):
    # The clusters_tmp.tsv paths come as params: a run made before the file was
    # kept has none, and the script degrades instead of the rule re-running souporcell.
    inputs = {name: str(path) for name, path in sm.input.items()}
    inputs.update({name: str(path) for name, path in sm.params.items() if name.endswith("_clusters_tmp")})
    with open(sm.log[0], "w") as log:
        run(sm.wildcards.capture_id, inputs, sm.output.table, log)


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
