"""Write and check the diagnostic tables under ``qc/``.

One writer and one check for every table under ``outs.qc`` (``qc/<capture_id>/``
per capture, cohort roll-ups in ``qc/``), so keys, empty values and row order
are the same in every table. Standard library only, in Python 3.7 syntax, so it
runs in every image. A collector imports it (Snakemake puts a script's folder on
``sys.path``) and writes with ``write_table(path, "cells.demux", rows)``.

``workflow/schemas/qc_columns.tsv`` declares every table and column: the key,
the type, a definition, where the file is written and whether a run must write
it. The rules are in ``docs/data_dictionary.md``, "Tables under qc/". On the
command line, each prints one line per problem and exits 1 on any::

    python qc_tables.py check [--dictionary TSV] [--table NAME] FILE...
    python qc_tables.py check-dir [--dictionary TSV] [--capture ID]... QC_DIR
"""
import argparse
import collections
import gzip
import hashlib
import math
import os
import re
import sys
from collections.abc import Mapping
from pathlib import Path

DICTIONARY_HEADER = tuple(
    "table column key_position type unit numerator denominator blind_to written_by"
    " definition values location presence".split()
)
TYPES = ("id", "int", "float", "bool", "category")
KEY_TYPES = ("id", "int", "category")
LOCATIONS = ("capture", "cohort", "capture|cohort")
PRESENCE = ("required", "optional")
# Never a missing value, outside a column whose name ends in _raw. Matched with their
# case: an id may be "na" or "none".
MISSING_WORDS = frozenset("NA N/A <NA> nan NaN NAN NaT None null NULL".split())
# Never in a cell: a character below U+0020 (the tab and \n among them), U+0085,
# U+2028 or U+2029, on which some readers break a line.
CONTROL = re.compile(r"[\x00-\x1f\x85\u2028\u2029]")
DEFAULT_DICTIONARY = Path(__file__).resolve().parents[1] / "schemas" / "qc_columns.tsv"
TABLE_NAME = re.compile(r"^[a-z][a-z0-9_]*\.demux(\.[a-z][a-z0-9_]*)?$")
COLUMN_NAME = re.compile(r"^[a-z][a-z0-9_]*$")
INT_CELL = re.compile(r"^-?[0-9]+$")
FLOAT_CELL = re.compile(r"^(-?inf|[-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?)$")
JoinCounts = collections.namedtuple("JoinCounts", "left_rows matched unmatched")


def fmt(value):
    """Return the cell text of a value: None, NaN and pandas' NA give the empty
    string, a bool gives true or false, an int its digits, a float %.6g, and a
    string itself. A numpy scalar is read as the Python value it holds; anything
    else, a pandas Series among them, raises TypeError."""
    kind = type(value)
    if kind is str:
        return value
    if value is None or kind.__name__ in ("NAType", "NaTType"):
        return ""
    if kind not in (bool, int, float) and any(
        c.__name__ == "generic" and c.__module__ == "numpy" for c in kind.__mro__
    ):
        value = value.item()
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return "" if math.isnan(value) else "%.6g" % value
    if isinstance(value, str):
        return value
    raise TypeError("no cell format for %r (%s)" % (value, type(value).__name__))


def _key_value(cells, kinds):
    """Sort value of a key: an int part by number, any other part by code point."""
    return tuple(int(c) if k == "int" else c for c, k in zip(cells, kinds))


def _parts(key):
    return key if isinstance(key, tuple) else (key,)


def sort_rows(rows, key_columns, types):
    """Return rows sorted by key. An int part sorts by number; any other part by
    code point, the byte order of UTF-8, so "10" comes before "2". key_columns are
    names for dict rows or indices for list rows; types maps each to its type."""
    kinds = [types[c] for c in key_columns]
    return sorted(rows, key=lambda r: _key_value([fmt(r[c]) for c in key_columns], kinds))


def write_tsv(path, header, rows, key=(), types=None):
    """Write a TSV table; return its number of rows. See _write."""
    return _write(path, header, rows, key, types or {}, False)


def write_tsv_gz(path, header, rows, key=(), types=None):
    """Write a gzipped TSV table (mtime 0, no file name); return its number of rows."""
    return _write(path, header, rows, key, types or {}, True)


def write_table(path, table, rows, dictionary=None):
    """Write a table with the header, key and types the dictionary declares (default:
    the tracked one). The file is <table>.tsv, or <table>.tsv.gz to gzip it."""
    dictionary = load_dictionary() if dictionary is None else dictionary
    header, key, types = table_spec(dictionary, table)
    name = Path(path).name
    if name not in (table + ".tsv", table + ".tsv.gz"):
        raise ValueError("%s: a %s table is %s.tsv or %s.tsv.gz" % (path, table, table, table))
    return _write(path, header, rows, key, types, name.endswith(".gz"), _values(dictionary, table))


def _write(path, header, rows, key, types, compress, values=None):
    """A row is a dict of the header's columns or a list in header order. Each cell
    passes the check's own rules before anything is written: the rules of its
    column's type (types; values gives a category's words), the missing-value
    words, control characters and the order of a pair. Rows are then sorted by the
    key columns (an absent type is id) and written in UTF-8 with \\n line ends, to a
    temporary file in the same folder that is then renamed. Refuses an empty key
    part and a key written twice. Cells are joined by hand, since the csv module
    would quote a value holding a quote mark."""
    header = list(header)
    key_idx = [header.index(c) for c in key]
    kinds = [types.get(c, "id") for c in key]
    rules, pairs = _row_rules(header, types, values or {})
    lines = []
    for n, row in enumerate(rows, start=1):
        if isinstance(row, Mapping):
            if set(row) != set(header):
                raise ValueError("%s: columns not in both row and header: %s"
                                 % (path, sorted(set(row) ^ set(header))))
            row = [row[c] for c in header]
        if len(row) != len(header):
            raise ValueError("%s: %d values for %d columns" % (path, len(row), len(header)))
        cells = [fmt(v) for v in row]
        where = "key %r" % (tuple(cells[i] for i in key_idx),) if key_idx else "row %d" % n
        problem = next(_row_problems(cells, rules, pairs), None)
        if problem:
            raise ValueError("%s: %s, column %s: %s: %r" % ((path, where) + problem))
        if any(cells[i] == "" for i in key_idx):
            raise ValueError("%s: %s has an empty key part" % (path, where))
        lines.append((_key_value([cells[i] for i in key_idx], kinds), "\t".join(cells)))
    if key_idx:
        lines.sort(key=lambda pair: pair[0])
        for (k1, _), (k2, _) in zip(lines, lines[1:]):
            if k1 == k2:
                raise ValueError("%s: key %r is written twice" % (path, k1))
    text = "".join(x + "\n" for x in ["\t".join(header)] + [line for _, line in lines])
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(".%s.%d.tmp" % (path.name, os.getpid()))
    try:
        with open(str(tmp), "wb") as raw:
            if compress:
                with gzip.GzipFile("", "wb", compresslevel=6, fileobj=raw, mtime=0) as gz:
                    gz.write(text.encode("utf-8"))
            else:
                raw.write(text.encode("utf-8"))
        os.replace(str(tmp), str(path))
    finally:
        if tmp.exists():
            tmp.unlink()
    return len(lines)


def _open(path):
    return (gzip.open if str(path).endswith(".gz") else open)(str(path), "rb")


def content_sha256(path):
    """SHA-256 of a file's content, of the decompressed bytes for a .gz file."""
    digest = hashlib.sha256()
    with _open(path) as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_dictionary(path=DEFAULT_DICTIONARY):
    """Read the column dictionary as {table: [row, ...]}, each table's columns in
    order and each row a dict of text. Raises ValueError listing what is wrong."""
    with open(str(path), encoding="utf-8", newline="") as handle:
        lines = handle.read().split("\n")
    if lines[-1] == "":
        lines.pop()
    if not lines or tuple(lines[0].split("\t")) != DICTIONARY_HEADER:
        raise ValueError("%s: the header is: %s" % (path, " ".join(DICTIONARY_HEADER)))
    tables, problems = {}, []
    for n, line in enumerate(lines[1:], start=2):
        fields = line.split("\t")
        if len(fields) != len(DICTIONARY_HEADER):
            problems.append("line %d: not %d fields" % (n, len(DICTIONARY_HEADER)))
        else:
            tables.setdefault(fields[0], []).append(dict(zip(DICTIONARY_HEADER, fields)))
    for table, rows in tables.items():
        problems.extend("%s: %s" % (table, p) for p in _dictionary_problems(table, rows))
    if problems:
        raise ValueError("%s:\n  %s" % (path, "\n  ".join(problems)))
    return tables


def _dictionary_problems(table, rows):
    out = [] if TABLE_NAME.match(table) else ["a table is <unit>.demux or <unit>.demux.<topic>"]
    names = [r["column"] for r in rows]
    for field, allowed in (("location", LOCATIONS), ("presence", PRESENCE)):
        found = sorted(set(r[field] for r in rows))
        if len(found) != 1 or found[0] not in allowed:
            out.append("%s is one of %s on every row; found %s" % (field, allowed, found))
    for r in rows:
        c, t = r["column"], r["type"]
        if not COLUMN_NAME.match(c) or names.count(c) > 1:
            out.append("column %r is not lower-case snake case, or is declared twice" % c)
        allowed_types = KEY_TYPES if r["key_position"] else TYPES
        if t not in allowed_types:
            out.append("column %s: type %r is not one of %s" % (c, t, allowed_types))
        if (c.startswith("n_") and t != "int") or (c.startswith("share_") and t != "float"):
            out.append("column %s: an n_ column is an int and a share_ column a float" % c)
        if r["values"] and t != "category":
            out.append("column %s: only a category has values" % c)
        if t == "category" and not r["values"]:
            out.append("column %s is a category with no values: declare values or type it id" % c)
        for field in ("unit", "written_by", "definition"):
            if not r[field]:
                out.append("column %s has no %s" % (c, field))
        if re.search(r"_id_[12]$", c):
            partner = c[:-1] + ("2" if c.endswith("1") else "1")
            if t != "id" or partner not in names:
                out.append("pair column %s is an id, with a partner %s" % (c, partner))
    positions = [r["key_position"] for r in rows]
    k = len([p for p in positions if p])
    if k == 0 or positions[:k] != [str(i) for i in range(1, k + 1)]:
        out.append("key columns come first, with key_position 1, 2, ... in column order")
    if "capture_id" in names and (names[0] != "capture_id" or rows[0]["key_position"] != "1"):
        out.append("capture_id is column 1 and key part 1")
    return out


def table_spec(dictionary, table):
    """Return (header, key columns, {column: type}) of a dictionary table."""
    rows = dictionary[table]
    key = [r["column"] for r in rows if r["key_position"]]
    return [r["column"] for r in rows], key, {r["column"]: r["type"] for r in rows}


def _values(dictionary, table):
    """{column: set of allowed words} for the categories of a dictionary table."""
    return {r["column"]: set(r["values"].split("|")) for r in dictionary[table] if r["values"]}


def _cell_rule(name, kind, allowed):
    """Return a function giving what is wrong with one cell of a column, or None.
    A column of no known kind (None) gets the rules that need no type."""
    raw = name.endswith("_raw")
    count = kind == "int" and name.startswith("n_")
    share = kind == "float" and name.startswith("share_")

    def rule(cell):
        if cell == "":
            return None
        if CONTROL.search(cell):
            return "a tab, line break or other control character"
        if cell in MISSING_WORDS:
            return None if raw else "a missing value written as a word (missing is the empty string)"
        if not raw and cell != cell.strip():
            return "a space at the start or end"
        if kind == "bool" and cell not in ("true", "false"):
            return "a bool is true, false or empty"
        if kind == "int" and not INT_CELL.match(cell):
            return "not an integer"
        if kind == "float" and not FLOAT_CELL.match(cell):
            return "not a number"
        if allowed and cell not in allowed:
            return "not one of the dictionary's values"
        if count and cell.startswith("-"):
            return "an n_ count is a non-negative integer"
        if share and not 0 <= float(cell) <= 1:
            return "a share_ is from 0 to 1"
        return None

    return rule


def _row_rules(header, types, values):
    """The rule of each column and the pairs to compare, used by the writer and the
    check alike. A column absent from types gets the rules that need no type."""
    rules = [(i, c, _cell_rule(c, types.get(c), values.get(c))) for i, c in enumerate(header)]
    partners = [(i, c[:-1] + "2") for i, c in enumerate(header) if c.endswith("_id_1")]
    pairs = [(i, header.index(p)) for i, p in partners if p in header]
    return rules, pairs


def _row_problems(cells, rules, pairs):
    """Yield (column, what is wrong, the cell or the pair) for each problem of a row."""
    for i, column, rule in rules:
        what = rule(cells[i])
        if what:
            yield column, what, cells[i]
    for i, j in pairs:
        if (cells[i] == "" and cells[j]) or (cells[j] and cells[i] > cells[j]):
            yield rules[i][1], "a pair is sorted, with a lone id in _1", (cells[i], cells[j])


def check_table(table_path, table_name, dictionary):
    """Return the problems of one table file against the dictionary; [] when clean."""
    if table_name not in dictionary:
        return ["table %s is not in the dictionary" % table_name]
    header, key, types = table_spec(dictionary, table_name)
    try:
        with _open(table_path) as handle:
            text = handle.read().decode("utf-8")
    except (OSError, EOFError, UnicodeDecodeError) as err:
        return ["cannot read the file as UTF-8 text: %s" % err]
    problems = []
    if str(table_path).endswith(".gz"):
        with open(str(table_path), "rb") as handle:
            head = handle.read(10)
        if head[4:8] != b"\0\0\0\0":
            problems.append("file: the gzip header holds a time stamp (write it with mtime 0)")
        if head[3] & 0x08:
            problems.append("file: the gzip header holds a file name (write it with none)")
    if "\r" in text or not text.endswith("\n"):
        problems.append("file: every line ends in \\n, and no line in \\r")
    lines = (text[:-1] if text.endswith("\n") else text).split("\n")
    got = lines[0].split("\t")
    if got != header:
        return problems + ["the header is %s; the dictionary has %s" % (got, header)]
    found = collections.OrderedDict()  # (where, what) -> [count, first line, what it held]

    def add(where, what, n, held=()):
        found.setdefault((where, what), [0, n, held])[0] += 1

    kinds = [types[c] for c in key]
    rules, pairs = _row_rules(header, types, _values(dictionary, table_name))
    seen, previous = set(), None
    for n, line in enumerate(lines[1:], start=2):
        cells = line.split("\t")
        if len(cells) != len(header):
            what = "%d fields for %d columns" % (len(cells), len(header))
            add("row", what, n, tuple(cells[: len(key)]))
            continue
        parts = cells[: len(key)]
        try:
            value = None if "" in parts else _key_value(parts, kinds)
        except ValueError:
            value = None  # the int rule names the cell
        if "" in parts:
            add("key", "an empty key part", n, tuple(parts))
        elif value in seen:
            add("key", "a key written twice", n, tuple(parts))
        elif value is not None and previous is not None and value < previous:
            add("key", "rows out of key order", n, tuple(parts))
        if value is not None:
            seen.add(value)
            previous = value
        for column, what, held in _row_problems(cells, rules, pairs):
            add(column, what, n, held)
    for (where, what), (count, n, held) in found.items():
        rows = " (%d rows)" % count if count > 1 else ""
        problems.append("%s: %s, first on line %d: %r%s" % (where, what, n, held, rows))
    return problems


def check_dir(qc_dir, dictionary, captures=()):
    """Check a qc folder: cohort tables at its top, one folder per capture.

    A file named <table>.tsv[.gz] is checked against the dictionary, and a
    required table missing where its location puts it is a problem. So is a file
    named like a table that the dictionary does not declare; other files are left
    alone. captures names the run's captures: another folder is then reported as
    not a capture of this run and left unchecked, and a named capture without a
    folder is a problem when a table is required per capture. Without captures,
    every folder is a capture."""
    qc_dir = Path(qc_dir)
    where = {t: rows[0]["location"].split("|") for t, rows in dictionary.items()}
    required = [t for t, rows in dictionary.items() if rows[0]["presence"] == "required"]
    per_capture = any("capture" in where[t] for t in required)
    if not qc_dir.is_dir():
        return ["%s: no such folder" % qc_dir] if required else []
    subfolders = [p for p in sorted(qc_dir.iterdir()) if p.is_dir()]
    problems = []
    if captures:
        problems += ["%s: not a capture of this run" % p for p in subfolders if p.name not in captures]
        subfolders = [p for p in subfolders if p.name in captures]
        if per_capture:
            missing = [c for c in captures if not (qc_dir / c).is_dir()]
            problems += ["%s: no folder for capture %s" % (qc_dir, c) for c in missing]
    elif per_capture and not subfolders:
        problems.append("%s: no capture folder" % qc_dir)
    for level, folder in [("cohort", qc_dir)] + [("capture", p) for p in subfolders]:
        names = set(p.name for p in folder.iterdir() if p.is_file())
        for table in dictionary:
            files = [folder / f for f in (table + ".tsv", table + ".tsv.gz") if f in names]
            if len(files) == 2:
                problems.append("%s: both .tsv and .tsv.gz" % files[0])
            if files and level not in where[table]:
                problems.append("%s: a %s table is not written here" % (files[0], where[table][0]))
            elif files:
                found = check_table(files[0], table, dictionary)
                problems.extend("%s: %s" % (files[0], p) for p in found)
            elif level in where[table] and table in required:
                problems.append("%s: the required table %s is missing" % (folder, table))
        for name in sorted(names):
            stem = re.sub(r"\.tsv(\.gz)?$", "", name)
            if stem != name and TABLE_NAME.match(stem) and stem not in dictionary:
                problems.append("%s: the dictionary does not declare %s" % (folder / name, stem))
    return problems


def join_counts(left_keys, right_keys, unique="right"):
    """Count a left join: JoinCounts(left_rows, matched, unmatched), the numbers to
    assert after it. A key is a string or a tuple of strings: ids are text, and
    another type raises TypeError. On the side named by unique (right, left, both
    or none) a repeated key or an empty key part raises ValueError. A key with an
    empty part never matches."""
    if unique not in ("right", "left", "both", "none"):
        raise ValueError("unique is right, left, both or none, not %r" % unique)
    sides = {"left": list(left_keys), "right": list(right_keys)}
    for side, keys in sides.items():
        bad = [k for k in keys if not all(isinstance(p, str) for p in _parts(k))]
        if bad:
            raise TypeError("%s key %r: ids are text" % (side, bad[0]))
        if unique in (side, "both"):
            repeated = [k for k, c in collections.Counter(keys).items() if c > 1]
            empty = [k for k in keys if "" in _parts(k)]
            if repeated or empty:
                what = "%d repeated %r, %d with an empty part" % (len(repeated), repeated[:3], len(empty))
                raise ValueError("%s keys are declared unique: %s" % (side, what))
    right = set(k for k in sides["right"] if "" not in _parts(k))
    matched = sum(1 for k in sides["left"] if k in right)
    return JoinCounts(len(sides["left"]), matched, len(sides["left"]) - matched)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Check qc tables against the column dictionary.")
    commands = parser.add_subparsers(dest="command")
    commands.required = True
    one = commands.add_parser("check", help="check table files")
    one.add_argument("--table", help="the dictionary's table; default: the file name, less .tsv[.gz]")
    one.add_argument("files", nargs="+")
    many = commands.add_parser("check-dir", help="check a qc folder and its capture folders")
    many.add_argument("--capture", action="append", default=[], help="a capture that must have a folder")
    many.add_argument("qc_dir")
    for sub in (one, many):
        sub.add_argument("--dictionary", default=str(DEFAULT_DICTIONARY))
    args = parser.parse_args(argv)
    try:
        dictionary = load_dictionary(args.dictionary)
    except (OSError, ValueError) as err:
        print("dictionary: %s" % err)
        return 2
    if args.command == "check":
        problems = []
        for f in args.files:
            table = args.table or re.sub(r"\.tsv(\.gz)?$", "", Path(f).name)
            problems.extend("%s: %s" % (f, p) for p in check_table(f, table, dictionary))
    else:
        problems = check_dir(args.qc_dir, dictionary, args.capture)
    print("\n".join(problems) if problems else "no problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
