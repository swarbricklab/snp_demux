"""The selection of a capture's genotyped donors in three rules.

known_genotypes (split.smk), subset_vcf (vireo.smk) and souporcell_cluster
(souporcell.smk) keep the declared donors that are samples of the panel, in the
sample sheet's order, and leave out a declared donor the panel does not hold
(the workflow finds that donor by elimination). Each rule lists the panel's
samples one per line in `avail` and tests every declared donor against it.

The tests take the selection loop from each rule file, render it as Snakemake
does (Python string escapes, then `{}` formatting) and run it under bash in
Snakemake's strict mode (`set -euo pipefail`) on made-up ids.

A static test checks every rule's shell block and every shell script under
workflow/scripts for a pipe into a reader that can exit before the writer has
finished (`grep -q`, `grep -m`, `head`, ...) in a condition. Under pipefail such
a pipeline fails when the writer is killed by SIGPIPE, so an `if` reads a match
as "not found". That fault is a race and no fast test reproduces it, so the
static test stands in for it.
"""
import ast
import gzip
import os
import re
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

RULES = Path(__file__).resolve().parents[2] / "workflow" / "rules"
SCRIPTS = Path(__file__).resolve().parents[2] / "workflow" / "scripts"

# rule name -> (rule file, params field with the declared donors, result variable,
# separator of the result)
SELECTIONS = {
    "known_genotypes": ("split.smk", "donor_ids", "keep", ","),
    "subset_vcf": ("vireo.smk", "donor_ids", "keep", ","),
    "souporcell_cluster": ("souporcell.smk", "donors", "names", " "),
}

SHELL = re.compile(
    r'^[ \t]+shell:[ \t]*\n[ \t]*("""(?:.|\n)*?"""|"(?:[^"\\\n]|\\.)*")', re.MULTILINE
)


def rule_text(rule):
    text = (RULES / SELECTIONS[rule][0]).read_text()
    return text.split(f"\nrule {rule}:\n", 1)[1].split("\nrule ", 1)[0]


def shell_source(rule_body):
    """The rule's shell string as written in the rule file, without its quotes."""
    m = SHELL.search(rule_body)
    assert m, "no shell: block"
    lit = m.group(1)
    return lit[3:-3] if lit.startswith('"""') else lit[1:-1]


def render(source):
    """Source text of a shell string as Snakemake receives it: Python's string
    escapes applied, before `{}` formatting."""
    return ast.literal_eval('"""' + source + '"""')


def selection_lines(rule):
    """The lines that build the kept list, from the result's initialization to the
    end of the loop, as written in the rule file."""
    _, _, var, _ = SELECTIONS[rule]
    lines = shell_source(rule_text(rule)).splitlines()
    start = next(i for i, s in enumerate(lines) if s.strip() == f'{var}=""')
    end = next(i for i in range(start, len(lines)) if lines[i].strip() == "done")
    return render("\n".join(lines[start : end + 1]))


def avail_line(rule):
    lines = [s.strip() for s in shell_source(rule_text(rule)).splitlines()]
    found = [s for s in lines if s.startswith("avail=")]
    assert len(found) == 1, found
    return render(found[0])


def run_selection(rule, panel, declared, cwd):
    """Run the rule's selection with the panel's samples `panel` (in panel order)
    and the sheet's donors `declared`, in the folder `cwd`; return the kept
    donors in order."""
    _, field, var, sep = SELECTIONS[rule]
    body = selection_lines(rule).format(params=SimpleNamespace(**{field: ",".join(declared)}))
    script = "\n".join(
        [
            "set -euo pipefail",
            'avail=$(printf "%s" "$PANEL")',
            body,
            f'printf "%s" "${var}"',
        ]
    )
    res = subprocess.run(
        ["bash", "-c", script],
        capture_output=True,
        text=True,
        env={**os.environ, "PANEL": "".join(p + "\n" for p in panel)},
        cwd=cwd,
    )
    assert res.returncode == 0, res.stderr
    return [x for x in res.stdout.split(sep) if x]


@pytest.mark.parametrize("rule", sorted(SELECTIONS))
@pytest.mark.parametrize(
    "panel, declared, kept",
    [
        # Every declared donor is in the panel: all kept, in the sheet's order.
        (["D3", "D1", "D2"], ["D1", "D2", "D3"], ["D1", "D2", "D3"]),
        # A declared donor the panel does not hold is left out.
        (["D1", "D3"], ["D1", "D2", "D3"], ["D1", "D3"]),
        # An id that is a prefix or an extension of another is not a match.
        (["D12", "D1x"], ["D1", "D12"], ["D12"]),
        (["D1"], ["D12", "D1"], ["D1"]),
        # Regular-expression characters match only themselves.
        (["a.b", "a+b", "a^b"], ["axb", "a.b", "aab", "a+b", "ab", "a^b"], ["a.b", "a+b", "a^b"]),
        # Identifiers are text: leading zeroes count.
        (["0093", "12"], ["93", "0093", "012", "12"], ["0093", "12"]),
        # Hyphens and underscores inside an id.
        (["D-3_x", "S-07"], ["S-07", "D-3_x"], ["S-07", "D-3_x"]),
        # A panel without samples keeps nobody.
        ([], ["D1", "D2"], []),
    ],
)
def test_selection_edge_cases(rule, panel, declared, kept, tmp_path):
    assert run_selection(rule, panel, declared, tmp_path) == kept


@pytest.mark.parametrize("rule", sorted(SELECTIONS))
def test_selection_of_fourteen_donors(rule, tmp_path):
    panel = [f"S{i}" for i in range(101, 115)]
    declared = list(reversed(panel))
    assert run_selection(rule, panel, declared, tmp_path) == declared


GLOB_PANEL = ["c*d", "e?f", "[g]", "R*"]
GLOB_DECLARED = ["c*d", "cxd", "e?f", "exf", "[g]", "g", "R*"]
# Files a glob pattern among those ids would match.
GLOB_FILES = ["cxd", "exf", "g", "Rx"]


def membership_lines(rule):
    """The loop body of the rule's selection: the lines between `for` and `done`."""
    lines = selection_lines(rule).splitlines()
    start = next(i for i, s in enumerate(lines) if s.strip().startswith("for d in "))
    end = next(i for i in range(start, len(lines)) if lines[i].strip() == "done")
    return "\n".join(lines[start + 1 : end])


@pytest.mark.parametrize("rule", sorted(SELECTIONS))
def test_membership_is_literal_beside_matching_files(rule, tmp_path):
    # The membership test alone, given each id as it is, in a folder holding
    # files that `c*d`, `e?f`, `[g]` and `R*` would match as glob patterns.
    for name in GLOB_FILES:
        (tmp_path / name).write_text("")
    _, _, var, sep = SELECTIONS[rule]
    script = "\n".join(
        [
            "set -euo pipefail",
            'avail=$(printf "%s" "$PANEL")',
            f'{var}=""',
            'for d in "$@"; do',
            membership_lines(rule),
            "done",
            f'printf "%s" "${var}"',
        ]
    )
    res = subprocess.run(
        ["bash", "-c", script, "selection", *GLOB_DECLARED],
        capture_output=True,
        text=True,
        env={**os.environ, "PANEL": "".join(p + "\n" for p in GLOB_PANEL)},
        cwd=tmp_path,
    )
    assert res.returncode == 0, res.stderr
    assert [x for x in res.stdout.split(sep) if x] == ["c*d", "e?f", "[g]", "R*"]


@pytest.mark.xfail(
    strict=True,
    reason="the loop's `for d in $(echo ... | tr ...)` splits and globs the declared ids, so "
    "an id that matches a file name in the run folder is replaced by that name; left as it is",
)
@pytest.mark.parametrize("rule", sorted(SELECTIONS))
def test_whole_loop_keeps_glob_ids_beside_matching_files(rule, tmp_path):
    for name in GLOB_FILES:
        (tmp_path / name).write_text("")
    assert run_selection(rule, GLOB_PANEL, GLOB_DECLARED, tmp_path) == ["c*d", "e?f", "[g]", "R*"]


@pytest.mark.parametrize("rule", ["known_genotypes", "subset_vcf"])
def test_failing_panel_read_stops_the_rule(rule, tmp_path):
    # `avail=$(bcftools query -l ...)` without `|| true`: a failing read stops
    # the shell at that line, before any donor is selected.
    line = avail_line(rule)
    assert not line.endswith("|| true"), line
    script = "set -euo pipefail\n" + line.replace("bcftools query -l", "false") + "\necho after\n"
    script = script.format(input=SimpleNamespace(vcf=tmp_path / "panel.vcf.gz"))
    res = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
    assert res.returncode != 0
    assert "after" not in res.stdout


@pytest.mark.parametrize("compressed", [False, True])
def test_souporcell_reads_the_sample_columns_of_variants_vcf(tmp_path, compressed):
    # souporcell_cluster takes the panel's samples from the #CHROM line of
    # sc_pileup's variants.vcf, plain or gzipped.
    header = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
    text = "##fileformat=VCFv4.2\n" + "\t".join(header + ["D2", "D1", "007"]) + "\n"
    text += "\t".join(["chr1", "1", ".", "A", "G", ".", ".", ".", "GT", "0/1", "0/0", "1/1"]) + "\n"
    vcf = tmp_path / "variants.vcf"
    if compressed:
        vcf.write_bytes(gzip.compress(text.encode()))
    else:
        vcf.write_text(text)
    body = selection_lines("souporcell_cluster")
    script = "\n".join(
        ["set -euo pipefail", avail_line("souporcell_cluster"), body, 'printf "%s" "$names"']
    )
    script = script.format(
        input=SimpleNamespace(variants=vcf), params=SimpleNamespace(donors="D1,D3,7,007,D2")
    )
    res = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    assert res.stdout.split() == ["D1", "007", "D2"]


# --- static check: no pipe into an early-exit reader in a condition ----------

EARLY_GREP_OPT = re.compile(
    r"-[A-Za-z0-9]*[qml][A-Za-z0-9]*|--quiet|--silent|--max-count\S*|--files-with-matches"
)
SED_QUIT = re.compile(r"(^|[0-9$;{}/!\s])[qQ][0-9]*\s*($|[;}])")


def command_words(command):
    """The command's words without leading `VAR=value` assignments, `command`,
    `env` and `builtin`, with the command name reduced to its base name."""
    words = command.split()
    prefix = ("command", "env", "builtin")
    while words and (re.match(r"[A-Za-z_][A-Za-z0-9_]*=", words[0]) or words[0] in prefix):
        words = words[1:]
    if words:
        words[0] = words[0].rsplit("/", 1)[-1]
    return words


def is_early_exit_reader(command):
    """True for a command that can exit before it has read all of its input."""
    words = command_words(command)
    if not words:
        return False
    if words[0] in ("grep", "fgrep", "egrep"):
        return any(EARLY_GREP_OPT.fullmatch(w) for w in words[1:] if w.startswith("-"))
    if words[0] in ("head", "read"):
        return True
    if words[0] == "sed":
        return any(SED_QUIT.search(w.strip("'\"")) for w in words[1:] if not w.startswith("-"))
    if words[0] in ("awk", "gawk", "mawk"):
        return re.search(r"\bexit\b", command) is not None
    return False


def scan(line):
    """Split one shell line into tokens that matter here, outside quotes, each
    with the parenthesis group it sits in: '|' (a pipe), '&&', '||', ';' and the
    text between them."""
    tokens, buf, stack, quote, i, counter = [], "", [0], None, 0, 0

    def flush():
        if buf.strip():
            tokens.append(("text", buf.strip(), stack[-1]))

    while i < len(line):
        c = line[i]
        if quote:
            buf += c
            if c == "\\" and quote == '"' and i + 1 < len(line):
                buf += line[i + 1]
                i += 1
            elif c == quote:
                quote = None
        elif c in "'\"":
            quote = c
            buf += c
        elif c == "(":
            flush()
            buf = ""
            counter += 1
            stack.append(counter)
        elif c == ")":
            flush()
            buf = ""
            if len(stack) > 1:
                stack.pop()
        elif line.startswith("||", i) or line.startswith("&&", i):
            flush()
            buf = ""
            tokens.append(("op", line[i : i + 2], stack[-1]))
            i += 1
        elif c in "|;":
            flush()
            buf = ""
            tokens.append(("op", c, stack[-1]))
        else:
            buf += c
        i += 1
    flush()
    return tokens


def condition_pipes_into_early_reader(line):
    """Readers that can exit early, after a pipe whose pipeline is a condition:
    the condition of if, elif, while or until, or an operand of && or || other
    than a final `|| true` or `|| :`."""
    tokens = scan(line)

    def is_sep(k, group):
        kind, value, g = tokens[k]
        return kind == "op" and value in (";", "&&", "||") and g == group

    hits = []
    for k, (kind, value, group) in enumerate(tokens):
        if kind != "op" or value != "|" or k + 1 >= len(tokens):
            continue
        reader = tokens[k + 1]
        if reader[0] != "text" or not is_early_exit_reader(reader[1]):
            continue
        # The pipeline runs from the separator before the pipe to the one after
        # the reader, in the same parenthesis group.
        lo = k
        while lo > 0 and not is_sep(lo - 1, group):
            lo -= 1
        hi = k + 1
        while hi + 1 < len(tokens) and not is_sep(hi + 1, group):
            hi += 1
        first = tokens[lo][1] if tokens[lo][0] == "text" else ""
        before = tokens[lo - 1][1] if lo > 0 else None
        after = tokens[hi + 1][1] if hi + 1 < len(tokens) else None
        after_word = tokens[hi + 2][1] if hi + 2 < len(tokens) else None
        in_if = re.match(r"(if|elif|while|until)\s", first) is not None
        ignored = after == "||" and after_word in ("true", ":")
        in_list = before in ("&&", "||") or (after in ("&&", "||") and not ignored)
        if in_if or in_list:
            hits.append(reader[1])
    return hits


def logical_lines(text):
    """Lines of a shell text with comments dropped and continuations joined: a
    line ending in a backslash, `|`, `&&` or `||`, and a line that is only `if`,
    `elif`, `while` or `until`, run on into the next."""
    out, cur = [], ""
    for raw in text.splitlines():
        s = raw.strip()
        if not cur and (not s or s.startswith("#")):
            continue
        if s.endswith("\\"):
            cur += s[:-1] + " "
            continue
        if s.endswith(("|", "&&")) or s in ("if", "elif", "while", "until"):
            cur += s + " "
            continue
        out.append(cur + s)
        cur = ""
    if cur:
        out.append(cur)
    return out


def flagged(text):
    return [hit for line in logical_lines(text) for hit in condition_pipes_into_early_reader(line)]


@pytest.mark.parametrize(
    "text, hit",
    [
        ("""if printf '%s\\n' "$avail" | grep -qxF -- "$d"; then keep="$keep,$d"; fi""", True),
        ("""echo "$present" | grep -qx "$n" || missing="$missing chr$n\"""", True),
        ("""zcat -f x.vcf | head -1 | grep -q '^#' && echo yes""", True),
        ("""while printf 'a\\nb\\n' | grep -m1 a; do break; done""", True),
        ("""if bcftools view -h x | awk '/^#CHROM/ {print; exit}'; then :; fi""", True),
        ("""if printf '%s\\n' "$avail" | fgrep -qx -- "$d"; then :; fi""", True),
        ("""if printf '%s\\n' "$avail" | egrep -q "^$d$"; then :; fi""", True),
        ("""if printf '%s\\n' "$avail" | LC_ALL=C grep -qxF -- "$d"; then :; fi""", True),
        ("""if printf '%s\\n' "$avail" | command grep -qxF -- "$d"; then :; fi""", True),
        ("""if printf '%s\\n' "$avail" | /bin/grep -qxF -- "$d"; then :; fi""", True),
        ("""if zcat -f v | sed 1q | grep -q '^#'; then :; fi""", True),
        ("""zcat -f v | sed -n '/^#CHROM/{p;q}' && echo found""", True),
        # A pipe continued on the next line, and `if` on a line of its own.
        ("""if printf '%s\\n' "$avail" |\n    grep -qxF -- "$d"; then\n    keep=1\nfi""", True),
        ("""if\n    printf '%s\\n' "$avail" | grep -qxF -- "$d"\nthen\n    keep=1\nfi""", True),
        # Status ignored, value read in full before the writer can be killed.
        (
            "avail=$( (zcat -f v 2>/dev/null || cat v) | grep -m1 '^#CHROM' | cut -f10- "
            "| tr '\\t' '\\n') || true",
            False,
        ),
        # A reader that reads to the end of its input.
        ("""n=$( (zcat -f v || cat v) | grep -c -v -e '^#' -e '^$') || true""", False),
        ("""echo "$order" | grep -E '^chr' || true""", False),
        ("""if printf '%s\\n' "$x" | sed 's/q/Q/' | grep -c q; then :; fi""", False),
        # grep reading a file, not a pipe.
        ("""donors=$(grep -m1 '^#CHROM' f | cut -f10-)""", False),
        ("""case $'\\n'"$avail"$'\\n' in *$'\\n'"$d"$'\\n'*) keep="$keep,$d" ;; esac""", False),
        ("""cat {input} > {output} 2> {log} && echo '# done' >> {output}""", False),
    ],
)
def test_detector(text, hit):
    assert bool(flagged(text)) == hit


def all_shell_texts():
    """Every shell string of the rule files, as written (one source line per
    line, escapes not applied), and every shell script under workflow/scripts."""
    for smk in sorted(RULES.glob("*.smk")):
        for m in SHELL.finditer(smk.read_text()):
            lit = m.group(1)
            yield smk.name, lit[3:-3] if lit.startswith('"""') else lit[1:-1]
    for sh in sorted(SCRIPTS.glob("*.sh")):
        yield sh.name, sh.read_text()


# Known instances, left as they are. check_panel.sh's autosome test can report a
# present autosome as missing, which fails the opt-in preflight with exit 1: a
# false failure, never a silent one. The test fails when an entry is no longer
# found, so a change to that line also removes it from here.
KNOWN = {
    ("check_panel.sh", 'echo "$present" | grep -qx "$n" || missing="$missing chr$n"'),
}


def test_no_pipe_into_an_early_exit_reader_in_a_condition():
    texts = list(all_shell_texts())
    assert len(texts) > 20
    hits = {
        (name, line)
        for name, text in texts
        for line in logical_lines(text)
        if condition_pipes_into_early_reader(line)
    }
    assert sorted(hits - KNOWN) == []
    assert sorted(KNOWN - hits) == []
