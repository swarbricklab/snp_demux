"""The capture wildcard is one path component, so no two rules claim one file.

Without a constraint a Snakemake wildcard matches across "/". The first
souporcell run writes souporcell/{capture_id}/clusters.tsv and the second
souporcell/{capture_id}/known/clusters.tsv, so the first rule's pattern also
matched the second run's file with capture_id read as "<capture>/known".
"""

import re
from pathlib import Path

WORKFLOW = Path(__file__).resolve().parents[2] / "workflow"
PATTERN = re.compile(r'"([^"\n]*\{capture_id\}[^"\n]*)"')


def constraint():
    """The regex the Snakefile gives capture_id in its global wildcard_constraints."""
    text = (WORKFLOW / "Snakefile").read_text()
    block = re.search(r"^wildcard_constraints:\n((?:[ \t]+.*\n)+)", text, flags=re.M)
    assert block, "the Snakefile declares no global wildcard_constraints"
    found = re.search(r'capture_id\s*=\s*"([^"]+)"', block.group(1))
    assert found, "wildcard_constraints does not constrain capture_id"
    return found.group(1)


def as_regex(pattern, wildcard):
    """A path pattern as a regex, with every {name} matched by `wildcard`."""
    parts = re.split(r"\{[A-Za-z_][A-Za-z0-9_]*\}", pattern)
    return re.compile("^" + ("(?:%s)" % wildcard).join(re.escape(p) for p in parts) + "$")


def patterns():
    """Every quoted path pattern of the rule files that holds {capture_id}: a
    string with a "/" in it, which leaves out messages and bare wildcards."""
    found = set()
    for path in sorted((WORKFLOW / "rules").glob("*.smk")):
        found.update(p for p in PATTERN.findall(path.read_text()) if "/" in p)
    return sorted(found)


def test_capture_id_is_one_path_component():
    regex = re.compile("^(?:%s)$" % constraint())
    for capture in ("cap01", "CAP_001a", "cap.01-b", "0093"):
        assert regex.match(capture), capture
    for not_a_capture in ("cap01/known", "a/b", "/cap01", "cap01/", ""):
        assert not regex.match(not_a_capture), not_a_capture


def test_the_two_souporcell_runs_do_not_share_a_pattern():
    first = "souporcell/{capture_id}/clusters_tmp.tsv"
    second = "souporcell/cap01/known/clusters_tmp.tsv"
    assert any(p.endswith(first) for p in patterns())
    # Unconstrained, the first run's pattern takes the second run's file.
    assert as_regex(first, ".+").match(second)
    assert not as_regex(first, constraint()).match(second)


def clashes(wildcard):
    """(pattern a file is made from, another pattern that matches that file)."""
    found = patterns()
    assert len(found) > 20
    out = []
    for made_from in found:
        path = re.sub(r"\{[A-Za-z_][A-Za-z0-9_]*\}", "cap01", made_from)
        out += [(made_from, other) for other in found if other != made_from and as_regex(other, wildcard).match(path)]
    return out


def test_no_pattern_takes_another_patterns_file_across_a_slash():
    unconstrained, constrained = clashes(".+"), clashes(constraint())
    # Unconstrained, every file under known/ is also matched by a first-run pattern.
    assert any("/known/" in made_from for made_from, _other in unconstrained)
    assert not any("/known/" in made_from for made_from, _other in constrained)
    # What is left differs by a dotted suffix in a log name (x.log against
    # x.metrics.log). Those are log files, which no rule requests from another,
    # and a dot is allowed in a capture id.
    assert all(a.endswith(".log") and b.endswith(".log") for a, b in constrained), constrained
