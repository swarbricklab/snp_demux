"""Read and check the sample sheet (samples.csv) while the workflow is parsed.

rules/common.smk loads this file by path, reads the sheet with it and checks
the sheet's rows, so a sheet that would give wrong results stops the run before
any job is built. It needs no `snakemake` object, so the unit tests import it
as they import the scripts.

A row is a mapping with `sample_id`, `donor_id` and `capture_id`, in sheet
order, with an empty cell given as the empty string. Identifiers are text and
are compared exactly as written: `0042` and `42` are two donors.
"""

import pandas as pd


def read_sheet(path):
    """samples.csv as a DataFrame indexed by sample_id, with every cell as text.

    The index is set after reading. With index_col, pandas parses the index
    column as numbers despite dtype=str, and sample_id 007 would become 7.
    """
    return pd.read_csv(path, dtype=str).set_index("sample_id")


def sheet_rows(samples):
    """The rows of a sheet from read_sheet, with an empty cell as ""."""
    return samples.reset_index().fillna("").to_dict("records")


def repeated_donors(rows):
    """List every (capture_id, donor_id) pair that more than one row holds.

    Returns (capture_id, donor_id, [(row, sample_id), ...]) for each such pair,
    in the order the pairs first appear. `row` counts the first row under the
    header as 1.
    """
    rows_of_pair = {}
    for row_number, row in enumerate(rows, start=1):
        pair = (str(row["capture_id"]), str(row["donor_id"]))
        rows_of_pair.setdefault(pair, []).append((row_number, str(row["sample_id"])))
    return [
        (capture_id, donor_id, hits)
        for (capture_id, donor_id), hits in rows_of_pair.items()
        if len(hits) > 1
    ]


def check_distinct_donors(rows, sheet="samples.csv"):
    """Raise ValueError when a capture lists a donor in more than one row.

    snp_demux calls a cell's donor and then writes the cell under that donor's
    sample_id (wrangle_assignments.R). Two rows of one donor in one capture
    hold one genotype, so the cells cannot be split between the two samples.
    The message names each capture, donor and row, and says how to fix it.
    """
    repeats = repeated_donors(rows)
    if not repeats:
        return
    lines = [
        "%s lists a donor in more than one row of a capture. "
        "Each (capture_id, donor_id) pair must appear once:" % sheet
    ]
    for capture_id, donor_id, hits in repeats:
        listed = ", ".join(
            "row %d (sample_id %r)" % (row_number, sample_id)
            for row_number, sample_id in hits
        )
        lines.append(
            "  capture_id %r, donor_id %r: %s" % (capture_id, donor_id, listed)
        )
    lines += [
        "Rows are counted from 1 below the header.",
        "snp_demux tells cells apart by donor genotype, so it cannot split one "
        "donor's cells between two samples of a capture.",
        "Fix the sheet: correct a donor_id that is wrong, or merge the rows of "
        "a donor pooled twice into one row with one sample_id.",
    ]
    raise ValueError("\n".join(lines))


def roster_donors(rows, capture_id):
    """The distinct donor_ids the sheet lists for capture_id, in sheet order.

    The number of clusters souporcell and freemuxlet look for is the length of
    this list. Every listed donor counts, including one the panel has no
    genotype for: souporcell gives that donor a cluster of its own. On a sheet
    that passes check_distinct_donors the length equals the capture's row
    count.
    """
    donors = []
    for row in rows:
        if str(row["capture_id"]) == capture_id:
            donor_id = str(row["donor_id"])
            if donor_id not in donors:
                donors.append(donor_id)
    return donors
