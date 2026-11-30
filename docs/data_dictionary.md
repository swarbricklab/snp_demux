# Data dictionary

Column definitions for snp_demux outputs that other pipelines consume.

General conventions of the tables outside `qc/` (the tables under `qc/` follow [their own rules](#tables-under-qc)):
- Missing values are written as `NA`.
- Derived floats are rounded to 6 decimal places.
- Sample ids are often bare digits, so read every id column as a string. A reader that infers types will read `007` as `7`.

## `doublet_summary.csv`

**Paths:**
- `assignment/<capture_id>/doublet_summary.csv`: one row for one capture (rule `doublet_summary`).
- `assignment/report/doublet_summary.csv`: the per-capture rows of every capture, concatenated (rule `combine_doublet_summary`).

**Purpose:** the doublets that genotype demultiplexing *can* see, the inputs needed to turn them into an expected *total* doublet rate for the capture, and that rate. Downstream expression-based doublet detection (e.g. scDblFinder in mkobj) uses that rate.

**Inputs, per capture:**
- the consensus call per barcode, from `cell_assignment.tsv` (`status`, `assignment`);
- vireo's per-barcode doublet posterior, from `sample_barcode_assignments.tsv` (`Vireo_prob_doublet`);
- the samples declared for the capture, from the samples sheet (`config["deps"]["samples"]`).

### Background

Genotype demultiplexing only sees **cross-donor** doublets, meaning two cells from different samples. If droplets pair up cells at random, a doublet is cross-donor with probability

    1 − Σ p_i²

where `p_i` is sample *i*'s share of the capture's cells. Σ p_i² is the chance that two randomly paired cells come from the same donor, so the cross-donor share is its complement. The observed cross-donor doublet rate (written *f_x* in the formulas below) and the sample proportions `p_i` together determine the expected total doublet rate. This file records both.

**Symbols used in the formulas:** *f_x* = `doublet_rate_cross_donor`; Σ p_i² = `same_donor_pair_prob`.

### Columns

| column | type | definition |
|---|---|---|
| `capture_id` | string | The capture this row describes. |
| `n_barcodes` | integer | Number of barcodes in the capture's `cell_assignment.tsv`, i.e. every barcode the demultiplexers were run on. This is the denominator of both `doublet_rate_cross_donor*` columns. |
| `n_singlet` | integer | Barcodes whose consensus `status` is `singlet`. |
| `n_doublet_hard` | integer | Barcodes whose consensus `status` is `doublet`: the hard (thresholded) doublet calls. |
| `n_unassigned` | integer | Barcodes whose consensus `status` is `unassigned`: the consensus couldn't call them. This includes a singlet call that couldn't be resolved to a sample of this capture. |
| `sum_prob_doublet` | float | Sum of `Vireo_prob_doublet` over the capture's barcodes, skipping barcodes vireo didn't score (`NA`). |
| `doublet_rate_cross_donor` | float in [0, 1] | `n_doublet_hard / n_barcodes`: the observed cross-donor doublet rate from the hard calls (*f_x*). |
| `doublet_rate_cross_donor_posterior` | float in [0, 1] | `sum_prob_doublet / n_barcodes`: the expected cross-donor doublet rate from vireo's posteriors. It counts the uncertain barcodes that the hard calls leave out. |
| `n_samples` | integer | Number of `sample_id`s declared for the capture in the samples sheet, **including passengers** (declared samples that contributed no cells). |
| `same_donor_pair_prob` | float in (0, 1] | `Σ p_i²` over all declared samples: the probability that two randomly paired cells come from the same sample. `p_i` = consensus singlets assigned to sample *i* ÷ consensus singlets assigned to any declared sample. `1` for a single-sample capture. `NA` if the capture has no singlets assigned to a declared sample. |
| `sample_props` | string | Every declared sample's `p_i`, as `sample:p;sample:p;…`, in samples-sheet order. Passengers appear as `sample:0.0`. `NA` when `same_donor_pair_prob` is `NA`. |
| `loading_rate_per_1k_cells` | float | Doublet rate per 1,000 cells **recovered** (here, barcodes demultiplexed), from 10x's multiplet-rate table for the capture's chip: e.g. `0.008` means 0.8% doublets per 1,000 cells. The chip comes from an optional `chip` column in `captures.csv` (blank → `params.doublet.default_chip`), and its rate from `params.doublet.rate_per_1k`. Defaults: `standard: 0.008`, `HT: 0.004`. Chip names match case-insensitively; a chip with no rate is an error. |
| `doublet_rate_total` | float | Expected **total** doublet rate: *f_x* / (1 − Σ p_i²), i.e. `doublet_rate_cross_donor / (1 − same_donor_pair_prob)`. This is the hard cross-donor rate scaled up by the share of doublets that are cross-donor under random pairing. `NA` when `doublet_rate_fallback` is set or `n_barcodes` is 0. |
| `doublet_rate_total_sd` | float | Standard error of `doublet_rate_total`: the binomial SE of *f_x*, √(*f_x* (1 − *f_x*) / `n_barcodes`), divided by (1 − Σ p_i²). Uncertainty in `same_donor_pair_prob` is ignored. `NA` whenever `doublet_rate_total` is. |
| `doublet_rate_within_donor` | float | Expected **within-donor** doublet rate, invisible to genotype methods: `doublet_rate_total − doublet_rate_cross_donor`. `NA` whenever `doublet_rate_total` is. |
| `doublet_rate_loading` | float | What the chip's loading curve predicts: `n_barcodes / 1000 × loading_rate_per_1k_cells`. Always computed. `n_barcodes` stands in for cells recovered, so it understates them when the barcode list is a subset of the capture or was filtered before demultiplexing, and `doublet_rate_vs_loading` is then too high. The OneK1K test fixture is such a subset: 1,400 of a capture's 20,982 barcodes, so its loading rate is 0.011 rather than 0.168, and the ratio reads 12.2 rather than 0.81. |
| `doublet_rate_vs_loading` | float | `doublet_rate_total / doublet_rate_loading`, as a QC: about 1 means the genotype-based estimate agrees with the loading curve; well above 1 suggests overloading, cell clumping or a demultiplexing problem. `NA` when `doublet_rate_total` is `NA` or `doublet_rate_loading` is 0. |
| `doublet_rate_fallback` | string | Empty when the rates were computed. Otherwise why `doublet_rate_total`, `doublet_rate_total_sd` and `doublet_rate_within_donor` are `NA`: `single_sample` (`n_samples < 2`, so no doublet can be cross-donor); `no_singlets` (`same_donor_pair_prob` is `NA`); `one_sample_only` (every singlet came from one declared sample, so `1 − same_donor_pair_prob = 0`). Written as an empty field, which most CSV readers return as missing. |

### Rules behind the columns

- **The consensus is whichever one is in force.** `status` and `assignment` come from `cell_assignment.tsv`, so the counts follow the consensus that produced it.
- **The status counts don't have to add up to `n_barcodes`.** `n_singlet + n_doublet_hard + n_unassigned` equals `n_barcodes` only when every barcode has one of those three statuses. A missing `status` is counted in `n_barcodes` but in none of the three.
- **`p_i` uses singlets only.** Doublets and unassigned barcodes have no single sample. Singlets assigned to a sample *not* declared for the capture are ignored, so `p_i` always sums to 1 over the declared samples. A sample whose cells are more often left unassigned or called doublets is under-counted, which raises `same_donor_pair_prob`. This can be the case for a sample without a genotype. For example, two samples of 500 cells each give 0.5; if half of one sample's cells are left unassigned, the singlets are 500 and 250, `same_donor_pair_prob` is 0.556, and the factor 1 / (1 − Σ p_i²) rises from 2.0 to 2.25.
- **Passengers stay in `n_samples` and `same_donor_pair_prob`.** A declared sample with no cells contributes `p_i = 0`. Keeping it in `sample_props` makes the dropout visible.
- **`doublet_rate_cross_donor_posterior` is not a bound in either direction.** vireo's `prob_doublet` is the posterior of the single most likely donor **pair**, not the sum over all pairs. Where several pairs are plausible, a barcode's total doublet probability is higher than its `prob_doublet`. On the other hand, the posterior counts partial doublet probability on many barcodes that no hard call includes. On the OneK1K test fixture, `doublet_rate_cross_donor_posterior` is 0.071 and vireo's own hard doublets are 0.065 of barcodes. `doublet_rate_cross_donor` (0.126 on the fixture) is not directly comparable: it counts the consensus of four methods, while the posterior column is vireo alone. The posterior also inherits vireo's doublet prior, which is the number of barcodes ÷ 100,000 (capped at 0.5), so it moves with the size of the barcode list.
- **A false cross-donor doublet is scaled up like a true one.** `n_doublet_hard` includes any singlet wrongly called a doublet, for example one carrying ambient RNA from another donor, which from allele counts alone can look like an unequal doublet. Dividing by `1 − same_donor_pair_prob` to reach a total rate multiplies those as well: by 1.14 for eight equal samples (two points of false doublets add 2.3 points) and by 5.56 for two samples at 90 and 10 per cent (11.1 points).
- **The expected rates are biased low, with one exception.** `doublet_rate_total` and `doublet_rate_within_donor` scale up `doublet_rate_cross_donor`, which undercounts: genotype methods miss some cross-donor doublets, and same-sample aggregates from incomplete dissociation are always within-donor. False cross-donor doublets (above) push the other way, so the rates are not strict lower bounds. mkobj passes `doublet_rate_total` / `doublet_rate_total_sd` to scDblFinder as `dbr` / `dbr.sd`.
- **Within-donor doublets are invisible to both `doublet_rate_cross_donor*` columns.** That includes two cells from one sample, and same-sample aggregates from incomplete dissociation.

### Worked example

Take a capture with 4 declared samples, A–D, and 10,000 barcodes:
- 600 consensus doublets;
- 2,350 singlets from each sample.

Then:
- `n_barcodes = 10000`, `n_singlet = 9400`, `n_doublet_hard = 600`, `n_unassigned = 0`.
- `doublet_rate_cross_donor = 600 / 10000 = 0.06`.
- `p_A = p_B = p_C = p_D = 2350 / 9400 = 0.25`, so `same_donor_pair_prob = 4 × 0.25² = 0.25`.
- `sample_props = A:0.25;B:0.25;C:0.25;D:0.25`.
- Under random pairing, `1 − 0.25 = 0.75` of doublets are cross-donor. The 6% observed are therefore three quarters of an expected 8% total.
- `doublet_rate_total = 0.06 / 0.75 = 0.08`, and `doublet_rate_within_donor = 0.08 − 0.06 = 0.02`.
- `doublet_rate_total_sd = sqrt(0.06 × 0.94 / 10000) / 0.75 ≈ 0.003166`.
- On a standard chip (`loading_rate_per_1k_cells = 0.008`): `doublet_rate_loading = 10000 / 1000 × 0.008 = 0.08`, so `doublet_rate_vs_loading = 1.0` and `doublet_rate_fallback` is empty.
- On an HT chip (`0.004`), `doublet_rate_loading = 0.04` and `doublet_rate_vs_loading = 2.0`.

## Tables under `qc/`

**Paths:** `<outs.qc>/<capture_id>/<file>` for a table of one capture, and `<outs.qc>/<file>` for a cohort roll-up, which stacks the capture tables. `outs.qc` defaults to `<outs.root>/qc`.

**The column dictionary is the authority.** `workflow/schemas/qc_columns.tsv` has one row per table and column, in the table's column order. Each table's columns, key, types and definitions are read from it. Its columns:

| column | meaning |
|---|---|
| `table` | The table: its file name without `.tsv` or `.tsv.gz`. |
| `column` | The column name. |
| `key_position` | 1, 2, 3, ... for the key columns in order; empty for the others. No two key columns share a position. |
| `type` | `id`, `int`, `float`, `bool` or `category`. A reader casts from it, so an `id` such as `0093` stays text. |
| `unit` | The unit the value describes, such as `cell`, `cluster` or `capture`. |
| `numerator`, `denominator` | For a count or a share: what is counted, and over which set. |
| `blind_to` | What the value cannot see. |
| `written_by` | The rule that writes the column. |
| `definition` | One sentence. |
| `values` | For a `category`, the allowed words, separated by `\|`. Every category declares them; a column whose words are not a closed list is an `id`, a verbatim `_raw` column among them. |
| `location` | Where the table is written: `capture`, `cohort` or `capture\|cohort`. The same on every row of a table. |
| `presence` | `required` (every run writes the table) or `optional` (a setting turns it on). The same on every row of a table. |

**File names:** `<unit>.demux.tsv[.gz]`, such as `clusters.demux.tsv` for a table of clusters. A second table on the same key takes a topic after the module: `<unit>.demux.<topic>.tsv[.gz]`.

**Rules:**
- Tab-separated, UTF-8, `\n` line ends and a header row. No cell holds a tab, a line break or another character below U+0020, nor U+0085, U+2028 or U+2029, on which some readers break a line. A large table is gzipped with `mtime` 0 and no file name in its header, so a rerun on the same inputs writes the same bytes. The digest of record of a `.tsv.gz` table is of its decompressed content, since the compressed bytes can differ between zlib builds.
- One row per key. The key columns come first, with `capture_id` as column 1 in a table that has it. Their positions are 1, 2, 3 and so on, each held by one column, and every key part is filled in every row. No key is written twice.
- Rows are sorted by the key. An `id` or `category` key part sorts by code point, the byte order of UTF-8, so `10` comes before `2`. An `int` key part sorts as a number.
- Identifiers are text. They are never cast to a number, split or pattern-matched, so a leading zero survives.
- A missing or inapplicable value is the empty string. A status column says why, one per group of columns with a common source. These words are refused as a value: `NA`, `N/A`, `<NA>`, `nan`, `NaN`, `NAN`, `NaT`, `None`, `null` and `NULL`. The list is matched with its case by choice, since an id may be `na` or `none`.
- A column whose name ends in `_raw` copies a tool's or a file's value unchanged, and keeps a literal `NA` the tool wrote.
- A `bool` is `true` or `false`. A column named `n_...` is a count, a non-negative integer. A column named `share_...` is a proportion from 0 to 1, never a percentage.
- A computed float is written with six significant figures (`%.6g`). A value copied from a tool keeps the tool's text.
- A pair of ids without an order, such as the two donors of a doublet, sits in two columns, `<name>_id_1` and `<name>_id_2`, sorted by code point. A pair with one id known writes it in `_1`.

**Checks:** `workflow/scripts/qc_tables.py` writes the tables and checks them against the dictionary. The writer applies the check's own rules to every cell before it writes, so a table it writes passes the check:

```bash
python workflow/scripts/qc_tables.py check --table clusters.demux <file>
python workflow/scripts/qc_tables.py check-dir <outs.qc>
```

`check` also reads a `.tsv.gz` table's gzip header, which must hold no time stamp and no file name. `check-dir` checks every table file in the folder and its capture folders. It also reports a required table that is missing where its `location` puts it, and a file named like a table that the dictionary does not declare. Given the run's captures (`--capture`, once per capture), it reports any other folder as not a capture of this run and leaves it unchecked, and reports a named capture without a folder when a table is required per capture; without them, every folder is a capture. Both commands print one line per problem and exit 1 on any. `run_test.sh --check` runs `check-dir` on the test fixture's output, with the qc folder and the captures read from the test config, because the golden comparison skips files that the golden does not hold.
