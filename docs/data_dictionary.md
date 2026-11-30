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
- A computed float is written with six significant figures (`%.6g`). A value copied from a tool keeps the tool's text. A sum of a tool's printed values is the exception: it is computed exactly and written with at most 12 significant digits, cut toward zero, so a written sum is never on the other side of a 12-digit cut (such as 0.9) from the exact one.
- A pair of ids without an order, such as the two donors of a doublet, sits in two columns, `<name>_id_1` and `<name>_id_2`, sorted by code point. A pair with one id known writes it in `_1`.

**Checks:** `workflow/scripts/qc_tables.py` writes the tables and checks them against the dictionary. The writer applies the check's own rules to every cell before it writes, so a table it writes passes the check:

```bash
python workflow/scripts/qc_tables.py check --table clusters.demux <file>
python workflow/scripts/qc_tables.py check-dir <outs.qc>
```

`check` also reads a `.tsv.gz` table's gzip header, which must hold no time stamp and no file name. `check-dir` checks every table file in the folder and its capture folders. It also reports a required table that is missing where its `location` puts it, and a file named like a table that the dictionary does not declare. Given the run's captures (`--capture`, once per capture), it reports any other folder as not a capture of this run and leaves it unchecked, and reports a named capture without a folder when a table is required per capture; without them, every folder is a capture. Both commands print one line per problem and exit 1 on any. `run_test.sh --check` runs `check-dir` on the test fixture's output, with the qc folder and the captures read from the test config, because the golden comparison skips files that the golden does not hold.

### `cells.demux.tsv.gz`

**Path:** `<outs.qc>/<capture_id>/cells.demux.tsv.gz`, written by the rule `qc_cells` (`workflow/scripts/qc_cells.py`). One row per barcode; the key is `capture_id`, `barcode`.

The table puts two outcomes for one barcode side by side, each with the calls it came from:

- **The hierarchy's decision**, from `hierarchical_consensus.tsv` and `hierarchical_clusters.tsv`: the consensus's own word (`status_raw`), the call (`status`) and the tier that reached it, the donor, the path, the donor the path chose before any override (`path_donor_id`), each doublet signal, the sex check, and vireo's own call against troublet's own status (`method_state`).
- **What was delivered**, from `cell_assignment.tsv` and `sample_barcode_assignments.tsv`, which are written from Demuxafy's vote: the three raw cells (`delivered_*_raw`), their reading (`delivered_status`), and the sample and donor of the delivered label through this capture's rows of the sample sheet.

**Rows.** Every barcode in any of four sets: the consensus table, `cellSNP.samples.tsv` (the barcode axis of the cellsnp-lite pileup), `barcodes.tsv` of the souporcell pileup (the vartrix barcode axis) and `cell_assignment.tsv`. A flag per set, and per tool output (`in_vireo`, `in_souporcell`), says where each barcode is, so a barcode missing from one set is a row with that flag `false`. For a barcode outside the consensus table, the hierarchy's columns are empty and `method_state` still holds the tools' calls. For a barcode outside `cell_assignment.tsv`, the delivered columns are empty apart from `delivered_droplet_type_raw`, which copies `sample_barcode_assignments.tsv` where that file lists it, and `delivered_source_status` (`barcode_not_in_file`).

**The reader contract.** `delivered_status` reads the delivered files as mkobj's `capture_io.load_assignments` does at commit `c581988d000950844f751bae266777a4128e57be` (`READER_CONTRACT` in `qc_cells.py`): `run.json` names the same contract in this table's entry, under `tables`, as `reader_contract`.

1. `singlet` where the barcode's `status` in `cell_assignment.tsv` is `singlet`;
2. otherwise `doublet` where its `AtLeastHalfSinglet_DropletType` in `sample_barcode_assignments.tsv` is `doublet`;
3. otherwise `unassigned`, which includes a barcode that file does not list.

The singlet call is read from `cell_assignment.tsv` alone, and Demuxafy's combined droplet type splits the rest. The table states what was delivered and the contract used to read it. What a consumer read depends on that consumer's own pin and product, and the table does not state it.

**`method_state`** compares the tools' own files, vireo's `donor_ids.tsv` and troublet's `clusters.tsv` of the first souporcell solve, not the per-method columns of the delivered table: Demuxafy rewrites souporcell's call there. Where both tools call a singlet, it compares vireo's donor with the donor the consensus gives the cells of troublet's cluster. That is the cluster's `annotate_label` where the by-elimination override applies (the cluster is annotated as a donor without genotypes), and the cluster map's `recovery_donor` otherwise. So a cell that vireo gives a genotyped donor inside a by-elimination cluster is `singlet_singlet_differ`, even where vireo's majority in that cluster is the same genotyped donor. The override is read from the cells' `recovery_rule`, the direct record of what the cells took, or, for a consensus file without the path columns, from the map's `by_elimination_override` column. Where both are present and name a cluster differently, the cells' answer is used and the log counts the cluster.

**Older runs.** The rule asks Snakemake for every input. On a run folder made with the cluster map and left unchanged since, `cells.demux.tsv.gz` plans `qc_cells` alone. On a run made before the cluster map, Snakemake first re-runs `hierarchical_consensus`, a script that takes seconds, and it writes the path columns. An input edited after the run, such as the sample sheet, re-plans whatever reads it, as for any target. The values for an older file (`path_status` and `sex_status` `unavailable_in_source_run`, `method_state` `singlet_singlet` with no suffix) are therefore written only when `qc_cells.run()` is called from Python on an older run's files. `run()` also reads a run without `sample_barcode_assignments.tsv`, where every non-singlet reads `unassigned`, as the reader reads it.

**Worked example**, on made-up ids. The hierarchy recovers a barcode for donor `D03` through its cluster, and the delivered files call it a doublet (columns in table order, some left out):

| Column | Value |
|---|---|
| `barcode` | `AAACCCAAGAAACGAA-1` |
| `status_raw`, `status`, `tier` | `recovered`, `singlet`, `recovered` |
| `donor_id`, `cluster_id` | `D03`, `4` |
| `path`, `path_donor_id` | `cluster`, `D03` |
| `doublet_signal_vireo`, `doublet_signal_souporcell` | `false`, `false` |
| `method_state` | `unassigned_singlet` |
| `delivered_assignment_raw`, `delivered_status_raw`, `delivered_droplet_type_raw` | `NA`, `doublet`, `doublet` |
| `delivered_status`, `delivered_source_status` | `doublet`, `ok` |

vireo left the cell unassigned and troublet called it a singlet of cluster 4, whose cells the consensus names `D03`. In Demuxafy's table neither method's column holds a singlet for it, and the combined droplet type has two states only, so it is `doublet`. `cell_assignment.tsv` writes the barcode as a doublet, its droplet type, with no sample.

### `calls.demux.tsv.gz`

**Path:** `<outs.qc>/<capture_id>/calls.demux.tsv.gz`, written by the rule `qc_calls` (`workflow/scripts/qc_calls.py`). One row per barcode, method and solve; the key is `capture_id`, `barcode`, `demux_method`, `solve`.

The table holds each method's own call, as the method wrote it, with the evidence behind it. The six call fields carry the prefix `method_` (`method_status_raw`, `method_status`, `method_donor_id`, `method_cluster_id`, `method_unassigned_reason`, `method_delivered_status`), so the table shares no column outside the join key with `cells.demux.tsv.gz`, whose `status` and `donor_id` are the consensus's. A method's columns are empty on another method's rows.

**vireo's rows** (`demux_method` `vireo`, `solve` `known_genotypes`; vireo always runs with as many donors as its donor file holds) read `donor_ids.tsv`, `prob_singlet.tsv.gz` and `prob_doublet.tsv.gz`:

- `method_status_raw` copies vireo's `donor_id` field, and `method_status` reads it as `singlet`, `doublet` or `unassigned`. The call is copied, never re-derived.
- `prob_doublet_max` is vireo's `prob_doublet`, the largest single pair. vireo calls a doublet when one pair reaches 0.9, so a barcode whose pair mass is spread over several pairs is `unassigned` however large the sum. `prob_doublet_sum` adds every pair, and `method_unassigned_reason` `pairs_split` marks a sum of 0.9 or more with no pair at 0.9. The other causes are listed in the dictionary, tested in order.
- Pairs are rebuilt by position: value column k of `prob_doublet.tsv.gz` is the k-th pair of `itertools.combinations` of the donor order in the header of `prob_singlet.tsv.gz`. vireoSNP 0.5.7 names the pairs from permutations, so `pair_raw` (vireo's `best_doublet`, as written) names another pair than the largest for most barcodes. `pair_donor_id_1` and `pair_donor_id_2` are right under both header forms.
- vireo prints posteriors with three significant figures, so one printed value is within 0.0005 of vireo's own and a sum within 0.005. The sums are computed exactly from the printed values and written with at most 12 significant digits, cut toward zero, and the causes of `unassigned` are tested in the same exact decimals.
- The posteriors are moved by vireo's doublet prior (barcodes / 100,000, at most 0.5), so they do not compare across captures of different size. `llr_doublet` (`doublet_logLikRatio`) carries no prior; it grows with the barcode's depth.

**Worked example**, on made-up ids. vireo's donor order is `C`, `A`, `B`, `D`, and a barcode's pair columns 0 to 5 hold 4.00e-01, 0, 0, 5.50e-01, 0, 0. Column 0 is the pair (C, A) and column 3 the pair (A, B), so the largest pair is (A, B) at 0.55 and the second (A, C) at 0.40; vireoSNP 0.5.7 writes `best_doublet` `A,C`. No pair reaches 0.9, so vireo writes `unassigned`:

| Column | Value |
|---|---|
| `method_status_raw`, `method_status` | `unassigned`, `unassigned` |
| `prob_doublet_max`, `prob_doublet_second`, `prob_doublet_sum` | 5.50e-01, 4.00e-01, 0.95 |
| `pair_raw` | `A,C` |
| `pair_donor_id_1`, `pair_donor_id_2` | `A`, `B` |
| `top_pairs_share_donor`, `pair_status` | `true`, `ok` |
| `method_unassigned_reason` | `pairs_split` |

**souporcell's rows** (`demux_method` `souporcell`) read, for each solve, troublet's `clusters.tsv` and souporcell's own `clusters_tmp.tsv`:

- **Two solves.** The rule sets `solve` from its input names: the first souporcell run is `known_genotypes` and the run under `known/` is `de_novo`, never read from a path. The labels are right for a run made at or after the change that made the second run de novo; on an older run the files under `known/` come from a run started from genotypes, and the run record's `solves` block says which run is which. Each solve's cluster ids are its own: cluster 0 of one solve is not cluster 0 of the other. No donor name is written on a souporcell row.
- **Two models in one row.** `prob_best` is troublet's `singlet_posterior`, a softmax over souporcell's own clustering log-probabilities (the barcode's row of `clusters_tmp.tsv`). The status, the assignment, `log_prob_singleton`, `log_prob_doublet` and the `clusterN` scores are troublet's. `best_cluster_id`, `runner_up_cluster_id` and `llr_runner_up` come from the `clusterN` scores, and `clustering_cluster_id` is souporcell's own cluster, so `clustering_differs` marks a barcode on which the two models disagree.
- **troublet's call.** troublet calls a singlet when its best cluster scores above its best pair (the best of the pairs among its four best clusters) and `singlet_posterior` is over 0.9, and a doublet when the pair scores higher and `doublet_posterior` is 0.9 or more; any other barcode is `unassigned`, and `method_unassigned_reason` says which side it sat on. The call is copied, never re-derived. `pair_raw` keeps troublet's pair text (`a/b`, the better-fitting cluster first) and `pair_cluster_id_1` and `_2` the same pair in byte order.
- **What moves the values.** The doublet posterior is moved by troublet's doublet prior (0.5, its default, which the module keeps), and troublet's ambient term is fixed at 0. `llr_doublet` holds no prior at 0.5 and grows with the barcode's depth, so another prior p applies to first order as `llr_doublet` + ln(p / (1 - p)); troublet's later rounds, which drop the called doublets from the cluster counts and score again, are not replayed.

**The delivered comparison**, for both methods. `method_delivered_status` reads the delivered `sample_barcode_assignments.tsv` (`Vireo_DropletType`, `Souporcell_DropletType`), and `delivered_recode` compares it with the method's own `method_status`: `as_called`, `unassigned_written_doublet`, `singlet_written_doublet` or `other`. It compares droplet types only. Demuxafy's combine step gives each souporcell cluster vireo's label where one label holds `params.demuxafy.pct_agreement` of the cluster's barcodes, and treats the barcodes troublet left `unassigned` as one more cluster; a cluster with no label, or labelled vireo's `doublet`, is written `doublet`. A cluster labelled vireo's `unassigned` keeps its singlets as singlets of no sample, and a pseudo-cluster labelled with a sample keeps its barcodes `unassigned` under that sample's name. Both are `as_called`, and `method_delivered_individual_raw`, the delivered `*_Individual_Assignment` word, shows them. Only the first solve feeds the delivered table, so the `de_novo` rows are `not_applicable`. The rule stops when the delivered table holds none of the capture's barcodes, which would otherwise read as a table of `not_delivered`.

**Older runs.** A run that did not keep `clusters_tmp.tsv` gives souporcell's rows with `clustering_cluster_id` and `clustering_differs` empty and `evidence_status` `missing_clusters_tmp`; the rule takes the file's path as a parameter, so it does not send souporcell back to run. A solve whose `clusters.tsv` is absent gives no rows.

**Worked example**, on made-up ids, for souporcell. A capture with four clusters; troublet writes `unassigned` with assignment `3/1`, `singlet_posterior` 0.99998, `doublet_posterior` 0.62, `log_prob_singleton` -60.5 and `log_prob_doublet` -60.0. Demuxafy finds no vireo label that holds `pct_agreement` of the barcodes troublet left unassigned, so the delivered table writes the barcode as a souporcell doublet:

| Column | Value |
|---|---|
| `method_status_raw`, `method_status` | `unassigned`, `unassigned` |
| `best_cluster_id`, `runner_up_cluster_id` | `3`, `1` |
| `prob_best`, `prob_doublet_max` | 0.99998, 0.62 |
| `llr_doublet`, `llr_runner_up` | 0.5, 0.7 |
| `pair_raw`, `pair_cluster_id_1`, `pair_cluster_id_2`, `pair_status` | `3/1`, `1`, `3`, `ok` |
| `method_unassigned_reason` | `doublet_below_threshold` |
| `clustering_cluster_id`, `clustering_differs` | `3`, `false` |
| `method_delivered_status`, `method_delivered_individual_raw`, `delivered_recode` | `doublet`, `doublet`, `unassigned_written_doublet` |

souporcell's clustering is sure of cluster 3, while troublet's pair (3, 1) fits better than cluster 3 by 0.5 log units, too little for a doublet call.

### `clusters.demux.tsv`

One row per souporcell cluster of each solve (rule `qc_clusters`), keyed by `capture_id`, `demux_method`, `solve` and `cluster_id`. Each solve has a row for every cluster it was asked for, an empty cluster included. The two solves are separate identities: cluster `0` of `de_novo` is not cluster `0` of `known_genotypes`.

Only the `known_genotypes` solve feeds Demuxafy's vote and the cluster names, so its rows carry three names for the cluster:

| Name | Where it comes from | What reads it |
|---|---|---|
| `consensus_donor_id` | The donor the hierarchical consensus gives the cluster's recovered cells: by elimination where the cluster's annotated donor has no genotypes (then every troublet singlet of the cluster takes it), otherwise the cluster map's `recovery_donor` | The `recovered` tier of `hierarchical_consensus.tsv` |
| `annotate_donor_id` | `annotate.py`'s genotype match: the one-to-one match, the donor without genotypes for the cluster left over, or a rename by its drop-out check | The consensus's by-elimination override and its `annotate_majority` fallback; the delivered `Souporcell_vireosnp_*` columns |
| `demuxafy_donor_id` | Demuxafy's table, which names a cluster after the vireo call holding at least `pct_agreement` of its rows; `demuxafy_individual_raw` keeps Demuxafy's own word, which can be `unassigned` or `doublet` | The delivered vote |

A confident vireo singlet keeps vireo's own donor in the consensus, so a cluster's consensus singlets can carry other donors than its name (`n_consensus_singlets_other_donor`).

Each name has a share beside it, `share_singlets_vireo_<name>_name`: the share of the cluster's troublet singlets whose vireo `best_singlet` is that donor. It measures agreement between the name and vireo, not truth. A doublet's `best_singlet` is one of its two donors, so read it beside `share_singlets_vireo_doublet`: vireo's best donor can agree with a name for most of a cluster whose singlets vireo mostly calls doublets. The table writes values only, and no class such as clean or split.

The de novo solve's rows keep troublet's counts, vireo's view of their singlets and the agreement with the other solve. Their name columns are empty with the status `not_applicable`.

A status of `unavailable_in_source_run` or `no_cluster_map` marks a missing or 0-byte input. A Snakemake run rebuilds a missing input before the rule runs, so these arise from an empty file or when the collector is run on an older run's files outside the workflow.

### `donors.demux.tsv`

One row per donor of a capture (rule `qc_donors`), keyed by `capture_id` and `donor_id`: every donor the capture's sheet rows list, with or without a genotype column in the panel, and every donor that the panel or a call set names without a sheet row (`in_roster` is `false` there). Each count is named `n_<what>_<call set>` and is counted on its own, with a status per source: vireo's calls, the consensus's tiers, the delivered singlets, and the `known_genotypes` clusters under each name. A donor with calls and no cluster under its consensus name has `n_clusters_consensus_name` 0. `n_clusters_vireo_best` counts the clusters a donor leads by vireo's best donor, at any size or share; the clusters table's `n_singlets` and `share_singlets_vireo_best` say what each cluster holds. The table writes counts only, and no class such as absent or split.

Where delivered singlets carry a sample label that no sheet row of the capture lists, as when the sheet changed after the run, a roster donor's `n_singlets_delivered` is kept as a lower bound (`lower_bound_sample_not_in_sheet`) and a donor without a sheet row is left empty (`sample_not_in_sheet`), since the label may be its own.

## `qc/<capture_id>/run.json`

The record of one capture's run: what it read, how it ran and what it wrote under `qc/`. Rule `qc_input_digests` reads the capture's input files and writes `qc/<capture_id>/input_digests.tsv`, one `key` and `value` line per fact. Rule `qc_run_record` writes `run.json` from it. `rule all` requests both for every capture (through `qc/all.done`), so the checks run in every run.

Neither rule reads a temporary file. Their inputs are the panel and its index, the pileup files, and outputs a run keeps: souporcell's `clusters.tsv` of each solve, `known_genotypes.vcf`, vireo's `prob_singlet.tsv.gz`, the column dictionary and the registered tables. To add the record to a finished run without re-running any tool, run `snakemake aggregate_qc --rerun-triggers mtime`. Under the default triggers, Snakemake also re-plans a rule whose `script:` file is newer than its outputs, as after a fresh clone of the module, and a rule whose recorded code differs from the current one; `rule all` re-plans the same rules on that tree. `relabel_vireo` is planned by the first, and vireo and `subset_vcf` with it, since their files are temporary; the souporcell rules are planned by the second on a tree whose records predate their current code.

**A failed comparison fails the rule that makes it,** with the comparison's name and both values in the message. Under the workflow profile's `keep-going` and `retries: 2`, the rule is tried three times, every other job still runs, the delivered files under `assignment/` are written, and the run exits with an error at the end, with `run.json` and `qc/all.done` missing. No delivered file depends on a qc rule. The retries stay because container starts fail now and then on the cluster; on a deterministic mismatch they repeat the rule's work. With `params.qc.on_identity_mismatch: record`, `run.json` holds the failure and the run goes on.

`run.json` is JSON with sorted keys and an indent of one space. It holds no time stamp, host name or absolute path, so a rerun on the same inputs writes the same bytes.

| Key | Holds |
|---|---|
| `module`, `units_version` | `snp_demux` and `1` |
| `capture_id` | The capture |
| `run_id` | 16 hex digits of SHA-256 over `module`, `units_version`, `containers`, `tool_versions`, `parameters` and `inputs`, written as JSON with sorted keys and no spaces |
| `git_commit`, `git_commit_status` | The commit of the workflow's checkout when `run.json` was written, read from its `.git`: a folder, or a file that names one (a worktree or a submodule), with a loose or packed ref or a commit in `HEAD`. The status is `read`, `no_checkout` or `unreadable`, and the commit is empty unless it is `read`. Uncommitted changes are not seen. Files outside `tables` can come from another commit of the same run folder: a module update that re-runs the consensus and not the record leaves the record's commit |
| `consumer_commit` | The config's `consumer_commit`, or empty |
| `containers` | The image of each tool, as `containers` in the config gives it |
| `tool_versions` | `bcftools`: the first line of `bcftools --version` in the image that made the digests |
| `parameters` | The parameters the rules use, defaults filled in, and `genotype_field`: `GT`, the genotype field vireo and souporcell read |
| `solves` | Each souporcell run under its role: `known_genotypes` for the run that starts from the donors' genotypes, `de_novo` for the run under `known/`. The role is set from the rule that writes the run's `clusters.tsv`, never read from a path. Each has its `rule`, `membership_sha256` and `n_barcodes`; the de novo run also its `restarts`, `seed` and `threads` |
| `inputs` | The facts of each input file, below |
| `identity` | `on_mismatch`, `pileup_record` (`not_configured`, `given`, or `given_without_fields` for a record that holds none of the fields read here) and `comparisons`, below |
| `tables` | Each table registered in `QC_TABLES` (`workflow/rules/common.smk`, appended to in `workflow/rules/qc.smk`): `n_rows`, `content_sha256` of the decompressed content, `domain`, `rule` and any other key of its registry entry, such as a reader contract. The rule checks each table against the column dictionary first and fails on any problem |
| `joins` | `left_rows` and `unmatched` of each join the rule counts: each engine's barcodes against the other's, the sheet's donors of the capture against the panel's samples, and the `barcode` column of each registered table against cellsnp-lite's barcodes. Keys must be unique on the right, and on both sides for the first three |

**Equal `run_id` values do not prove equal products.** The id leaves out both commits, `solves`, `tables`, `joins` and `identity`, so a module update that changes no input or parameter keeps it. Before stacking two runs, compare `git_commit` and each table's `content_sha256` as well.

**Inputs.**

| Group | Fields |
|---|---|
| `panel` | `site_axis_sha256`, `panel_samples_sha256`, `panel_records_sha256`, `n_records`, `n_samples`, `samples` (in column order) and `n_records_repeated_allele`, the records whose CHROM, POS, REF and ALT an earlier record already has |
| `pileup_cellsnp` | cellsnp-lite's `row_axis_sha256`, `barcode_axis_sha256` and `n_barcodes`; for each of AD and DP its `ad_sha256` (`dp_sha256`), the dimensions and entry count of its header (`ad_n_rows`, `ad_n_cols`, `ad_n_entries`) and the entry lines read (`ad_n_lines`); and the walk's counts |
| `pileup_souporcell` | The same for vartrix (`variants.vcf`, `barcodes.tsv`, `ref.mtx`, `alt.mtx`), the `samples` of `variants.vcf`, the walk's counts with genotypes, and troublet's rows: `n_rows_20_lines`, `n_rows_20_lines_with_count` and `n_lines_unpaired` |
| `pileup_popscle` | `status`: `read` when demuxlet or freemuxlet runs, else `not_read`; then `var_sha256`, `cel_sha256`, `plp_sha256` and `umi_sha256` of the decompressed `pileup.*.gz` |
| `donor_file` | The file `subset_vcf` passes to vireo, which is temporary. `qc_input_digests` recomputes it (`source`: `recomputed`) with `subset_vcf`'s own steps from `subset_vcf`'s own inputs: the sheet's donors that are samples of its panel, in sheet order, and `bcftools view --regions-file` at the positions of its sites file (cellsnp-lite's list). Fields: `records_sha256`, `samples`, `n_rows` (the records kept by position), `panel_records_sha256` of the panel it is cut from, `n_panel_records_at_site_positions`, the walk's counts with genotypes, `n_records_allele_in_cellsnp` (records whose CHROM, POS, REF and ALT is a cellsnp-lite row) and `n_cellsnp_rows_matched_by_allele` (cellsnp-lite rows whose allele is a donor record with a one-base REF and ALT, the most vireo can report as matched). When `subset_vcf` reads another panel than the module's, the donor file is walked against that one, whose counts go under `donor_panel` |
| `sample_sheet` | `n_rows` and `n_donors` of the capture, `rows_sha256`, and `panel_donors`: the sheet's donors of the capture that are panel samples, in sheet order, the donors each tool should have |
| `captures_sheet` | `columns` of `captures.csv`, `capture_id` first, and `row_sha256` of the capture's row |
| `sex_calls` | `status` (`present`, `absent` or `not_configured`) and `sha256` of the file's decompressed content when present. The file is read through its path, not as an input, since it may be absent, so a file replaced at the same path does not re-run the record |

The two donor-file counts differ where the panel writes an allele twice and cellsnp-lite keeps one row of it: the donor file keeps both records at that position, and vireo, which matches cellsnp-lite's rows by CHROM, POS, REF and ALT and reads only records with a one-base REF and ALT, can match the one row. Demuxlet's barcode list (the `barcodes` column of `captures.csv`) is not digested.

**Digest recipes.** Each digest is the SHA-256 of a text stream, in hex:

```bash
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' panel.vcf.gz | sha256sum         # panel site_axis_sha256
bcftools query -l panel.vcf.gz | sha256sum                                     # panel_samples_sha256, in column order
bcftools view -H panel.vcf.gz | sha256sum                                      # panel_records_sha256 (bcftools rewrites records: see tool_versions)
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' cellSNP.base.vcf.gz | sha256sum  # pileup_cellsnp row_axis_sha256
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' variants.vcf | sha256sum         # pileup_souporcell row_axis_sha256
sha256sum < cellSNP.samples.tsv                                                # barcode_axis_sha256: the file as written
sha256sum < barcodes.tsv
sha256sum < cellSNP.tag.AD.mtx                                                 # ad_sha256; dp_sha256, ref_sha256, alt_sha256 the same way
gzip -dc pileup.var.gz | sha256sum                                             # pileup_popscle var_sha256, and cel, plp, umi
bcftools view panel.vcf.gz --regions-file cellSNP.base.vcf.gz --samples <donors> -H | sha256sum   # donor_file records_sha256
tail -n +2 clusters.tsv | cut -f 1,3 | LC_ALL=C sort | sha256sum              # a solve's membership_sha256
```

The script takes the site axis from the same `bcftools view -H` pass that gives `panel_records_sha256` (columns 1, 2, 4 and 5), and the row axes from `bcftools view -H` as well, so a truncated file fails the rule; the `query` recipes give the same digests. `<donors>` is the comma-separated list of the sheet's donors of the capture that are panel samples, in sheet order, as `subset_vcf` builds it; the digest equals `bcftools view -H donor_subset.vcf | sha256sum` on the file `subset_vcf` writes. `rows_sha256` of the sheet is the same over the capture's rows written as `capture_id`, `sample_id` and `donor_id`, tab-separated, sorted with `LC_ALL=C sort`. `row_sha256` of the captures sheet is over the capture's row with its fields tab-separated in file order, `capture_id` first, ending in a line break (`grep '^<capture_id>,' captures.csv | tr , '\t' | sha256sum` when `capture_id` is the first column and no field is quoted). A membership digest is over barcode and cluster number, so renumbering the clusters of a solve changes it.

**The walk.** `qc_input_digests` matches three lists to the panel's records in one pass: cellsnp-lite's rows, the records of `variants.vcf` and the records of the donor file. It goes through the panel one position (a CHROM and POS) at a time:

- The rows of a list at a position are matched to the panel's records there by REF and ALT, and for `variants.vcf` and the donor file by the GT of each of their samples too, with `|` read as `/`. Each panel record matches at most one row.
- At an allele the panel writes twice, a row takes the first copy in panel order, unless its genotypes point to the other. A sites-only row cannot say which copy it came from; `n_rows_at_repeated_allele` counts these rows.
- A row equal to an earlier row of its position, with no record left, is a repeated emission (`n_rows_repeated_emission`).
- The rows of one position may come in another order than the panel's (`n_rows_reordered_at_position`); cellsnp-lite and vartrix write them so.
- A row with the allele and other genotypes is matched and counted in `n_rows_genotype_differs`, the first in `first_genotype_difference`.
- Any other row stops the walk of its list. `first_row_not_found` names it, and `n_rows_found_in_panel_order` counts the rows found.

`n_panel_records_at_row_positions` counts the panel's records at the positions where a list has a row found. Two cases stop a check without a fault in the files, and neither occurs in the current panels, which hold biallelic SNPs: a pileup row with one of the two ALT alleles of a panel record stops the walk, and a panel deletion that spans a cellsnp-lite position from an earlier one is selected by `bcftools view --regions-file` but not counted at the site's position, so the donor-file comparison fails.

**troublet's rows.** troublet (souporcell 2.5) pairs the lines of `ref.mtx` and `alt.mtx`, counts every line of a row whatever its counts, and leaves a row with fewer than 20 lines out of its doublet test. vartrix writes a line for a barcode whose reads gave neither a REF nor an ALT count. `n_rows_20_lines` counts the rows with 20 or more lines, and `n_rows_20_lines_with_count` those with 20 or more lines whose REF plus ALT is above zero. The rows in between pass troublet's rule only through lines without a count. `n_lines_unpaired` counts line pairs whose row or barcode differ between the two files, or that have no partner.

**Comparisons.** Each entry of `identity.comparisons` has a `status`, a `result` (`pass`, `fail`, or empty when not verifiable) and a `detail` that gives both sides.

| Status | Meaning |
|---|---|
| `compared` | Two values read here were compared: two input files, a tool's output and the donors it should have, or a digest and the pileup run record's |
| `reconstructed` | The relation was rebuilt from the files, by the walk against the panel |
| `not_verifiable` | Nothing read here can check it; the detail says what was rebuilt in part, if anything |

| Comparison | Status | Passes when |
|---|---|---|
| `pileup_cellsnp.rows_equal_matrix_rows` | `compared` | AD and DP have a row per record of `cellSNP.base.vcf.gz` |
| `pileup_cellsnp.barcodes_equal_matrix_columns` | `compared` | AD and DP have a column per line of `cellSNP.samples.tsv` |
| `pileup_cellsnp.matrix_lines_equal_header_entries` | `compared` | AD and DP have as many entry lines as their headers say |
| `pileup_souporcell.rows_equal_matrix_rows` | `compared` | `ref.mtx` and `alt.mtx` have a row per record of `variants.vcf` |
| `pileup_souporcell.barcodes_equal_matrix_columns` | `compared` | `ref.mtx` and `alt.mtx` have a column per line of `barcodes.tsv` |
| `pileup_souporcell.matrix_lines_equal_header_entries` | `compared` | `ref.mtx` and `alt.mtx` have as many entry lines as their headers say |
| `pileup_souporcell.matrix_lines_paired` | `compared` | Every line of `ref.mtx` pairs with the line of `alt.mtx` at the same place (`n_lines_unpaired` is 0), as troublet requires |
| `barcode_axes_equal_as_sets` | `compared` | The two barcode lists hold the same barcodes, in any order |
| `pileup_cellsnp.rows_ordered_subset_of_panel` | `reconstructed` | The walk finds every row |
| `pileup_souporcell.rows_ordered_subset_of_panel` | `reconstructed` | The walk finds every record |
| `pileup_souporcell.samples_ordered_subset_of_panel` | `compared` | The samples of `variants.vcf` are panel samples, in panel order |
| `pileup_souporcell.genotypes_equal_panel` | `reconstructed` | Every record found has the panel's GT in every sample |
| `donor_file.records_positional_selection_of_panel` | `reconstructed` | The walk against `subset_vcf`'s panel finds every record, and they are as many as that panel's records at the sites' positions |
| `known_genotypes.samples_equal_expected_donors` | `compared` | The samples of `known_genotypes.vcf` (read by demuxlet, the cluster annotation and the consensus) are the expected donors (`sample_sheet.panel_donors`), in that order |
| `vireo.donors_equal_expected_donors` | `compared` | vireo's donor columns, as `vireo/<capture_id>/prob_singlet.tsv.gz` lists them, are the expected donors, in that order |
| `souporcell.known_genotype_names_equal_expected_donors` | `not_verifiable` | souporcell records no names given to `--known_genotypes_sample_names` in a kept file, and its cluster count is the sheet's donor count whatever names it is given |
| `pileup_record.panel_site_axis`, `pileup_record.panel_samples`, `pileup_record.panel_records` | `compared` or `not_verifiable` | With a pileup run record, the panel digest equals the record's; `panel_records` only when the record's bcftools version equals `tool_versions.bcftools`. Without one, the detail names the walks, the sample check and the genotype check, which see only the records the pileups hold |
| `pileup_record.cellsnp_row_axis`, `pileup_record.cellsnp_barcode_axis`, `pileup_record.cellsnp_ad`, `pileup_record.cellsnp_dp`, `pileup_record.souporcell_row_axis`, `pileup_record.souporcell_barcode_axis`, `pileup_record.souporcell_ref`, `pileup_record.souporcell_alt` | `compared` or `not_verifiable` | With a pileup run record, the digest equals the record's. Without one, nothing read here tells an axis or a matrix from another of the same shape |

A donor-list comparison that fails names the donors missing and those not expected. It is the check that shows a tool given fewer donors than the sheet and the panel hold, whatever rule dropped one.

**The pileup run record** (`deps.pileup_run_record`) is sc_pileup's record of the capture, read as JSON. sc_pileup writes none yet, so these field names are this module's proposal: `tool_versions.bcftools`; `inputs.panel.site_axis_sha256`, `inputs.panel.panel_samples_sha256` and `inputs.panel.panel_records_sha256`; and `row_axis_sha256`, `barcode_axis_sha256` and the matrix digests of `engines.cellsnp` (`ad_sha256`, `dp_sha256`) and `engines.souporcell` (`ref_sha256`, `alt_sha256`), each under the recipe above. A field the record lacks makes its comparison `not_verifiable`. The panel digests here are the parent panel's, so a panel view made from it can be checked against them.
