# SNP Demux

[![DOI](https://zenodo.org/badge/934015429.svg)](https://doi.org/10.5281/zenodo.23657537)
[![CI](https://github.com/swarbricklab/snp_demux/actions/workflows/ci.yml/badge.svg)](https://github.com/swarbricklab/snp_demux/actions/workflows/ci.yml)
[![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A57.32.4-brightgreen.svg)](https://snakemake.github.io)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Code style: snakefmt](https://img.shields.io/badge/code%20style-snakefmt-000000.svg)](https://github.com/snakemake/snakefmt)
[![WorkflowHub](https://img.shields.io/badge/WorkflowHub-2362-14b8a6.svg)](https://workflowhub.eu/workflows/2362)

This workflow demultiplexes "pooled captures".
A "pooled capture" is when multiple tissues samples are dissociated into single cells together in the same test tube, and then captured together using the 10X Chromium platform to generate scRNA-seq libraries.

```mermaid
flowchart LR
    SA["Sample A"] --> POOL
    SB["Sample B"] --> POOL
    SC["Sample C"] --> POOL

    POOL["Dissociate and pool<br/>into one tube"] --> CAP["10x Chromium<br/>capture"]
    CAP --> LIB["scRNA-seq library<br/><i>barcode of origin unknown</i>"]

    GT["Donor SNP profiles<br/>(VCF)"] --> DEMUX
    LIB --> DEMUX{{"SNP demultiplexing"}}

    DEMUX --> OA["Sample A"]
    DEMUX --> OB["Sample B"]
    DEMUX --> OC["Sample C"]
    DEMUX --> OD["Heterotypic<br/>doublets"]
```

When these libraries are sequenced, it is not obvious which cell barcode came from which sample.
But by utilizing SNP profiles for each sample in the pool, we can attempt to demultiplex the capture by assigning each barcode to an individual sample.
We can also use SNP information to detect "heterotypic doublets", where a barcode represents a doublet of two cells, each from a different sample.

## Contributions

This workflow is a simplification and refactoring of the [demuxafy](https://github.com/swarbricklab/demuxafy) workflow developed by [Daniel Roden](https://github.com/dlroden) and [Beata Kiedik](https://github.com/BeataKiedik). 
The demuxafy workflow is, in turn, a Snakemake wrapper around the [Demuxafy](https://demultiplexing-doublet-detecting-docs.readthedocs.io/en/latest/index.html) package and tools developed by [Drew Neavin](https://github.com/drneavin) at the Powell Lab.

The main difference between this workflow and the [demuxafy](https://github.com/swarbricklab/demuxafy) workflow is that several phases have been factored out into separate, reusable workflows that are prerequisites for this one:

- [genotyping](https://github.com/swarbricklab/genotyping) and [imputation](https://github.com/swarbricklab/imputation) — build the donor SNP-genotype panel;
- [sc_pileup](https://github.com/swarbricklab/sc_pileup) — the expensive, deterministic **per-cell pileup** (cellSNP-lite, popscle `dsc-pileup`, souporcell `vartrix`). snp_demux no longer computes pileups: it **consumes sc_pileup's outputs** and runs only the (comparatively fast) demultiplexing + consensus. This means the pileups can be frozen and the demux re-run and re-tuned cheaply, and it greatly simplifies this workflow's rule graph (see below).

## Method

Briefly, this workflow runs four well-established SNP demux methods in parallel and then uses [Demuxafy](https://demultiplexing-doublet-detecting-docs.readthedocs.io/en/latest/index.html) to call doublets and find a consensus sample-barcode assignment.
The four methods are
1. vireo [docs](https://vireosnp.readthedocs.io/en/latest/)| [paper](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1865-2) | [GitHub](https://github.com/single-cell-genetics/vireo)
2. souporcell [paper](https://www.nature.com/articles/s41592-020-0820-1) | [GitHub](https://github.com/wheaton5/souporcell)
3. demuxlet [docs](https://github.com/statgen/demuxlet/blob/master/tutorial/README.MD) | [paper](https://www.nature.com/articles/nbt.4042) | [GitHub](https://github.com/statgen/demuxlet)
4. freemuxlet [GitHub](https://github.com/statgen/popscle)

See the links above for details on the algorithms used by each of these methods.

The results of each method are combined using Demuxafy's [AtLeastHalfSinglet](https://demultiplexing-doublet-detecting-docs.readthedocs.io/en/latest/CombineResults.html) option, but there is scope to extend this workflow to include other options for combining results.

### souporcell cluster annotation

souporcell is genotype-free: it clusters barcodes by SNP profile but cannot name the clusters.
The workflow maps those clusters onto the known donor genotypes twice, by two independent routes:

1. Demuxafy's own correlation-based matching, which feeds the consensus above.
2. [vireoSNP](https://vireosnp.readthedocs.io/en/latest/), which scores each cluster against each donor genotype and is run separately.

The vireoSNP annotation is appended to the combined results as an additional assignment column *after* the consensus has been called, so it does not influence it.
The barcode-level output therefore carries five assignments per cell — `Demuxlet`, `Freemuxlet`, `Souporcell`, `Vireo` and `Souporcell_vireosnp` — plus the `AtLeastHalfSinglet` consensus over the first four.
Treating vireoSNP as a fifth opinion is useful when reviewing a capture: it is the only assignment derived from a genotype-free clustering that was named after the fact.

### Ambient RNA

vireo estimates the fraction of ambient RNA per barcode as a by-product of assignment.
The workflow summarises this per capture into a distribution over bins, which is a useful first check when a capture has an unexpectedly high doublet rate or a low singlet fraction.

The estimate comes from vireo's `--callAmbientRNAs`, which takes 85 to 99 per cent of vireo's CPU time; no call depends on it.
It varies from run to run.
With `params.vireo.seed` set and vireo on one worker it repeats: on a 2,562-cell capture, two runs on different nodes wrote byte-identical tables.
Above one worker a seed does not make it repeat.
To run vireo on one worker, pass a copy of `profiles/workflow` whose `vireo` entry sets `threads: 1` as `--workflow-profile`; `--set-resources` on the command line would replace the profile's whole `set-resources` list.
Runs that need only the calls can set `params.vireo.call_ambient: false`: `prop_ambient.tsv` is then written with `NA` for every cell, the ambient summaries are empty, and the capture report says there is no vireo estimate.
Runs whose outputs feed a cell object that reads `prop_ambient.tsv` (mkobj) keep the default: with the estimate off, mkobj's `ambient_other` and `logLik_ratio` are `NA` for every cell.

At a high level of abstraction, the overall processing flow is as follows:

```mermaid
flowchart TB
    IN["Barcodes, BAM and donor genotypes"]

    IN --> DL["demuxlet<br/><i>genotype-aware</i>"]
    IN --> VI["vireo<br/><i>genotype-aware</i>"]
    IN --> FM["freemuxlet<br/><i>genotype-free</i>"]
    IN --> SO["souporcell<br/><i>genotype-free</i>"]

    DL --> DX
    VI --> DX
    FM --> DX
    SO --> DX

    DX["<b>Demuxafy</b><br/>matches the genotype-free clusters to donors<br/>by correlation, then calls the<br/>AtLeastHalfSinglet consensus"]

    SO --> VS["<b>vireoSNP</b><br/>names souporcell's clusters<br/>independently"]

    DX --> OUT["One assignment per barcode from each<br/>method, plus the consensus"]
    VS -. "appended after<br/>the consensus" .-> OUT
```

### Rule graph

Because the pileups are produced upstream by [sc_pileup](https://github.com/swarbricklab/sc_pileup)
and consumed here, the rule graph contains **only** the demultiplexing, consensus,
aggregation and reporting rules — no per-cell pileup, per-chromosome split, or
merge rules:

![snp_demux rule graph](docs/rulegraph.svg)

Each engine reads sc_pileup's output for the capture (`cellSNP.*` for vireo,
`pileup.{cel,var,plp,umi}.gz` for demuxlet/freemuxlet, `ref/alt.mtx` for
souporcell) and the per-pool donor-genotype panel; nothing re-reads the BAM.

## Requirements

This workflow requires, per capture:
1. **sc_pileup outputs** — the per-cell pileups produced by [sc_pileup](https://github.com/swarbricklab/sc_pileup) (cellSNP-lite, popscle `dsc-pileup`, souporcell `vartrix`), under `deps.pileup_root`.
2. **A per-pool donor-genotype panel** — the donors' SNP profiles at the piled sites, as `deps.panel_root/<capture>/informative.vcf.gz` (bgzipped + `.csi`-indexed).

The cellranger `barcodes.tsv.gz` and `possorted_genome_bam.bam` are inputs to **sc_pileup** (which reads the BAM once to build the pileups); snp_demux itself never re-reads the BAM. Run [sc_pileup](https://github.com/swarbricklab/sc_pileup) first against the panel's sites, then point `deps.pileup_root` at its output root.

Before running, make sure the panel and BAM satisfy the tool requirements (all-autosome coverage, matching contig order, a populated `R2` field for demuxlet) — see [`docs/data_prep_requirements.md`](docs/data_prep_requirements.md).

### `cellranger` barcodes (for sc_pileup)

sc_pileup takes the following `cellranger` "outs":
1. `barcodes.tsv.gz`
2. `possorted_genome_bam.bam`

In particular, the `barcodes.tsv.gz` file under `filtered_bc_matrix` should be preferred over the `raw_bc_matrix`, because `cellranger` filters out empty droplets and other low-quality barcodes.
Excluding these barcodes should improve the performance and accuracy of this workflow.

> Theoretically, it may be possible to further improve performance and accuracy by further filtering the barcode list, based on criteria such as gene counts, mitochondrial content or other doublet detection methods.
> However this theoretical benefit has not been benchmarked.

### VCF file

This workflow has been tested with SNP profiles based on microarray data.
Raw microarray data (`.CEL` files) for each donor sample can be aggregated into an appropriate VCF file via the [genotyping](https://github.com/swarbricklab/genotyping) workflow. 
The resulting VCF can be used directly as an input to this workflow.
Alternatively, additional SNPs can be imputed based on the 1000 Genomes project via the [imputation](https://github.com/swarbricklab/imputation) workflow.
Imputation provides more SNPs and therefore a better chance of finding matching reads in sparse scRNA-seq data, which [apparently](https://demultiplexing-doublet-detecting-docs.readthedocs.io/_/downloads/en/v0.0.3/pdf/) yields better results but we have not benchmarked this.


> (*) Note that SNP profiles do not have to be generated from the same tissue as the sample being demultiplexed.
> We get good results with other tissues from the same donor, including blood samples.

Our experience so far is with SNP profiles based on SNP microarrays, but theoretically VCF files derived from whole genome sequencing should also work, if appropriately filtered to exclude non-SNP variants.

> Note: make sure that the chromosome notation (`chr1`, `chr2`, .. versus `1`, `2`, ...) in the VCF file matches that used by the reference transcriptome specified with `cellranger`.

## Configuration

The workflow is driven by a single config file, passed with `--configfile`.
See [`config/template_config.yaml`](config/template_config.yaml) for a starting point.

| Key | Meaning |
| --- | --- |
| `deps.samples` | Sample sheet: which samples are in which capture (see below) |
| `deps.captures` | Capture sheet: one row per capture (see below) |
| `deps.pileup_root` | Root of the sc_pileup outputs consumed here: `<pileup_root>/<engine>/<platform>/<capture>/` |
| `deps.panel_root` | Per-pool donor-genotype panels: `<panel_root>/<capture>/informative.vcf.gz`. Defaults to `<pileup_root>/panel` |
| `deps.default_platform` | Platform used when a capture row has no `platform` column (default `short`) |
| `deps.vcf` | Legacy cohort donor VCF; retained for reference. Donor genotypes now come per-capture from the panel above |
| `deps.pileup_run_record` | Optional. sc_pileup's run record of each capture, a format string on `{capture_id}`. `run.json` then compares the panel and axis digests it holds with the files read here (see Diagnostic tables) |
| `outs.root` | Root for all data outputs |
| `outs.logs` | Root for per-rule logs |
| `outs.reports` | Optional. Where the HTML reports are written; defaults to `<outs.root>/report` |
| `outs.qc` | Optional. Where the diagnostic tables are written: `<outs.qc>/<capture_id>/` per capture and cohort roll-ups in `<outs.qc>/`; defaults to `<outs.root>/qc` (see Diagnostic tables) |
| `params.cellsnp_lite` | Legacy pileup thresholds; the pileup is now done upstream in sc_pileup, so these are unused here |
| `params.demuxlet` | `coeff` and `offset` for the demuxlet doublet prior |
| `params.demuxafy` | Correlation limits for matching souporcell and freemuxlet clusters to donors, and the agreement threshold for the consensus |
| `params.souporcell` | `min_ref` and `min_alt` (cells, not reads) and `ploidy`, for both souporcell runs. The first run starts from known genotypes and runs one solve. The second (`souporcell/<capture_id>/known/`) is de novo, and its result depends on `restarts` (required; 100 in the template), `seed` (default 4) and `denovo_threads` (default 10). `known_gt` is read by no rule (see the comments in `workflow/rules/souporcell.smk`) |
| `params.vireo` | Optional. `call_ambient` (default `true`) passes `--callAmbientRNAs`, which writes `vireo/<capture_id>/prop_ambient.tsv`; `false` writes that file with `NA` for every cell (see Ambient RNA). `seed` (default none; 0 to 2**32 - 1) passes `--randSeed` |
| `params.qc` | Optional. `on_identity_mismatch`: `stop` (default) fails the run-record rule when the panel, the pileups, the donor file passed to vireo or a tool's donor list disagree; `record` writes the failure into `run.json` and lets the rule finish |
| `params.doublet` | Optional. `rate_per_1k` (doublet rate per 1,000 cells recovered, here barcodes demultiplexed, keyed by chip, from 10x's multiplet-rate table; default `standard: 0.008`, `HT: 0.004`) and `default_chip` (default `standard`). Used for `doublet_rate_loading` in `doublet_summary.csv` |
| `consumer_commit` | Optional. The commit of the repository that runs the module, copied into `run.json`. Quote it in YAML, so a commit of digits stays text |
| `ref.souporcell.genome_fasta` | Reference genome FASTA, matching the transcriptome used by `cellranger` |
| `containers.*` | Per-tool container images (replaces the old monolithic Demuxafy.sif): `bcftools`, `popscle` (demuxlet/freemuxlet), `vireo` (demux CLI), `vireosnp` (souporcell-genotyping + cell counts), `souporcell`, `r` (all R/Rmd rules), `demuxafy` (consensus/summary/assign scripts). See `config/template_config.yaml` and the recipes under [`containers/`](containers) |

Set `outs.reports` when the reports should be published alongside a dataset's other reports rather than buried in the data tree.
For example, in a dataset repository:

```yaml
outs:
  root: data/snp/demux/
  logs: logs/snp/demux
  reports: reports/snp_demux
```

### Sample sheets

`captures.csv` — one row per capture:

```csv
capture_id,pool_id,barcodes,bam,cells_captured,possible_live_cells
Mixed_1,Mixed_1,path/to/barcodes.tsv.gz,path/to/possorted_genome_bam.bam,15000,12000
```

`pool_id` is optional and is used only to group captures in the reports.
Leave it blank if the captures are not organised into named pools.
`cells_captured` and `possible_live_cells` are carried for provenance and are not read by the workflow.
An optional `chip` column (e.g. `standard`, `HT`) selects the capture's loading-curve doublet rate from `params.doublet.rate_per_1k`; blank uses `params.doublet.default_chip`.

`samples.csv` — one row per sample per capture:

```csv
sample_id,donor_id,capture_id
DONOR_1,DONOR_1,Mixed_1
DONOR_2,DONOR_2,Mixed_1
```

`sample_id` identifies the sample in the pool; `donor_id` identifies the genotype in the VCF.
They can differ: one donor can have samples in different captures, for example a primary and a metastasis pooled apart.
A donor appears once per capture, because genotypes cannot split its cells between two samples, and the workflow stops at the start if a `(capture_id, donor_id)` pair repeats.
The number of donors listed for a capture sets the number of clusters souporcell and freemuxlet look for, so this sheet must be complete.
vireo is told the number of donors in its donor file: the listed donors that have genotypes in the panel.

The donor-genotype panel and the BAM must satisfy a few tool requirements (all-autosome
coverage, matching contig order, a populated `R2` field for demuxlet) — see
[`docs/data_prep_requirements.md`](docs/data_prep_requirements.md).

## Running

### Preflight the inputs

Before a full run, validate each capture's donor panel against the
[input requirements](docs/data_prep_requirements.md):

```bash
snakemake check_inputs --workflow-profile profiles/workflow
```

This read-only check (one `check_panel` per capture) confirms the
`informative.vcf.gz` panel spans every autosome (chr1–chr22), carries an `R2`
INFO value on every site, and is contig-ordered to match Cell Ranger — the three
things that otherwise surface as cryptic popscle/demuxlet FATALs partway through
a run. It is not part of `rule all`, so running or skipping it cannot change any
demux result.

### The pipeline

This module is defined as a [Snakemake](https://snakemake.readthedocs.io/en/v7.32.3/) workflow.
The pipeline is roughly as follows. This is a simplification: each box stands for a
group of rules. The per-cell pileups are produced upstream by
[sc_pileup](https://github.com/swarbricklab/sc_pileup) and consumed here, so this
workflow starts from those pileups and the donor panel — it does not read the BAM
or run the pileup/split/merge steps itself (see the full rule graph above).

```mermaid
flowchart TB
    PANEL["donor panel<br/>informative.vcf.gz"]
    PLP["sc_pileup outputs<br/>(cellSNP · popscle · souporcell pileups)"]

    PLP --> DL["demuxlet"]
    PANEL --> DL
    PLP --> FM["freemuxlet"]
    PANEL --> FM
    PLP --> VI["vireo"]
    PANEL --> VI
    VI --> AMB["ambient RNA<br/>summary"]
    PLP --> SO["souporcell"]
    PANEL --> SO
    SO --> VS["vireoSNP<br/>cluster annotation"]

    DL --> DX
    FM --> DX
    VI --> DX
    SO --> DX
    DX["Demuxafy consensus"] --> ASSIGN
    VS --> ASSIGN

    ASSIGN["<b>sample_barcode_assignments.tsv</b><br/>per capture"] --> STATS["cell counts<br/>per sample"]
    ASSIGN --> COMB["combined_results.tsv<br/>all captures"]

    STATS --> REP["HTML reports"]
    AMB --> REP
    COMB --> REP
```

Run it from the root of the dataset repository:

```bash
bash modules/snp_demux/run_mod.sh
```

On NCI, `run_mod.sh` loads `singularity`, activates the `snakemake_7.32.4` environment and selects the cluster profiles under [`profiles/`](profiles), which submit each job to PBS.
Elsewhere it runs locally.
Any additional arguments are passed through to `snakemake`, so `--dry-run`, `--until` and friends work as usual.

The DAG is large — well over a hundred jobs per capture — so build it on a compute node rather than a login node.

After `snakemake` finishes, `run_mod.sh` does two clean-up steps:

1. Deletes the empty placeholder PNGs that `relabel_vireo` creates to trigger downstream rules when a capture has no unknown genotypes.
2. Appends the per-rule logs to `<outs.logs>.tar.gz` and removes the directory. This workflow produces tens of thousands of small log files, which is a real problem on a shared filesystem with an inode quota. The archive is appended to, not recreated, so an incremental run keeps the logs of every capture run previously. The logs of vireo, souporcell and troublet are also copied beside their outputs (see [Outputs](#outputs)), so they stay readable.

## Outputs

```
<outs.root>/
  demuxlet/<capture_id>/          per-method results
  freemuxlet/<capture_id>/
  souporcell/<capture_id>/
    clusters_tmp.tsv              souporcell's own best cluster and per-cluster log-probabilities, before troublet
    souporcell.log                copy of souporcell's log
    troublet.log                  copy of troublet's log: the cells it removed as doublets, round by round
    known/                        the second, de novo run: its clusters.tsv and the same three files
  souporcell/annotation/vireosnp/<capture_id>/
  vireo/<capture_id>/
    vireo_log.txt                 copy of vireo's _log.txt: the fit's logLik and allele-ratio (theta) parameters
    vireo_console.log             copy of vireo's console output: sites matched to the donor file, donor sizes
    sample_map.tsv                vireo's relabel map; 0 bytes when no donor is relabelled
    ambient_stats.csv             ambient RNA fraction, binned
    ambient_summary.csv
    ambient_plot.png
  assignment/<capture_id>/
    sample_barcode_assignments.tsv  one row per barcode, all five methods plus consensus
    cell_assignment.tsv
    all_cells_stats.tsv             cells per sample, including doublet and unassigned
    all_singlets_stats.tsv          cells per sample, singlets only
    doublet_summary.csv             one row: cross-donor doublet fraction + sample proportions
  assignment/report/
    combined_results.tsv            all captures, stamped with capture_id
    all_cells_stats_full.tsv
    all_singlets_stats_full.tsv
    doublet_summary.csv             all captures' doublet_summary.csv rows
  qc/<capture_id>/                  (outs.qc) diagnostic tables, and:
    run.json                        the run record: what the capture's run read, how it ran, what it wrote under qc/
    input_digests.tsv               the digests, counts and checks of the input files behind run.json
```

`sample_barcode_assignments.tsv` is the main result.

It also carries vireo's and souporcell's per-barcode posteriors, for
expression-based doublet detection downstream (e.g. scDblFinder
`knownDoublets`). Hard doublet calls undercount cross-donor doublets (low-UMI
barcodes, donor pairs with few informative SNPs), which is why the posteriors
are exported alongside them. Each tool's values are copied verbatim, and keep
its own names because they mean different things:

| column | source | meaning |
|---|---|---|
| `Vireo_prob_max` | vireo `prob_max` | posterior of the best singlet donor, joint with the doublet hypotheses |
| `Vireo_prob_doublet` | vireo `prob_doublet` | posterior of the most likely donor *pair* (the max over pairs, not their sum), under vireo's doublet prior: barcodes in the capture / 100,000, capped at 0.5 and not configurable |
| `Vireo_best_singlet` | vireo `best_singlet` | `sample_id` of the best singlet donor |
| `Souporcell_singlet_posterior` | troublet `singlet_posterior` | posterior of the best cluster, normalised over clusters (given a singlet) |
| `Souporcell_doublet_posterior` | troublet `doublet_posterior` | best donor pair vs best singlet, under troublet's doublet prior (0.5) |
| `Souporcell_best_singlet` | troublet per-cluster log-probabilities | `sample_id` of the best cluster, named as the consensus names it; `NA` if the cluster is unnamed |

The `*_best_singlet` columns hold `sample_id`s only, never cluster numbers or
unrelabelled vireo donors (those are `NA`). A barcode missing from a tool's
output is `NA` in that tool's columns. The values are copied verbatim into both
the per-capture table and the cohort roll-up (`assignment/report/combined_results.tsv`).

The two doublet columns use different priors: troublet's is 0.5, vireo's is
0.014 on the 1,400-barcode test fixture and 0.21 on a 21,000-barcode capture.
So compare them only after rescaling, and expect `Vireo_prob_doublet` for a
barcode to move if the barcode list changes (a stricter cell filter upstream, or
a subset).

`Souporcell_DropletType` is not troublet's own status. The consensus step
writes `doublet` there for a barcode troublet left `unassigned`, and for one it
assigned to a cluster with no donor name, so `doublet` can sit beside a
`Souporcell_doublet_posterior` below 0.9. troublet's own call is `doublet`
exactly when `Souporcell_doublet_posterior >= 0.9`.

souporcell's values reproduce exactly: the rule starts every cluster from the
donor genotypes (`--known_genotypes`), which draws no random numbers.

`doublet_summary.csv` records, per capture, the observed cross-donor doublet
rate (`doublet_rate_cross_donor`, `doublet_rate_cross_donor_posterior`) and
every declared sample's share of the consensus singlets (`sample_props`,
`same_donor_pair_prob`): the inputs for an expected total doublet rate. Every column is defined in the
[data dictionary](docs/data_dictionary.md#doublet_summarycsv).

It also carries the expected total and within-donor doublet rates
(`doublet_rate_total`, `doublet_rate_total_sd`, `doublet_rate_within_donor`)
that `mkobj` passes to scDblFinder as `dbr` / `dbr.sd`, and a loading-curve
check (`doublet_rate_loading`, `doublet_rate_vs_loading`). The rates are
biased low (missed cross-donor doublets, same-sample aggregates), except that
false cross-donor doublets push them up; see the data dictionary for
definitions, caveats and fallbacks.

> Note on reading these files: sample ids are frequently bare digits, so a TSV
> reader left to infer types will read `sample_id` as numeric for some captures
> and character for others, and the two then refuse to join. Always declare the
> expected column types.

### Diagnostic tables

Diagnostic tables are written under `outs.qc`: one folder per capture, `<outs.qc>/<capture_id>/`, and cohort roll-ups in `<outs.qc>/`.
`workflow/schemas/qc_columns.tsv` declares every table and column, with its key, type and definition, and the [data dictionary](docs/data_dictionary.md#tables-under-qc) gives the rules the tables follow; their missing values are empty, not `NA`.
`python workflow/scripts/qc_tables.py check-dir <outs.qc>` checks a finished folder against the dictionary, and `run_test.sh --check` runs it on the test fixture.

`<outs.qc>/<capture_id>/run.json` records each capture's run: digests and counts of the input files, the parameters and images, a digest of each souporcell solve's clusters and each table's content digest, with a `run_id` over the inputs and parameters. Every run checks that the capture's files belong together: each matrix against its row and barcode lists and its own header, each pileup's sites against the panel's records in order, the genotypes of `variants.vcf` against the panel's, the donor file passed to vireo against the panel's records at cellsnp-lite's positions, the two engines' barcodes against each other, and the donors of `known_genotypes.vcf` and of vireo against the sheet's donors that are panel samples. A disagreement fails the run-record rule unless `params.qc.on_identity_mismatch` is `record`; with the workflow profile's `keep-going`, every other job still runs and the delivered files are written, and the run exits with an error at the end. No rule of the record reads a temporary file (the donor file passed to vireo is recomputed with `subset_vcf`'s own steps), so `snakemake aggregate_qc --rerun-triggers mtime` adds the record to a finished run without re-running any tool; the data dictionary says what the default triggers re-plan there. With `deps.pileup_run_record`, the digests are also compared with sc_pileup's own record, the only check that sees an axis or a matrix swapped for another of the same shape. The [data dictionary](docs/data_dictionary.md#qccapture_idrunjson) defines every field and gives each digest's recipe.

## Reports

The workflow renders a set of linked HTML pages under `outs.reports`:

```
<outs.reports>/
  index.html
  captures/<capture_id>.html
  metrics/<capture_id>.tsv
```

`index.html` is the landing page:

- **Overview** — singlet fraction across all captures, and a callout naming any declared sample that was not recovered as a singlet.
- **By capture** — one row per capture.
- **By sample** — one row per sample per capture, so searching a sample id finds every capture it appears in, plus a listing of samples spanning more than one capture.

Both tables are filterable per column and export to CSV, and every capture id links through to its page.

Each capture page covers:

- **Summary** — barcodes, singlets, doublets, unassigned, samples declared vs recovered, ambient RNA.
- **Cell counts by sample** — as a share of all barcodes and as a share of singlets.
- **Ambient RNA** — the binned distribution, plus vireo's genotype-distance figure.
- **Agreement between methods** — the calls each method made, how many methods back the consensus for each barcode, and the pairwise concordance between methods.
- **Method diagnostics** — the freemuxlet correlation and vireoSNP matching heatmaps.

Figures are embedded rather than linked, so a capture page can be sent on its own.

The `metrics/<capture_id>.tsv` files are the per-capture roll-up that both the capture page and the index read, so the two cannot disagree.

## Reproducibility

Every rule runs in a pinned container (the Demuxafy-toolchain images are pinned to
the exact versions the retired `Demuxafy.sif` shipped), and all demultiplexing
**calls** reproduce byte-for-byte given the same frozen pileups + panel. The one
output that is *not* bit-reproducible is vireo's ambient-RNA proportion QC
(`--callAmbientRNAs` uses multithreaded, non-associative float reductions) — it
does not affect any donor assignment. See
[`docs/reproducibility.md`](docs/reproducibility.md) for the container pins, the
full list of what is / isn't reproducible, and how the container split was
verified against the `Demuxafy.sif` baseline.

## Validation

Reproducibility (above) proves **determinism**; separately the pipeline is validated
for **correctness**. On the *full* OneK1K pool, `sc_pileup → snp_demux` reproduces the
per-method demultiplexing numbers Neavin et al. publish for Demuxafy: freemuxlet and
souporcell match at default settings, and vireo matches once cellSNP thresholds are
matched to theirs. The comparison tables, methodology, and the one-off full-depth run
configs (`config/test_config.full{,_neavin}.yaml`) are in
[`docs/validation/demuxafy_consistency.md`](docs/validation/demuxafy_consistency.md).
