# Hierarchical, sex-aware, WGS+micro demux — design

**Branch:** `hierarchical-sex-consensus` (module `swarbricklab/snp_demux`).
**Status:** design + implementation in progress. This doc is the PR narrative.

## Motivation — the failure taxonomy

An investigation into the previous **micro-only** production run (see the consuming
workspace `bcarc_chromium/data/snp/experiments/overnight/ANALYSIS_HANDOFF.md`) sorted
every hard capture into three failure modes:

1. **MAF-culling of minority-donor sites.** A donor's private site has pooled AF ≈
   (cell-fraction × 0.5), so `minMAF 0.1` systematically culled the distinctive sites of
   spike-ins / small donors (keep@0.1: DONOR_J = 1 %, PBMC = 2–10 % vs majority donors 80 %).
   *Fixable:* pile up at `minMAF 0`; add WGS density (15–27× more surviving sites).
2. **Genuinely too few cells** (DONOR_J/Pool_5d, DONOR_G): no signal at any MAF, negative de-novo
   silhouette. *Not fixable by genotyping — flag.*
3. **Pool-wide ambient contamination** (DONOR_Q/P1b, Pool_9a): 16 % of souporcell singlets carry
   a high doublet-posterior, and confident vs uncertain singlets show *no* separation in vireo
   `prob_doublet` (both ≈ 0.45). *Not fixable by genotyping — flag as low-quality.*

**The structural lesson:** the old Demuxafy consensus is a *symmetric* vote
(`Combine_Results.R --method AtLeastHalfSinglet`). When souporcell de-novo **recovers** a
minority donor as a clean cluster but genotype-based vireo **fails to label** it, the two
"disagree" and the cell is dropped. Recovery and labelling must be decoupled:

> **De-novo clustering decides *which cells group together* (recovery); genotypes decide
> *which donor a group is* (labelling). Keep recovered cells even when the label is weak,
> and report recovery-confidence and label-confidence separately.**

Success is **not** "assign every cell" — it is "assign confidently where the data allows and
flag honestly where it does not."

## What we can and cannot get

Incoming WGS (a few weeks): the upcoming sample list + **PBMC-6**. That upgrades **36/138**
pools to full-WGS (PBMC-6 alone flips +24, being the shared spike-in). The remaining difficult
donors (**DONOR_U, DONOR_I, DONOR_P, DONOR_D, DONOR_J**) **cannot** be WGS'd (insufficient material), so their
pools stay permanently mixed (WGS majority + micro-only minority). The method must therefore
resolve a **micro-only minority donor against a WGS majority** — and upgrade automatically when
the WGS lands, with no code change.

## Strategy

### A. Genotype panel — principled WGS+micro, adaptive per pool (UPSTREAM)

The module already consumes a per-pool panel at `panel_root/<capture_id>/informative.vcf.gz`
(the `deps.vcf` key is dead). Panel construction stays **upstream** in the consuming
workspace's `build_informative_panels`; this module is source-agnostic. The panel is built as:

- **Tier 1 — discriminative core:** sites where *every* pool donor has a real call. Full-WGS
  pool → WGS intersection (dense); mixed pool → WGS ∩ micro (every donor genuinely typed, **no
  `./.` confound**). This is the "one common complete site set" and drives distinctiveness +
  the primary genotype match.
- **Tier 2 — WGS boost (missingness-aware, A/B):** WGS-private sites present only for WGS
  donors, micro donors explicit `./.`. Consumed *only* by vireo (which models missing GTs),
  never by the distinctiveness metric. Sharpens the WGS majority so a micro-only minority
  falls out by elimination. Shipped as a panel A/B, not the default.

Pileup at `minMAF 0` (retain minority sites) — already the cohort default.

### B0. Configurable tool set

`params.tools` (subset of `{souporcell, vireo, demuxlet, freemuxlet}`, default all four)
selects which per-cell demux tools run. `rule all`, the per-tool aggregates, and the Demuxafy
consensus adapt: only enabled tools are required/passed to `Combine_Results.R`, and `--ref` is
chosen from the enabled set (Vireo > Souporcell). Demuxafy needs ≥2 tools or it fails fast with
an actionable message. This lets a workspace without popscle pileups run `[souporcell, vireo]`
end-to-end (both consensuses + report) without demuxlet/freemuxlet.

### B. Pipeline — souporcell twice + vireo + hierarchical consensus (ALONGSIDE Demuxafy)

- **souporcell, first run** (existing `souporcell.smk`) — the recovery backbone. Keep.
- **souporcell, second run** (NEW second mode) — de novo, with no genotypes, for a partition to
  compare against the first run's. Writes to a parallel `souporcell/{c}/known/…` path.

  *Implementation note.* The first souporcell run passes `--known_genotypes` (`variants.vcf`
  carries the donor columns), so it starts from genotypes and is not de novo. A genotype start
  draws no random number, so one solve gives the same output as 100 restarts, and the rule runs
  one. The second run passes no genotypes and runs de novo: `params.souporcell.restarts`, `seed`
  and `denovo_threads` set it, and its result depends on all three. It feeds only the
  `denovo_known_agree` column of `hierarchical_consensus.tsv`, which compares the
  genotype-started first run with the de novo one. The run keeps the `souporcell/{c}/known/`
  path, and the column keeps its name.
- **vireo** genotype-based (existing) — per-cell donor + `prob_doublet`.
- **vireosnp** cluster↔genotype matcher (existing `annotate.py`) — the `GPb_diff` margin.
- **Demuxafy `Combine_Results.R`** — **kept, unchanged**, runs in parallel for head-to-head.
- **NEW hierarchical consensus** (`hierarchical_consensus.smk`) — consumes the same per-tool
  inputs plus vireosnp `clusters_annotated.tsv` and the sex join, and emits
  `assignment/{c}/hierarchical_consensus.tsv` with **separate `recovery_confidence` and
  `label_confidence`** columns. Decision order:
  1. **cluster membership** from de-novo souporcell (high trust);
  2. **cluster→donor label** = genotype margin (vireosnp `GPb_diff` + vireo), **sex-constrained**;
  3. **per-cell confidence** = f(cluster posterior, genotype margin, sex agreement);
  4. **doublet** = souporcell doublet-posterior ∨ vireo `prob_doublet` ∨ sex-conflict.
  Cells de-novo recovers with a weak label are kept as `recovered / low-confidence-label`,
  never silently dropped. Agreement between the two souporcell modes and vireo is a per-cluster
  QC signal, not a gate.

### C. Sex-per-barcode — cross-check *and* integrated prior

Per-barcode sex calls already exist upstream
(`data/cellranger/count/predemux/<capture>/sex_calls.csv`:
`barcode,…,sex_call∈{female,male,no_signal},confidence`). **Donor sex is derived from the
panel itself** (chrX heterozygosity / chrY calls) — no external metadata, fully principled.

- **Constraint:** aggregate high-confidence per-barcode sex per de-novo cluster; a cluster's
  donor must match its sex. This partitions the pool into within-sex subproblems and **breaks
  low-margin ties** — the direct attack on the "flat cluster" problem.
- **QC:** cells whose sex conflicts with the assigned donor's sex, or `no_signal` enrichment,
  flag doublet/ambient. Sex-signal degradation is itself an ambient metric (expected on P1b).

### D. Reports (every capture, every round) — as QC gates, not just diagnostics

Donor **distinctiveness** (Tier-1 unique sites, VCF vs scRNA-detectable, with the MAF-impact
curve), **PCA/UMAP** coloured by de-novo cluster, per-cluster **silhouette**, cluster↔donor
`GPb_diff` margin tables, **sex-concordance**, ambient/doublet fractions. Silhouette +
distinctiveness become gates that decide *trusted* vs *flagged* per pool.

### E. Iterative refinement (the rescue for un-WGS-able minorities)

- **Round 1:** full pipeline → confident cells, flagged clusters, doublet/ambient set.
- **Round 2:** (a) drop flagged doublet/ambient barcodes, re-cluster the clean set (sharper
  separation; marginal help for ambient pools); (b) **build an empirical consensus genotype per
  de-novo cluster from Round-1 confident cells, then match *that* to the micro panel.** A
  pooled-cell empirical genotype is far denser than any single-cell readout — the principled way
  to label a weak micro-only donor (DONOR_D/DONOR_I/DONOR_P/DONOR_U). This is where the biggest gains on the
  un-WGS-able donors will come from.
- **Leave-one-out** per pool: drop each majority donor, confirm the minority cluster survives as
  novel/unassigned (distinct ✓) rather than being absorbed (not separable ✗). Also detects swaps.

### F. Forward-compatibility

Panel build is parameterised by per-donor source availability, so when the WGS lands a re-run
upgrades 36 pools mixed→full-WGS automatically; the un-WGS-able difficult donors stay on the
mixed path. Round-1 artifacts (empirical cluster genotypes, margin tables) are durable so Round-2
and the WGS upgrade reuse them.

## Tuning experiments (pilot on the 6-pool shortlist first)

Shortlist spread: 2 full-WGS, 2 mixed-recoverable (Pool_7, Pool15), 2 quality-limited (P1b,
Pool_5d). Settle these knobs before cohort-scale compute:

1. **Panel A/B** — Tier-1 vs Tier-1+2 boost → margin on mixed pools.
2. **k / overclustering** — k=n vs k=n+2-then-merge → does overclustering isolate ambient/doublet?
3. **Sex-prior ablation** — assignment ± sex constraint → Δ margin on low-margin clusters.
4. **Empirical-genotype rescue** — quantify Round-2 boost on the un-WGS-able donors.
5. **Ambient denoise** — cellbender / soup ambient correction on P1b/9a → Δ silhouette.
6. **Min-cell floor** — sweep donor cell-count vs recoverability → auto-flag threshold (DONOR_J anchors it).

## Implementation map (files touched / added in this module)

| change | file(s) | note |
|---|---|---|
| souporcell known-GT second mode | `workflow/rules/souporcell.smk` (+ parallel troublet/consensus → `souporcell/{c}/known/`) | de-novo run stays as-is |
| hierarchical consensus rule | **NEW** `workflow/rules/hierarchical_consensus.smk` + `workflow/scripts/hierarchical_consensus.py` | runs alongside `demuxafy` |
| sex-call input + join | `workflow/rules/common.smk` (`sex_path` helper, `deps.sex_calls`), **NEW** `workflow/scripts/join_sex.py` | CSV keyed on capture |
| report panels (distinctiveness/UMAP/silhouette) | **NEW** `workflow/scripts/report_variant_embedding.py` + `report_distinctiveness.py`; inputs added to `report.smk`/`report_capture.Rmd` | py via `envs/vireosnp.yaml` (pandas/matplotlib) |
| leave-one-out validator | **NEW** `workflow/scripts/leave_one_out.py` + optional rule (diagnostic target) | per-pool QC |
| config keys | `config/template_config.yaml` (+ consuming workspace config) | `deps.sex_calls`, `params.hierarchical.*`, `params.souporcell.known_gt: true`, panel tier flag |
| aggregate/targets | `workflow/rules/aggregate.smk`, `Snakefile` | new `aggregate_hier` sentinel; keep the 5 existing |

Demuxafy's `demuxafy.smk` / `Combine_Results.R` path is **not modified** — the hierarchical
consensus is additive so the PR can show both side by side.

## Output files

The rule `hierarchical_consensus` writes two tables per capture. The delivered
files (`cell_assignment.tsv`, `sample_barcode_assignments.tsv`) come from
Demuxafy's vote and read neither. The negative test (`negative_test.py`) reads
`hierarchical_consensus.tsv` by column name.

Both tables write a boolean as `True` or `False` and a missing value as the
empty string.

### `assignment/<capture_id>/hierarchical_consensus.tsv`

One row per barcode of souporcell's first solve, then the barcodes that only
vireo has. The first eleven columns are those listed in the script's header,
ending with `status`. Eight diagnostic columns follow `status`. They record
how the status was reached, and the script never reads them back.

| Column | Values | Meaning |
|---|---|---|
| `backbone` | `vireo`, `vireo_doublet`, `recovered`, `none` | Where the donor came from before the doublet check: vireo's donor, vireo's doublet call, a souporcell cluster, or nowhere |
| `recovery_rule` | `by_elimination`, `cluster`, `weak_vireo_confirmed`, empty | The recovery branch that chose the donor. `by_elimination` and `cluster` stay when a doublet signal fires later; `weak_vireo_confirmed` appears only with status `recovered` |
| `path_donor` | donor id, empty | The donor the path chose, before a doublet flag or an unassigned branch replaced it; empty where the path chose none |
| `doublet_sig_vireo` | `True`, `False` | vireo's `donor_id` is `doublet`, or its `prob_doublet` is above 0.9 |
| `doublet_sig_vireo_ignored` | `True`, `False` | `doublet_sig_vireo` is set and `backbone` is `recovered`, so the flag left it out |
| `doublet_sig_souporcell` | `True`, `False` | troublet's status in the first solve is `doublet` |
| `doublet_sig_sex` | `True`, `False` | The cell's confident sex call conflicts with the panel sex of `path_donor` |
| `donor_sex` | `male`, `female`, `unknown` | Panel sex of `path_donor`; `unknown` where the path chose no donor or the panel cannot tell |

The three recovery rules:

- `by_elimination`: souporcell calls the cell a singlet of a cluster that
  vireoSNP annotated as a donor absent from the GPb_diff matrix
  (`by_elimination_override` `True` in the cluster map). That donor overrides
  vireo and the map's `recovery_donor`.
- `cluster`: vireo left the cell unassigned or does not list it, and the cell
  takes its cluster's `recovery_donor`. In a cluster under `min_cells_floor`
  the status is `low_cell`.
- `weak_vireo_confirmed`: vireo named a donor with `prob_max` under 0.9, and the
  cluster's `recovery_donor` is the same donor. The status is `recovered`.

`doublet_flag` is `True` exactly when `doublet_sig_vireo` is set and not
ignored, or when `doublet_sig_souporcell` or `doublet_sig_sex` is set. A status
reads with its path. For example, `status` `recovered` with `recovery_rule`
`cluster` is a cell vireo left unassigned that took its cluster's donor, and
`status` `doublet` with only `doublet_sig_souporcell` set is a doublet on
troublet's call alone.

### `assignment/<capture_id>/hierarchical_clusters.tsv`

The map from souporcell clusters to recovery donors that the consensus builds
for the `recovered` tier, with whether the by-elimination override replaces the
map's donor for the cluster's cells. One row per cluster of souporcell's first solve:
every cluster with a log-probability column in `clusters.tsv`, a singlet member
or a GPb_diff column, including a cluster with no recovery donor. Rows are in
numeric cluster order.

| Column | Meaning |
|---|---|
| `cluster` | The cluster id of souporcell's first solve |
| `n_members` | troublet singlets in the cluster |
| `recovery_donor` | The donor the map gives the cluster; empty if none. Where `by_elimination_override` is `True`, the cluster's singlets take `annotate_label` instead, and no cell takes this donor |
| `recovery_label_confidence` | The `label_confidence` a cell of the cluster starts from when it is recovered, from the cluster or by elimination, to four decimal places |
| `recovery_source` | The rule that named the cluster: `vireo_majority`, `by_elimination`, `gpb_best` or `annotate_majority`; empty if none |
| `n_votes_donor` | Confident vireo singlets in the cluster that name `recovery_donor`; empty without a recovery donor |
| `n_votes` | Confident vireo singlets in the cluster, any donor |
| `gpb_label` | The genotyped donor with the lowest GPb_diff, after the sex re-rank |
| `gpb_margin` | The second-lowest GPb_diff less the lowest, before the sex re-rank (the margin that `gpb_best` scales by), to six significant figures; `inf` with one donor |
| `annotate_label` | The donor most of the cluster's barcodes carry in `clusters_annotated.tsv` |
| `cluster_sex` | The majority of the members' confident sex calls; empty for a cluster with no member |
| `cluster_sex_resolved` | `True` where the cluster's sex changed or confirmed `gpb_label`; empty without a GPb_diff column |
| `second_run_majority_cluster` | The members' most common `assignment` in the second souporcell run, behind `denovo_known_agree`. It is a pair such as `5/3` where most of them are doublets there; empty without a second run |
| `gpb_label_before_sex` | The genotyped donor with the lowest GPb_diff, before the sex re-rank |
| `by_elimination_override` | `True` where `annotate_label` is a donor absent from the GPb_diff matrix, the condition of the by-elimination override, so the cluster's singlets take `annotate_label`; `False` where `annotate_label` is in the matrix; empty without an annotation |

The four sources are tried in this order:

1. `vireo_majority`: the donor most of the cluster's confident vireo singlets
   carry (`prob_max` 0.9 or more). `n_votes_donor` of `n_votes` is that count.
2. `by_elimination`: no confident vote, and vireoSNP annotated the cluster as a
   donor absent from the GPb_diff matrix.
3. `gpb_best`: `gpb_label`, with a confidence scaled by `gpb_margin`.
4. `annotate_majority`: `annotate_label`.

A cell's `recovery_rule` and its cluster's `recovery_source` can differ. The
by-elimination override reads the cluster's vireoSNP annotation, not the map.
Where `by_elimination_override` is `True`, the cluster's souporcell singlets take
`annotate_label` even when confident vireo singlets gave the cluster a
`vireo_majority` donor, and they start from the cluster's
`recovery_label_confidence`.
