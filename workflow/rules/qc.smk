# ==================================
# qc: diagnostic tables under outs.qc
# ----------------------------------
# One block per table: the rule that writes it, then its entry in QC_TABLES.
# QC_TABLES, QC_DICTIONARY and qc_path are defined in common.smk. Tables go to
# <outs.qc>/{capture_id}/, with capture_id as their first column.
# ==================================

# --- The run record --------------------------------------------------------------
# qc/{capture_id}/run.json says what a capture's run read, how it ran and what it
# wrote. qc_input_digests reads every input file of the capture, records digests
# and counts, and checks the files against each other; qc_run_record adds the
# parameters, the souporcell solves and every table in QC_TABLES.
# aggregate_qc (rules/aggregate.smk) puts both in rule all, so the checks run in
# every run. Both read kept files only. docs/data_dictionary.md ("run.json")
# defines each field and digest.


rule qc_input_digests:
    input:
        panel=panel_vcf(),
        # The donor file vireo reads (subset_vcf) is temporary, so the script
        # recomputes it from subset_vcf's own inputs, with its steps. No qc rule
        # takes a temporary file as input: on a finished run it would send
        # subset_vcf, and vireo after it, back to work.
        donor_panel=rules.subset_vcf.input.vcf,
        donor_panel_index=rules.subset_vcf.input.idx,
        donor_sites=rules.subset_vcf.input.base,
        cellsnp_base=pileup_path("cellsnp", "cellSNP.base.vcf.gz"),
        cellsnp_barcodes=pileup_path("cellsnp", "cellSNP.samples.tsv"),
        cellsnp_ad=pileup_path("cellsnp", "cellSNP.tag.AD.mtx"),
        cellsnp_dp=pileup_path("cellsnp", "cellSNP.tag.DP.mtx"),
        souporcell_barcodes=pileup_path("souporcell", "barcodes.tsv"),
        souporcell_variants=pileup_path("souporcell", "variants.vcf"),
        souporcell_ref=pileup_path("souporcell", "ref.mtx"),
        souporcell_alt=pileup_path("souporcell", "alt.mtx"),
        # Read only when demuxlet or freemuxlet runs.
        popscle=qc_popscle_files,
    output:
        # Kept, so a rerun of qc_run_record (for a newly registered table, say)
        # does not read every input file again.
        digests=qc_path("input_digests.tsv"),
    log:
        logs / "qc/{capture_id}/input_digests.log",
    container:
        config["containers"]["bcftools"]
    params:
        donor_ids=rules.subset_vcf.params.donor_ids,
        on_mismatch=QC_ON_IDENTITY_MISMATCH,
    script:
        "../scripts/qc_input_digests.sh"


rule qc_run_record:
    input:
        digests=rules.qc_input_digests.output.digests,
        clusters_known_genotypes=rules.souporcell_troublet.output.clusters,
        clusters_de_novo=rules.souporcell_troublet_known.output.clusters,
        cellsnp_barcodes=pileup_path("cellsnp", "cellSNP.samples.tsv"),
        souporcell_barcodes=pileup_path("souporcell", "barcodes.tsv"),
        # Each tool's donor list, from kept outputs: the known-genotypes file
        # (demuxlet, the cluster annotation and the consensus read it) and the
        # donor columns of vireo's singlet probabilities.
        known_genotypes=rules.known_genotypes.output.vcf,
        vireo_donors=rules.relabel_vireo.output.prob_singlet,
        dictionary=QC_DICTIONARY,
        tables=qc_table_files,
        pileup_record=qc_pileup_record,
    output:
        record=qc_path("run.json"),
    log:
        logs / "qc/{capture_id}/run_record.log",
    container:
        config["containers"]["vireosnp"]
    params:
        # Read when the job is built, after every table block below has
        # appended its entry.
        tables=lambda wildcards: QC_TABLES,
        parameters=qc_run_parameters(),
        containers=config["containers"],
        solves=QC_SOLVES,
        sheet_rows=qc_sheet_rows,
        capture_row=qc_capture_row,
        sex_calls=sex_path(),
        consumer_commit=CONSUMER_COMMIT,
        on_mismatch=QC_ON_IDENTITY_MISMATCH,
    script:
        "../scripts/qc_run_record.py"


# ----------------------------------
# cells.demux: one row per barcode, the hierarchy's call beside the delivered one
# ----------------------------------
# Rows are the union of the consensus table, both pileup engines' barcode axes
# and the delivered cell_assignment.tsv, with a flag per set. The delivered
# columns are read under the reader contract named in scripts/qc_cells.py.
# On a run folder made with the cluster map (hierarchical_clusters.tsv) and left
# unchanged since, this rule is the only job planned. On a run made before the
# map, Snakemake re-runs hierarchical_consensus first (a script, seconds); an
# input edited after the run re-plans whatever reads it, as for any target.
# Every input is a file a finished run keeps. The dictionary is ancient(): a
# table added to it by another rule does not re-run this one.
rule qc_cells:
    input:
        hier=rules.hierarchical_consensus.output.hier,
        clusters=rules.hierarchical_consensus.output.clusters,
        vireo=rules.relabel_vireo.output.donor_ids,
        souporcell=rules.souporcell_troublet.output.clusters,
        cellsnp_barcodes=pileup_path("cellsnp", "cellSNP.samples.tsv"),
        vartrix_barcodes=pileup_path("souporcell", "barcodes.tsv"),
        cell_assignment=rules.wrangle_demuxafy_assignments.output.cell_assignment,
        sample_barcode_assignments=rules.wrangle_demuxafy_assignments.output.sample_barcode_assignments,
        samples=config["deps"]["samples"],
        dictionary=ancient(QC_DICTIONARY),
    output:
        table=qc_path("cells.demux.tsv.gz"),
    log:
        logs / "qc/{capture_id}/qc_cells.log",
    container:
        config["containers"]["vireosnp"]
    script:
        "../scripts/qc_cells.py"


QC_TABLES.append(
    {
        "name": "cells.demux.tsv.gz",
        "rule": "qc_cells",
        "domain": "predemux_cells",
        # Copied into run.json: the reader the delivered columns are read as.
        # It repeats READER_CONTRACT of scripts/qc_cells.py, and a unit test
        # keeps the two equal.
        "reader_contract": {
            "repository": "swarbricklab/mkobj",
            "path": "workflow/scripts/capture_io.py",
            "function": "load_assignments",
            "commit": "c581988d000950844f751bae266777a4128e57be",
        },
    }
)


# ----------------------------------
# calls.demux.tsv.gz: each method's own call per barcode, with its evidence
# ----------------------------------
# One row per barcode, method and solve. vireo's rows read its kept donor_ids.tsv
# and both probability tables, which no other rule reads: the largest and the
# summed pair posterior, the pair rebuilt from the pair columns beside vireo's own
# pair text, and a cause for each unassigned call. vireo always runs with as many
# donors as its donor file holds, so its solve is known_genotypes.
# souporcell's rows read troublet's clusters.tsv and souporcell's clusters_tmp.tsv
# of each solve. The input names set the solve: the first run is known_genotypes
# and the run under known/ de_novo. Each method's call is compared with the
# delivered sample_barcode_assignments.tsv (only souporcell's first solve feeds
# it). Every input is a file a run keeps. The clusters_tmp.tsv paths are params,
# not inputs: a run made before the file was kept has none, and as an input it
# would send souporcell, troublet and every later rule back to run. Troublet
# reads the file, so a fresh run has it before this rule starts; without it the
# two clustering columns are empty and evidence_status says so. The delivered
# input brings the Demuxafy chain into this rule's DAG. On a run folder made by
# this version, or with --rerun-triggers mtime, this rule is the only job
# planned; under the default triggers a script rule upstream re-plans when its
# script file is newer than its outputs, as after a fresh clone of the module.
# The dictionary is ancient(): a table added to it by another rule does not
# re-run this one.
rule qc_calls:
    input:
        dictionary=ancient(QC_DICTIONARY),
        vireo_donor_ids=rules.relabel_vireo.output.donor_ids,
        vireo_prob_singlet=rules.relabel_vireo.output.prob_singlet,
        vireo_prob_doublet=rules.relabel_vireo.output.prob_doublet,
        souporcell_known_genotypes_clusters=rules.souporcell_troublet.output.clusters,
        souporcell_de_novo_clusters=rules.souporcell_troublet_known.output.clusters,
        delivered=rules.wrangle_demuxafy_assignments.output.sample_barcode_assignments,
    output:
        table=qc_path("calls.demux.tsv.gz"),
    log:
        logs / "qc/{capture_id}/qc_calls.log",
    container:
        config["containers"]["vireosnp"]
    params:
        souporcell_known_genotypes_clusters_tmp=rules.souporcell_cluster.output.clusters_tmp,
        souporcell_de_novo_clusters_tmp=rules.souporcell_cluster_known.output.clusters_tmp,
    script:
        "../scripts/qc_calls.py"


QC_TABLES.append(
    {"name": "calls.demux.tsv.gz", "rule": "qc_calls", "domain": "predemux_cells"}
)


# ----------------------------------
# clusters.demux.tsv: every souporcell cluster of both solves
# ----------------------------------
# One row per cluster each souporcell solve was asked for (0 to k-1), an empty
# cluster included: troublet's counts and vireo's calls of the cluster's
# singlets. For the solve that feeds Demuxafy's vote and the cluster names,
# also the three names the cluster has been given (the consensus's, annotate.py's
# and Demuxafy's) and the share of its singlets whose vireo best donor is each
# name. The solve labels are the names of the two souporcell inputs, listed in
# params.solves with that solve first; the script reads no solve from a path.
# Every input is a file a finished run keeps. The dictionary is ancient(): a
# table added to it by another rule does not re-run this one.
rule qc_clusters:
    input:
        known_genotypes=rules.souporcell_troublet.output.clusters,
        de_novo=rules.souporcell_troublet_known.output.clusters,
        vireo=rules.relabel_vireo.output.donor_ids,
        consensus=rules.hierarchical_consensus.output.hier,
        cluster_map=rules.hierarchical_consensus.output.clusters,
        annotate_matched=rules.vireosnp.output.scores_matched,
        annotate_full=rules.vireosnp.output.scores_full,
        annotate_final=rules.vireosnp.output.final_sample_cluster_mappings,
        delivered=rules.wrangle_demuxafy_assignments.output.sample_barcode_assignments,
        samples=config["deps"]["samples"],
        dictionary=ancient(QC_DICTIONARY),
    output:
        table=qc_path("clusters.demux.tsv"),
    log:
        logs / "qc/{capture_id}/qc_clusters.log",
    container:
        config["containers"]["vireosnp"]
    params:
        solves=["known_genotypes", "de_novo"],
        # The number of clusters both solves were asked for, from the same function.
        k=get_number_of_samples_in_capture_pool,
    script:
        "../scripts/qc_clusters.py"


QC_TABLES.append(
    {"name": "clusters.demux.tsv", "rule": "qc_clusters", "domain": "clusters"}
)


# ----------------------------------
# donors.demux.tsv: every donor of the capture and where it shows up
# ----------------------------------
# One row per donor the capture's sheet rows list, with or without a genotype
# column in the panel, and per donor that the panel or a call set names without a
# sheet row. Membership of the roster and of the panel's sample columns, then
# counts from each call set with its own status: vireo's calls, the consensus's
# tiers, the delivered singlets, and the clusters of one souporcell solve under
# each name (from clusters.demux.tsv). Counts only, no cut point or class label.
# Every input is a file a finished run keeps. The dictionary is ancient(): a
# table added to it by another rule does not re-run this one.
rule qc_donors:
    input:
        samples=config["deps"]["samples"],
        panel=panel_vcf(),
        vireo=rules.relabel_vireo.output.donor_ids,
        consensus=rules.hierarchical_consensus.output.hier,
        delivered=rules.wrangle_demuxafy_assignments.output.cell_assignment,
        clusters=rules.qc_clusters.output.table,
        dictionary=ancient(QC_DICTIONARY),
    output:
        table=qc_path("donors.demux.tsv"),
    log:
        logs / "qc/{capture_id}/qc_donors.log",
    container:
        config["containers"]["vireosnp"]
    params:
        # The solve of clusters.demux.tsv whose clusters are counted: the one that
        # feeds Demuxafy's vote and the cluster names.
        solve="known_genotypes",
    script:
        "../scripts/qc_donors.py"


QC_TABLES.append({"name": "donors.demux.tsv", "rule": "qc_donors", "domain": "donors"})
