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
