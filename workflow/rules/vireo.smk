# cellSNP-lite pileups are produced upstream by sc_pileup (engine `cellsnp`) and
# consumed here via pileup_path(...); this stage no longer runs cellsnp-lite.


rule subset_vcf:
    input:
        # Per-pool informative panel from sc_pileup (already pool-subset +
        # informative-filtered); here we further intersect with the cellSNP base
        # sites actually piled in this capture.
        vcf=panel_vcf(),
        idx=panel_vcf(".csi"),
        base=pileup_path("cellsnp", "cellSNP.base.vcf.gz"),
    output:
        donor_subset=temp(out_dir / "vireo/tmp/{capture_id}/donor_subset.vcf"),
    log:
        logs / "subset_vcf/subset_{capture_id}.log",
    container:
        config["containers"]["bcftools"]
    params:
        donor_ids=get_donors_in_capture,
    shell:
        """
        # Select only the declared pool donors ACTUALLY PRESENT in the panel
        # (declared ∩ panel samples). A donor absent from every genotype source
        # is OMITTED from the panel by build_harmonized_panel.sh; the previous
        # `--samples <declared> --force-samples` RE-ADDED it here as an all-./.
        # column, which vireo treats as an unknown catch-all donor and bleeds a
        # dominant donor's fringe cells into (the by-elimination donor is instead
        # recovered downstream via souporcell + vireoSNP + hierarchical_consensus).
        # Mirrors the known_genotypes rule, membership test included (see
        # split.smk: no pipe, a failing bcftools query stops the rule).
        avail=$(bcftools query -l {input.vcf})
        keep=""
        for d in $(echo {params.donor_ids} | tr ',' ' '); do
            case $'\\n'"$avail"$'\\n' in *$'\\n'"$d"$'\\n'*) keep="$keep,$d" ;; esac
        done
        keep=${{keep#,}}
        echo "subset_vcf {wildcards.capture_id}: declared=[{params.donor_ids}] kept=[$keep]" >{log}
        bcftools view {input.vcf} \
            --regions-file {input.base} \
            --samples "$keep" \
            -Ov -o {output.donor_subset} \
            2>>{log}
        """


# This rule runs the vireo algorithm to estimate the probability of each cell being a doublet or singlet,
# and assigns donor IDs to cells based on their genotype data.


rule vireo:
    input:
        base=pileup_path("cellsnp", "cellSNP.base.vcf.gz"),
        samples=pileup_path("cellsnp", "cellSNP.samples.tsv"),
        ad_mtx=pileup_path("cellsnp", "cellSNP.tag.AD.mtx"),
        dp_mtx=pileup_path("cellsnp", "cellSNP.tag.DP.mtx"),
        donor_vcf=rules.subset_vcf.output.donor_subset,
    output:
        donor_ids=temp(out_dir / "vireo/tmp/{capture_id}/donor_ids.tsv"),
        fig_est=temp(out_dir / "vireo/tmp/{capture_id}/fig_GT_distance_estimated.pdf"),
        fig_input=temp(out_dir / "vireo/tmp/{capture_id}/fig_GT_distance_input.pdf"),  # only for unknown genotypes
        prob_doublet=temp(out_dir / "vireo/tmp/{capture_id}/prob_doublet.tsv.gz"),
        prob_singlet=temp(out_dir / "vireo/tmp/{capture_id}/prob_singlet.tsv.gz"),
        prop_ambient=temp(out_dir / "vireo/tmp/{capture_id}/prop_ambient.tsv"),
        summary=temp(out_dir / "vireo/tmp/{capture_id}/summary.tsv"),
        vcf=temp(out_dir / "vireo/tmp/{capture_id}/GT_donors.vireo.vcf.gz"),  # only for unknown genotypes
        # Kept copies of the two logs below (run_mod.sh archives the log folder
        # and deletes it): _log.txt holds the fit's logLik and the allele-ratio
        # (theta) parameters, the console log the matched sites and donor sizes.
        # Not requested by rule all, as for souporcell's kept files.
        vireo_log=out_dir / "vireo/{capture_id}/vireo_log.txt",
        vireo_console=out_dir / "vireo/{capture_id}/vireo_console.log",
    log:
        console=logs / "vireo/{capture_id}.console.log",
        vireo=logs / "vireo/{capture_id}_log.txt",
    container:
        config["containers"]["vireo"]
    params:
        field="GT",
        n=get_number_of_samples_in_capture_pool,
        # params.vireo (common.smk). The defaults give --callAmbientRNAs and no seed.
        ambient_flag="--callAmbientRNAs" if VIREO_CALL_AMBIENT else "",
        seed_flag="" if VIREO_SEED is None else "--randSeed=%d" % VIREO_SEED,
    shell:
        """
        base={input.base}
        cell_data=$(dirname $base)
        donor_ids={output.donor_ids}
        vireo_dir=$(dirname $donor_ids)
        # nDonor = the number of donors ACTUALLY in the donorFile (the genotyped,
        # panel-present donors), NOT the full pool roster ({params.n}). Passing the
        # roster tells vireo to estimate one extra DE-NOVO donor for the omitted
        # (ungenotyped) one; that estimate is unstable -- when the missing donor is
        # rare under a dominant donor it latches onto the dominant donor's fringe
        # cells and mislabels them (the "suspect" recoveries). The ungenotyped
        # by-elimination donor is instead recovered from souporcell's de-novo
        # clustering + vireoSNP downstream (see hierarchical_consensus.py).
        # Counted from the donor file's #CHROM line (the columns after FORMAT, the
        # samples bcftools query -l would list): the vireo image has no bcftools,
        # and subset_vcf writes plain text. A header with no sample has no FORMAT
        # column either, so it counts 0; a file with no #CHROM line fails the rule.
        n=$(awk -F'\\t' '$1 == "#CHROM" {{ print (NF > 9 ? NF - 9 : 0); found = 1; exit }} END {{ exit !found }}' {input.donor_vcf})
        cmd="vireo --cellData=$cell_data \
            --donorFile={input.donor_vcf} \
            --nDonor=$n \
            --nproc={resources.threads} \
            {params.ambient_flag} {params.seed_flag} \
            --outDir=$vireo_dir \
            --genoTag={params.field} \
            > {log.console} 2>&1"
        echo $cmd
        eval $cmd
        mv $vireo_dir/_log.txt {log.vireo}

        # call_ambient false -> vireo writes no prop_ambient.tsv. Write vireo's header
        # (cell, the donor file's donors in order, logLik_ratio) and NA for every cell
        # of donor_ids.tsv, so relabel_vireo and summarise_ambient run unchanged; the
        # capture report then says there is no vireo estimate.
        if [ -z "{params.ambient_flag}" ]; then
            donors=$(grep -m1 '^#CHROM' {input.donor_vcf} | cut -f10-)
            awk -v donors="$donors" 'BEGIN {{ FS = OFS = "\\t"; n = split(donors, d, "\\t") }}
                NR == 1 {{ print "cell", donors, "logLik_ratio"; next }}
                {{ line = $1; for (i = 0; i <= n; i++) line = line OFS "NA"; print line }}' \
                {output.donor_ids} >{output.prop_ambient}
            echo "params.vireo.call_ambient is false: prop_ambient.tsv is a stub (NA for every cell)" >>{log.console}
        fi

        # Touch optional outputs if they don't exist
        [ -f {output.fig_input} ] || touch {output.fig_input}
        [ -f {output.vcf} ] || touch {output.vcf}
        [ -f {output.fig_est} ] || touch {output.fig_est}

        # Keep the logs beside the outputs, after vireo has run.
        cp {log.vireo} {output.vireo_log}
        cp {log.console} {output.vireo_console}
        """


# This rule relabels the outputs of the vireo rule using donor information and writes them to the final output locations.
# It uses the relabel_vireo.R script, which takes all inputs and outputs from Snakemake variables.


rule relabel_vireo:
    input:
        samples_csv=config["deps"]["samples"],
        donor_ids=rules.vireo.output.donor_ids,
        prob_doublet=rules.vireo.output.prob_doublet,
        prob_singlet=rules.vireo.output.prob_singlet,
        prop_ambient=rules.vireo.output.prop_ambient,
        fig_est=rules.vireo.output.fig_est,
        fig_input=rules.vireo.output.fig_input,
        summary=rules.vireo.output.summary,
    output:
        donor_ids=out_dir / "vireo/{capture_id}/donor_ids.tsv",
        # Kept. relabel_vireo.R writes it empty when no donor id in vireo's
        # donor_ids.tsv starts with "donor"; otherwise it lists each vireo donor
        # id with the id it is relabelled to.
        sample_map=out_dir / "vireo/{capture_id}/sample_map.tsv",
        prob_doublet=out_dir / "vireo/{capture_id}/prob_doublet.tsv.gz",
        prob_singlet=out_dir / "vireo/{capture_id}/prob_singlet.tsv.gz",
        prop_ambient=out_dir / "vireo/{capture_id}/prop_ambient.tsv",
        fig_est_png=out_dir / "vireo/{capture_id}/fig_GT_distance_estimated.png",
        input_dist_png=out_dir / "vireo/{capture_id}/fig_GT_distance_input.png",
        summary=out_dir / "vireo/{capture_id}/summary.tsv",
    log:
        logs / "vireo/relabel_{capture_id}.log",
    container:
        config["containers"]["r"]
    # conda:  # conda fallback for platforms without singularity (use instead of the container)
    #     "../envs/relabel_vireo.yaml"
    script:
        "../scripts/relabel_vireo.R"


# This rule reheaders the VCF file produced by the vireo rule using the sample_map.tsv file from the relabel_vireo rule.
# It uses bcftools reheader to update the sample names in the VCF.


rule reheader_vireo_vcf:
    input:
        vcf=rules.vireo.output.vcf,
        sample_map=rules.relabel_vireo.output.sample_map,
    output:
        vcf=out_dir / "vireo/{capture_id}/GT_donors.vireo.vcf.gz",
    log:
        logs / "vireo/reheader_{capture_id}.log",
    container:
        config["containers"]["bcftools"]
    shell:
        """
        if [ -s {input.vcf} ]; then
            bcftools reheader -s {input.sample_map} {input.vcf} -o {output.vcf} >{log} 2>&1
        else
            echo "No donor vcf file produced by vireo" >{output.vcf}
        fi
        """


# Summarise ambient RNA per barcode using vireo outputs
rule summarise_ambient:
    input:
        prop_ambient=rules.relabel_vireo.output.prop_ambient,
        donor_ids=rules.relabel_vireo.output.donor_ids,
    output:
        summary=out_dir / "vireo/{capture_id}/ambient_summary.csv",
        stats=out_dir / "vireo/{capture_id}/ambient_stats.csv",
        plot=out_dir / "vireo/{capture_id}/ambient_plot.png",
    log:
        logs / "vireo/summarise_ambient_{capture_id}.log",
    container:
        config["containers"]["r"]
    # conda:  # conda fallback for platforms without singularity (use instead of the container)
    #     "../envs/ambient.yaml"
    script:
        "../scripts/summarise_ambient.R"
