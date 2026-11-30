# The per-chromosome BAM/VCF split rules were only needed to feed popscle
# dsc-pileup; that pileup now comes from sc_pileup, so they are gone. This file
# retains the donor-aware genotype helpers used by souporcell/demuxlet.


rule known_genotypes:
    input:
        # Per-pool informative panel from sc_pileup (donor GTs, already pool-subset
        # + informative-filtered). A donor absent from every genotype source is
        # OMITTED from this panel by build_harmonized_panel.sh (NOT an all-./.
        # column). The --samples step below selects only the pool donors that are
        # ACTUALLY PRESENT as samples in the panel (declared donors ∩ panel
        # samples), preserving declared order. It deliberately does NOT use
        # --force-samples: that would RE-ADD the omitted donor as an all-./. column,
        # making it look "genotyped" to extract_genotyped_donors and undoing the
        # by-elimination recovery + causing vireo cluster mis-steal. Mirrors the
        # name-filter guard in souporcell.smk. The omitted donor still appears in
        # the samples.csv roster annotate.py diffs against, so it becomes the "one
        # unknown" and is recovered downstream.
        vcf=panel_vcf(),
    output:
        vcf=out_dir / "souporcell/annotation/{capture_id}/known_genotypes.vcf",
    log:
        logs / "souporcell/annotation/known_genotypes_{capture_id}.log",
    container:
        config["containers"]["bcftools"]
    params:
        donor_ids=get_donors_in_capture,
    shell:
        """
        # Intersect declared pool donors with the panel's actual samples (order
        # preserved). The test is a whole-line literal match done by the shell
        # itself. Snakemake runs this under `set -euo pipefail`, where
        # `printf ... | grep -q` reads a present donor as absent whenever grep
        # exits before printf has written its last line (printf dies of SIGPIPE
        # and the pipeline fails), so no pipe is used. A failing bcftools query
        # stops the rule.
        avail=$(bcftools query -l {input.vcf})
        keep=""
        for d in $(echo {params.donor_ids} | tr ',' ' '); do
            case $'\\n'"$avail"$'\\n' in *$'\\n'"$d"$'\\n'*) keep="$keep,$d" ;; esac
        done
        keep=${{keep#,}}
        echo "known_genotypes {wildcards.capture_id}: declared=[{params.donor_ids}] kept=[$keep]" >{log}
        bcftools view {input.vcf} \
            --samples "$keep" \
            -Ov -o {output.vcf} \
            2>>{log}
        """


rule extract_genotyped_donors:
    input:
        vcf=rules.known_genotypes.output.vcf,
    output:
        genotyped_donors=out_dir / "demuxlet/{capture_id}/genotyped_donors.txt",
    log:
        logs / "souporcell/annotation/extract_genotyped_donors_{capture_id}.log",
    container:
        config["containers"]["bcftools"]
    shell:
        """
        bcftools query -l {input.vcf} >{output.genotyped_donors}
        """
