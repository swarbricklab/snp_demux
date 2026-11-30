#!/usr/bin/env bash
# The identity of the files one capture's run reads, and the checks of those
# files against each other. Rule qc_input_digests (workflow/rules/qc.smk) runs
# it in the bcftools image; Snakemake passes the rule's files and parameters in
# the bash arrays snakemake_input, snakemake_output, snakemake_params and
# snakemake_log, and the unit tests set the same arrays.
#
# The output has a header (key, value) and one line per fact: digests and
# counts of the panel, of each pileup engine's axes and matrices, of popscle's
# pileup when demuxlet or freemuxlet runs, and of the donor file passed to
# vireo, which is recomputed here. A key written on several lines holds a list,
# in order. Then each comparison writes three lines, identity.<name>.status,
# .result and .detail. docs/data_dictionary.md ("run.json") defines every key
# and gives each digest's recipe.
#
# A comparison that fails makes the rule fail, with its name and both values in
# the message, unless params.qc.on_identity_mismatch is record.
set -euo pipefail
shopt -s inherit_errexit

panel=${snakemake_input[panel]}
donor_panel=${snakemake_input[donor_panel]}
donor_sites=${snakemake_input[donor_sites]}
cellsnp_base=${snakemake_input[cellsnp_base]}
cellsnp_barcodes=${snakemake_input[cellsnp_barcodes]}
cellsnp_ad=${snakemake_input[cellsnp_ad]}
cellsnp_dp=${snakemake_input[cellsnp_dp]}
souporcell_barcodes=${snakemake_input[souporcell_barcodes]}
souporcell_variants=${snakemake_input[souporcell_variants]}
souporcell_ref=${snakemake_input[souporcell_ref]}
souporcell_alt=${snakemake_input[souporcell_alt]}
popscle=${snakemake_input[popscle]:-}
donor_ids=${snakemake_params[donor_ids]}
out=${snakemake_output[digests]}
log=${snakemake_log[0]}
on_mismatch=${snakemake_params[on_mismatch]}

# VCF record lines (bcftools view -H) as rows of CHROM POS REF ALT and, with
# gt=1, the GT of each sample, tab-separated.
readonly vcf_rows='
BEGIN { FS = OFS = "\t" }
{
    row = $1 OFS $2 OFS $4 OFS $5
    if (gt && NF > 9) {
        if ($9 != format) {
            format = $9
            n = split(format, keys, ":")
            g = 0
            for (j = 1; j <= n; j++) if (keys[j] == "GT") g = j
        }
        for (i = 10; i <= NF; i++) {
            split($i, f, ":")
            v = g ? f[g] : ""
            row = row OFS v
        }
    }
    print row
}'

# The walk of each list of records against a panel, in one pass over the panel.
# Standard input: the panel's record lines (bcftools view -H), in file order.
# dir holds <panel_name>.samples and, for each
# name in lists, <name>.rows (vcf_rows) and, for a list with genotypes,
# <name>.samples. With sites set (a file of vcf_rows), the walk also counts the
# panel's records at the sites' positions, as bcftools view --regions-file
# selects SNP records; a panel record that spans a site from an earlier position
# (a deletion) is selected and not counted, so the donor-file check stops on it. The walk goes through the panel position by position, where
# a position is a CHROM and POS. The rows of a list at one position are matched
# to the panel's records at that position by REF and ALT, and for a list with
# genotypes by the GT of each of its samples too, with | read as /. Each panel
# record matches at most one row, and a row takes the first such record left
# in panel order, so at an allele the panel writes twice the walk takes the
# first copy unless the genotypes point to the second. A row with no record
# left that equals an earlier row of the same position is counted as a repeated
# emission. A row with the allele but other genotypes is matched and counted as
# a genotype difference. Rows at one position may come in another order than
# the panel's (cellsnp-lite and vartrix write the records of a position in
# their own order). Any other row stops the list's walk, and the rows from it
# on are not found: so does a row with one of two ALT alleles of a panel record.
readonly walk='
BEGIN {
    FS = OFS = "\t"
    if (sites != "") {
        while ((getline s < sites) > 0) { split(s, f, FS); at_site[f[1] FS f[2]] = 1 }
        close(sites)
    }
    while ((getline s < (dir "/" panel_name ".samples")) > 0) panel_col[s] = 4 + ++n_panel_samples
    n_lists = split(lists, name, " ")
    for (k = 1; k <= n_lists; k++) {
        rows[k] = dir "/" name[k] ".rows"
        samples = dir "/" name[k] ".samples"
        while ((r = (getline s < samples)) > 0) gt_col[k, ++n_gt[k]] = (s in panel_col) ? panel_col[s] : 0
        has_gt[k] = (r == 0)
        next_row(k)
    }
}

function next_row(k,    line, f) {
    if ((getline line < rows[k]) > 0) {
        n_rows[k]++
        head[k] = line
        split(line, f, FS)
        head_pos[k] = f[1] FS f[2]
        head_allele[k] = f[1] FS f[2] FS f[3] FS f[4]
    } else
        done[k] = 1
}

# 1 when the head row of list k holds the GT of panel record j in each sample.
function same_gt(k, j,    h, p, i, a, b) {
    split(head[k], h, FS)
    split(rec[j], p, FS)
    for (i = 1; i <= n_gt[k]; i++) {
        if (!gt_col[k, i]) return 0
        a = h[4 + i]
        b = p[gt_col[k, i]]
        gsub(/[|]/, "/", a)
        gsub(/[|]/, "/", b)
        if (a != b) return 0
    }
    return 1
}

# Panel record j, with its GT for each sample of list k (. where the panel lacks one).
function panel_view(k, j,    p, i, s) {
    split(rec[j], p, FS)
    s = p[1] " " p[2] " " p[3] " " p[4]
    for (i = 1; i <= n_gt[k]; i++) s = s " " (gt_col[k, i] ? p[gt_col[k, i]] : ".")
    return s
}

function show(line) {
    gsub(FS, " ", line)
    return line
}

function close_position(    k, j, a, hit, full, last, seen) {
    for (k = 1; k <= n_lists; k++) {
        last = 0
        split("", seen)
        while (!done[k] && !stopped[k] && head_pos[k] == pos) {
            hit = 0
            full = 0
            for (j = 1; j <= n_rec; j++)
                if (!used[k, j] && allele[j] == head_allele[k]) {
                    if (!hit) hit = j
                    if (!n_gt[k] || same_gt(k, j)) { full = j; break }
                }
            if (hit) {
                j = full ? full : hit
                used[k, j] = 1
                if (!full && n_gt_differs[k]++ == 0)
                    first_gt_difference[k] = "row " n_rows[k] " " show(head[k]) "; panel " panel_view(k, j)
                if (copies[allele[j]] > 1) n_at_repeated[k]++
                if (j < last) n_reordered[k]++
                if (j > last) last = j
                seen[head[k]] = 1
            } else if (head[k] in seen) {
                n_repeated_emission[k]++
            } else {
                stopped[k] = 1
                break
            }
            n_found[k]++
            if (!at_this_pos[k]++) n_at_positions[k] += n_rec
            next_row(k)
        }
        at_this_pos[k] = 0
    }
    if (n_rec > 1)
        for (a in copies) if (copies[a] > 1) n_repeated_allele += copies[a] - 1
    split("", copies)
    split("", used)
    n_rec = 0
}

{
    if ($9 != format) {
        format = $9
        nk = split(format, keys, ":")
        g = 0
        for (i = 1; i <= nk; i++) if (keys[i] == "GT") g = i
    }
    row = $1 OFS $2 OFS $4 OFS $5
    for (i = 10; i <= NF; i++) {
        split($i, f, ":")
        v = g ? f[g] : ""
        row = row OFS v
    }
    if (NR > 1 && ($1 FS $2) != pos) close_position()
    pos = $1 FS $2
    if (pos in at_site) n_at_sites++
    rec[++n_rec] = row
    allele[n_rec] = $1 FS $2 FS $4 FS $5
    copies[allele[n_rec]]++
}

END {
    if (n_rec) close_position()
    print panel_name ".n_records", NR
    print panel_name ".n_records_repeated_allele", n_repeated_allele + 0
    if (sites != "") print panel_name ".n_records_at_site_positions", n_at_sites + 0
    for (k = 1; k <= n_lists; k++) {
        first = done[k] ? "" : "row " n_rows[k] " " show(head[k])
        while (!done[k]) next_row(k)
        print name[k] ".n_rows", n_rows[k] + 0
        print name[k] ".n_rows_found_in_panel_order", n_found[k] + 0
        print name[k] ".first_row_not_found", first
        print name[k] ".n_rows_repeated_emission", n_repeated_emission[k] + 0
        print name[k] ".n_rows_at_repeated_allele", n_at_repeated[k] + 0
        print name[k] ".n_rows_reordered_at_position", n_reordered[k] + 0
        print name[k] ".n_panel_records_at_row_positions", n_at_positions[k] + 0
        if (has_gt[k]) {
            print name[k] ".n_rows_genotype_differs", n_gt_differs[k] + 0
            print name[k] ".first_genotype_difference", first_gt_difference[k]
        }
    }
}'

say() { printf '%s\n' "$*" | tee -a "$log" >&2; }
sha() { sha256sum | cut -d ' ' -f 1; }
count() { awk 'END { print NR }' "$1"; }
# A Matrix Market file's rows, columns and entries (its first line not starting
# with %), and the lines that follow it. awk stops at that line and wc counts the
# rest: busybox awk over every line of a large matrix took longer than the walk.
mtx() {
    local at r c e
    read -r at r c e <<<"$(awk '!/^%/ { print NR, $1, $2, $3; exit }' "$1")"
    if [ -z "$at" ]; then
        echo "0 0 0 0"
    else
        echo "$r $c $e $(($(wc -l <"$1") - at))"
    fi
}
# The lines of a file joined by spaces.
joined() { awk '{ printf "%s%s", sep, $0; sep = " " }' "$1"; }

: >"$log"
work=$(mktemp -d -p "$(dirname "$out")" .input_digests.XXXXXX)
trap 'rm -rf "$work"' EXIT
facts=$work/facts.tsv
printf 'key\tvalue\n' >"$facts"
put() { printf '%s\t%s\n' "$1" "$2" >>"$facts"; }
put_list() { while IFS= read -r item; do put "$1" "$item"; done <"$2"; }

failed=""
# A comparison: its name, status (compared, reconstructed), result (pass, fail)
# and a detail that gives both sides.
check() {
    put "identity.$1.status" "$2"
    put "identity.$1.result" "$3"
    put "identity.$1.detail" "$4"
    if [ "$3" = fail ]; then failed="$failed  $1: $4"$'\n'; fi
}

version=$(bcftools --version | awk 'NR == 1')
put tool.bcftools_version "$version"

# --- The lists walked against the panel -------------------------------------------
bcftools query -l "$panel" >"$work/panel.samples"
bcftools view -H "$cellsnp_base" | awk -v gt=0 "$vcf_rows" >"$work/pileup_cellsnp.rows"
bcftools view -H "$souporcell_variants" | awk -v gt=1 "$vcf_rows" >"$work/pileup_souporcell.rows"
bcftools query -l "$souporcell_variants" >"$work/pileup_souporcell.samples"

# The donor file subset_vcf (workflow/rules/vireo.smk) passes to vireo is a
# temporary file, so it is recomputed here with subset_vcf's own steps from the
# rule's own inputs (rules/qc.smk takes them from rules.subset_vcf): the
# declared donors present in the panel, in sheet order, and the panel's records
# at cellsnp-lite's positions. A unit test runs both and compares their bcftools
# calls and outputs. The stream is digested and listed, never written as a
# file: its record lines are those bcftools view -H writes. A donor is looked up
# in the sample list without a pipe: a grep that leaves a pipe at its first match
# can kill the writer under pipefail, and the lookup then misses a donor that is
# present. A panel whose samples cannot be read stops the script, as it stops
# subset_vcf.
avail=$(bcftools query -l "$donor_panel")
keep=""
for d in $(echo "$donor_ids" | tr ',' ' '); do
    case $'\n'"$avail"$'\n' in *$'\n'"$d"$'\n'*) keep="$keep,$d" ;; esac
done
keep=${keep#,}
: >"$work/donor_file.samples"
: >"$work/donor_file.rows"
bcftools view "$donor_panel" --regions-file "$donor_sites" --samples "$keep" -Ov |
    awk -v dir="$work" '
        BEGIN { FS = OFS = "\t" }
        /^##/ { next }
        /^#CHROM/ { for (i = 10; i <= NF; i++) print $i > (dir "/donor_file.samples"); next }
        {
            print
            row = $1 OFS $2 OFS $4 OFS $5
            n = split($9, keys, ":")
            g = 0
            for (j = 1; j <= n; j++) if (keys[j] == "GT") g = j
            for (i = 10; i <= NF; i++) {
                split($i, f, ":")
                gt = g ? f[g] : ""
                row = row OFS gt
            }
            print row > (dir "/donor_file.rows")
        }' | sha256sum >"$work/donor_file.sha256sum"

# subset_vcf selects the panel's records at the positions of its sites file;
# the walk of its panel counts them.
if [ "$donor_sites" -ef "$cellsnp_base" ]; then
    sites=$work/pileup_cellsnp.rows
else
    sites=$work/donor_sites.rows
    bcftools view -H "$donor_sites" | awk -v gt=0 "$vcf_rows" >"$sites"
fi

# One pass of bcftools view -H over the panel gives its records digest, its site
# axis digest and the walk: tee copies the lines to the two digests through
# named pipes (busybox awk writes a line to a pipe with a system call of its
# own, which on a 6-million-record panel cost more than the walk). When
# subset_vcf reads another panel, the donor file is walked against that one, in
# a second pass.
walk_panel() { # file, name, lists, records digest file, site digest file, sites
    local copies=() pids=()
    if [ -n "$4" ]; then
        mkfifo "$work/$2.records.fifo"
        sha256sum <"$work/$2.records.fifo" >"$4" &
        pids+=($!)
        copies+=("$work/$2.records.fifo")
    fi
    if [ -n "$5" ]; then
        mkfifo "$work/$2.site.fifo"
        cut -f 1,2,4,5 <"$work/$2.site.fifo" | sha256sum >"$5" &
        pids+=($!)
        copies+=("$work/$2.site.fifo")
    fi
    bcftools view -H "$1" | tee "${copies[@]}" |
        awk -v dir="$work" -v panel_name="$2" -v lists="$3" -v sites="$6" "$walk"
    wait "${pids[@]}"
}
if [ "$donor_panel" -ef "$panel" ]; then
    donor_panel_name=panel
    walk_panel "$panel" panel "pileup_cellsnp pileup_souporcell donor_file" \
        "$work/panel.records.sha" "$work/panel.site.sha" "$sites" >"$work/walk.tsv"
    cp "$work/panel.records.sha" "$work/donor_panel.records.sha"
else
    donor_panel_name=donor_panel
    walk_panel "$panel" panel "pileup_cellsnp pileup_souporcell" \
        "$work/panel.records.sha" "$work/panel.site.sha" "" >"$work/walk.tsv"
    bcftools query -l "$donor_panel" >"$work/donor_panel.samples"
    walk_panel "$donor_panel" donor_panel donor_file "$work/donor_panel.records.sha" "" "$sites" >>"$work/walk.tsv"
fi
awk -F '\t' '$1 !~ /[.]n_records_at_site_positions$/' "$work/walk.tsv" >>"$facts"
declare -A walked
while IFS=$'\t' read -r key value; do walked[$key]=$value; done <"$work/walk.tsv"

# --- The panel: three digests, each named for what it covers ---------------------
site_axis=$(cut -d ' ' -f 1 "$work/panel.site.sha")
records=$(cut -d ' ' -f 1 "$work/panel.records.sha")
samples_sha=$(sha <"$work/panel.samples")
n=$(count "$work/panel.samples")
put panel.site_axis_sha256 "$site_axis"
put panel.panel_samples_sha256 "$samples_sha"
put panel.panel_records_sha256 "$records"
put panel.n_samples "$n"
put_list panel.samples "$work/panel.samples"

# --- cellsnp-lite: row axis, barcode axis and the AD and DP matrices -------------
row_axis=$(sha <"$work/pileup_cellsnp.rows")
barcode_axis=$(sha <"$cellsnp_barcodes")
n_barcodes=$(count "$cellsnp_barcodes")
ad=$(mtx "$cellsnp_ad")
dp=$(mtx "$cellsnp_dp")
ad_sha=$(sha <"$cellsnp_ad")
dp_sha=$(sha <"$cellsnp_dp")
read -r ad_rows ad_cols ad_entries ad_lines <<<"$ad"
read -r dp_rows dp_cols dp_entries dp_lines <<<"$dp"
put pileup_cellsnp.row_axis_sha256 "$row_axis"
put pileup_cellsnp.barcode_axis_sha256 "$barcode_axis"
put pileup_cellsnp.n_barcodes "$n_barcodes"
put pileup_cellsnp.ad_sha256 "$ad_sha"
put pileup_cellsnp.ad_n_rows "$ad_rows"
put pileup_cellsnp.ad_n_cols "$ad_cols"
put pileup_cellsnp.ad_n_entries "$ad_entries"
put pileup_cellsnp.ad_n_lines "$ad_lines"
put pileup_cellsnp.dp_sha256 "$dp_sha"
put pileup_cellsnp.dp_n_rows "$dp_rows"
put pileup_cellsnp.dp_n_cols "$dp_cols"
put pileup_cellsnp.dp_n_entries "$dp_entries"
put pileup_cellsnp.dp_n_lines "$dp_lines"
cellsnp_n_rows=${walked[pileup_cellsnp.n_rows]}
cellsnp_n_barcodes=$n_barcodes

# --- vartrix (the souporcell engine): axes, matrices and troublet's 20 lines -----
# troublet pairs the lines of ref.mtx and alt.mtx, counts the lines of each row
# whatever their counts, and skips a row with fewer than 20 (souporcell 2.5,
# troublet/src/main.rs). vartrix writes lines with no REF and no ALT count, so
# some rows reach 20 only through such lines.
row_axis=$(cut -f 1-4 "$work/pileup_souporcell.rows" | sha)
barcode_axis=$(sha <"$souporcell_barcodes")
n_barcodes=$(count "$souporcell_barcodes")
ref_sha=$(sha <"$souporcell_ref")
alt_sha=$(sha <"$souporcell_alt")
lines=$(paste "$souporcell_ref" "$souporcell_alt" | awk '
    BEGIN { FS = "\t" }
    {
        nr = split($1, r, " ")
        na = split($2, a, " ")
        re = 0
        ae = 0
        if (nr && r[1] !~ /^%/) {
            if (rh) { re = 1; ref_lines++ } else { rh = 1; ref_rows = r[1]; ref_cols = r[2]; ref_entries = r[3] }
        }
        if (na && a[1] !~ /^%/) {
            if (ah) { ae = 1; alt_lines++ } else { ah = 1; alt_rows = a[1]; alt_cols = a[2]; alt_entries = a[3] }
        }
        if (!re && !ae) next
        if (!re || !ae || r[1] != a[1] || r[2] != a[2]) { unpaired++; next }
        n[r[1]]++
        if (r[3] + a[3] > 0) counted[r[1]]++
    }
    END {
        for (row in n) if (n[row] >= 20) { n20++; if (counted[row] >= 20) n20c++ }
        print n20 + 0, n20c + 0, unpaired + 0, ref_rows, ref_cols, ref_entries, ref_lines + 0, alt_rows, alt_cols, alt_entries, alt_lines + 0
    }')
read -r n_20 n_20_with_count n_unpaired ref_rows ref_cols ref_entries ref_lines alt_rows alt_cols alt_entries alt_lines <<<"$lines"
put pileup_souporcell.row_axis_sha256 "$row_axis"
put pileup_souporcell.barcode_axis_sha256 "$barcode_axis"
put pileup_souporcell.n_barcodes "$n_barcodes"
put pileup_souporcell.ref_sha256 "$ref_sha"
put pileup_souporcell.ref_n_rows "$ref_rows"
put pileup_souporcell.ref_n_cols "$ref_cols"
put pileup_souporcell.ref_n_entries "$ref_entries"
put pileup_souporcell.ref_n_lines "$ref_lines"
put pileup_souporcell.alt_sha256 "$alt_sha"
put pileup_souporcell.alt_n_rows "$alt_rows"
put pileup_souporcell.alt_n_cols "$alt_cols"
put pileup_souporcell.alt_n_entries "$alt_entries"
put pileup_souporcell.alt_n_lines "$alt_lines"
put pileup_souporcell.n_rows_20_lines "$n_20"
put pileup_souporcell.n_rows_20_lines_with_count "$n_20_with_count"
put pileup_souporcell.n_lines_unpaired "$n_unpaired"
put_list pileup_souporcell.samples "$work/pileup_souporcell.samples"
souporcell_n_rows=${walked[pileup_souporcell.n_rows]}

# --- popscle's pileup, read by demuxlet and freemuxlet when they run -------------
if [ -n "$popscle" ]; then
    put pileup_popscle.status read
    for f in $popscle; do
        part=$(basename "$f")
        part=${part#pileup.}
        d=$(gzip -dc "$f" | sha)
        put "pileup_popscle.${part%.gz}_sha256" "$d"
    done
else
    put pileup_popscle.status not_read
fi

# --- The donor file passed to vireo ------------------------------------------------
# vireo matches the donor file's records to cellsnp-lite's rows by CHROM, POS, REF
# and ALT, reading only records with a one-base REF and ALT (vireoSNP
# load_VCF(biallelic_only=True)).
records=$(cut -d ' ' -f 1 "$work/donor_file.sha256sum")
donor_panel_records=$(cut -d ' ' -f 1 "$work/donor_panel.records.sha")
alleles=$(awk -F '\t' '
    FILENAME == ARGV[1] { cellsnp[$1 FS $2 FS $3 FS $4]++; next }
    {
        a = $1 FS $2 FS $3 FS $4
        if (a in cellsnp) in_cellsnp++
        if (length($3) == 1 && length($4) == 1) donor[a] = 1
    }
    END {
        for (a in donor) if (a in cellsnp) matched += cellsnp[a]
        print in_cellsnp + 0, matched + 0
    }' "$work/pileup_cellsnp.rows" "$work/donor_file.rows")
read -r n_in_cellsnp n_matched <<<"$alleles"
put donor_file.source recomputed
put donor_file.records_sha256 "$records"
put donor_file.panel_records_sha256 "$donor_panel_records"
put donor_file.n_panel_records_at_site_positions "${walked[$donor_panel_name.n_records_at_site_positions]}"
put donor_file.n_records_allele_in_cellsnp "$n_in_cellsnp"
put donor_file.n_cellsnp_rows_matched_by_allele "$n_matched"
put_list donor_file.samples "$work/donor_file.samples"

# --- Comparisons -----------------------------------------------------------------
if [ "$ad_rows" = "$cellsnp_n_rows" ] && [ "$dp_rows" = "$cellsnp_n_rows" ]; then r=pass; else r=fail; fi
check pileup_cellsnp.rows_equal_matrix_rows compared $r \
    "cellSNP.base.vcf.gz has $cellsnp_n_rows records; AD has $ad_rows rows and DP $dp_rows"
if [ "$ad_cols" = "$cellsnp_n_barcodes" ] && [ "$dp_cols" = "$cellsnp_n_barcodes" ]; then r=pass; else r=fail; fi
check pileup_cellsnp.barcodes_equal_matrix_columns compared $r \
    "cellSNP.samples.tsv has $cellsnp_n_barcodes barcodes; AD has $ad_cols columns and DP $dp_cols"
if [ "$ad_lines" = "$ad_entries" ] && [ "$dp_lines" = "$dp_entries" ]; then r=pass; else r=fail; fi
check pileup_cellsnp.matrix_lines_equal_header_entries compared $r \
    "AD has $ad_lines entry lines and its header says $ad_entries; DP has $dp_lines and its header says $dp_entries"
if [ "$ref_rows" = "$souporcell_n_rows" ] && [ "$alt_rows" = "$souporcell_n_rows" ]; then r=pass; else r=fail; fi
check pileup_souporcell.rows_equal_matrix_rows compared $r \
    "variants.vcf has $souporcell_n_rows records; ref.mtx has $ref_rows rows and alt.mtx $alt_rows"
if [ "$ref_cols" = "$n_barcodes" ] && [ "$alt_cols" = "$n_barcodes" ]; then r=pass; else r=fail; fi
check pileup_souporcell.barcodes_equal_matrix_columns compared $r \
    "barcodes.tsv has $n_barcodes barcodes; ref.mtx has $ref_cols columns and alt.mtx $alt_cols"
if [ "$ref_lines" = "$ref_entries" ] && [ "$alt_lines" = "$alt_entries" ]; then r=pass; else r=fail; fi
check pileup_souporcell.matrix_lines_equal_header_entries compared $r \
    "ref.mtx has $ref_lines entry lines and its header says $ref_entries; alt.mtx has $alt_lines and its header says $alt_entries"
if [ "$n_unpaired" = 0 ]; then r=pass; else r=fail; fi
check pileup_souporcell.matrix_lines_paired compared $r \
    "$n_unpaired line pairs of ref.mtx and alt.mtx differ in row or barcode, or have no partner"

for engine in pileup_cellsnp pileup_souporcell; do
    n=${walked[$engine.n_rows]}
    found=${walked[$engine.n_rows_found_in_panel_order]}
    first=${walked[$engine.first_row_not_found]}
    if [ "$found" = "$n" ]; then r=pass; else r=fail; fi
    check $engine.rows_ordered_subset_of_panel reconstructed $r \
        "$found of $n rows found in panel order${first:+; not found: $first}"
done

sets=$(awk '
    FILENAME == ARGV[1] { cellsnp[$0] = 1; next }
    { souporcell[$0] = 1 }
    END {
        for (b in cellsnp) if (!(b in souporcell)) only_cellsnp++
        for (b in souporcell) if (!(b in cellsnp)) only_souporcell++
        print only_cellsnp + 0, only_souporcell + 0
    }' "$cellsnp_barcodes" "$souporcell_barcodes")
read -r only_cellsnp only_souporcell <<<"$sets"
if [ "$only_cellsnp" = 0 ] && [ "$only_souporcell" = 0 ]; then r=pass; else r=fail; fi
check barcode_axes_equal_as_sets compared $r \
    "$only_cellsnp cellsnp barcodes are not in barcodes.tsv; $only_souporcell barcodes.tsv barcodes are not in cellsnp's"

# sc_pileup cuts variants.vcf from the panel, so its sample columns are panel
# samples in panel order; columns in another order come from another file.
r=$(awk '
    FILENAME == ARGV[1] { at[$0] = FNR; next }
    !($0 in at) || at[$0] <= last { bad = 1 }
    { last = at[$0] }
    END { print bad ? "fail" : "pass" }' "$work/panel.samples" "$work/pileup_souporcell.samples")
check pileup_souporcell.samples_ordered_subset_of_panel compared "$r" \
    "variants.vcf: $(joined "$work/pileup_souporcell.samples"); panel: $(joined "$work/panel.samples")"
n=${walked[pileup_souporcell.n_rows_found_in_panel_order]}
d=${walked[pileup_souporcell.n_rows_genotype_differs]}
first=${walked[pileup_souporcell.first_genotype_difference]}
if [ "$d" = 0 ]; then r=pass; else r=fail; fi
check pileup_souporcell.genotypes_equal_panel reconstructed $r \
    "$d of the $n rows found differ in a genotype${first:+; first: $first}"

n=${walked[donor_file.n_rows]}
found=${walked[donor_file.n_rows_found_in_panel_order]}
first=${walked[donor_file.first_row_not_found]}
expected=${walked[$donor_panel_name.n_records_at_site_positions]}
if [ "$found" = "$n" ] && [ "$n" = "$expected" ]; then r=pass; else r=fail; fi
check donor_file.records_positional_selection_of_panel reconstructed $r \
    "$found of $n records found in panel order${first:+ (not found: $first)}; the panel has $expected records at the sites' positions"

if [ -n "$failed" ]; then
    say "qc_input_digests: the input files disagree:"
    say "${failed%$'\n'}"
    if [ "$on_mismatch" != record ]; then
        say "The rule fails (params.qc.on_identity_mismatch: stop). Check that the panel and the pileups belong together."
        exit 1
    fi
    say "params.qc.on_identity_mismatch is record: run.json records the failure."
fi
mv "$facts" "$out"
