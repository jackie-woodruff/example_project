#!/bin/bash
#BSUB -J 08_task4_link_regions_to_genes[1-2]
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 2
#BSUB -W 04:00
#BSUB -R "rusage[mem=8000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J_%I.stdout
#BSUB -eo %J_%I.stderr
#BSUB -L /bin/bash

# Task 4, part B: are the genes linked to each region class preferentially up- or downregulated after ARID2 loss?
# One job per cell type (job 1: NHEM, job 2: 4L melanoma). Each job:
#   1. Protein-coding transcript TSSs
#   2. Open sites that overlap no ARID2 or SS18 peak
#   3. Assigns regions to genes under two rules (nearest TSS, promoter only)
#   4. Tests (08_task4_link_regions_to_genes.R): the gene sets against the expression changes of part A
#   5. GO enrichment (08_task4_go_enrichment.R)
# The transcription-factor-target step is not written yet: it needs a decision about Enrichr or msigdbr (see the plan)

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, data_processed, results, ...
# one output folder per cell type inside it: NHEM/ and 4L_melanoma/
task_dir="${results}/08_task4_link_regions_to_genes"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# Task 1, one folder per cell type: regions.tsv, <class>.summits.bed, <class>.peaks.bed
task1_dir="${results}/05_task1_define_regions"
# Task 2, one folder per cell type: region_annotation.tsv, control_sites.bed
task2_dir="${results}/06_task2_characterize_regions"
# Task 4 part A, one folder per cell type: deseq2_ko_vs_ntc.tsv, deseq2_sg1_vs_ntc.tsv, deseq2_sg5_vs_ntc.tsv
diff_dir="${results}/08_task4_differential_expression"
# 04a / 04b: macs3's own peak files at every q (macs3/)
peak_calling="${data_processed}/04_peak_calling_chip_chic"
# 00_download_data.sh and 00_gene_annotation.R, ${gene_annotation} of config.sh: genes.tsv, transcript_tss.bed

# ================================ PARAMETERS ================================
# this job's cell type and its samples: job 1 is NHEM, job 2 is the 4L melanoma line
if [ "${LSB_JOBINDEX}" = "1" ]; then
    cell_type="NHEM"
    arid2="SRR29904057"       # ARID2 ChIP-seq, GSM8409485
    ss18="SRR29904056"        # SS18 ChIP-seq, GSM8409486
    rest="SRR29904076"        # REST ChIP-seq, GSM8409492 (Task 2's REST_peak column says which regions overlap its peaks)
elif [ "${LSB_JOBINDEX}" = "2" ]; then
    cell_type="4L_melanoma"
    arid2="SRR29904081"       # ARID2 ChIP-seq, GSM8409471
    ss18="SRR29904070"        # SS18 ChIP-seq, GSM8409472
    rest="SRR29904061"        # REST ChIP-seq, untreated, GSM8409481
else
    echo "[task4_link_regions_to_genes] no cell type for job ${LSB_JOBINDEX}"
    exit 1
fi
absence_q="0.05"        # the comparison sets drop what overlaps an ARID2 or SS18 peak at this q, the most lenient call (as Task 2's null check)
promoter_window=1000    # promoter rule: every gene with a transcript TSS within this many bp of the summit (paper's promoter, TSS +/- 1 kb)

# ================================ EXPERIMENTAL CODE ================================
scratch="${task_dir}/${cell_type}"
task1="${task1_dir}/${cell_type}"
task2="${task2_dir}/${cell_type}"
diff="${diff_dir}/${cell_type}"
mkdir -p "${scratch}"/{plots,tmp}
export TMPDIR="${scratch}/tmp"
# set +u around activation: conda activation scripts may reference unset variables
set +u; micromamba activate 05_task1_define_regions; set -u

# stop if an input is missing
for file in "${task1}/regions.tsv" "${task2}/region_annotation.tsv" "${task2}/control_sites.bed" \
    "${diff}/deseq2_ko_vs_ntc.tsv" "${diff}/deseq2_sg1_vs_ntc.tsv" \
    "${diff}/deseq2_sg5_vs_ntc.tsv" "${gene_annotation}/done"; do
    if [ ! -f "${file}" ]; then
        echo "[task4_link_regions_to_genes][${cell_type}] no ${file} -- run the earlier steps first"
        exit 1
    fi
done
arid2_peaks="${peak_calling}/macs3/${arid2}.q${absence_q}_peaks.narrowPeak"
ss18_peaks="${peak_calling}/macs3/${ss18}.q${absence_q}_peaks.narrowPeak"
for file in "${arid2_peaks}" "${ss18_peaks}"; do
    if [ ! -f "${file}" ]; then
        echo "[task4_link_regions_to_genes][${cell_type}] no ${file}"
        exit 1
    fi
done

# the samples and thresholds, for the R script
printf "parameter\tvalue\n" > "${scratch}/parameters.tsv"
printf "ARID2_sample\t%s\n" "${arid2}" >> "${scratch}/parameters.tsv"
printf "SS18_sample\t%s\n" "${ss18}" >> "${scratch}/parameters.tsv"
printf "REST_sample\t%s\n" "${rest}" >> "${scratch}/parameters.tsv"
printf "absence_q\t%s\n" "${absence_q}" >> "${scratch}/parameters.tsv"
printf "promoter_window_bp\t%s\n" "${promoter_window}" >> "${scratch}/parameters.tsv"

# 1. TSS FILES -- every protein-coding transcript TSS. bedtools wants its files sorted.
# the protein-coding gene_ids are the lines of ids.txt; grep keeps the TSS lines with one of them (-w: the whole
# id, so ENSG...2 does not match ENSG...20)
awk -F'\t' '$3 == "protein_coding" {print $1}' "${gene_annotation}/genes.tsv" > "${scratch}/tmp/protein_coding_ids.txt"
grep -w -F -f "${scratch}/tmp/protein_coding_ids.txt" "${gene_annotation}/transcript_tss.bed" \
    | sort -k1,1 -k2,2n > "${scratch}/tmp/transcript_tss.protein_coding.bed"

# 2. THE COMPARISON SETS -- nothing that overlaps an ARID2 or SS18 peak at q ${absence_q} (macs3's own files,
# from before the blacklist filter, as in Task 2's null check)
# 2a. open sites: Task 2's control sites (ATAC-seq peaks that overlap no class region) without those peaks.
# BED6, the midpoint of each site in column 2 to 3
bedtools intersect -v -a "${task2}/control_sites.bed" -b "${arid2_peaks}" "${ss18_peaks}" > "${scratch}/tmp/open_sites.bed"
awk -v OFS='\t' '{centre = int(($2 + $3) / 2); print $1, centre, centre + 1, $4, 0, "+"}' \
    "${scratch}/tmp/open_sites.bed" > "${scratch}/tmp/open_sites.midpoints.bed"

# check: no open site overlaps an ARID2 or SS18 peak
n_overlapping=$(cut -f1-3 "${scratch}/tmp/open_sites.bed" \
    | bedtools intersect -u -a - -b "${arid2_peaks}" "${ss18_peaks}" | wc -l)
if [ "${n_overlapping}" -ne 0 ]; then
    echo "[task4_link_regions_to_genes][${cell_type}] check failed: ${n_overlapping} comparison intervals overlap an ARID2 or SS18 peak"
    exit 1
fi

# 3. REGIONS TO GENES -- one BED of points: the summits of the three classes (Task 1; the two subsets are among
# them, with the same region_ids) and the midpoints of the open sites
cat "${task1}/PBAF_only.summits.bed" "${task1}/shared.summits.bed" "${task1}/BAF_only.summits.bed" \
    "${scratch}/tmp/open_sites.midpoints.bed" \
    | sort -k1,1 -k2,2n > "${scratch}/tmp/points.bed"

# main rule: the nearest TSS at any distance. -t all keeps every TSS at the same distance (several transcripts of
# one gene, or two genes); -d adds the distance as the last column; strand is ignored
bedtools closest -a "${scratch}/tmp/points.bed" -b "${scratch}/tmp/transcript_tss.protein_coding.bed" -d -t all \
    > "${scratch}/tmp/closest.protein_coding.tsv"
# promoter rule: every TSS within ${promoter_window} bp on either side. One row per point and TSS
bedtools window -a "${scratch}/tmp/points.bed" -b "${scratch}/tmp/transcript_tss.protein_coding.bed" -w "${promoter_window}" \
    > "${scratch}/tmp/window.promoter.tsv"

wc -l "${scratch}/tmp/points.bed" "${scratch}/tmp/closest.protein_coding.tsv" \
    "${scratch}/tmp/window.promoter.tsv" "${scratch}/tmp/open_sites.bed"

# 4. TESTS (R). The checks are at the end of the R script.
micromamba run -n r_analysis Rscript "${repo}/scripts/08_task4_link_regions_to_genes/08_task4_link_regions_to_genes.R" \
    "${scratch}" "${diff}" "${task1}" "${task2}" "${gene_annotation}" "${cell_type}"

# 5. GO ENRICHMENT (R)
micromamba run -n r_analysis Rscript "${repo}/scripts/08_task4_link_regions_to_genes/08_task4_go_enrichment.R" \
    "${scratch}" "${diff}" "${gene_annotation}" "${cell_type}"

cat "${scratch}/de_enrichment_main.tsv" | head -40
echo "[task4_link_regions_to_genes][${cell_type}] Done -- ${scratch}"
