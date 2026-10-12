#!/bin/bash
#BSUB -J 09b_task5_rest_ctcf_pbaf
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 1
#BSUB -W 01:00
#BSUB -R "rusage[mem=8000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J.stdout
#BSUB -eo %J.stderr
#BSUB -L /bin/bash

# Task 5: are the PBAF_only regions bound by REST and those bound by CTCF two kinds of region, in NHEM (the 4L
# melanoma line has no CTCF sample). One LSF job: 1 core x 8 GB, 1 h. Bedtools overlaps, then the R tests.
#   1. Stop if an input is missing
#   2. REST and CTCF summits, widened by 100 bp
#   3. The four PBAF_only groups, and the same overlap in shared and BAF_only
#   4. Distance from each region's summit to the nearest REST and CTCF summit
#   5. Tables, tests and plots (09b_task5_rest_ctcf_pbaf.R), and GO (09b_task5_go_enrichment.R)
#   6. Checks
# The chromatin test is Task 2's H3K27me3 island and ChromHMM state. Position, sequence, the other histone marks,
# and the comparison of a factor's PBAF sites with its other sites are not part of this run.

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, data_processed, results, ...
# one output folder inside it, NHEM/, as in Tasks 2 to 4, so a cell type can be added without moving files
task_dir="${results}/09_task5_rest_ctcf_pbaf"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# Task 1: regions.tsv, <class>.peaks.bed, PBAF_only.summits.bed
task1="${results}/05_task1_define_regions/NHEM"
# Task 2: region_annotation.tsv (promoter, H3K27me3 island); the chromatin state of each region
task2="${results}/06_task2_characterize_regions/NHEM"
task2_states="${results}/06_task2_chromatin_states/NHEM"
# Task 3: region_motifs.tsv
task3="${results}/07_task3_motifs/NHEM"
# Task 4: deseq2_*_vs_ntc.tsv, and region_gene_links.tsv with the tests of its sets
task4_diff="${results}/08_task4_differential_expression/NHEM"
task4_links="${results}/08_task4_link_regions_to_genes/NHEM"
# 04b: the final REST (WT) and CTCF peaks. The sgNTC REST libraries are a different experiment and are not used
peak_calling="${data_processed}/04_peak_calling_chip_chic"
# 00_download_data.sh, ${gene_annotation} of config.sh: genes.tsv

# ================================ PARAMETERS ================================
rest="SRR29904076"        # NHEM REST ChIP-seq, WT, GSM8409492 (the REST peaks of Tasks 2 to 4)
ctcf="SRR29904071"        # NHEM CTCF ChIP-seq, GSM8409497
summit_window=100         # a region is bound when its peak overlaps the factor summit +/- this many bp. A 1 bp overlap of the
                          # whole peaks is not used: a factor peak that only touches the edge of a broad ARID2 peak does not count

# ================================ FUNCTIONS ================================
# the peak interval of every peak of a narrowPeak ($1), as a BED6 with the same names, sorted ($2)
function make_peaks {
    awk -v OFS='\t' '{print $1, $2, $3, $4, 0, "+"}' "$1" | sort -k1,1 -k2,2n > "$2"
}

# the 1 bp summit of every peak of a narrowPeak ($1): column 10 is the summit's offset from the peak start
function make_summits {
    awk -v OFS='\t' '{print $1, $2 + $10, $2 + $10 + 1, $4, 0, "+"}' "$1" | sort -k1,1 -k2,2n > "$2"
}

# one row of parameters.tsv
function parameter_row {
    printf "%s\t%s\n" "$1" "$2" >> "${scratch}/parameters.tsv"
}

# ================================ EXPERIMENTAL CODE ================================
scratch="${task_dir}/NHEM"
mkdir -p "${scratch}"/{plots,tmp}
# temp files of sort and R go to scratch
export TMPDIR="${scratch}/tmp"
# set +u around activation: conda activation scripts may reference unset variables
set +u; micromamba activate 09_task5_rest_ctcf_pbaf; set -u

# 1. INPUTS -- stop if one is missing
rest_peaks=$(ls "${peak_calling}/peaks/final/${rest}".*)
ctcf_peaks=$(ls "${peak_calling}/peaks/final/${ctcf}".*)
for file in "${task1}/regions.tsv" "${task1}/enrichment_by_class.tsv" "${task1}/PBAF_only.peaks.bed" \
    "${task1}/PBAF_only.summits.bed" "${task1}/shared.peaks.bed" "${task1}/BAF_only.peaks.bed" \
    "${task2}/region_annotation.tsv" "${task2_states}/region_states.tsv" "${task3}/region_motifs.tsv" \
    "${task4_diff}/deseq2_ko_vs_ntc.tsv" "${task4_diff}/deseq2_sg1_vs_ntc.tsv" "${task4_diff}/deseq2_sg5_vs_ntc.tsv" \
    "${task4_links}/region_gene_links.tsv" "${task4_links}/claims.tsv" "${task4_links}/de_enrichment_main.tsv" \
    "${gene_annotation}/done" "${gene_annotation}/genes.tsv" \
    "${rest_peaks}" "${ctcf_peaks}" "${hg38_fasta}.fai"; do
    if [ ! -f "${file}" ]; then
        echo "[task5_rest_ctcf_pbaf] no ${file} -- run the earlier steps first"
        exit 1
    fi
done

# 2. FACTOR PEAKS AND SUMMITS -- REST (WT) and CTCF. A region is bound when its peak overlaps the factor summit
# +/- ${summit_window} bp
make_peaks "${rest_peaks}" "${scratch}/tmp/REST.peaks.bed"
make_summits "${rest_peaks}" "${scratch}/tmp/REST.summits.bed"
make_peaks "${ctcf_peaks}" "${scratch}/tmp/CTCF.peaks.bed"
make_summits "${ctcf_peaks}" "${scratch}/tmp/CTCF.summits.bed"
cut -f1,2 "${hg38_fasta}.fai" > "${scratch}/tmp/chrom_sizes.tsv"
bedtools slop -i "${scratch}/tmp/REST.summits.bed" -g "${scratch}/tmp/chrom_sizes.tsv" -b "${summit_window}" \
    > "${scratch}/tmp/REST.summit_window.bed"
bedtools slop -i "${scratch}/tmp/CTCF.summits.bed" -g "${scratch}/tmp/chrom_sizes.tsv" -b "${summit_window}" \
    > "${scratch}/tmp/CTCF.summit_window.bed"

printf "parameter\tvalue\n" > "${scratch}/parameters.tsv"
parameter_row "REST_sample" "${rest}"
parameter_row "CTCF_sample" "${ctcf}"
parameter_row "REST_peaks" "$(wc -l < "${scratch}/tmp/REST.peaks.bed")"
parameter_row "CTCF_peaks" "$(wc -l < "${scratch}/tmp/CTCF.peaks.bed")"
parameter_row "binding_rule" "factor summit +/- ${summit_window} bp"
parameter_row "summit_window_bp" "${summit_window}"

# 3. REGIONS AND FACTOR SUMMITS
# 3a. the region_ids of every class whose peak overlaps a factor summit +/- ${summit_window} bp. The 1 bp overlap
# with the whole WT REST peak is Task 4's rule, kept for that check
for class in PBAF_only shared BAF_only; do
    bedtools intersect -u -a "${task1}/${class}.peaks.bed" -b "${scratch}/tmp/REST.summit_window.bed" | cut -f4 \
        > "${scratch}/tmp/${class}.in_REST_summit_window.txt"
    bedtools intersect -u -a "${task1}/${class}.peaks.bed" -b "${scratch}/tmp/CTCF.summit_window.bed" | cut -f4 \
        > "${scratch}/tmp/${class}.in_CTCF_summit_window.txt"
done
bedtools intersect -u -a "${task1}/PBAF_only.peaks.bed" -b "${scratch}/tmp/REST.peaks.bed" | cut -f4 \
    > "${scratch}/tmp/PBAF_only.in_REST_peak_1bp.txt"

# 3b. the four groups of PBAF_only: the region peaks, region_ids in column 4
bedtools intersect -u -a "${task1}/PBAF_only.peaks.bed" -b "${scratch}/tmp/REST.summit_window.bed" \
    > "${scratch}/tmp/PBAF_only.with_REST.peaks.bed"
bedtools intersect -u -a "${scratch}/tmp/PBAF_only.with_REST.peaks.bed" -b "${scratch}/tmp/CTCF.summit_window.bed" \
    > "${scratch}/tmp/REST_and_CTCF.peaks.bed"
bedtools intersect -v -a "${scratch}/tmp/PBAF_only.with_REST.peaks.bed" -b "${scratch}/tmp/CTCF.summit_window.bed" \
    > "${scratch}/tmp/REST_only.peaks.bed"
bedtools intersect -u -a "${task1}/PBAF_only.peaks.bed" -b "${scratch}/tmp/CTCF.summit_window.bed" \
    | bedtools intersect -v -a - -b "${scratch}/tmp/REST.summit_window.bed" > "${scratch}/tmp/CTCF_only.peaks.bed"
bedtools intersect -v -a "${task1}/PBAF_only.peaks.bed" -b "${scratch}/tmp/REST.summit_window.bed" \
    "${scratch}/tmp/CTCF.summit_window.bed" > "${scratch}/tmp/neither.peaks.bed"

# 4. SUMMIT-TO-SUMMIT DISTANCE -- from each PBAF_only summit to the nearest factor summit. bedtools closest wants
# sorted files; a chromosome with no factor peak gives -1, and the R script leaves those out
sort -k1,1 -k2,2n "${task1}/PBAF_only.summits.bed" > "${scratch}/tmp/PBAF_only.summits.sorted.bed"
bedtools closest -d -t first -a "${scratch}/tmp/PBAF_only.summits.sorted.bed" -b "${scratch}/tmp/REST.summits.bed" \
    > "${scratch}/tmp/PBAF_only.REST_summit_distance.tsv"
bedtools closest -d -t first -a "${scratch}/tmp/PBAF_only.summits.sorted.bed" -b "${scratch}/tmp/CTCF.summits.bed" \
    > "${scratch}/tmp/PBAF_only.CTCF_summit_distance.tsv"

# 5. TABLES, TESTS AND PLOTS (R), then GO (R)
micromamba run -n r_analysis Rscript "${repo}/scripts/09_task5_rest_ctcf_pbaf/09b_task5_rest_ctcf_pbaf.R" \
    "${scratch}" "${task1}" "${task2}" "${task2_states}" "${task3}" "${task4_diff}" "${task4_links}" "${gene_annotation}"
micromamba run -n r_analysis Rscript "${repo}/scripts/09_task5_rest_ctcf_pbaf/09b_task5_go_enrichment.R" \
    "${scratch}" "${task4_diff}" "${task4_links}" "${gene_annotation}"

# 6. CHECKS -- the four groups together are PBAF_only (the checks of the tables are at the end of the R script)
n_pbaf_only=$(wc -l < "${task1}/PBAF_only.peaks.bed")
n_groups=$(cat "${scratch}/tmp/REST_only.peaks.bed" "${scratch}/tmp/CTCF_only.peaks.bed" \
    "${scratch}/tmp/REST_and_CTCF.peaks.bed" "${scratch}/tmp/neither.peaks.bed" | wc -l)
if [ "${n_groups}" -ne "${n_pbaf_only}" ]; then
    echo "[task5_rest_ctcf_pbaf] check failed: ${n_groups} regions in the four groups for ${n_pbaf_only} PBAF_only regions"
    exit 1
fi

wc -l "${scratch}/tmp/REST_only.peaks.bed" "${scratch}/tmp/CTCF_only.peaks.bed" \
    "${scratch}/tmp/REST_and_CTCF.peaks.bed" "${scratch}/tmp/neither.peaks.bed"
cat "${scratch}/cooccurrence.tsv"
cat "${scratch}/claims.tsv"
echo "[task5_rest_ctcf_pbaf] Done -- ${scratch}"
