#!/bin/bash
#BSUB -J 06b_task2_characterize_regions[1-2]
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 8
#BSUB -W 04:00
#BSUB -R "rusage[mem=4000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J_%I.stdout
#BSUB -eo %J_%I.stderr
#BSUB -L /bin/bash

# Task 2: histone marks and position of the region classes, and the repressed subset of PBAF_only, in NHEM and in
# the 4L melanoma line, with the paper's methods (Grossi et al. 2025, Fig. 1A, B, E, F, 2A, B, S1B, S2B)
# One step is not the paper's: the null check, which compares the regions with matched control sites
# submits a job array, one job per cell type (job 1: NHEM, job 2: 4L melanoma). Each job:
#   1. Subsets: the PBAF_only peaks that overlap an H3K27me3 island (PBAF_repressed) and the others (PBAF_active)
#   2. Control sites: the ATAC-seq peaks that overlap no region
#   3. Null check, inputs: the control sites without any ARID2 or SS18 peak, and the GC content of every site
#   4. deepTools matrices around the peak centres: the classes, the two subsets, and the signal of every region
#   5. Tables, statistics and plots, with the null check (06b_task2_characterize_regions.R)
#   6. Heatmaps of the classes and of the two subsets
#   7. Checks
# The chromatin states (ChromHMM, Fig. 1C) are a job of their own: 06c_task2_chromatin_states.sh

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, data_processed, results, ...
# one output folder per cell type inside it: NHEM/ and 4L_melanoma/
task_dir="${results}/06_task2_characterize_regions"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# Task 1, one folder per cell type: regions.tsv, <class>.peaks.bed, <class>.summits.bed, all.summits.bed
task1_dir="${results}/05_task1_define_regions"
# 04a / 04b: each sample's final peaks or islands (peaks/final/), and macs3's own peak files at every q (macs3/)
peak_calling="${data_processed}/04_peak_calling_chip_chic"
# 04c: the ATAC-seq peaks of each group, peaks/<group>.merged_peaks.noblacklist.narrowPeak
atac_peak_calling="${data_processed}/04_peak_calling_atac"
# 00_download_data.sh, ${gene_annotation} of config.sh: gencode_v50.txdb.sqlite, genes.tsv
# 06a_task2_signal_tracks.sh, one folder per cell type: <SRR>.rpgc.bw
tracks_dir="${task_dir}/signal_tracks"

# ================================ PARAMETERS ================================
# this job's cell type and its samples: job 1 is NHEM, job 2 is the 4L melanoma line
# "extra": in the same GEO series but not in the exercise's table (which lists NHEM samples only; a 4L melanoma
# sample is marked like the NHEM sample of the same mark)
# marks: every sample of the cell type, in the order of the heatmap columns
if [ "${LSB_JOBINDEX}" = "1" ]; then
    cell_type="NHEM"
    cell_name="NHEM"          # as it is written in the titles of the heatmaps
    arid2="SRR29904057"       # ARID2 ChIP-seq, GSM8409485
    ss18="SRR29904056"        # SS18 ChIP-seq, GSM8409486
    h3k27ac="SRR29904055"     # H3K27ac ChIP-seq, GSM8409487
    h3k4me3="SRR29904078"     # H3K4me3 ChIP-seq, GSM8409490
    h3k4me1="SRR29904077"     # H3K4me1 ChIC (CUT&RUN), GSM8409491
    h3k27me3="SRR29904079"    # H3K27me3 ChIP-seq, GSM8409489
    input="SRR29904058"       # input, GSM8409484
    h2ak119ub="SRR32632395"   # extra: H2AK119ub ChIP-seq, GSM8837080
    h3k9me3="SRR29904080"     # extra: H3K9me3 ChIP-seq, GSM8409488
    atac="SRR32693018"        # extra: ATAC-seq, GSM8844776
    atac_group="NHEM_WT"      # extra: the group of 04c that holds this ATAC-seq sample's peaks
    rest="SRR29904076"        # extra: REST ChIP-seq, GSM8409492
    ctcf="SRR29904071"        # extra: CTCF ChIP-seq, GSM8409497
    marks="ARID2 SS18 H3K27ac H3K4me3 H3K4me1 H3K27me3 H2AK119ub H3K9me3 ATAC REST CTCF Input"
elif [ "${LSB_JOBINDEX}" = "2" ]; then
    cell_type="4L_melanoma"
    cell_name="4L melanoma"
    arid2="SRR29904081"       # ARID2 ChIP-seq, GSM8409471
    ss18="SRR29904070"        # SS18 ChIP-seq, GSM8409472
    h3k27ac="SRR29904065"     # H3K27ac ChIP-seq, GSM8409477
    h3k4me3="SRR29904066"     # H3K4me3 ChIP-seq, GSM8409476
    h3k4me1="SRR29904063"     # H3K4me1 ChIC (CUT&RUN), GSM8409479
    h3k27me3="SRR29904064"    # H3K27me3 ChIC (CUT&RUN), GSM8409478
    input="SRR29904082"       # input, GSM8409470
    h2ak119ub="SRR32632396"   # extra: H2AK119ub ChIP-seq, GSM8837079
    h3k9me3="SRR29904062"     # extra: H3K9me3 ChIC (CUT&RUN), GSM8409480
    atac="SRR32693019"        # extra: ATAC-seq, untreated, GSM8844775
    atac_group="4L_melanoma_WT"   # extra: the group of 04c that holds this ATAC-seq sample's peaks
    rest="SRR29904061"        # extra: REST ChIP-seq, untreated, GSM8409481
    # the sample table has no CTCF sample of the 4L melanoma line
    marks="ARID2 SS18 H3K27ac H3K4me3 H3K4me1 H3K27me3 H2AK119ub H3K9me3 ATAC REST Input"
else
    echo "[task2_characterize_regions] no cell type for job ${LSB_JOBINDEX}"
    exit 1
fi
threads=8
flank=3000              # the matrices cover this many bp on each side of a peak centre (the paper's figures)
heatmap_bin=10          # deepTools' default bin size; the paper names none
sort_track=3            # heatmap rows are sorted by this column of ${marks}: H3K27ac, as in the paper's Fig. 1B
null_q="0.05"           # null check: its control sites overlap no peak of either factor at this q, the most lenient

# ================================ FUNCTIONS ================================
# add one sample to samples.tsv: its mark, SRR and role (core or extra)
# the job stops if the sample has no bigWig yet
function add_sample {
    local mark=$1
    local srr=$2
    local role=$3
    if [ ! -f "${tracks}/logs/done_${srr}" ]; then
        echo "[task2_characterize_regions][${cell_type}] no bigWig for ${mark} (${srr}) -- run 06a_task2_signal_tracks.sh first"
        exit 1
    fi
    printf "%s\t%s\t%s\n" "${mark}" "${srr}" "${role}" >> "${scratch}/samples.tsv"
}

# one heatmap as a pdf and a png. The arguments after the title are the region labels.
# zmax is one number per track; it stays unquoted so plotHeatmap gets one --zMax value per track.
function draw_heatmap {
    local matrix=$1
    local name=$2
    local title=$3
    shift 3
    for format in pdf png; do
        plotHeatmap -m "${matrix}" -o "${scratch}/plots/${name}.${format}" \
            --dpi 300 --sortUsingSamples "${sort_track}" --whatToShow "heatmap and colorbar" --colorMap Greys \
            --zMin 0 --zMax ${zmax} --regionsLabel "$@" --refPointLabel 0 \
            --xAxisLabel "" --heatmapHeight 18 --heatmapWidth 3 \
            --plotTitle "${title}"
    done
}

# ================================ EXPERIMENTAL CODE ================================
scratch="${task_dir}/${cell_type}"
task1="${task1_dir}/${cell_type}"
tracks="${tracks_dir}/${cell_type}"
mkdir -p "${scratch}"/{matrices,plots,tmp,logs}
# temp files of sort, deepTools and R go to scratch
export TMPDIR="${scratch}/tmp"
# set +u around activation: conda activation scripts (openjdk, pulled in by picard) may reference unset variables
set +u; micromamba activate 03_qc_aligned_data; set -u

# stop if Task 1's regions or the gene annotation is missing
if [ ! -f "${task1}/regions.tsv" ]; then
    echo "[task2_characterize_regions][${cell_type}] no regions.tsv in ${task1} -- rerun Task 1 first"
    exit 1
fi
if [ ! -f "${gene_annotation}/gencode_v50.txdb.sqlite" ]; then
    echo "[task2_characterize_regions][${cell_type}] no TxDb in ${gene_annotation} -- run 00_download_data.sh first"
    exit 1
fi
# samples.tsv: one row per sample. Every later step looks a mark's SRR up in it
printf "mark\tsrr\trole\n" > "${scratch}/samples.tsv"
add_sample ARID2 "${arid2}" core
add_sample SS18 "${ss18}" core
add_sample H3K27ac "${h3k27ac}" core
add_sample H3K4me3 "${h3k4me3}" core
add_sample H3K4me1 "${h3k4me1}" core
add_sample H3K27me3 "${h3k27me3}" core
add_sample H2AK119ub "${h2ak119ub}" extra
add_sample H3K9me3 "${h3k9me3}" extra
add_sample ATAC "${atac}" extra
add_sample REST "${rest}" extra
if [ "${cell_type}" = "NHEM" ]; then
    add_sample CTCF "${ctcf}" extra
fi
add_sample Input "${input}" core

# 1. SUBSETS -- repressed PBAF regions are the PBAF regions that overlap an H3K27me3 peak (paper, Fig. 1F, S2B)
# each sample's final peak set from step 04 (one file per SRR)
h3k27me3_islands=$(ls "${peak_calling}/peaks/final/${h3k27me3}".*)
rest_peaks=$(ls "${peak_calling}/peaks/final/${rest}".*)

# the regions of every class whose peak overlaps an H3K27me3 island, and those whose peak overlaps a REST peak:
# their region_ids (column 4), one per line
cat "${task1}/PBAF_only.peaks.bed" "${task1}/shared.peaks.bed" "${task1}/BAF_only.peaks.bed" \
    > "${scratch}/tmp/all_peaks.bed"
bedtools intersect -u -a "${scratch}/tmp/all_peaks.bed" -b "${h3k27me3_islands}" | cut -f4 \
    > "${scratch}/tmp/all_peaks.in_H3K27me3_island.txt"
bedtools intersect -u -a "${scratch}/tmp/all_peaks.bed" -b "${rest_peaks}" | cut -f4 \
    > "${scratch}/tmp/all_peaks.in_REST_peak.txt"

# the two subsets of PBAF_only: -u keeps the peaks with an overlap, -v the peaks without one
bedtools intersect -u -a "${task1}/PBAF_only.peaks.bed" -b "${h3k27me3_islands}" > "${scratch}/PBAF_repressed.peaks.bed"
bedtools intersect -v -a "${task1}/PBAF_only.peaks.bed" -b "${h3k27me3_islands}" > "${scratch}/PBAF_active.peaks.bed"
for subset in PBAF_repressed PBAF_active; do
    if [ ! -s "${scratch}/${subset}.peaks.bed" ]; then
        echo "[task2_characterize_regions][${cell_type}] ${subset} is empty: there are no two subsets to describe"
        exit 1
    fi
    # the summits of the subset: the lines of Task 1's summits that carry one of its region_ids (column 4)
    cut -f4 "${scratch}/${subset}.peaks.bed" > "${scratch}/tmp/${subset}.ids.txt"
    grep -w -F -f "${scratch}/tmp/${subset}.ids.txt" "${task1}/PBAF_only.summits.bed" > "${scratch}/${subset}.summits.bed"
done

# 2. CONTROL SITES -- the ATAC-seq peaks that overlap no region (the paper's CTRL sites, Fig. 2B)
# BED6 with a name of its own in column 4
bedtools intersect -v -a "${atac_peak_calling}/peaks/${atac_group}.merged_peaks.noblacklist.narrowPeak" \
    -b "${scratch}/tmp/all_peaks.bed" \
    | awk -v OFS='\t' '{print $1, $2, $3, sprintf("CTRL_%06d", NR), 0, "+"}' > "${scratch}/control_sites.bed"

# 3. NULL CHECK, INPUTS -- the R script asks whether the regions are in H3K27me3 islands more often than control
# sites that are as accessible and have the same GC content
# 3a. the control sites a region may be compared with: those that overlap no ARID2 or SS18 peak at q ${null_q}
# (macs3's own files, from before the blacklist filter)
bedtools intersect -v -a "${scratch}/control_sites.bed" \
    -b "${peak_calling}/macs3/${arid2}.q${null_q}_peaks.narrowPeak" \
    "${peak_calling}/macs3/${ss18}.q${null_q}_peaks.narrowPeak" > "${scratch}/tmp/null_candidates.bed"

# 3b. GC content of the window the signal is taken from (the peak centre +/- ${flank} bp), for every region and
# every one of those control sites. bedtools nuc prints a header line, then the 4 BED columns, the AT fraction
# and the GC fraction (column 6)
cut -f1,2 "${hg38_fasta}.fai" > "${scratch}/tmp/chrom_sizes.tsv"
cat "${scratch}/tmp/all_peaks.bed" "${scratch}/tmp/null_candidates.bed" \
    | awk -v OFS='\t' '{centre = int(($2 + $3) / 2); print $1, centre, centre + 1, $4}' \
    | bedtools slop -i - -g "${scratch}/tmp/chrom_sizes.tsv" -b "${flank}" > "${scratch}/tmp/site_windows.bed"
printf "id\tgc\n" > "${scratch}/tmp/site_windows.gc.tsv"
bedtools nuc -fi "${hg38_fasta}" -bed "${scratch}/tmp/site_windows.bed" \
    | awk -F'\t' -v OFS='\t' 'NR > 1 {print $4, $6}' >> "${scratch}/tmp/site_windows.gc.tsv"

# 3c. the H3K27me3 islands as a 3-column BED for the R script
cut -f1-3 "${h3k27me3_islands}" > "${scratch}/tmp/H3K27me3_islands.bed"

# 4. MATRICES -- deepTools computeMatrix on the RPGC tracks, with the centre of each peak as the reference point
# (paper). A BED of peaks gives the centre of each peak
# one bigWig path per line. The unquoted $(cat) below gives computeMatrix one file per track.
rm -f "${scratch}/tmp/bigwigs.txt"
for mark in ${marks}; do
    srr=$(awk -F'\t' -v m="${mark}" '$1 == m {print $2}' "${scratch}/samples.tsv")
    printf "%s\n" "${tracks}/${srr}.rpgc.bw" >> "${scratch}/tmp/bigwigs.txt"
done

# 4a. the classes. No --skipZeros: every region stays in the matrix, so its rows are the classes, group after
# group in the order of their BED files (PBAF_only first). Skipped when its done marker is newer (-nt) than
# Task 1's peaks
if [ ! "${scratch}/logs/done_matrix_classes" -nt "${task1}/PBAF_only.peaks.bed" ]; then
    computeMatrix reference-point --referencePoint center -a "${flank}" -b "${flank}" --binSize "${heatmap_bin}" \
        -R "${task1}/PBAF_only.peaks.bed" "${task1}/shared.peaks.bed" "${task1}/BAF_only.peaks.bed" \
        -S $(cat "${scratch}/tmp/bigwigs.txt") --samplesLabel ${marks} --missingDataAsZero -p "${threads}" \
        -o "${scratch}/matrices/classes.matrix.gz"
    touch "${scratch}/logs/done_matrix_classes"
fi

# 4b. the two subsets of PBAF_only
computeMatrix reference-point --referencePoint center -a "${flank}" -b "${flank}" --binSize "${heatmap_bin}" \
    -R "${scratch}/PBAF_repressed.peaks.bed" "${scratch}/PBAF_active.peaks.bed" \
    -S $(cat "${scratch}/tmp/bigwigs.txt") --samplesLabel ${marks} --missingDataAsZero -p "${threads}" \
    -o "${scratch}/matrices/subsets.matrix.gz"

# the average of each group of regions in every bin, as a table for the R script
plotProfile -m "${scratch}/matrices/classes.matrix.gz" --regionsLabel PBAF_only shared BAF_only \
    -o "${scratch}/matrices/classes.profile.pdf" --outFileNameData "${scratch}/matrices/classes.profile.tsv"
plotProfile -m "${scratch}/matrices/subsets.matrix.gz" --regionsLabel PBAF_repressed PBAF_active \
    -o "${scratch}/matrices/subsets.profile.pdf" --outFileNameData "${scratch}/matrices/subsets.profile.tsv"

# 4c. the signal of every region and control site, for the violin and box plots of the R script: the same window
# in two bins, one on each side of the peak centre. --averageTypeBins sum adds up the signal of a bin
computeMatrix reference-point --referencePoint center -a "${flank}" -b "${flank}" --binSize "${flank}" \
    --averageTypeBins sum \
    -R "${task1}/PBAF_only.peaks.bed" "${task1}/shared.peaks.bed" "${task1}/BAF_only.peaks.bed" \
    "${scratch}/control_sites.bed" \
    -S $(cat "${scratch}/tmp/bigwigs.txt") --samplesLabel ${marks} --missingDataAsZero -p "${threads}" \
    -o "${scratch}/matrices/signal.matrix.gz"

# 5. TABLES, STATISTICS AND PLOTS (R), with the null check
micromamba run -n r_analysis Rscript \
    "${repo}/scripts/06_task2_characterize_regions/06b_task2_characterize_regions.R" "${task1}" "${gene_annotation}" \
    "${scratch}" "${flank}" "${cell_type}"

# 6. HEATMAPS -- rows sorted by H3K27ac within each group of regions (the analogues of the paper's Fig. 1B and 1F)
# the top of each track's colour scale, one number per track in the order of ${marks}, written by the R script
# the title also leaves room above the first group: without it the label of a small group is cut off at the top
zmax=$(cat "${scratch}/tmp/heatmap_zmax.txt")
draw_heatmap "${scratch}/matrices/classes.matrix.gz" heatmap_classes \
    "${cell_name}: signal around the peak centres of each class (RPGC), rows sorted by H3K27ac" \
    PBAF_only shared BAF_only
draw_heatmap "${scratch}/matrices/subsets.matrix.gz" heatmap_subsets \
    "${cell_name}: signal around the PBAF_only peak centres (RPGC), rows sorted by H3K27ac" \
    PBAF_repressed PBAF_active

# 7. CHECKS -- the two subsets together are PBAF_only (the checks of the tables are at the end of the R script)
n_pbaf_only=$(wc -l < "${task1}/PBAF_only.peaks.bed")
n_repressed=$(wc -l < "${scratch}/PBAF_repressed.peaks.bed")
n_active=$(wc -l < "${scratch}/PBAF_active.peaks.bed")
if [ $((n_repressed + n_active)) -ne "${n_pbaf_only}" ]; then
    echo "[task2_characterize_regions][${cell_type}] check failed: ${n_repressed} + ${n_active} subset regions for" \
        "${n_pbaf_only} PBAF_only regions"
    exit 1
fi

# the sizes of the two subsets (peaks and summits) and of PBAF_only, as the number of lines of each BED
wc -l "${scratch}/PBAF_repressed.peaks.bed" "${scratch}/PBAF_repressed.summits.bed" \
    "${scratch}/PBAF_active.peaks.bed" "${scratch}/PBAF_active.summits.bed" "${task1}/PBAF_only.peaks.bed"
cat "${scratch}/repressed_by_class.tsv"
cat "${scratch}/island_by_tss.tsv"
cat "${scratch}/null_check.tsv"
echo "[task2_characterize_regions][${cell_type}] Done -- ${scratch}"
