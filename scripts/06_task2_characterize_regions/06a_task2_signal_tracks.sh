#!/bin/bash
#BSUB -J 06a_task2_signal_tracks[1-2]
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 8
#BSUB -W 04:00
#BSUB -R "rusage[mem=1000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J_%I.stdout
#BSUB -eo %J_%I.stderr
#BSUB -L /bin/bash

# Task 2: signal tracks (bigWig) of every ChIP-seq, ChIC and ATAC-seq sample, made as in the paper: deepTools
# bamCoverage normalized to 1x coverage (RPGC) in 10 bp bins, on the analysis BAMs
# submits a job array, one job per cell type (job 1: NHEM, job 2: 4L melanoma). Each job:
#   1. One bigWig per sample of the cell type, and its row of samples.tsv
#   2. Positive control: H3K4me3, H3K27ac, H3K27me3 and the input around the TSSs of protein-coding genes

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # mapping, data_processed, results
# one output folder per cell type inside it: NHEM/ and 4L_melanoma/
tracks_dir="${results}/06_task2_characterize_regions/signal_tracks"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# analysis BAMs from 02_align_to_hg38.sh: <SRR>.sorted.markdup.dedup.filtered.bam
bams="${data_processed}/02_align_to_hg38/bam"
# 03b: the read length of every sample (srr, read_length)
read_lengths="${data_processed}/03b_qc_aligned_data_summary/tables/read_length.tsv"
# 03b: one TSS per protein-coding gene of GENCODE v50 (BED6)
tss="${data_processed}/03b_qc_aligned_data_summary/tss_enrichment/gencode_v50.protein_coding.tss.bed"

# ================================ PARAMETERS ================================
# this job's cell type and the samples of its positive control: job 1 is NHEM, job 2 is the 4L melanoma line
if [ "${LSB_JOBINDEX}" = "1" ]; then
    cell_type="NHEM"
    h3k4me3="SRR29904078"    # H3K4me3 ChIP-seq, GSM8409490
    h3k27ac="SRR29904055"    # H3K27ac ChIP-seq, GSM8409487
    h3k27me3="SRR29904079"   # H3K27me3 ChIP-seq, GSM8409489
    input="SRR29904058"      # input, GSM8409484
elif [ "${LSB_JOBINDEX}" = "2" ]; then
    cell_type="4L_melanoma"
    h3k4me3="SRR29904066"    # H3K4me3 ChIP-seq, GSM8409476
    h3k27ac="SRR29904065"    # H3K27ac ChIP-seq, GSM8409477
    h3k27me3="SRR29904064"   # H3K27me3 ChIC (CUT&RUN), GSM8409478
    input="SRR29904082"      # input, GSM8409470
else
    echo "[task2_signal_tracks] no cell type for job ${LSB_JOBINDEX}"
    exit 1
fi
threads=8
bin_size=10     # paper
extension=200   # single-end reads are extended to this length: macs3's fallback fragment length in step 04

# ================================ EXPERIMENTAL CODE ================================
scratch="${tracks_dir}/${cell_type}"
mkdir -p "${scratch}"/{tss_check,logs}
# set +u around activation: conda activation scripts (openjdk, pulled in by picard) may reference unset variables
set +u; micromamba activate 03_qc_aligned_data; set -u

# stop if 03b's tables are missing
if [ ! -f "${read_lengths}" ] || [ ! -f "${tss}" ]; then
    echo "[task2_signal_tracks][${cell_type}] no ${read_lengths} or no ${tss} -- rerun 03b first"
    exit 1
fi

# 1. BIGWIGS -- the ChIP-seq, ChIC and ATAC-seq samples of the cell type in the mapping table
# a sample with a done marker is not made again; samples.tsv is written again on every run
printf "srr\tcell_type\tmark\tcondition\tread_length\textension\teffective_genome_size\n" > "${scratch}/samples.tsv"
for srr in $(awk -F'\t' -v c="${cell_type}" 'NR > 1 && $3 == c && $7 != "RNA-seq" {print $1}' "${mapping}"); do
    # mark, condition and layout are columns 4, 5 and 8 of this sample's row
    sample_row=$(awk -F'\t' -v r="${srr}" '$1 == r {print $4 "\t" $5 "\t" $8}' "${mapping}")
    IFS=$'\t' read -r mark condition layout <<< "${sample_row}"
    read_length=$(awk -F'\t' -v r="${srr}" '$1 == r {print $2}' "${read_lengths}")

    # deepTools' effective genome size of GRCh38 for reads of 50, 75, 100 and 150 bp: the one for the read length
    # nearest the sample's
    if [ "${read_length}" -lt 63 ]; then
        genome_size=2701495761
    elif [ "${read_length}" -lt 88 ]; then
        genome_size=2747877777
    elif [ "${read_length}" -lt 125 ]; then
        genome_size=2805636331
    else
        genome_size=2862010578
    fi

    # paired-end: --extendReads without a length extends each read to the end of its mate, the real fragment
    if [ "${layout}" = "PAIRED" ]; then
        extension_used="fragment"
    else
        extension_used="${extension}"
    fi
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "${srr}" "${cell_type}" "${mark}" "${condition}" \
        "${read_length}" "${extension_used}" "${genome_size}" >> "${scratch}/samples.tsv"

    if [ ! -f "${scratch}/logs/done_${srr}" ]; then
        if [ "${layout}" = "PAIRED" ]; then
            bamCoverage -b "${bams}/${srr}.sorted.markdup.dedup.filtered.bam" -o "${scratch}/${srr}.rpgc.bw" \
                --normalizeUsing RPGC --effectiveGenomeSize "${genome_size}" --binSize "${bin_size}" \
                --extendReads -p "${threads}"
        else
            bamCoverage -b "${bams}/${srr}.sorted.markdup.dedup.filtered.bam" -o "${scratch}/${srr}.rpgc.bw" \
                --normalizeUsing RPGC --effectiveGenomeSize "${genome_size}" --binSize "${bin_size}" \
                --extendReads "${extension}" -p "${threads}"
        fi
        touch "${scratch}/logs/done_${srr}"
    fi
done

# 2. POSITIVE CONTROL -- average signal 2 kb around each TSS, with 03b's settings for its ATAC TSS profile
# H3K4me3 and H3K27ac should peak at the TSS; H3K27me3 and the input should not
computeMatrix reference-point --referencePoint TSS -b 2000 -a 2000 --binSize "${bin_size}" \
    -S "${scratch}/${h3k4me3}.rpgc.bw" "${scratch}/${h3k27ac}.rpgc.bw" "${scratch}/${h3k27me3}.rpgc.bw" \
    "${scratch}/${input}.rpgc.bw" --samplesLabel H3K4me3 H3K27ac H3K27me3 Input \
    -R "${tss}" --missingDataAsZero -p "${threads}" -o "${scratch}/tss_check/tss_matrix.gz"
plotProfile -m "${scratch}/tss_check/tss_matrix.gz" --perGroup --plotTitle "${cell_type}" \
    -o "${scratch}/tss_check/tss_profile.pdf" --outFileNameData "${scratch}/tss_check/tss_profile.tsv"

# one bigWig per row of samples.tsv
ls "${scratch}"/*.rpgc.bw | wc -l
wc -l "${scratch}/samples.tsv"
echo "[task2_signal_tracks][${cell_type}] Done -- ${scratch}"
