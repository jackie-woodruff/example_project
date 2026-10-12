#!/bin/bash
#BSUB -J 04d_peak_qc
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 6
#BSUB -W 06:00
#BSUB -R "rusage[mem=4000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J.stdout
#BSUB -eo %J.stderr
#BSUB -L /bin/bash

# QC of the peaks, run once 04b (ChIP-seq / ChIC final peak sets) and 04c (ATAC-seq group peaks) have finished
#   1. FRiP of every ChIP-seq, ChIC and ATAC-seq sample against its final peak set
#   2. Peaks of each ATAC replicate on its own, only to compare the replicates in step 3
#   3. Replicate concordance: the peaks the two replicates of a sample share (ENCODE's overlap rule)

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, mapping, data_processed, ...
scratch="${data_processed}/04d_peak_qc"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# analysis BAMs from 02_align_to_hg38.sh: <SRR>.sorted.markdup.dedup.filtered.bam
bams="${data_processed}/02_align_to_hg38/bam"
# 04b: the final peak set of every ChIP-seq / ChIC SRR, one file per SRR
final_peaks="${data_processed}/04_peak_calling_chip_chic/peaks/final"
# 04c: the ATAC peaks of each merge group, and its table of group<TAB>SRR
atac_peaks="${data_processed}/04_peak_calling_atac/peaks"
atac_groups="${data_processed}/04_peak_calling_atac/groups.tsv"

# ================================ PARAMETERS ================================
threads=6

# ================================ EXPERIMENTAL CODE ================================
mkdir -p "${scratch}"/{macs3,replicate_peaks,tmp,logs}
# set +u around activation: conda activation scripts may reference unset variables
set +u; micromamba activate 04_peak_calling; set -u

list_samples > "${scratch}/samples.tsv"

# 1. FRIP (ENCODE) -- reads in a peak / all reads, for every sample that has peaks
printf "srr\tassay\tcell_type\tmark\tcondition\treplicate\tpeaks\treads\treads_in_peaks\tfrip\n" > "${scratch}/frip.tsv"
while read -r r layout assay; do
    cell_type=$(awk -F'\t' -v r="${r}" '$1 == r {print $3}' "${mapping}")
    mark=$(awk -F'\t' -v r="${r}" '$1 == r {print $4}' "${mapping}")
    condition=$(awk -F'\t' -v r="${r}" '$1 == r {print $5}' "${mapping}")
    replicate=$(awk -F'\t' -v r="${r}" '$1 == r {print $6}' "${mapping}")
    # RNA-seq and the two inputs have no peaks
    if [ "${assay}" = "RNA-seq" ] || [ "${mark}" = "Input" ]; then continue; fi
    bam="${bams}/${r}.sorted.markdup.dedup.filtered.bam"

    if [ "${assay}" = "ATAC-seq" ]; then
        # the peaks of its merge group; both mates are counted, as 04c called the peaks
        group=$(awk -F'\t' -v r="${r}" '$2 == r {print $1}' "${atac_groups}")
        peak_file="${atac_peaks}/${group}.merged_peaks.noblacklist.narrowPeak"
        reads=$(samtools view -c -@ "${threads}" "${bam}")
        reads_in_peaks=$(samtools view -c -@ "${threads}" -L "${peak_file}" "${bam}")
    else
        # its final peak set; read 1 only, as 04a called the peaks
        peak_file=$(ls "${final_peaks}/${r}".*)
        reads=$(samtools view -c -@ "${threads}" -F 128 "${bam}")
        reads_in_peaks=$(samtools view -c -@ "${threads}" -F 128 -L "${peak_file}" "${bam}")
    fi

    peaks=$(wc -l < "${peak_file}")
    frip=$(awk -v a="${reads_in_peaks}" -v b="${reads}" 'BEGIN {printf "%.4f", a / b}')
    # one value per line, joined into one tab-separated row (paste -s)
    printf "%s\n" "${r}" "${assay}" "${cell_type}" "${mark}" "${condition}" "${replicate}" "${peaks}" \
        "${reads}" "${reads_in_peaks}" "${frip}" | paste -s - >> "${scratch}/frip.tsv"
done < "${scratch}/samples.tsv"

# 2. PEAKS OF EACH ATAC REPLICATE ON ITS OWN -- 04c's commands on one BAM; a replicate with a done marker is skipped
# 04c calls the ATAC peaks on merged BAMs, so the replicates have no peaks of their own to compare
awk -F'\t' '$7 == "ATAC-seq" && $6 != "" {print $1}' "${mapping}" > "${scratch}/atac_replicates.txt"
for r in $(cat "${scratch}/atac_replicates.txt"); do
    if [ -f "${scratch}/logs/done_${r}" ]; then continue; fi
    bed="${scratch}/tmp/${r}.sorted.markdup.dedup.filtered.bed"

    bedtools bamtobed -i "${bams}/${r}.sorted.markdup.dedup.filtered.bam" > "${bed}"
    macs3 callpeak -t "${bed}" -f BED -g hs --nomodel --shift -100 --extsize 200 --keep-dup all -q 0.05 \
        -n "${r}" --outdir "${scratch}/macs3" > "${scratch}/logs/${r}.log" 2>&1
    bedtools intersect -v -a "${scratch}/macs3/${r}_peaks.narrowPeak" -b "${blacklist}" \
        > "${scratch}/replicate_peaks/${r}_peaks.noblacklist.narrowPeak"

    rm "${bed}"
    touch "${scratch}/logs/done_${r}"
done

# 3. REPLICATE CONCORDANCE -- one row for every sample that has a replicate 1 and a replicate 2
# ENCODE's overlap rule: two peaks match when their overlap is at least 50% of either peak (-f 0.5 -F 0.5 -e)
#   shared_1: peaks of replicate 1 that match a peak of replicate 2; shared_2: the other way round
printf "assay\tcell_type\tmark\tcondition\tsrr_1\tsrr_2\tpeaks_1\tpeaks_2\t" > "${scratch}/replicate_concordance.tsv"
printf "shared_1\tshared_2\tfraction_1\tfraction_2\n" >> "${scratch}/replicate_concordance.tsv"
while read -r r1 layout assay; do
    cell_type=$(awk -F'\t' -v r="${r1}" '$1 == r {print $3}' "${mapping}")
    mark=$(awk -F'\t' -v r="${r1}" '$1 == r {print $4}' "${mapping}")
    condition=$(awk -F'\t' -v r="${r1}" '$1 == r {print $5}' "${mapping}")
    replicate=$(awk -F'\t' -v r="${r1}" '$1 == r {print $6}' "${mapping}")
    if [ "${assay}" = "RNA-seq" ] || [ "${replicate}" != "1" ]; then continue; fi

    # replicate 2: the same assay, cell type, mark and condition
    r2=$(awk -F'\t' -v a="${assay}" -v c="${cell_type}" -v m="${mark}" -v d="${condition}" \
        '$7 == a && $3 == c && $4 == m && $5 == d && $6 == "2" {print $1}' "${mapping}")
    if [ -z "${r2}" ]; then continue; fi

    if [ "${assay}" = "ATAC-seq" ]; then
        peaks_1="${scratch}/replicate_peaks/${r1}_peaks.noblacklist.narrowPeak"
        peaks_2="${scratch}/replicate_peaks/${r2}_peaks.noblacklist.narrowPeak"
    else
        peaks_1=$(ls "${final_peaks}/${r1}".*)
        peaks_2=$(ls "${final_peaks}/${r2}".*)
    fi

    n_1=$(wc -l < "${peaks_1}")
    n_2=$(wc -l < "${peaks_2}")
    shared_1=$(bedtools intersect -u -a "${peaks_1}" -b "${peaks_2}" -f 0.5 -F 0.5 -e | wc -l)
    shared_2=$(bedtools intersect -u -a "${peaks_2}" -b "${peaks_1}" -f 0.5 -F 0.5 -e | wc -l)
    fraction_1=$(awk -v a="${shared_1}" -v b="${n_1}" 'BEGIN {printf "%.4f", a / b}')
    fraction_2=$(awk -v a="${shared_2}" -v b="${n_2}" 'BEGIN {printf "%.4f", a / b}')
    printf "%s\n" "${assay}" "${cell_type}" "${mark}" "${condition}" "${r1}" "${r2}" "${n_1}" "${n_2}" \
        "${shared_1}" "${shared_2}" "${fraction_1}" "${fraction_2}" \
        | paste -s - >> "${scratch}/replicate_concordance.tsv"
done < "${scratch}/samples.tsv"

echo "[peak_qc] Done -- ${scratch}/frip.tsv, ${scratch}/replicate_concordance.tsv"
