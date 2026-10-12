#!/bin/bash
#BSUB -J 04c_peak_calling_atac
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 6
#BSUB -W 24:00
#BSUB -R "rusage[mem=8000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J.stdout
#BSUB -eo %J.stderr
#BSUB -L /bin/bash

# ATAC-seq peak calling on the filtered BAMs from 02_align_to_hg38.sh (paper methods)
# for each group: merge its BAMs -> single-end BED -> macs3 -> drop peaks in ENCODE blacklisted regions
# groups: one per cell type and condition -- 4L_melanoma_DMSO, 4L_melanoma_BRM014_10m / _1h / _6h (2 replicates each),
#         4L_melanoma_WT, NHEM_WT (one sample each)

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, mapping, data_processed, ...
scratch="${data_processed}/04_peak_calling_atac"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# analysis BAMs from 02_align_to_hg38.sh: <SRR>.sorted.markdup.dedup.filtered.bam
bams="${data_processed}/02_align_to_hg38/bam"

# ================================ PARAMETERS ================================
threads=6

# ================================ EXPERIMENTAL CODE ================================
mkdir -p "${scratch}"/{merged,macs3,peaks,tmp,logs}
# set +u around activation: conda activation scripts may reference unset variables
set +u; micromamba activate 04_peak_calling; set -u

# MERGE GROUPS: group<TAB>SRR for every ATAC SRR. A group is a cell type and a condition (e.g. 4L_melanoma_BRM014_1h),
# so the replicates of a condition are merged and nothing else
awk -F'\t' -v OFS='\t' '$7 == "ATAC-seq" {print $3 "_" $5, $1}' "${mapping}" > "${scratch}/groups.tsv"
cut -f1 "${scratch}/groups.tsv" | sort -u > "${scratch}/group_names.txt"
echo "[peak_calling_atac] $(wc -l < "${scratch}/group_names.txt") groups: $(tr '\n' ' ' < "${scratch}/group_names.txt")"

# PEAK CALLING: one group after the other; a group with a done marker is skipped
for group in $(cat "${scratch}/group_names.txt"); do
    if [ -f "${scratch}/logs/done_${group}" ]; then continue; fi
    merged="${scratch}/merged/${group}.merged.bam"
    bed="${scratch}/tmp/${group}.merged.bed"

    # 1. MERGE the group's BAMs (their paths, one per line, go in a list file)
    awk -F'\t' -v g="${group}" -v dir="${bams}" '$1 == g {print dir "/" $2 ".sorted.markdup.dedup.filtered.bam"}' \
        "${scratch}/groups.tsv" > "${scratch}/merged/${group}.bams.txt"
    samtools merge -f -@ "${threads}" -b "${scratch}/merged/${group}.bams.txt" -o "${merged}"
    samtools index "${merged}"

    # 2. SINGLE-END BED: each mate is its own read, and its 5' end is a Tn5 cut site
    bedtools bamtobed -i "${merged}" > "${bed}"

    # 3. MACS3: a 200 bp window centred on each cut site (--shift -100 --extsize 200, paper)
    macs3 callpeak -t "${bed}" -f BED -g hs --nomodel --shift -100 --extsize 200 --keep-dup all -q 0.05 \
        -n "${group}.merged" --outdir "${scratch}/macs3" > "${scratch}/logs/${group}.log" 2>&1

    # 4. DROP PEAKS IN BLACKLISTED REGIONS
    bedtools intersect -v -a "${scratch}/macs3/${group}.merged_peaks.narrowPeak" -b "${blacklist}" \
        > "${scratch}/peaks/${group}.merged_peaks.noblacklist.narrowPeak"

    rm "${bed}"
    touch "${scratch}/logs/done_${group}"
done

echo "[peak_calling_atac] Done -- ${scratch}/peaks (FRiP: 04d_peak_qc.sh)"
