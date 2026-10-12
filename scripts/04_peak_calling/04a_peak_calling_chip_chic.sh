#!/bin/bash
#BSUB -J 04a_peak_calling_chip_chic[1-97]
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 1
#BSUB -W 24:00
#BSUB -R "rusage[mem=8000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J_%I.stdout
#BSUB -eo %J_%I.stderr
#BSUB -L /bin/bash

# Peak calling for ChIP-seq and ChIC (CUT&RUN) on the filtered BAMs from 02_align_to_hg38.sh (paper methods)
#   histone marks: SICER2 (broad peaks)
#   everything else (SWI/SNF subunits, TFs, EZH2): macs3 (narrow peaks)
# each against the input of the same cell type; peaks in ENCODE blacklisted regions are then dropped
# submits a job array, one job per peak call (list_peak_calls in config.sh): macs3 is run once per SRR and q-value
# in ${peak_qvalues}, SICER2 once per SRR. 04b_peak_calling_chip_chic_summary.sh then picks each SRR's final q

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, mapping, data_processed, ...
scratch="${data_processed}/04_peak_calling_chip_chic"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# analysis BAMs from 02_align_to_hg38.sh: <SRR>.sorted.markdup.dedup.filtered.bam
bams="${data_processed}/02_align_to_hg38/bam"

# ================================ FUNCTIONS ================================
# print one row of the q-value table for a peak file of this job's SRR
function qvalue_row {
    local q=$1           # q-value (macs3) or FDR (SICER2) cutoff
    local peak_file=$2   # blacklist-filtered peaks at that cutoff, relative to ${scratch}
    local in_peaks=0
    local frip median_fe
    # FRiP (ENCODE): reads in a peak / all reads, read 1 only
    if [ -s "${scratch}/${peak_file}" ]; then
        in_peaks=$(samtools view -c -F 128 -L "${scratch}/${peak_file}" "${bam}")
    fi
    frip=$(awk -v a="${in_peaks}" -v b="${total}" 'BEGIN {printf "%.4f", a / b}')
    # median fold enrichment over the input (column 7 for both callers), NA if there are no peaks
    median_fe=$(cut -f7 "${scratch}/${peak_file}" | sort -g | awk '
        { v[NR] = $1 }
        END {
            if (NR == 0) print "NA"
            else if (NR % 2 == 1) print v[(NR + 1) / 2]
            else print (v[NR / 2] + v[NR / 2 + 1]) / 2
        }')
    # one value per line, joined into one tab-separated row (paste -s)
    printf "%s\n" "${r}" "${cell}" "${mark}" "${caller}" "${q}" "$(wc -l < "${scratch}/${peak_file}")" \
        "${frip}" "${median_fe}" "${peak_file}" | paste -s -
}

# ================================ EXPERIMENTAL CODE ================================
# this job's peak call: row ${LSB_JOBINDEX} of the peak-call list
read -r r cell mark caller q <<< "$(list_peak_calls | sed -n "${LSB_JOBINDEX}p")"
if [ -z "${r}" ]; then echo "[peak_calling_chip_chic] no peak call on row ${LSB_JOBINDEX}"; exit 1; fi
call="${r}.${caller}.${q}"   # e.g. SRR29904057.macs3.0.01, SRR29904079.sicer.all
if [ -f "${scratch}/logs/done_${call}" ]; then
    echo "[peak_calling_chip_chic][${call}] already done -- skipped"
    exit 0
fi

mkdir -p "${scratch}"/{macs3,sicer,peaks/all,qc,tmp,logs}
# this job's own temp dir: SICER2 writes its intermediate files to $TMPDIR
job_tmp="${scratch}/tmp/${call}"
rm -rf "${job_tmp}"
mkdir -p "${job_tmp}"
export TMPDIR="${job_tmp}"

# set +u around activation: conda activation scripts may reference unset variables
set +u; micromamba activate 04_peak_calling; set -u

bam="${bams}/${r}.sorted.markdup.dedup.filtered.bam"
# the input of the same cell type (ChIC samples use the ChIP-seq input too)
input=$(awk -F'\t' -v c="${cell}" '$3 == c && $4 == "Input" {print $1}' "${mapping}")
input_bam="${bams}/${input}.sorted.markdup.dedup.filtered.bam"
total=$(samtools view -c -F 128 "${bam}")   # all reads (read 1 only), for FRiP

if [ "${caller}" = "macs3" ]; then
    # 1. MACS3 at this q. The cutoff analysis is written by the q 0.05 job only: it covers every cutoff
    cutoff_flag=""
    if [ "${q}" = "0.05" ]; then cutoff_flag="--cutoff-analysis"; fi
    macs3 callpeak -t "${bam}" -c "${input_bam}" -f BAM -g hs --keep-dup all --fix-bimodal -q "${q}" ${cutoff_flag} \
        -n "${r}.q${q}" --outdir "${scratch}/macs3" > "${scratch}/logs/${call}.log" 2>&1

    # 2. DROP PEAKS IN BLACKLISTED REGIONS
    peak_file="peaks/all/${r}.q${q}_peaks.noblacklist.narrowPeak"
    bedtools intersect -v -a "${scratch}/macs3/${r}.q${q}_peaks.narrowPeak" -b "${blacklist}" \
        > "${scratch}/${peak_file}"

    # 3. ITS ROW OF THE Q-VALUE TABLE
    qvalue_row "${q}" "${peak_file}" > "${scratch}/qc/${call}.qvalue_rows.tsv"
else
    # 1. READ-1 BEDS of the SRR and of its input (SICER2 reads BED only), in this job's temp dir
    bed="${job_tmp}/${r}.sorted.markdup.dedup.filtered.read1.bed"
    input_bed="${job_tmp}/${input}.sorted.markdup.dedup.filtered.read1.bed"
    samtools view -u -F 128 "${bam}" | bedtools bamtobed -i stdin > "${bed}"
    samtools view -u -F 128 "${input_bam}" | bedtools bamtobed -i stdin > "${input_bed}"

    # 2. SICER2 with its defaults (200 bp windows, 600 bp gap)
    sicer -t "${bed}" -c "${input_bed}" -s hg38 -cpu 1 -o "${scratch}/sicer" > "${scratch}/logs/${call}.log" 2>&1

    # 3. DROP ISLANDS IN BLACKLISTED REGIONS
    islands="${scratch}/sicer/${r}.sorted.markdup.dedup.filtered.read1-W200-G600-islands-summary"
    bedtools intersect -v -a "${islands}" -b "${blacklist}" > "${scratch}/peaks/all/${r}.islands.noblacklist.bed"

    # 4. ISLANDS AT EACH FDR CUTOFF (column 8 <= q) and their rows of the q-value table
    for fdr in ${peak_qvalues}; do
        peak_file="peaks/all/${r}.islands.noblacklist.fdr${fdr}.bed"
        awk -v q="${fdr}" '$8 <= q' "${scratch}/peaks/all/${r}.islands.noblacklist.bed" > "${scratch}/${peak_file}"
        qvalue_row "${fdr}" "${peak_file}"
    done > "${scratch}/qc/${call}.qvalue_rows.tsv"
fi

rm -rf "${job_tmp}"
touch "${scratch}/logs/done_${call}"
echo "[peak_calling_chip_chic][${call}] Done"
