#!/bin/bash
#BSUB -J 01_qc_raw_data
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 12
#BSUB -W 24:00
#BSUB -R "rusage[mem=4000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J.stdout
#BSUB -eo %J.stderr
#BSUB -L /bin/bash

# QC + adapter trimming of every FASTQ from 00_download_data.sh (ChIP-seq, ChIC/CUT&RUN, ATAC-seq, RNA-seq)
# ChIP-seq / ChIC / ATAC-seq: FastQC (raw) -> fastp -> FastQC (trimmed) per SRR
# RNA-seq: FastQC (raw) only -- no trimming

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, mapping, data_raw, ...
scratch="${data_processed}/01_qc_raw_data"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# raw FASTQs from 00_download_data.sh (<SRR>.fastq.gz SE; <SRR>_1/_2.fastq.gz PE)
raw_fastq="${data_raw}/fastq"

# ================================ FUNCTIONS ================================
# FastQC raw -> fastp -> FastQC trimmed for one SRR (RNA-seq: FastQC raw only); idempotent via logs/done_<SRR>
function qc_srr {
    local r=$1       # SRR ID from the mapping table
    local layout=$2  # SINGLE | PAIRED
    local assay=$3   # ChIP-seq | ChIC | ATAC-seq | RNA-seq -> selects the adapters / skips trimming
    [ -f "${scratch}/logs/done_${r}" ] && return 0

    local raw
    if [ "${layout}" = "PAIRED" ]; then
        raw=("${raw_fastq}/${r}_1.fastq.gz" "${raw_fastq}/${r}_2.fastq.gz")
    else
        raw=("${raw_fastq}/${r}.fastq.gz")
    fi

    # RNA-seq stops after the raw FastQC: 02 aligns its raw FASTQs with STAR
    if [ "${assay}" = "RNA-seq" ]; then
        fastqc -t 1 -o "${scratch}/fastqc/raw" "${raw[@]}" > "${scratch}/logs/${r}.log" 2>&1 \
            && touch "${scratch}/logs/done_${r}" \
            || echo "${r}" >> "${scratch}/logs/failed.txt"
        return 0
    fi

    # adapters given explicitly from the known library preps (paper methods): fastp's auto-detection is a
    # k-mer heuristic on the first reads and can come up empty, and PE overlap trimming needs >=30 bp of
    # R1/R2 overlap, so short-insert pairs (adapter dimers) are only caught by the adapter sequence
    local a1 a2
    if [ "${assay}" = "ATAC-seq" ]; then
        # Tn5/Nextera mosaic end, same on R1 and R2
        a1="CTGTCTCTTATACACATCT"
        a2="CTGTCTCTTATACACATCT"
    else
        # Illumina TruSeq: ChIP-seq; ChIC (NEBNext Ultra II DNA kit, GEO). ChIC checked in the reads:
        # R1 adapter on _1, R2 adapter on _2, no Nextera
        a1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
        a2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
    fi

    local trimmed io
    if [ "${layout}" = "PAIRED" ]; then
        trimmed=("${scratch}/trimmed/${r}_1.trimmed.fastq.gz" "${scratch}/trimmed/${r}_2.trimmed.fastq.gz")
        # PE: overlap-based trimming (default) + sequence-based trimming with the given adapter pair
        io=(-i "${raw[0]}" -I "${raw[1]}" -o "${trimmed[0]}" -O "${trimmed[1]}" \
            --adapter_sequence "${a1}" --adapter_sequence_r2 "${a2}")
    else
        trimmed=("${scratch}/trimmed/${r}.trimmed.fastq.gz")
        io=(-i "${raw[0]}" -o "${trimmed[0]}" --adapter_sequence "${a1}")
    fi

    # FastQC raw --> fastp (adapter + polyG trim, quality/length/N filter) --> FastQC trimmed --> done marker
    # --trim_poly_g explicit: fastp only auto-enables it from Illumina read names, which SRA strips
    # || if any error, log the SRR ID as failed
    fastqc -t 1 -o "${scratch}/fastqc/raw" "${raw[@]}" > "${scratch}/logs/${r}.log" 2>&1 \
        && fastp "${io[@]}" --trim_poly_g --length_required 15 \
            --qualified_quality_phred 15 --unqualified_percent_limit 40 --n_base_limit 5 \
            -w 1 -R "${r}" \
            -j "${scratch}/fastp/${r}.fastp.json" -h "${scratch}/fastp/${r}.fastp.html" >> "${scratch}/logs/${r}.log" 2>&1 \
        && fastqc -t 1 -o "${scratch}/fastqc/trimmed" "${trimmed[@]}" >> "${scratch}/logs/${r}.log" 2>&1 \
        && touch "${scratch}/logs/done_${r}" \
        || echo "${r}" >> "${scratch}/logs/failed.txt"
}

# ================================ EXPERIMENTAL CODE ================================
mkdir -p "${scratch}"/{fastqc/{raw,trimmed},fastp,trimmed,multiqc,logs}
rm -f "${scratch}/logs/failed.txt"
micromamba activate 01_qc

# QC + TRIM
list_samples > "${scratch}/samples.tsv"
echo "[qc_raw_data] $(wc -l < "${scratch}/samples.tsv") SRRs to QC"

export scratch raw_fastq
export -f qc_srr
# run the QC pipeline -> 12 samples at once (-P)
xargs -P 12 -L 1 bash -c 'qc_srr "$@"' _ < "${scratch}/samples.tsv" 2>&1 \
    | tee "${scratch}/logs/qc.log"

# MULTIQC: one report per assay and stage
#   <assay>_raw      FastQC on the raw reads
#   <assay>_trimmed  fastp + FastQC on the trimmed reads (none for RNA-seq, which isn't trimmed)
# each report gets an explicit list of its assay's files (--file-list), so no SRR lands in another assay's report
for assay in $(cut -f3 "${scratch}/samples.tsv" | sort -u); do
    for stage in raw trimmed; do
        [ "${assay}" = "RNA-seq" ] && [ "${stage}" = "trimmed" ] && continue
        list="${scratch}/multiqc/${assay}_${stage}.files.txt"
        while read -r r layout a; do
            if [ "${a}" != "${assay}" ]; then continue; fi
            if [ "${layout}" = "PAIRED" ]; then mates=("${r}_1" "${r}_2"); else mates=("${r}"); fi
            files=()
            for m in "${mates[@]}"; do
                if [ "${stage}" = "raw" ]; then
                    files+=("${scratch}/fastqc/raw/${m}_fastqc.zip")
                else
                    files+=("${scratch}/fastqc/trimmed/${m}.trimmed_fastqc.zip")
                fi
            done
            if [ "${stage}" = "trimmed" ]; then files+=("${scratch}/fastp/${r}.fastp.json"); fi
            # only files that exist: an SRR that failed is reported by stop_if_failed below, not by MultiQC
            for f in "${files[@]}"; do
                if [ -f "${f}" ]; then echo "${f}"; fi
            done
        done < "${scratch}/samples.tsv" > "${list}"
        multiqc -f -o "${scratch}/multiqc" -n "${assay}_${stage}" --file-list "${list}"
    done
done

micromamba deactivate

# Stop if any SRR failed QC/trimming
stop_if_failed "${scratch}"
echo "[qc_raw_data] Done -- all SRRs QC'd (ChIP-seq / ChIC / ATAC-seq trimmed; RNA-seq raw FastQC only)"
