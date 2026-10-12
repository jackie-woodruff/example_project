#!/bin/bash
#BSUB -J 02_align_to_hg38[1-61]
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 8
#BSUB -W 12:00
#BSUB -R "rusage[mem=6000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J_%I.stdout
#BSUB -eo %J_%I.stderr
#BSUB -L /bin/bash

# Aligns the reads to hg38, then filters them
# submits a job array, one job for each fastq file
# Input: trimmed FASTQs from 01_qc_raw_data.sh (raw FASTQs for RNA-seq)
# Outputs (bam/): <SRR>.sorted.markdup.dedup.filtered.bam (ChIP-seq, ATAC-seq, ChIC), <SRR>.sorted.bam (RNA-seq)
# Per-assay breakdown:
#   ChIP-seq, ATAC-seq and CUT&RUN (ChIC) share one path, as in the paper: Bowtie2 with default parameters ->
#       duplicates marked -> duplicates, MAPQ < 30, improper pairs, chrM and scaffolds removed.
#       ENCODE blacklist regions are removed later, from the peaks (04), as in the paper.
#   ChIP-seq: aligned to one combined hg38 + dm6 reference (some samples have Drosophila spike-in chromatin).
#       The BAM is split by chromosome into a human BAM (chr1-22/X/Y) and a fly BAM (dm6 nuclear chromosomes),
#       both with the same filters; fly/human fragment counts are saved for normalisation.
#   ATAC-seq: aligned to hg38, allowing fragments up to 2 kb.
#   CUT&RUN: aligned to hg38, and separately to E. coli (spike-in). The E. coli alignment only gives the scale
#       factor (10000 / E. coli pairs, as nf-core/cutandrun does).
#   RNA-seq: STAR with the paper's parameters, no further filtering.


set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, mapping, data_processed, hg38_bt2, ...
scratch="${data_processed}/02_align_to_hg38"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# trimmed FASTQs from 01_qc_raw_data.sh (<SRR>.trimmed.fastq.gz SE; <SRR>_1/_2.trimmed.fastq.gz PE) -- ChIP / ChIC / ATAC
trimmed="${data_processed}/01_qc_raw_data/trimmed" # ChIP-seq, ATAC-seq, and Cut&Run
raw_fastq="${data_raw}/fastq" # RNA-seq

# references used (paths in config.sh):
#   ${hg38_bt2}        hg38 Bowtie2 index -- ATAC-seq, ChIC
#   ${hg38_dm6_bt2}    hg38 + dm6 Bowtie2 index -- ChIP-seq (Drosophila spike-in)
#   ${ecoli_bt2}       E. coli K-12 MG1655 Bowtie2 index -- ChIC spike-in
#   ${hg38_star}       STAR index -- RNA-seq

# ================================ PARAMETERS ================================
threads=8

# ================================ EXPERIMENTAL CODE ================================
# this job's sample: row ${LSB_JOBINDEX} of the sample list
read -r r layout assay <<< "$(list_samples | sed -n "${LSB_JOBINDEX}p")"
if [ -z "${r}" ]; then echo "[align_to_hg38] no sample on row ${LSB_JOBINDEX}"; exit 1; fi
if [ -f "${scratch}/logs/done_${r}" ]; then echo "[align_to_hg38][${r}] already done -- skipped"; exit 0; fi

mkdir -p "${scratch}"/{bam,qc/{bowtie2,markdup,filtered,star,spikein},tmp,logs}
# set +u around activation: conda activation scripts (openjdk, pulled in by picard) may reference unset variables
set +u; micromamba activate 02_alignment; set -u

if [ "${assay}" = "RNA-seq" ]; then
    # ---------------- RNA-SEQ: STAR (every RNA-seq run in GSE278549 is single-end, 75 bp) ----------------
    star_bam="${scratch}/bam/${r}.sorted.bam"   # STAR aligns and coordinate-sorts

    # 1. ALIGN -- STAR sorts the BAM itself; its logs (Log.final.out = mapping summary) go to qc/star
    # parameters are the same as the paper
    STAR --runMode alignReads --runThreadN "${threads}" --genomeDir "${hg38_star}" \
         --readFilesIn "${raw_fastq}/${r}.fastq.gz" --readFilesCommand zcat \
         --outFilterMultimapNmax 10 --outFilterMismatchNmax 10 --outFilterType BySJout \
         --outFilterIntronMotifs RemoveNoncanonicalUnannotated \
         --outSAMtype BAM SortedByCoordinate --outSAMattrRGline "ID:${r}" "SM:${r}" "PL:ILLUMINA" \
         --outFileNamePrefix "${scratch}/qc/star/${r}."
    mv "${scratch}/qc/star/${r}.Aligned.sortedByCoord.out.bam" "${star_bam}" # renamed to match the rest of the datasets

    # 2. INDEX + QC -- flagstat for the alignment rate, idxstats for the chrM fraction
    samtools index -@ "${threads}" "${star_bam}"
    samtools flagstat -@ "${threads}" "${star_bam}" > "${scratch}/qc/star/${r}.flagstat"
    samtools idxstats "${star_bam}" > "${scratch}/qc/star/${r}.idxstats"
    # NOTE: reads are not filtered yet!

else
    # ---------------- CHIP-SEQ / ATAC-SEQ / CUT&RUN (ChIC): Bowtie2 with default parameters (paper) ----------------
    markdup="${scratch}/bam/${r}.sorted.markdup.bam"                    # every read, duplicates flagged (kept for QC / re-filtering)
    filtered="${scratch}/bam/${r}.sorted.markdup.dedup.filtered.bam"    # analysis-ready (human): duplicates removed + filtered

    # ChIP-seq: hg38 + dm6, for the Drosophila spike-in chromatin; ATAC-seq and ChIC: hg38
    if [ "${assay}" = "ChIP-seq" ]; then index="${hg38_dm6_bt2}"; else index="${hg38_bt2}"; fi

    # Bowtie2 inputs and samtools filters depend on the layout (every ChIC run in GSE278549 is paired-end)
    filter=(-q 30 -F 3844)
    if [ "${layout}" = "PAIRED" ]; then
        bowtie2_input=(-1 "${trimmed}/${r}_1.trimmed.fastq.gz" -2 "${trimmed}/${r}_2.trimmed.fastq.gz")
        # ATAC fragments can exceed the 500 bp default. ChIP-seq and ChIC keep it ("standard parameters")
        if [ "${assay}" = "ATAC-seq" ]; then bowtie2_input+=(-X 2000); fi
        filter+=(-f 2 -e "[MQ] >= 30")
    else
        bowtie2_input=(-U "${trimmed}/${r}.trimmed.fastq.gz")
    fi

    # 1. ALIGN + SORT -- bowtie2 --> fixmate (MQ tag for the mate-MAPQ filter; fine on SE reads too)
    # --> coordinate sort (1 GB per thread)
    rm -f "${scratch}/tmp/${r}".*.bam   # sort temp files left by a killed run
    bowtie2 -p "${threads}" -x "${index}" "${bowtie2_input[@]}" \
            --rg-id "${r}" --rg "SM:${r}" --rg "PL:ILLUMINA" 2> "${scratch}/qc/bowtie2/${r}.log" \
        | samtools fixmate -u - - \
        | samtools sort -@ "${threads}" -m 1G -T "${scratch}/tmp/${r}" -o "${scratch}/tmp/${r}.sorted.bam" -

    # 2. MARK DUPLICATES (Picard, all reads kept, duplicates flagged). --READ_NAME_REGEX null turns off optical
    # duplicate detection: SRA read names don't carry the tile/x/y coordinates it needs
    picard -Xmx8g MarkDuplicates --INPUT "${scratch}/tmp/${r}.sorted.bam" --OUTPUT "${markdup}" \
        --METRICS_FILE "${scratch}/qc/markdup/${r}.picard_markdup_metrics.txt" \
        --ASSUME_SORT_ORDER coordinate --REMOVE_DUPLICATES false --READ_NAME_REGEX null \
        --TMP_DIR "${scratch}/tmp" > "${scratch}/qc/markdup/${r}.picard.log" 2>&1
    rm -f "${scratch}/tmp/${r}.sorted.bam"

    # 3. INDEX + QC, ALL READS -- flagstat for alignment/duplicate rates, idxstats for the chrM (and fly) fraction
    samtools index -@ "${threads}" "${markdup}"
    samtools flagstat -@ "${threads}" "${markdup}" > "${scratch}/qc/markdup/${r}.flagstat"
    samtools idxstats "${markdup}" > "${scratch}/qc/markdup/${r}.idxstats"

    # 4. DEDUP + FILTER -- one samtools view: -F 3844 drops the duplicates Picard flagged (0x400) along with unmapped /
    # secondary / QC-fail / supplementary reads; -q MAPQ; PE: proper pairs with both mates passing MAPQ, so no orphan
    # mates are left behind; only reads on chr1-22, X, Y (regions need the index from step 3)
    samtools view -@ "${threads}" -b "${filter[@]}" -o "${filtered}" "${markdup}" chr{1..22} chrX chrY
    samtools index -@ "${threads}" "${filtered}"
    samtools flagstat -@ "${threads}" "${filtered}" > "${scratch}/qc/filtered/${r}.flagstat"
    samtools stats -@ "${threads}" "${filtered}" > "${scratch}/qc/filtered/${r}.stats"

    # 5. CHIP-SEQ SPIKE-IN -- the same filter on the fly nuclear chromosomes -> spike-in BAM (DiffBind's "Spikein"
    # column) + fragment counts (reads for SE, pairs for PE: -F 128 counts read 1 / unpaired reads only)
    if [ "${assay}" = "ChIP-seq" ]; then
        spikein="${scratch}/bam/${r}.sorted.markdup.dedup.filtered.dm6.bam"
        samtools view -@ "${threads}" -b "${filter[@]}" -o "${spikein}" "${markdup}" "${dm6_spikein_chroms[@]}"
        samtools index -@ "${threads}" "${spikein}"
        human=$(samtools view -c -F 128 "${filtered}")
        fly=$(samtools view -c -F 128 "${spikein}")
        awk -v r="${r}" -v h="${human}" -v f="${fly}" -v OFS='\t' 'BEGIN {
            print "srr", "human_fragments", "dm6_fragments", "dm6_fraction"
            print r, h, f, (h + f > 0 ? f / (h + f) : 0)
        }' > "${scratch}/qc/spikein/${r}.counts.tsv"
    fi

    # 6. CHIC SPIKE-IN -- every read aligned again, to E. coli (default Bowtie2), then the scale factor from its log
    if [ "${assay}" = "ChIC" ]; then
        spikein="${scratch}/bam/${r}.spikein.sorted.bam"   # E. coli alignments (QC; the scale factor comes from the log)
        bowtie2 -p "${threads}" -x "${ecoli_bt2}" "${bowtie2_input[@]}" \
                --rg-id "${r}" --rg "SM:${r}" --rg "PL:ILLUMINA" 2> "${scratch}/qc/spikein/${r}.bowtie2.log" \
            | samtools sort -@ "${threads}" -m 1G -T "${scratch}/tmp/${r}.spikein" -o "${spikein}" -
        samtools index -@ "${threads}" "${spikein}"
        samtools flagstat -@ "${threads}" "${spikein}" > "${scratch}/qc/spikein/${r}.flagstat"

        # spike-in pairs = "aligned concordantly exactly 1 time" + "aligned concordantly >1 times"; 1 if there are none
        normalisation_c=10000 # nf-core standard
        awk -v r="${r}" -v c="${normalisation_c}" -v OFS='\t' '
            /aligned concordantly exactly 1 time/ { once = $1 }
            /aligned concordantly >1 times/       { multi = $1 }
            END {
                n = once + multi
                print "srr", "spikein_pairs", "normalisation_c", "scale_factor"
                print r, n, c, (n > 0 ? c / n : 1)
            }' "${scratch}/qc/spikein/${r}.bowtie2.log" > "${scratch}/qc/spikein/${r}.scale_factor.tsv"
    fi
fi

touch "${scratch}/logs/done_${r}"
echo "[align_to_hg38][${r}] Done"
