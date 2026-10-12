#!/bin/bash
#BSUB -J 08a_task4_rnaseq_counts
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 8
#BSUB -W 02:00
#BSUB -R "rusage[mem=4000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J.stdout
#BSUB -eo %J.stderr
#BSUB -L /bin/bash

# Task 4: gene counts of the 20 RNA-seq samples (NHEM and 4L melanoma), counted with featureCounts as in the paper
#   1. Strandedness: one sample counted three ways (-s 0, 1, 2); the setting with the most assigned reads is used
#   2. One count matrix for all 20 samples
#   3. MultiQC report of STAR's mapping summaries and the featureCounts summary
# 8 of the 20 samples are not used by Task 4 (4L melanoma sgNTC, REST knockdown and scrambled shRNA); they are counted
# too, so there is one matrix for the project. 08b picks the columns it needs.

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, data_processed, results, ...
scratch="${results}/08_task4_differential_expression/rnaseq_counts"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# 02_align_to_hg38.sh: STAR's coordinate-sorted BAM of each RNA-seq sample, and STAR's mapping summary
bam_dir="${data_processed}/02_align_to_hg38/bam"
star_logs="${data_processed}/02_align_to_hg38/qc/star"
# ${gencode_gtf} of config.sh: the GENCODE v50 annotation that STAR's index was built with

# ================================ PARAMETERS ================================
threads=8
# the sample that is counted three ways: NHEM sgNTC rep 1 (GSM8476629). All 20 samples are from the same kit
strand_test_srr="SRR30333846"
# a count is a read that overlaps an exon of a gene; the read is assigned to the gene_id of that exon
feature="exon"
attribute="gene_id"

# ================================ EXPERIMENTAL CODE ================================
mkdir -p "${scratch}"/{logs,tmp,multiqc}
export TMPDIR="${scratch}/tmp"
# set +u around activation: conda activation scripts may reference unset variables
set +u; micromamba activate 08_task4_rnaseq_counts; set -u

# the 20 BAMs, one path per line (the unquoted $(cat) below gives featureCounts one file per path)
list_samples | awk -F'\t' -v dir="${bam_dir}" '$3 == "RNA-seq" {print dir "/" $1 ".sorted.bam"}' > "${scratch}/tmp/bams.txt"
n_bams=$(wc -l < "${scratch}/tmp/bams.txt")
if [ "${n_bams}" -ne 20 ]; then
    echo "[task4_rnaseq_counts] ${n_bams} RNA-seq samples in the mapping table, expected 20"
    exit 1
fi
for bam in $(cat "${scratch}/tmp/bams.txt"); do
    if [ ! -f "${bam}" ]; then
        echo "[task4_rnaseq_counts] no BAM ${bam} -- run 02_align_to_hg38.sh first"
        exit 1
    fi
done

# 1. STRANDEDNESS -- the paper does not say. The kit (NEXTFLEX Rapid Directional RNA-seq 2.0) is directional, so
# reads are expected on the strand opposite to the gene (-s 2). The fraction of reads that get a gene says which
# setting is right: a wrong strand setting assigns about half of them.
# Without -M, featureCounts leaves out the reads that map to more than one place (STAR's NH > 1)
if [ ! -f "${scratch}/logs/done_strandedness" ]; then
    printf "strand_setting\tassigned_fraction\n" > "${scratch}/strandedness.tsv"
    for s in 0 1 2; do
        featureCounts -a "${gencode_gtf}" -t "${feature}" -g "${attribute}" -s "${s}" -T "${threads}" \
            -o "${scratch}/tmp/strand_test_s${s}.txt" "${bam_dir}/${strand_test_srr}.sorted.bam"
        # the summary has one row per status (Assigned, Unassigned_NoFeatures, ...). The fraction is Assigned / all rows.
        awk -F'\t' -v s="${s}" -v OFS='\t' '
            NR > 1 { total += $2 }
            $1 == "Assigned" { assigned = $2 }
            END { print s, assigned / total }' "${scratch}/tmp/strand_test_s${s}.txt.summary" >> "${scratch}/strandedness.tsv"
    done
    touch "${scratch}/logs/done_strandedness"
fi
cat "${scratch}/strandedness.tsv"
# the setting with the highest fraction
strand=$(tail -n +2 "${scratch}/strandedness.tsv" | sort -k2,2nr | head -1 | cut -f1)
echo "[task4_rnaseq_counts] strand setting ${strand}"

# 2. COUNTS -- one matrix for the 20 samples
if [ ! -f "${scratch}/logs/done_counts" ]; then
    featureCounts -a "${gencode_gtf}" -t "${feature}" -g "${attribute}" -s "${strand}" -T "${threads}" \
        -o "${scratch}/featurecounts.txt" $(cat "${scratch}/tmp/bams.txt")
    touch "${scratch}/logs/done_counts"
fi

# gene_counts.tsv: gene_id, Length (the summed length of the gene's exons, used for TPM), then one column per SRR.
# featureCounts' file has a comment line, then Geneid Chr Start End Strand Length and the BAMs, named by their paths.
# cut keeps column 1 and columns 6 on; sed turns each path into the SRR
tail -n +2 "${scratch}/featurecounts.txt" | cut -f1,6- \
    | sed -e "1s#${bam_dir}/##g" -e '1s#\.sorted\.bam##g' -e '1s#^Geneid#gene_id#' > "${scratch}/gene_counts.tsv"

# 3. MULTIQC -- STAR's mapping summaries of the 20 samples and the featureCounts summary
list_samples | awk -F'\t' -v dir="${star_logs}" '$3 == "RNA-seq" {print dir "/" $1 ".Log.final.out"}' > "${scratch}/tmp/star_logs.txt"
micromamba run -n 02_alignment multiqc --force --filename rnaseq --outdir "${scratch}/multiqc" \
    $(cat "${scratch}/tmp/star_logs.txt") "${scratch}/featurecounts.txt.summary"

# 4. CHECKS -- the matrix has gene_id, Length and the 20 samples; every SRR of the mapping table is a column
n_columns=$(head -1 "${scratch}/gene_counts.tsv" | awk -F'\t' '{print NF}')
if [ "${n_columns}" -ne 22 ]; then
    echo "[task4_rnaseq_counts] check failed: ${n_columns} columns in gene_counts.tsv, expected 22"
    exit 1
fi
for srr in $(list_samples | awk -F'\t' '$3 == "RNA-seq" {print $1}'); do
    if ! head -1 "${scratch}/gene_counts.tsv" | grep -q -w "${srr}"; then
        echo "[task4_rnaseq_counts] check failed: no column for ${srr}"
        exit 1
    fi
done
wc -l "${scratch}/gene_counts.tsv"
echo "[task4_rnaseq_counts] Done -- ${scratch}"
