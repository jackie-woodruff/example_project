#!/bin/bash
#BSUB -J 08b_task4_differential_expression[1-2]
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 2
#BSUB -W 01:00
#BSUB -R "rusage[mem=4000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J_%I.stdout
#BSUB -eo %J_%I.stderr
#BSUB -L /bin/bash

# Task 4, part A: differential expression of ARID2 knockout against the control, in NHEM and in the 4L melanoma line
# (DESeq2, as in the paper). One job per cell type (job 1: NHEM, job 2: 4L melanoma). Each job:
#   1. Writes the sample table and reads the sequencing run of each sample from its FASTQ
#   2. Runs 08b_task4_differential_expression.R: the main model (KO against control), each guide on its own, TPM,
#      silent and switched-on genes, QC and plots

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, mapping, data_raw, results, ...
# one output folder per cell type inside it: NHEM/ and 4L_melanoma/. The counts are in rnaseq_counts/
task_dir="${results}/08_task4_differential_expression"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# 08a_task4_rnaseq_counts.sh: gene_counts.tsv (gene_id, Length and one column per RNA-seq sample) and featurecounts.txt.summary
counts_dir="${task_dir}/rnaseq_counts"
# 00_download_data.sh and 00_gene_annotation.R, ${gene_annotation} of config.sh: genes.tsv
# 00_download_data.sh: ${data_raw}/fastq/<SRR>.fastq.gz

# ================================ PARAMETERS ================================
# this job's cell type and its six samples: two controls and two samples of each guide
# NTC is the name of the control group in every table
if [ "${LSB_JOBINDEX}" = "1" ]; then
    cell_type="NHEM"
    # the control is the non-targeting guide; the exercise calls it WT (GSM8476629 to GSM8476634). The KO cells are
    # pooled CRISPR populations
    ntc_1="SRR30333846"   # sgNTC rep 1, GSM8476629
    ntc_2="SRR30333845"   # sgNTC rep 2, GSM8476630
    sg1_1="SRR30333844"   # ARID2KO_sg1 rep 1, GSM8476631
    sg1_2="SRR30333843"   # ARID2KO_sg1 rep 2, GSM8476632
    sg5_1="SRR30333842"   # ARID2KO_sg5 rep 1, GSM8476633
    sg5_2="SRR30333841"   # ARID2KO_sg5 rep 2, GSM8476634
elif [ "${LSB_JOBINDEX}" = "2" ]; then
    cell_type="4L_melanoma"
    # the control is the untransduced WT, which is the paper's comparison (Fig. 6A, "ARID2 KO vs. WT"). It was sequenced
    # on the same flow cell as the KO clones; the two sgNTC samples of the cell line were not (see batch.tsv)
    # none of these samples is in the exercise's table; they are in the same GEO series
    ntc_1="SRR30333854"   # WT rep 1, GSM8476621
    ntc_2="SRR30333853"   # WT rep 2, GSM8476622
    sg1_1="SRR30333850"   # ARID2KO_sg1.17 rep 1 (a clone), GSM8476625
    sg1_2="SRR30333849"   # ARID2KO_sg1.17 rep 2, GSM8476626
    sg5_1="SRR30333848"   # ARID2KO_sg5.11 rep 1 (a clone), GSM8476627
    sg5_2="SRR30333847"   # ARID2KO_sg5.11 rep 2, GSM8476628
else
    echo "[task4_differential_expression] no cell type for job ${LSB_JOBINDEX}"
    exit 1
fi

# ================================ EXPERIMENTAL CODE ================================
scratch="${task_dir}/${cell_type}"
mkdir -p "${scratch}/plots"
export TMPDIR="${scratch}"

if [ ! -f "${counts_dir}/gene_counts.tsv" ]; then
    echo "[task4_differential_expression][${cell_type}] no gene_counts.tsv in ${counts_dir} -- run 08a_task4_rnaseq_counts.sh first"
    exit 1
fi

# 1. SAMPLES -- srr, replicate, guide (NTC, sg1 or sg5) and group (NTC or KO)
printf "srr\treplicate\tguide\tgroup\n" > "${scratch}/samples.tsv"
printf "%s\t1\tNTC\tNTC\n" "${ntc_1}" >> "${scratch}/samples.tsv"
printf "%s\t2\tNTC\tNTC\n" "${ntc_2}" >> "${scratch}/samples.tsv"
printf "%s\t1\tsg1\tKO\n" "${sg1_1}" >> "${scratch}/samples.tsv"
printf "%s\t2\tsg1\tKO\n" "${sg1_2}" >> "${scratch}/samples.tsv"
printf "%s\t1\tsg5\tKO\n" "${sg5_1}" >> "${scratch}/samples.tsv"
printf "%s\t2\tsg5\tKO\n" "${sg5_2}" >> "${scratch}/samples.tsv"

# the first read name of each FASTQ holds the instrument, run, flow cell and lane (the sequencing batch).
# head reads from a process substitution, so zcat is stopped when head has its line
printf "srr\tread_name\n" > "${scratch}/fastq_headers.tsv"
for srr in "${ntc_1}" "${ntc_2}" "${sg1_1}" "${sg1_2}" "${sg5_1}" "${sg5_2}"; do
    header=$(head -n 1 <(zcat "${data_raw}/fastq/${srr}.fastq.gz"))
    printf "%s\t%s\n" "${srr}" "$(echo "${header}" | cut -d' ' -f2)" >> "${scratch}/fastq_headers.tsv"
done

# 2. DIFFERENTIAL EXPRESSION AND QC (R)
micromamba run -n r_analysis Rscript "${repo}/scripts/08_task4_differential_expression/08b_task4_differential_expression.R" \
    "${scratch}" "${counts_dir}/gene_counts.tsv" "${gene_annotation}/genes.tsv" "${scratch}/samples.tsv" "${mapping}" \
    "${scratch}/fastq_headers.tsv" "${cell_type}"

cat "${scratch}/summary.tsv"
echo "[task4_differential_expression][${cell_type}] Done -- ${scratch}"
