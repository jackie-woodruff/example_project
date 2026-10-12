#!/bin/bash
#BSUB -J 06c_task2_chromatin_states[1-2]
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 8
#BSUB -W 08:00
#BSUB -R "rusage[mem=4000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J_%I.stdout
#BSUB -eo %J_%I.stderr
#BSUB -L /bin/bash

# Task 2: chromatin states of the region classes with ChromHMM, in NHEM and in the 4L melanoma line (paper,
# Fig. 1C and S1C)
# submits a job array, one job per cell type (job 1: NHEM, job 2: 4L melanoma). Each job:
#   1. Binarize: every 200 bp bin of the genome gets a 1 or a 0 for each of the five histone marks
#   2. Learn a model of the cell type with 7 states
#   3. The state at the centre of every region's peak
#   4. Tables and plots (06c_task2_chromatin_states.R)
#   5. Checks
# The states of a model are numbered, not named. After the first run, look at plots/emissions.png, write the name
# of each state in data/chromhmm_state_labels.tsv, and run the job again: steps 1 and 2 are skipped

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, data_processed, results, ...
# one output folder per cell type inside it: NHEM/ and 4L_melanoma/
task_dir="${results}/06_task2_chromatin_states"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# Task 1, one folder per cell type: <class>.peaks.bed
task1_dir="${results}/05_task1_define_regions"
# analysis BAMs from 02_align_to_hg38.sh: <SRR>.sorted.markdup.dedup.filtered.bam
bams="${data_processed}/02_align_to_hg38/bam"
# the name of each state of each cell type's model: cell_type, state, label (written by hand, see above)
state_labels="${repo}/data/chromhmm_state_labels.tsv"

# ================================ PARAMETERS ================================
# this job's cell type and its samples: job 1 is NHEM, job 2 is the 4L melanoma line
# the five histone marks of the paper's models (Fig. S1C); the input is the control of every mark
if [ "${LSB_JOBINDEX}" = "1" ]; then
    cell_type="NHEM"
    h3k4me1="SRR29904077"     # H3K4me1 ChIC (CUT&RUN), GSM8409491
    h3k27ac="SRR29904055"     # H3K27ac ChIP-seq, GSM8409487
    h3k4me3="SRR29904078"     # H3K4me3 ChIP-seq, GSM8409490
    h3k27me3="SRR29904079"    # H3K27me3 ChIP-seq, GSM8409489
    h3k9me3="SRR29904080"     # H3K9me3 ChIP-seq, GSM8409488 (not in the exercise's table)
    input="SRR29904058"       # input, GSM8409484
elif [ "${LSB_JOBINDEX}" = "2" ]; then
    cell_type="4L_melanoma"
    h3k4me1="SRR29904063"     # H3K4me1 ChIC (CUT&RUN), GSM8409479
    h3k27ac="SRR29904065"     # H3K27ac ChIP-seq, GSM8409477
    h3k4me3="SRR29904066"     # H3K4me3 ChIP-seq, GSM8409476
    h3k27me3="SRR29904064"    # H3K27me3 ChIC (CUT&RUN), GSM8409478
    h3k9me3="SRR29904062"     # H3K9me3 ChIC (CUT&RUN), GSM8409480
    input="SRR29904082"       # input, GSM8409470
else
    echo "[task2_chromatin_states] no cell type for job ${LSB_JOBINDEX}"
    exit 1
fi
threads=8
n_states=7              # the states of the paper's models (Fig. 1C, S1C)
java_memory="-Xmx24g"   # ChromHMM's wrapper gives Java 1 GB unless told otherwise

# ================================ EXPERIMENTAL CODE ================================
scratch="${task_dir}/${cell_type}"
task1="${task1_dir}/${cell_type}"
mkdir -p "${scratch}"/{binarized,model,plots,tmp,logs}
export TMPDIR="${scratch}/tmp"
# set +u around activation: the activation script of openjdk references unset variables
set +u; micromamba activate 06_chromhmm; set -u

if [ ! -f "${task1}/PBAF_only.peaks.bed" ]; then
    echo "[task2_chromatin_states][${cell_type}] no PBAF_only.peaks.bed in ${task1} -- rerun Task 1 first"
    exit 1
fi

# chromosome lengths of chr1-22, X and Y: the chromosomes the model is learned on
awk -v OFS='\t' '$1 ~ /^chr([0-9]+|X|Y)$/ {print $1, $2}' "${hg38_fasta}.fai" > "${scratch}/tmp/chrom_sizes.tsv"

# 1. BINARIZE -- ChromHMM BinarizeBam with its defaults: 200 bp bins, and a mark is 1 in a bin when its reads are
# more than expected from the input reads around the bin (Poisson, p < 0.0001)
# the table ChromHMM reads: cell type, mark, the mark's BAM, the BAM of its control
printf "%s\t%s\t%s\t%s\n" "${cell_type}" H3K4me1 "${h3k4me1}.sorted.markdup.dedup.filtered.bam" \
    "${input}.sorted.markdup.dedup.filtered.bam" > "${scratch}/tmp/marks.tsv"
printf "%s\t%s\t%s\t%s\n" "${cell_type}" H3K27ac "${h3k27ac}.sorted.markdup.dedup.filtered.bam" \
    "${input}.sorted.markdup.dedup.filtered.bam" >> "${scratch}/tmp/marks.tsv"
printf "%s\t%s\t%s\t%s\n" "${cell_type}" H3K4me3 "${h3k4me3}.sorted.markdup.dedup.filtered.bam" \
    "${input}.sorted.markdup.dedup.filtered.bam" >> "${scratch}/tmp/marks.tsv"
printf "%s\t%s\t%s\t%s\n" "${cell_type}" H3K27me3 "${h3k27me3}.sorted.markdup.dedup.filtered.bam" \
    "${input}.sorted.markdup.dedup.filtered.bam" >> "${scratch}/tmp/marks.tsv"
printf "%s\t%s\t%s\t%s\n" "${cell_type}" H3K9me3 "${h3k9me3}.sorted.markdup.dedup.filtered.bam" \
    "${input}.sorted.markdup.dedup.filtered.bam" >> "${scratch}/tmp/marks.tsv"

# -mixed: the BAMs are a mix of single-end and paired-end samples. A pair is counted once, a single-end read as
# usual; without it both reads of a pair are counted
if [ ! -f "${scratch}/logs/done_binarize" ]; then
    ChromHMM.sh "${java_memory}" BinarizeBam -mixed "${scratch}/tmp/chrom_sizes.tsv" "${bams}" \
        "${scratch}/tmp/marks.tsv" "${scratch}/binarized"
    touch "${scratch}/logs/done_binarize"
fi

# 2. LEARN THE MODEL -- ChromHMM LearnModel with its defaults. It writes the emissions of the states
# (emissions_<states>.txt) and the state of every bin of the genome (<cell type>_<states>_segments.bed)
# -noautoopen -nobrowser -noenrich -noimage: no web page, genome browser files, enrichment tables or images
if [ ! -f "${scratch}/logs/done_model_${n_states}" ]; then
    ChromHMM.sh "${java_memory}" LearnModel -p "${threads}" -noautoopen -nobrowser -noenrich -noimage \
        "${scratch}/binarized" "${scratch}/model" "${n_states}" hg38
    touch "${scratch}/logs/done_model_${n_states}"
fi
segments="${scratch}/model/${cell_type}_${n_states}_segments.bed"

# 3. THE STATE OF EVERY REGION -- the state of the bin that holds the centre of the region's peak
# 1 bp at the centre of each peak, with the region_id in column 4
cat "${task1}/PBAF_only.peaks.bed" "${task1}/shared.peaks.bed" "${task1}/BAF_only.peaks.bed" \
    | awk -v OFS='\t' '{centre = int(($2 + $3) / 2); print $1, centre, centre + 1, $4}' \
    > "${scratch}/tmp/peak_centres.bed"
# -wa -wb prints the centre (4 columns) and then the segment it lies in (chrom, start, end, state)
printf "region_id\tstate\n" > "${scratch}/tmp/region_states.tsv"
bedtools intersect -wa -wb -a "${scratch}/tmp/peak_centres.bed" -b "${segments}" | cut -f4,8 \
    >> "${scratch}/tmp/region_states.tsv"

# 4. TABLES AND PLOTS (R)
# the table of an earlier run is removed first: the R script writes it again once every state has a name
rm -f "${scratch}/state_by_class.tsv"
micromamba run -n r_analysis Rscript \
    "${repo}/scripts/06_task2_characterize_regions/06c_task2_chromatin_states.R" "${task1}" "${scratch}" \
    "${n_states}" "${cell_type}" "${state_labels}"

# 5. CHECKS
# no peak centre is in two segments
centres_twice=$(cut -f1 "${scratch}/tmp/region_states.tsv" | sort | uniq -d | wc -l)
if [ "${centres_twice}" -ne 0 ]; then
    echo "[task2_chromatin_states][${cell_type}] check failed: ${centres_twice} regions have two states"
    exit 1
fi
if [ -f "${scratch}/state_by_class.tsv" ]; then
    cat "${scratch}/state_by_class.tsv"
    echo "[task2_chromatin_states][${cell_type}] Done -- ${scratch}"
else
    echo "[task2_chromatin_states][${cell_type}] the model is learned; name its states in ${state_labels}" \
        "(see ${scratch}/plots/emissions.png) and run the job again"
fi
