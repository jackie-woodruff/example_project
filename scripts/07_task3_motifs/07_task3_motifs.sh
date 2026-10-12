#!/bin/bash
#BSUB -J 07_task3_motifs[1-2]
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 12
#BSUB -W 12:00
#BSUB -R "rusage[mem=2000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J_%I.stdout
#BSUB -eo %J_%I.stderr
#BSUB -L /bin/bash

# Task 3: motifs in each region class and in repressed PBAF, in NHEM and in 4L melanoma (HOMER, -size 200).
# One job per cell type (job 1: NHEM, job 2: 4L melanoma). Every job copies the current results of Tasks 1 and 2
# and makes every HOMER run again:
#   1. Summit BEDs for the classes, the subsets and the ATAC-seq peaks
#   2. 13 HOMER runs in two passes: each set against all ATAC-seq peaks, then the sets against each other in pairs
#   3. Where the seven selected motifs match
#   4. Tables and plots (07_task3_motifs.R). The R script checks the counts.

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, data_processed, results, ...
# one output folder per cell type inside it: NHEM/ and 4L_melanoma/
task_dir="${results}/07_task3_motifs"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# Task 1, one folder per cell type: <class>.summits.bed, all.summits.bed
task1_dir="${results}/05_task1_define_regions"
# Task 2, one folder per cell type: PBAF_repressed.summits.bed, PBAF_active.summits.bed
task2_dir="${results}/06_task2_characterize_regions"
# 04c: the ATAC-seq peaks of each group, peaks/<group>.merged_peaks.noblacklist.narrowPeak
atac_peak_calling="${data_processed}/04_peak_calling_atac"
# the motifs looked at one by one: label, motif file of HOMER's library, HOMER's name, where the paper names it
selected_motifs="${repo}/data/task3_selected_motifs.tsv"

# ================================ PARAMETERS ================================
# this job's cell type and its samples: job 1 is NHEM, job 2 is the 4L melanoma line
# none of these samples is in the exercise's table; they are in the same GEO series
if [ "${LSB_JOBINDEX}" = "1" ]; then
    cell_type="NHEM"
    atac_group="NHEM_WT"          # the group of 04c that holds the untreated ATAC-seq sample (SRR32693018, GSM8844776)
elif [ "${LSB_JOBINDEX}" = "2" ]; then
    cell_type="4L_melanoma"
    atac_group="4L_melanoma_WT"   # the group of 04c that holds the untreated ATAC-seq sample (SRR32693019, GSM8844775)
else
    echo "[task3_motifs] no cell type for job ${LSB_JOBINDEX}"
    exit 1
fi
motif_window=200    # HOMER looks for motifs in this many bp, centred on each summit (-size 200, paper)
runs_at_once=4      # HOMER runs that go at the same time
homer_threads=3     # threads of each HOMER run: 4 runs x 3 threads = the 12 cores of the job

# ================================ FUNCTIONS ================================
# One HOMER run: a target set against a background set, both BEDs in sets/.
# A run that fails is recorded; the other runs keep going.
function run_homer {
    local targets=$1
    local background=$2
    local run="${targets}.vs_${background}"

    # HOMER does not clear its output folder, so an old de novo motif file would be left behind
    rm -rf "${scratch}/homer/${run}"
    local homer_failed=0
    # -mset vertebrates: with a FASTA, HOMER would otherwise test every organism's motifs
    # -nofacts: HOMER adds a joke to the log unless told not to
    findMotifsGenome.pl "${scratch}/sets/${targets}.bed" "${hg38_fasta}" "${scratch}/homer/${run}" \
        -size "${motif_window}" -mset vertebrates -p "${homer_threads}" -nofacts \
        -bg "${scratch}/sets/${background}.bed" > "${scratch}/logs/${run}.log" 2>&1 || homer_failed=1
    if [ "${homer_failed}" -eq 1 ]; then
        echo "${run}" >> "${scratch}/logs/failed.txt"
    fi
}

# ================================ EXPERIMENTAL CODE ================================
scratch="${task_dir}/${cell_type}"
task1="${task1_dir}/${cell_type}"
task2="${task2_dir}/${cell_type}"
mkdir -p "${scratch}/sets" "${scratch}/homer" "${scratch}/preparsed" "${scratch}/plots" "${scratch}/tmp" \
    "${scratch}/logs"
rm -f "${scratch}/logs/failed.txt"
export TMPDIR="${scratch}/tmp"
# HOMER writes temp files into the directory it is run from, so the job moves to scratch
cd "${scratch}/tmp"
# set +u around activation: conda activation scripts may reference unset variables
set +u; micromamba activate 07_task3_motifs; set -u

if [ ! -f "${task1}/all.summits.bed" ]; then
    echo "[task3_motifs][${cell_type}] no all.summits.bed in ${task1} -- rerun Task 1 first"
    exit 1
fi
if [ ! -f "${task2}/PBAF_repressed.summits.bed" ]; then
    echo "[task3_motifs][${cell_type}] no PBAF_repressed.summits.bed in ${task2} -- rerun Task 2 first"
    exit 1
fi

# 1. TARGET SETS AND BACKGROUNDS -- one BED of 1 bp summits per set, region_id in column 4
# Always the current results of Tasks 1 and 2, copied every time, and every run below is made again.
cp "${task1}/PBAF_only.summits.bed" "${scratch}/sets/PBAF_only.bed"
cp "${task1}/shared.summits.bed" "${scratch}/sets/shared.bed"
cp "${task1}/BAF_only.summits.bed" "${scratch}/sets/BAF_only.bed"
cp "${task2}/PBAF_repressed.summits.bed" "${scratch}/sets/PBAF_repressed.bed"
cp "${task2}/PBAF_active.summits.bed" "${scratch}/sets/PBAF_active.bed"
# every region, for the motif scan
cp "${task1}/all.summits.bed" "${scratch}/sets/all_regions.bed"
# the paper's background. Column 10 of a narrowPeak is the distance from the peak start to the summit.
awk -v OFS='\t' '{summit = $2 + $10; print $1, summit, summit + 1, $4, 0, "+"}' \
    "${atac_peak_calling}/peaks/${atac_group}.merged_peaks.noblacklist.narrowPeak" > "${scratch}/sets/atac_peaks.bed"

# 2. HOMER, one row per run: target set, background.
# Pass 1: each of the five sets against all ATAC-seq peaks.
rm -f "${scratch}/runs.tsv"
for targets in PBAF_only shared BAF_only PBAF_repressed PBAF_active; do
    printf "%s\tatac_peaks\n" "${targets}" >> "${scratch}/runs.tsv"
done
# Pass 2: the sets in pairs, each pair in both directions.
printf "PBAF_only\tBAF_only\n" >> "${scratch}/runs.tsv"
printf "PBAF_only\tshared\n" >> "${scratch}/runs.tsv"
printf "shared\tPBAF_only\n" >> "${scratch}/runs.tsv"
printf "shared\tBAF_only\n" >> "${scratch}/runs.tsv"
printf "BAF_only\tPBAF_only\n" >> "${scratch}/runs.tsv"
printf "BAF_only\tshared\n" >> "${scratch}/runs.tsv"
printf "PBAF_repressed\tPBAF_active\n" >> "${scratch}/runs.tsv"
printf "PBAF_active\tPBAF_repressed\n" >> "${scratch}/runs.tsv"

# Start four runs, wait for those four to finish, then start the next four. The & does not wait.
# </dev/null keeps the run from reading runs.tsv, which this loop is still reading.
n_running=0
while read -r targets background; do
    run_homer "${targets}" "${background}" </dev/null &
    n_running=$((n_running + 1))
    if [ "${n_running}" -eq "${runs_at_once}" ]; then
        wait
        n_running=0
    fi
done < "${scratch}/runs.tsv"
wait
if [ -s "${scratch}/logs/failed.txt" ]; then
    echo "[task3_motifs][${cell_type}] a HOMER run failed -- see ${scratch}/logs"
    exit 1
fi

# 3. WHERE THE SELECTED MOTIFS ARE
# Stick the seven motif files into one file, then ask HOMER where each motif matches.
# -preparsedDir: the scan cuts the genome into 200 bp pieces first. Without it HOMER writes them next to the FASTA.
rm -f "${scratch}/selected.motifs"
cut -f2 "${selected_motifs}" | tail -n +2 | while read -r motif_file; do
    cat "${CONDA_PREFIX}/share/homer/motifs/${motif_file}" >> "${scratch}/selected.motifs"
done
findMotifsGenome.pl "${scratch}/sets/all_regions.bed" "${hg38_fasta}" "${scratch}/homer/selected_motif_matches" \
    -size "${motif_window}" -find "${scratch}/selected.motifs" -p "${homer_threads}" -nofacts \
    -preparsedDir "${scratch}/preparsed" \
    > "${scratch}/motif_matches.tsv" 2> "${scratch}/logs/selected_motif_matches.log"

# 4. TABLES AND PLOTS (R). The checks are at the end of the R script.
micromamba run -n r_analysis Rscript "${repo}/scripts/07_task3_motifs/07_task3_motifs.R" "${scratch}" \
    "${cell_type}" "${selected_motifs}" "${motif_window}"

cat "${scratch}/comparisons.tsv"
echo "[task3_motifs][${cell_type}] Done -- ${scratch}"
