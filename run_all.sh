#!/bin/bash

set -euo pipefail
set -x

cd "$(dirname "$0")"   # run from the repo root on a Minerva login node

# submit an LSF job (bsub args + script on stdin) and print its job ID. Dependencies below use these IDs, not
# job names: -w "done(<name>)" covers every recent job with that name, so one earlier run that was killed or
# failed (EXIT) leaves the dependency unsatisfiable and the next step pending forever
function submit {
    local out id
    out=$(bsub "$@")
    echo "${out}" >&2
    id=$(sed -n 's/^Job <\([0-9]*\)>.*/\1/p' <<< "${out}")
    if [ -z "${id}" ]; then echo "[run_all] could not read a job ID from: ${out}" >&2; exit 1; fi
    echo "${id}"
}

# ================================ ENVIRONMENT CREATION ================================
# TODO: write the scripts to ensure that all micromamba envs are created and exist

# ================================ EXECUTION ================================

# Step 0: Download raw data + hg38 reference + GENCODE annotation + ENCODE blacklist, then build the gene annotation of
# the tasks and the STAR index -- login node (needs internet); both are built as LSF jobs that the script waits for.
# Blocks until done, SRRs with done markers are skipped, the reference is only downloaded/built the first time
bash scripts/00_download_data.sh

# Step 1: QC raw data -- LSF job (#BSUB header in the script); only submitted once step 0 has passed its checks
qc=$(submit < scripts/01_qc_raw_data.sh)

# Step 2: Align to hg38 + filter -- LSF job array, one job per sample; starts only once step 1 has finished
# successfully (standalone rerun: bsub < scripts/02_align_to_hg38.sh)
align=$(submit -w "done(${qc})" < scripts/02_align_to_hg38.sh)

# Step 3a: QC of the aligned data -- LSF job array, one job per sample; starts once every 02 job has finished
# successfully (standalone rerun: bsub < scripts/03_qc_aligned_data/03a_qc_aligned_data.sh)
qc_aligned=$(submit -w "done(${align})" < scripts/03_qc_aligned_data/03a_qc_aligned_data.sh)

# Step 3b: QC summary (tables, MultiQC reports, plots) -- LSF job; starts once every 03a job has finished successfully
# (standalone rerun: bsub < scripts/03_qc_aligned_data/03b_qc_aligned_data_summary.sh)
qc_summary=$(submit -w "done(${qc_aligned})" < scripts/03_qc_aligned_data/03b_qc_aligned_data_summary.sh)

# Step 4a: ChIP-seq / ChIC peak calling -- LSF job array, one job per peak call; starts once every 02 job has finished
# successfully (standalone rerun: bsub < scripts/04_peak_calling/04a_peak_calling_chip_chic.sh)
calls=$(submit -w "done(${align})" < scripts/04_peak_calling/04a_peak_calling_chip_chic.sh)

# Step 4b: q-value table + final peak sets + elbow plots -- LSF job; starts once every peak-call job has finished successfully
# (standalone rerun, e.g. after changing data/final_qvalues_chip_chic.tsv:
# bsub < scripts/04_peak_calling/04b_peak_calling_chip_chic_summary.sh)
summary=$(submit -w "done(${calls})" < scripts/04_peak_calling/04b_peak_calling_chip_chic_summary.sh)

# Step 4c: ATAC-seq peak calling -- LSF job; starts once every 02 job has finished successfully
# (standalone rerun: bsub < scripts/04_peak_calling/04c_peak_calling_atac.sh)
atac=$(submit -w "done(${align})" < scripts/04_peak_calling/04c_peak_calling_atac.sh)

# Step 4d: peak QC (FRiP, replicate concordance) -- LSF job; starts once 04b and 04c have finished successfully
# (standalone rerun: bsub < scripts/04_peak_calling/04d_peak_qc.sh)
submit -w "done(${summary}) && done(${atac})" < scripts/04_peak_calling/04d_peak_qc.sh > /dev/null

# Step 5: Task 1, PBAF and BAF regions -- LSF job array, one job per cell type (NHEM, 4L melanoma); starts once 03b
# and 04b have finished successfully
# (standalone rerun: bsub < scripts/05_task1_define_regions/05_task1_define_regions.sh)
regions=$(submit -w "done(${qc_summary}) && done(${summary})" \
    < scripts/05_task1_define_regions/05_task1_define_regions.sh)

# Step 6a: Task 2, signal tracks: one bigWig per ChIP-seq, ChIC and ATAC-seq sample -- LSF job array, one job per cell
# type (NHEM, 4L melanoma); starts once 03b has finished successfully (it reads 03b's read lengths and TSS file)
# (standalone rerun: bsub < scripts/06_task2_characterize_regions/06a_task2_signal_tracks.sh)
tracks=$(submit -w "done(${qc_summary})" < scripts/06_task2_characterize_regions/06a_task2_signal_tracks.sh)

# Step 6b: Task 2, histone marks and position of the region classes -- LSF job array, one job per cell type (NHEM,
# 4L melanoma); starts once Task 1 and the signal tracks have finished successfully (the gene annotation is step 0's)
# (standalone rerun: bsub < scripts/06_task2_characterize_regions/06b_task2_characterize_regions.sh)
characterize=$(submit -w "done(${regions}) && done(${tracks})" \
    < scripts/06_task2_characterize_regions/06b_task2_characterize_regions.sh)

# Step 6c: Task 2, chromatin states of the region classes (ChromHMM) -- LSF job array, one job per cell type; starts
# once Task 1 has finished successfully. It makes its tables once the states of each model are named in
# data/chromhmm_state_labels.tsv
# (standalone rerun: bsub < scripts/06_task2_characterize_regions/06c_task2_chromatin_states.sh)
states=$(submit -w "done(${regions})" < scripts/06_task2_characterize_regions/06c_task2_chromatin_states.sh)

# Step 7: Task 3, motifs of the region classes and of the repressed PBAF subset (HOMER) -- LSF job array, one job
# per cell type; starts once Task 2 has finished successfully (it reads Task 1's classes and Task 2's subsets)
# (standalone rerun: bsub < scripts/07_task3_motifs/07_task3_motifs.sh)
motifs=$(submit -w "done(${characterize})" < scripts/07_task3_motifs/07_task3_motifs.sh)


# Step 8a: Task 4, RNA-seq gene counts of the 20 RNA-seq samples (featureCounts) -- LSF job; starts once every 02 job
# has finished successfully
# (standalone rerun: bsub < scripts/08_task4_differential_expression/08a_task4_rnaseq_counts.sh)
counts=$(submit -w "done(${align})" < scripts/08_task4_differential_expression/08a_task4_rnaseq_counts.sh)

# Step 8b: Task 4, differential expression of ARID2 KO against the control (DESeq2) -- LSF job array, one job per cell
# type (NHEM, 4L melanoma); starts once the counts are done
# (standalone rerun: bsub < scripts/08_task4_differential_expression/08b_task4_differential_expression.sh)
diff_expression=$(submit -w "done(${counts})" < scripts/08_task4_differential_expression/08b_task4_differential_expression.sh)

# Step 8c: Task 4, the genes linked to each region class against the expression changes -- LSF job array, one job per
# cell type; starts once part A and Task 2 have finished (it reads Task 1's classes, Task 2's subsets and control sites)
# (standalone rerun: bsub < scripts/08_task4_link_regions_to_genes/08_task4_link_regions_to_genes.sh)
links=$(submit -w "done(${diff_expression}) && done(${characterize})" \
    < scripts/08_task4_link_regions_to_genes/08_task4_link_regions_to_genes.sh)

# Step 9: Task 5, REST-bound and CTCF-bound PBAF_only regions as two kinds of region (NHEM only) -- LSF job; starts once
# Task 1, Task 2 (06b and 06c), Task 3 and Task 4's link script have finished. REST is the WT peaks of Tasks 2 to 4
# (standalone rerun: bsub < scripts/09_task5_rest_ctcf_pbaf/09b_task5_rest_ctcf_pbaf.sh)
submit -w "done(${regions}) && done(${characterize}) && done(${states}) && done(${motifs}) && done(${links})" \
    < scripts/09_task5_rest_ctcf_pbaf/09b_task5_rest_ctcf_pbaf.sh > /dev/null
