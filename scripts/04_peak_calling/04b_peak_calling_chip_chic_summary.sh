#!/bin/bash
#BSUB -J 04b_peak_calling_chip_chic_summary
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 1
#BSUB -W 01:00
#BSUB -R "rusage[mem=2000]"
#BSUB -o %J.stdout
#BSUB -eo %J.stderr
#BSUB -L /bin/bash

# Summary of 04a_peak_calling_chip_chic.sh, run once every peak-call job has finished
#   1. q-value table: one row per SRR and q (FDR for SICER2)
#   2. final peak sets: each SRR's peaks at its chosen q (data/final_qvalues_chip_chic.tsv), copied to peaks/final/
#   3. elbow plots: macs3's cutoff analysis of every macs3 sample, with its final q marked

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, mapping, data_processed, ...
scratch="${data_processed}/04_peak_calling_chip_chic"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# 04a_peak_calling_chip_chic.sh: qc/*.qvalue_rows.tsv (each job's rows of the table), the peak files in peaks/all/
# and macs3/<SRR>.q0.05_cutoff_analysis.txt (macs3's cutoff analysis of each macs3 SRR)
# chosen q of each SRR: data/final_qvalues_chip_chic.tsv (column final_q; see final_q_for_srr in config.sh)
final_qvalues="${repo}/data/final_qvalues_chip_chic.tsv"

# ================================ PARAMETERS ================================
default_final_q=0.01   # for SRRs not in final_qvalues_chip_chic.tsv

# ================================ EXPERIMENTAL CODE ================================
# set +u around activation: conda activation scripts may reference unset variables
set +u; micromamba activate 04_peak_calling; set -u

list_peak_calls > "${scratch}/peak_calls.tsv"

# stop if a peak call didn't finish
while read -r r cell mark caller q; do
    if [ ! -f "${scratch}/logs/done_${r}.${caller}.${q}" ]; then
        echo "[peak_calling_summary] ${r} ${caller} ${q} didn't finish -- rerun 04a_peak_calling_chip_chic.sh first"
        exit 1
    fi
done < "${scratch}/peak_calls.tsv"

# 1. Q-VALUE TABLE -- every job's rows, sorted by SRR and then from the most lenient q to the strictest
printf "srr\tcell_type\tmark\tcaller\tq\tpeaks\tfrip\tmedian_fold_enrichment\tpeak_file\n" \
    > "${scratch}/qvalue_table.tsv"
cat "${scratch}"/qc/*.qvalue_rows.tsv | sort -t $'\t' -k1,1 -k5,5gr >> "${scratch}/qvalue_table.tsv"

# 2. FINAL PEAK SETS -- for each SRR: its q --> the table row at that q --> that row's peak file, copied to peaks/final/
# final_qvalues_used.tsv: the q each SRR's final peaks were taken at, for the plot in step 3
mkdir -p "${scratch}/peaks/final"
printf "srr\tfinal_q\n" > "${scratch}/final_qvalues_used.tsv"
for r in $(cut -f1 "${scratch}/peak_calls.tsv" | sort -u); do
    q=$(final_q_for_srr "${r}")
    if [ -z "${q}" ]; then q="${default_final_q}"; fi
    # awk compares $5 and q as numbers, so 0.00001 and 1e-05 match
    peak_file=$(awk -F'\t' -v r="${r}" -v q="${q}" '$1 == r && $5 == q {print $9}' "${scratch}/qvalue_table.tsv")
    if [ -z "${peak_file}" ]; then
        echo "[peak_calling_summary] ${r}: q ${q} from final_qvalues_chip_chic.tsv is not a q-value called (${peak_qvalues})"
        exit 1
    fi
    rm -f "${scratch}/peaks/final/${r}".*   # the old final file, so changing the q never leaves two
    cp "${scratch}/${peak_file}" "${scratch}/peaks/final/"
    printf "%s\n" "${r}" "${q}" | paste -s - >> "${scratch}/final_qvalues_used.tsv"
done

# 3. ELBOW PLOTS -- peak count and average peak length at each cutoff, for every macs3 sample
mkdir -p "${scratch}/plots"
Rscript "${repo}/scripts/04_peak_calling/04b_cutoff_analysis_plots.R" "${mapping}" "${scratch}"

echo "[peak_calling_summary] Done -- ${scratch}/qvalue_table.tsv, ${scratch}/peaks/final, ${scratch}/plots"
