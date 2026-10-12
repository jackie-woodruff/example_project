#!/bin/bash
#BSUB -J 05_task1_define_regions[1-2]
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 4
#BSUB -W 04:00
#BSUB -R "rusage[mem=4000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J_%I.stdout
#BSUB -eo %J_%I.stderr
#BSUB -L /bin/bash

# Task 1: PBAF and BAF regions from the ARID2 and SS18 peaks, in NHEM and in the 4L melanoma line
# submits a job array, one job per cell type (job 1: NHEM, job 2: 4L melanoma). Each job:
#   1. downsamples the deeper library to the other's number of reads and calls its peaks again (1b)
#   2. classes: PBAF_only (ARID2 peak, no SS18 peak), shared (both), BAF_only (SS18 peak, no ARID2 peak)
#   3. class sizes at other q-values (a), with a stricter overlap rule (b) and at full depth (d); reads at every
#      region (c), with a density flag on the deeper factor's "only" class
#   4. tables and plots (05_task1_define_regions.R)

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, data_processed, results, ...
task_dir="${results}/05_task1_define_regions" # one output folder per cell type inside it: NHEM/ and 4L_melanoma/

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
bams="${data_processed}/02_align_to_hg38/bam" # analysis BAMs Step 02: <SRR>.sorted.markdup.dedup.filtered.bam
qc_tables="${data_processed}/03b_qc_aligned_data_summary/tables" # 03b: qc_summary.tsv and chip_cross_correlation.tsv
peak_calling="${data_processed}/04_peak_calling_chip_chic" # peak files with the blacklist peaks removed
final_qvalues="${repo}/data/final_qvalues_chip_chic.tsv" # chosen q per SRR in column final_q (final_q_for_srr in config.sh)

# ================================ PARAMETERS ================================
# this job's cell type and its three samples
if [ "${LSB_JOBINDEX}" = "1" ]; then
    cell_type="NHEM"
    arid2="SRR29904057"   # NHEM ARID2 ChIP-seq, GSM8409485 (PBAF)
    ss18="SRR29904056"    # NHEM SS18 ChIP-seq, GSM8409486 (BAF)
    input="SRR29904058"   # NHEM input, GSM8409484
elif [ "${LSB_JOBINDEX}" = "2" ]; then
    cell_type="4L_melanoma"
    arid2="SRR29904081"   # 4L melanoma ARID2 ChIP-seq, GSM8409471 (PBAF)
    ss18="SRR29904070"    # 4L melanoma SS18 ChIP-seq, GSM8409472 (BAF)
    input="SRR29904082"   # 4L melanoma input, GSM8409470
else
    echo "[task1_define_regions] no cell type for job ${LSB_JOBINDEX}"
    exit 1
fi
threads=4
# NOTE: 200bp was chosen here because that was a close estimate of the fragment sizes of both ARID2 and SS18
summit_distance=200   # 3b: the summits of two overlapping peaks are at most this far apart (bp) (SENSITIVITY TEST)
window=250            # 3c: reads are counted within this many bp on each side of a summit (SENSITIVITY TEST)
density_quantile=0.10 # 3c: other-factor enrichment at or above this quantile of shared is "like shared"
input_max_ratio=5     # ENCODE: subsample the input if it is deeper than this many times the ChIP
input_subsample_seed=1
seeds="1 2 3"         # 1b: the deeper library is downsampled once per seed

# ================================ FUNCTIONS ================================
# re-counts the classes using a different peak set for the deeper factor (full depth, the master set, or one seed)
function depth_row {
    local run=$1 seed=$2 run_peaks=$3 reads=$4 d=$5
    local run_ARID2 run_SS18 also_PBAF_only also_BAF_only also_shared

    # the deeper factor takes this run's peaks, the other factor keeps its own
    # also_*: how many of the main (step 2, depth-matched) regions ALSO overlap a peak of this run
    if [ "${deeper}" = "ARID2" ]; then
        run_ARID2="${run_peaks}"
        run_SS18="${scratch}/tmp/SS18.peaks.narrowPeak"
        # PBAF_only regions are ARID2 peaks, so this run can call them again
        also_PBAF_only=$(bedtools intersect -u -a "${scratch}/PBAF_only.peaks.bed" -b "${run_peaks}" | wc -l)
        # BAF_only regions are SS18 peaks, so an ARID2 run does not re-call them.
        # The BAF_only count in this row still changes: it is the SS18 peaks this ARID2 set misses.
        also_BAF_only="NA"
    else
        run_ARID2="${scratch}/tmp/ARID2.peaks.narrowPeak"
        run_SS18="${run_peaks}"
        # PBAF_only regions are ARID2 peaks, so an SS18 run does not re-call them.
        # The PBAF_only count in this row still changes: it is the ARID2 peaks this SS18 set misses.
        also_PBAF_only="NA"
        # BAF_only regions are SS18 peaks, so this run can call them again
        also_BAF_only=$(bedtools intersect -u -a "${scratch}/BAF_only.peaks.bed" -b "${run_peaks}" | wc -l)
    fi
    # the main shared regions (ARID2 peaks) that overlap a peak of this run's deeper factor
    also_shared=$(bedtools intersect -u -a "${scratch}/shared.peaks.bed" -b "${run_peaks}" | wc -l)

    local n_arid2 n_ss18 pbaf_only shared baf_only
    n_arid2=$(wc -l < "${run_ARID2}")
    n_ss18=$(wc -l < "${run_SS18}")
    pbaf_only=$(bedtools intersect -v -a "${run_ARID2}" -b "${run_SS18}" | wc -l)
    shared=$(bedtools intersect -u -a "${run_ARID2}" -b "${run_SS18}" | wc -l)
    baf_only=$(bedtools intersect -v -a "${run_SS18}" -b "${run_ARID2}" | wc -l)
    local pbaf_only_fraction baf_only_fraction
    pbaf_only_fraction=$(awk -v a="${pbaf_only}" -v b="${n_arid2}" 'BEGIN {printf "%.4f", a / b}')
    baf_only_fraction=$(awk -v a="${baf_only}" -v b="${n_ss18}" 'BEGIN {printf "%.4f", a / b}')

    # one value per line, joined into one tab-separated row (paste -s)
    printf "%s\n" "${run}" "${seed}" "${deeper}" "${reads}" "${d}" "${n_arid2}" "${n_ss18}" \
        "${pbaf_only}" "${shared}" "${baf_only}" "${pbaf_only_fraction}" "${baf_only_fraction}" \
        "${also_PBAF_only}" "${also_shared}" "${also_BAF_only}" | paste -s -
}

# macs3 with 04a's settings, then drop blacklisted peaks. done is the marker path.
function call_macs3_noblacklist {
    local treat=$1 control=$2 name=$3 q=$4 done=$5
    if [ -f "${done}" ]; then
        return 0
    fi
    macs3 callpeak -t "${treat}" -c "${control}" -f BAM -g hs --keep-dup all --fix-bimodal -q "${q}" \
        -n "${name}" --outdir "${scratch}/depth_matched/macs3" > "${scratch}/logs/${name}.log" 2>&1
    bedtools intersect -v -a "${scratch}/depth_matched/macs3/${name}_peaks.narrowPeak" -b "${blacklist}" \
        > "${scratch}/depth_matched/${name}_peaks.noblacklist.narrowPeak"
    touch "${done}"
}

# ================================ EXPERIMENTAL CODE ================================
scratch="${task_dir}/${cell_type}"
mkdir -p "${scratch}"/{depth_matched/macs3,plots,tmp,logs}
export TMPDIR="${scratch}/tmp" # puts all tmp files from macs, samtools sort, etc here

# set +u around activation: conda activation scripts may reference unset variables
set +u; micromamba activate 05_task1_define_regions; set -u

# stop if step 04's peak calls of the two factors, or 03b's QC table, are missing
for r in "${arid2}" "${ss18}"; do
    for q in ${peak_qvalues}; do
        if [ ! -f "${peak_calling}/logs/done_${r}.macs3.${q}" ]; then
            echo "[task1_define_regions][${cell_type}] no 04a done marker for ${r} at q ${q} -- rerun 04a first"
            exit 1
        fi
    done
done
if [ ! -f "${qc_tables}/qc_summary.tsv" ] || [ ! -f "${qc_tables}/chip_cross_correlation.tsv" ]; then
    echo "[task1_define_regions][${cell_type}] no ${qc_tables}/qc_summary.tsv or chip_cross_correlation.tsv -- rerun 03b first"
    exit 1
fi

# 1. THE TWO LIBRARIES AND THEIR Q-VALUES
# the q chosen in step 04, and the peaks macs3 called at that q
arid2_q=$(final_q_for_srr "${arid2}")
ss18_q=$(final_q_for_srr "${ss18}")
arid2_peaks="${peak_calling}/peaks/all/${arid2}.q${arid2_q}_peaks.noblacklist.narrowPeak"
ss18_peaks="${peak_calling}/peaks/all/${ss18}.q${ss18_q}_peaks.noblacklist.narrowPeak"
if [ ! -f "${arid2_peaks}" ] || [ ! -f "${ss18_peaks}" ]; then
    echo "[task1_define_regions][${cell_type}] final_qvalues_chip_chic.tsv: q '${arid2_q}' (ARID2) or '${ss18_q}' (SS18) is" \
        "not a q-value called (${peak_qvalues})"
    exit 1
fi

# reads in each analysis BAM (all three libraries are single-end) -- determine which sample needs to be downsampled
arid2_bam="${bams}/${arid2}.sorted.markdup.dedup.filtered.bam"
ss18_bam="${bams}/${ss18}.sorted.markdup.dedup.filtered.bam"
input_bam="${bams}/${input}.sorted.markdup.dedup.filtered.bam"
arid2_reads=$(samtools view -c -@ "${threads}" "${arid2_bam}")
ss18_reads=$(samtools view -c -@ "${threads}" "${ss18_bam}")
input_reads=$(samtools view -c -@ "${threads}" "${input_bam}")

# the fragment length macs3 estimated in step 04: the "# d = <length>" line of its .xls file
arid2_d=$(awk '$1 == "#" && $2 == "d" {print $4}' "${peak_calling}/macs3/${arid2}.q${arid2_q}_peaks.xls")
ss18_d=$(awk '$1 == "#" && $2 == "d" {print $4}' "${peak_calling}/macs3/${ss18}.q${ss18_q}_peaks.xls")

# 1b. DEPTH-MATCHED PEAKS -- the deeper library is downsampled to the other's number of reads and its peaks are
# called again, so a factor does not have more peaks only because it has more reads.
# ENCODE: if the input is more than input_max_ratio times the ChIP, downsample the input to that cap.
if [ "${arid2_reads}" -gt "${ss18_reads}" ]; then
    deeper="ARID2"
    deeper_srr="${arid2}"
    deeper_bam="${arid2_bam}"
    deeper_q="${arid2_q}"
    deeper_reads="${arid2_reads}"
    deeper_peaks="${arid2_peaks}"
    deeper_d="${arid2_d}"
    shallower="SS18"
    shallower_srr="${ss18}"
    shallower_bam="${ss18_bam}"
    shallower_q="${ss18_q}"
    target_reads="${ss18_reads}"
elif [ "${ss18_reads}" -gt "${arid2_reads}" ]; then
    deeper="SS18"
    deeper_srr="${ss18}"
    deeper_bam="${ss18_bam}"
    deeper_q="${ss18_q}"
    deeper_reads="${ss18_reads}"
    deeper_peaks="${ss18_peaks}"
    deeper_d="${ss18_d}"
    shallower="ARID2"
    shallower_srr="${arid2}"
    shallower_bam="${arid2_bam}"
    shallower_q="${arid2_q}"
    target_reads="${arid2_reads}"
else
    echo "[task1_define_regions][${cell_type}] ARID2 and SS18 have the same number of reads (${arid2_reads})"
    exit 1
fi

# the fraction of the deeper library's reads to keep
fraction=$(awk -v a="${target_reads}" -v b="${deeper_reads}" 'BEGIN {printf "%.6f", a / b}')

# input cap: 5 x the shallower ChIP (the depth both factors are compared at). 3c still counts the full input.
input_cap=$(awk -v t="${target_reads}" -v r="${input_max_ratio}" 'BEGIN {printf "%.0f", t * r}')
call_input_bam="${input_bam}"
input_capped=0
input_reads_for_macs="${input_reads}"
input_fraction="NA"
done_tag=""
input_cap_reads_file=""
if [ "${input_reads}" -gt "${input_cap}" ]; then
    input_capped=1
    done_tag=".max${input_max_ratio}"
    input_fraction=$(awk -v a="${input_cap}" -v b="${input_reads}" 'BEGIN {printf "%.6f", a / b}')
    call_input_bam="${scratch}/depth_matched/${input}.sorted.markdup.dedup.filtered.inputcap.max${input_max_ratio}.bam"
    input_cap_reads_file="${scratch}/depth_matched/${input}.inputcap.max${input_max_ratio}.reads.txt"
    need_call_input=0
    for seed in ${seeds}; do
        for q in ${peak_qvalues}; do
            if [ ! -f "${scratch}/logs/done_${deeper_srr}.downsampled.seed${seed}.q${q}${done_tag}" ]; then
                need_call_input=1
            fi
        done
    done
    for q in ${peak_qvalues}; do
        if [ ! -f "${scratch}/logs/done_${shallower_srr}.inputcap.max${input_max_ratio}.q${q}" ]; then
            need_call_input=1
        fi
    done
    if [ "${need_call_input}" = "1" ]; then
        samtools view -b -@ "${threads}" --subsample "${input_fraction}" \
            --subsample-seed "${input_subsample_seed}" -o "${call_input_bam}" "${input_bam}"
        samtools view -c -@ "${threads}" "${call_input_bam}" > "${input_cap_reads_file}"
    fi
    if [ ! -f "${input_cap_reads_file}" ]; then
        echo "[task1_define_regions][${cell_type}] no read count for the capped input -- rerun without the done markers"
        exit 1
    fi
    input_reads_for_macs=$(cat "${input_cap_reads_file}")
    # off by 1% or more: the absolute difference, times 100, is at least the cap
    input_diff=$((input_reads_for_macs - input_cap))
    if [ "${input_diff}" -lt 0 ]; then
        input_diff=$((-input_diff))
    fi
    if [ $((input_diff * 100)) -ge "${input_cap}" ]; then
        echo "[task1_define_regions][${cell_type}] capped input is 1% or more off ${input_cap} reads" \
            "(${input_reads_for_macs})"
        exit 1
    fi
fi
printf "input_srr\tinput_reads_full\tinput_max_ratio\ttreatment_reads\tinput_cap\tinput_capped\tinput_reads_for_macs\tsubsample_fraction\n" \
    > "${scratch}/input_control.tsv"
printf "%s\n" "${input}" "${input_reads}" "${input_max_ratio}" "${target_reads}" "${input_cap}" \
    "${input_capped}" "${input_reads_for_macs}" "${input_fraction}" | paste -s - >> "${scratch}/input_control.tsv"

# one BAM per seed, then macs3 at every q on that BAM. The chosen q makes the classes.
# The other q-values are the q-grid (3a). samtools --subsample is deterministic for a seed
# and a fraction, so drawing once is the same reads at every q.
for seed in ${seeds}; do
    bam="${scratch}/depth_matched/${deeper_srr}.sorted.markdup.dedup.filtered.downsampled.seed${seed}.bam"
    reads_file="${scratch}/depth_matched/${deeper_srr}.downsampled.seed${seed}.reads.txt"

    missing=0
    for q in ${peak_qvalues}; do
        if [ ! -f "${scratch}/logs/done_${deeper_srr}.downsampled.seed${seed}.q${q}${done_tag}" ]; then
            missing=1
        fi
    done

    if [ "${missing}" = "1" ]; then
        samtools view -b -@ "${threads}" --subsample "${fraction}" --subsample-seed "${seed}" -o "${bam}" \
            "${deeper_bam}"
        samtools view -c -@ "${threads}" "${bam}" > "${reads_file}"
        for q in ${peak_qvalues}; do
            name="${deeper_srr}.downsampled.seed${seed}.q${q}"
            call_macs3_noblacklist "${bam}" "${call_input_bam}" "${name}" "${q}" \
                "${scratch}/logs/done_${name}${done_tag}"
        done
        rm "${bam}"
    fi
done

# if the input was capped, the shallower factor's step-04 peaks were also called against a too-deep control.
# call them again at every q against the same capped input (same treatment depth as the 1b ChIPs).
if [ "${input_capped}" = "1" ]; then
    for q in ${peak_qvalues}; do
        name="${shallower_srr}.inputcap.max${input_max_ratio}.q${q}"
        call_macs3_noblacklist "${shallower_bam}" "${call_input_bam}" "${name}" "${q}" \
            "${scratch}/logs/done_${name}"
    done
    shallower_peaks="${scratch}/depth_matched/${shallower_srr}.inputcap.max${input_max_ratio}.q${shallower_q}_peaks.noblacklist.narrowPeak"
    shallower_d=$(awk '$1 == "#" && $2 == "d" {print $4}' \
        "${scratch}/depth_matched/macs3/${shallower_srr}.inputcap.max${input_max_ratio}.q${shallower_q}_peaks.xls")
    if [ "${shallower}" = "SS18" ]; then
        ss18_peaks="${shallower_peaks}"
        ss18_d="${shallower_d}"
    else
        arid2_peaks="${shallower_peaks}"
        arid2_d="${shallower_d}"
    fi
fi
if [ "${input_capped}" = "1" ] && [ -f "${call_input_bam}" ]; then
    rm "${call_input_bam}"
fi

# master set at each q: peaks found in at least 2 of the 3 seeds (1 bp overlap).
# seed 1's coordinates when seed 1 has the peak, otherwise seed 2's. Seed 3 only votes.
master="${scratch}/depth_matched/${deeper_srr}.downsampled.master"
for q in ${peak_qvalues}; do
    seed1="${scratch}/depth_matched/${deeper_srr}.downsampled.seed1.q${q}_peaks.noblacklist.narrowPeak"
    seed2="${scratch}/depth_matched/${deeper_srr}.downsampled.seed2.q${q}_peaks.noblacklist.narrowPeak"
    seed3="${scratch}/depth_matched/${deeper_srr}.downsampled.seed3.q${q}_peaks.noblacklist.narrowPeak"

    # seed 1 peaks that overlap seed 2 or seed 3
    bedtools intersect -u -a "${seed1}" -b "${seed2}" "${seed3}" > "${scratch}/tmp/master.narrowPeak"
    # seed 2 peaks that overlap seed 3 and do not overlap any seed 1 peak
    bedtools intersect -u -a "${seed2}" -b "${seed3}" | bedtools intersect -v -a - -b "${seed1}" \
        >> "${scratch}/tmp/master.narrowPeak"
    sort -k1,1 -k2,2n "${scratch}/tmp/master.narrowPeak" > "${master}.q${q}_peaks.noblacklist.narrowPeak"
done

# libraries.tsv: input for 05_task1_define_regions.R
# each library's reads, and where its peaks for the classes come from (peak_call)
# the downsampled factor's fragment length is seed 1's
master_d=$(awk '$1 == "#" && $2 == "d" {print $4}' \
    "${scratch}/depth_matched/macs3/${deeper_srr}.downsampled.seed1.q${deeper_q}_peaks.xls")
printf "mark\tsrr\tchosen_q\treads\tpeak_call\tmacs3_fragment_length\n" > "${scratch}/libraries.tsv"
# each row: one value per line, joined into one tab-separated row (paste -s)
if [ "${deeper}" = "ARID2" ]; then
    printf "%s\n" ARID2 "${arid2}" "${arid2_q}" "${arid2_reads}" downsampled_2_of_3_seeds "${master_d}" \
        | paste -s - >> "${scratch}/libraries.tsv"
    printf "%s\n" SS18 "${ss18}" "${ss18_q}" "${ss18_reads}" full_depth "${ss18_d}" \
        | paste -s - >> "${scratch}/libraries.tsv"
else
    printf "%s\n" ARID2 "${arid2}" "${arid2_q}" "${arid2_reads}" full_depth "${arid2_d}" \
        | paste -s - >> "${scratch}/libraries.tsv"
    printf "%s\n" SS18 "${ss18}" "${ss18_q}" "${ss18_reads}" downsampled_2_of_3_seeds "${master_d}" \
        | paste -s - >> "${scratch}/libraries.tsv"
fi
printf "%s\n" Input "${input}" NA "${input_reads}" NA NA | paste -s - >> "${scratch}/libraries.tsv"

# 2. CLASSES -- two peaks overlap when they share at least 1 bp (bedtools intersect's default)
# each factor's peaks at its chosen q, sorted by chromosome and start (the order the regions are numbered in):
# the master set (1b) for the downsampled factor, step 04's (or input-capped) for the other
master_peaks="${master}.q${deeper_q}_peaks.noblacklist.narrowPeak"
if [ "${deeper}" = "ARID2" ]; then
    sort -k1,1 -k2,2n "${master_peaks}" > "${scratch}/tmp/ARID2.peaks.narrowPeak"
    sort -k1,1 -k2,2n "${ss18_peaks}" > "${scratch}/tmp/SS18.peaks.narrowPeak"
else
    sort -k1,1 -k2,2n "${arid2_peaks}" > "${scratch}/tmp/ARID2.peaks.narrowPeak"
    sort -k1,1 -k2,2n "${master_peaks}" > "${scratch}/tmp/SS18.peaks.narrowPeak"
fi

# PBAF_only: ARID2 peaks that overlap no SS18 peak (-v)
bedtools intersect -v -a "${scratch}/tmp/ARID2.peaks.narrowPeak" -b "${scratch}/tmp/SS18.peaks.narrowPeak" \
    > "${scratch}/tmp/PBAF_only.narrowPeak"
# shared: ARID2 peaks that overlap an SS18 peak (-u)
bedtools intersect -u -a "${scratch}/tmp/ARID2.peaks.narrowPeak" -b "${scratch}/tmp/SS18.peaks.narrowPeak" \
    > "${scratch}/tmp/shared.narrowPeak"
# BAF_only: SS18 peaks that overlap no ARID2 peak (-v)
bedtools intersect -v -a "${scratch}/tmp/SS18.peaks.narrowPeak" -b "${scratch}/tmp/ARID2.peaks.narrowPeak" \
    > "${scratch}/tmp/BAF_only.narrowPeak"

# regions.tsv: one row per region, with the coordinates of its anchor peak (ARID2's, or SS18's for BAF_only)
# region_id = class + a 5-digit number; summit = start + narrowPeak column 10; -log10 q = column 9; fold = column 7
printf "region_id\tclass\tchrom\tstart\tend\tsummit\tanchor\tminus_log10_q\tfold_enrichment\n" \
    > "${scratch}/regions.tsv"
for class in PBAF_only shared BAF_only; do
    anchor="ARID2"
    if [ "${class}" = "BAF_only" ]; then anchor="SS18"; fi

    # turns the class' narrowPeak file into rows of regions.tsv
    # one row = one peak, adding a region_id (ex: PBAF_only_00001), the class, and the anchor
    awk -F'\t' -v OFS='\t' -v class="${class}" -v anchor="${anchor}" \
        '{print sprintf("%s_%05d", class, NR), class, $1, $2, $3, $2 + $10, anchor, $9, $7}' \
        "${scratch}/tmp/${class}.narrowPeak" >> "${scratch}/regions.tsv"

    # keeps only the current class peaks, and converts to a BED6, adding a score of 0 and the + strand
    # BED6: adds the region_id, the anchor peak, and its 1 bp summit
    awk -F'\t' -v OFS='\t' -v class="${class}" '$2 == class {print $3, $4, $5, $1, 0, "+"}' \
        "${scratch}/regions.tsv" > "${scratch}/${class}.peaks.bed"
    awk -F'\t' -v OFS='\t' -v class="${class}" '$2 == class {print $3, $6, $6 + 1, $1, 0, "+"}' \
        "${scratch}/regions.tsv" > "${scratch}/${class}.summits.bed"
done
cat "${scratch}/PBAF_only.summits.bed" "${scratch}/shared.summits.bed" "${scratch}/BAF_only.summits.bed" \
    | sort -k1,1 -k2,2n > "${scratch}/all.summits.bed"

# the size of each class, and of the two peak sets (used in 3b)
n_arid2=$(wc -l < "${scratch}/tmp/ARID2.peaks.narrowPeak")
n_ss18=$(wc -l < "${scratch}/tmp/SS18.peaks.narrowPeak")
n_pbaf_only=$(wc -l < "${scratch}/PBAF_only.peaks.bed")
n_shared=$(wc -l < "${scratch}/shared.peaks.bed")
n_baf_only=$(wc -l < "${scratch}/BAF_only.peaks.bed")

# 3a. Q-VALUE GRID -- the class sizes at every ARID2 q x SS18 q (the downsampled factor: its master set at that q)
# this is a sensitivity check, testing how the classes change at different q-scores
printf "arid2_q\tss18_q\tarid2_peaks\tss18_peaks\tPBAF_only\tshared\tBAF_only\n" > "${scratch}/class_sizes_qgrid.tsv"
for grid_arid2_q in ${peak_qvalues}; do
    for grid_ss18_q in ${peak_qvalues}; do
        grid_arid2="${peak_calling}/peaks/all/${arid2}.q${grid_arid2_q}_peaks.noblacklist.narrowPeak"
        grid_ss18="${peak_calling}/peaks/all/${ss18}.q${grid_ss18_q}_peaks.noblacklist.narrowPeak"
        if [ "${deeper}" = "ARID2" ]; then
            grid_arid2="${master}.q${grid_arid2_q}_peaks.noblacklist.narrowPeak"
        else
            grid_ss18="${master}.q${grid_ss18_q}_peaks.noblacklist.narrowPeak"
        fi
        if [ "${input_capped}" = "1" ]; then
            if [ "${shallower}" = "SS18" ]; then
                grid_ss18="${scratch}/depth_matched/${ss18}.inputcap.max${input_max_ratio}.q${grid_ss18_q}_peaks.noblacklist.narrowPeak"
            else
                grid_arid2="${scratch}/depth_matched/${arid2}.inputcap.max${input_max_ratio}.q${grid_arid2_q}_peaks.noblacklist.narrowPeak"
            fi
        fi
        pbaf_only=$(bedtools intersect -v -a "${grid_arid2}" -b "${grid_ss18}" | wc -l)
        shared=$(bedtools intersect -u -a "${grid_arid2}" -b "${grid_ss18}" | wc -l)
        baf_only=$(bedtools intersect -v -a "${grid_ss18}" -b "${grid_arid2}" | wc -l)
        printf "%s\n" "${grid_arid2_q}" "${grid_ss18_q}" "$(wc -l < "${grid_arid2}")" "$(wc -l < "${grid_ss18}")" \
            "${pbaf_only}" "${shared}" "${baf_only}" | paste -s - >> "${scratch}/class_sizes_qgrid.tsv"
    done
done

# 3b. OVERLAP RULES at the chosen q
# NOTE: shared here is counted at the ARID2 side, shared_ss18_side does the opposite (ex: differs when >1 SS18 overlaps ARID2)
printf "rule\tarid2_peaks\tss18_peaks\tPBAF_only\tshared\tBAF_only\tshared_ss18_side\n" \
    > "${scratch}/class_sizes_overlap_rules.tsv"

# rule 1, the main rule (step 2): at least 1 bp overlap
# shared_ss18_side: the shared regions counted from the SS18 side (SS18 peaks that overlap an ARID2 peak)
# -u counts each SS18 peak once
shared_ss18_side=$(bedtools intersect -u -a "${scratch}/tmp/SS18.peaks.narrowPeak" \
    -b "${scratch}/tmp/ARID2.peaks.narrowPeak" | wc -l)
printf "%s\n" at_least_1bp "${n_arid2}" "${n_ss18}" "${n_pbaf_only}" "${n_shared}" "${n_baf_only}" \
    "${shared_ss18_side}" | paste -s - >> "${scratch}/class_sizes_overlap_rules.tsv"

# rule 2, stricter: at least 1 bp, and the two summits at most ${summit_distance} bp apart
# NOTE: this is a sensitivity check because summit coordinates are imprecise
# every overlapping pair of peaks on one line: columns 1-10 are the ARID2 peak, columns 11-20 the SS18 peak (-wa -wb)
# sensitivity check, testing how the classes change if you ensure that peaks overlap more than just at the edges
bedtools intersect -wa -wb -a "${scratch}/tmp/ARID2.peaks.narrowPeak" -b "${scratch}/tmp/SS18.peaks.narrowPeak" \
    > "${scratch}/tmp/overlapping_pairs.tsv"

# keep the pairs whose summits (start + column 10 of each peak) are close enough
close_pairs="${scratch}/tmp/overlapping_pairs.summits_within_${summit_distance}bp.tsv"
awk -F'\t' -v max="${summit_distance}" '{
    distance = ($2 + $10) - ($12 + $20)
    if (distance < 0) distance = -distance
    if (distance <= max) print
}' "${scratch}/tmp/overlapping_pairs.tsv" > "${close_pairs}"

# an ARID2 peak in a kept pair is shared (column 4: its name); an SS18 peak in no kept pair is BAF_only (column 14)
shared=$(cut -f4 "${close_pairs}" | sort -u | wc -l)
shared_ss18_side=$(cut -f14 "${close_pairs}" | sort -u | wc -l)
# whatever is left of each peak set
pbaf_only=$((n_arid2 - shared))
baf_only=$((n_ss18 - shared_ss18_side))
printf "%s\n" "at_least_1bp_and_summits_within_${summit_distance}bp" "${n_arid2}" "${n_ss18}" "${pbaf_only}" \
    "${shared}" "${baf_only}" "${shared_ss18_side}" | paste -s - >> "${scratch}/class_sizes_overlap_rules.tsv"

# 3c. READS AT EVERY REGION -- counted here, turned into enrichment in the R script
# shows the ARID2 and SS18 signal of each class from the reads themselves, not from a peak call at a cutoff
# chromosome sizes of chr1-22, X and Y
awk -v OFS='\t' '$1 ~ /^chr([0-9]+|X|Y)$/ {print $1, $2}' "${hg38_fasta}.fai" > "${scratch}/tmp/chrom_sizes.tsv"

# one window per region: its summit +/- ${window} bp (chrom, start, end, region_id)
bedtools slop -i "${scratch}/all.summits.bed" -g "${scratch}/tmp/chrom_sizes.tsv" -b "${window}" | cut -f1-4 \
    > "${scratch}/tmp/region_windows.bed"

# count the reads of each library in every window, from the full BAMs
printf "chrom\tstart\tend\tregion_id\tarid2_reads\tss18_reads\tinput_reads\n" \
    > "${scratch}/tmp/region_windows.counts.tsv"
# bedcov -c writes the BED columns, then the depth sum of each BAM, then the read count of each BAM.
# With 3 BAMs the counts are columns 8-10 (samtools 1.21). Columns 5-7 are the depth sums.
samtools bedcov -c "${scratch}/tmp/region_windows.bed" "${arid2_bam}" "${ss18_bam}" "${input_bam}" | cut -f1-4,8-10 \
    >> "${scratch}/tmp/region_windows.counts.tsv"

# 3d. DEPTH AND SEED -- the classes counted again with the deeper factor's peaks at full depth (step 04's), as the
# master set (the main classification, step 2) and from each seed on its own
printf "run\tseed\tdeeper_mark\tdeeper_mark_reads\tmacs3_fragment_length\tarid2_peaks\tss18_peaks\t" \
    > "${scratch}/class_sizes_depth_matched.tsv"
printf "PBAF_only\tshared\tBAF_only\tPBAF_only_fraction\tBAF_only_fraction\t" \
    >> "${scratch}/class_sizes_depth_matched.tsv"
printf "main_PBAF_only_also_called\tmain_shared_also_called\tmain_BAF_only_also_called\n" \
    >> "${scratch}/class_sizes_depth_matched.tsv"

# classify the deeper factor at full depth to count peaks and resulting classes (to determine sensitivity of classes)
# extra depth can inflate the deeper factor's peak counts, and the classes' sizes
depth_row full_depth NA "${deeper_peaks}" "${deeper_reads}" "${deeper_d}" >> "${scratch}/class_sizes_depth_matched.tsv"
# the master set comes from three downsampled BAMs, so it has no single read count or fragment length
depth_row master NA "${master_peaks}" NA NA >> "${scratch}/class_sizes_depth_matched.tsv"

# classify the deeper factor at downsampled depth to count peaks and resulting classes
# shows how much the class sizes move with which seed is chosen
for seed in ${seeds}; do
    name="${deeper_srr}.downsampled.seed${seed}.q${deeper_q}"
    reads_file="${scratch}/depth_matched/${deeper_srr}.downsampled.seed${seed}.reads.txt"
    if [ ! -f "${reads_file}" ]; then
        echo "[task1_define_regions][${cell_type}] no read count for seed ${seed}"
        exit 1
    fi
    reads=$(cat "${reads_file}")
    d=$(awk '$1 == "#" && $2 == "d" {print $4}' "${scratch}/depth_matched/macs3/${name}_peaks.xls")
    depth_row depth_matched "${seed}" "${scratch}/depth_matched/${name}_peaks.noblacklist.narrowPeak" "${reads}" \
        "${d}" >> "${scratch}/class_sizes_depth_matched.tsv"
done

# 4. TABLES AND PLOTS (R)
Rscript "${repo}/scripts/05_task1_define_regions/05_task1_define_regions.R" "${qc_tables}" "${peak_calling}" \
    "${scratch}" "${cell_type}" "${window}" "${density_quantile}" "${summit_distance}"

# 5. CHECKS -- no region may overlap the blacklist
cat "${scratch}/PBAF_only.peaks.bed" "${scratch}/shared.peaks.bed" "${scratch}/BAF_only.peaks.bed" \
    > "${scratch}/tmp/all.peaks.bed"
regions_in_blacklist=$(bedtools intersect -u -a "${scratch}/tmp/all.peaks.bed" -b "${blacklist}" | wc -l)
if [ "${regions_in_blacklist}" -ne 0 ]; then
    echo "[task1_define_regions][${cell_type}] check failed: ${regions_in_blacklist} regions overlap the blacklist"
    exit 1
fi

# the class sizes, as the number of lines of each class's BED
wc -l "${scratch}/PBAF_only.peaks.bed" "${scratch}/shared.peaks.bed" "${scratch}/BAF_only.peaks.bed"
echo "[task1_define_regions][${cell_type}] Done -- ${scratch}"
