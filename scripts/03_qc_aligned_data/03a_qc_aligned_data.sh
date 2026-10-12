#!/bin/bash
#BSUB -J 03a_qc_aligned_data[1-61]
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 8
#BSUB -W 06:00
#BSUB -R "rusage[mem=4000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J_%I.stdout
#BSUB -eo %J_%I.stderr
#BSUB -L /bin/bash

# QC of the aligned BAMs from 02_align_to_hg38.sh, before peak calling
# submits a job array, one job for each sample (same rows as 02)
# Per-assay breakdown:
#   ChIP-seq, ATAC-seq and ChIC: library complexity (NRF / PBC1 / PBC2, preseq), blacklist fraction
#   paired-end samples: fragment length (Picard)
#   ChIP-seq: fingerprint against its input (deepTools), strand cross-correlation (phantompeakqualtools)
#   ChIC: fingerprint on its own (no IgG in GSE278549)
#   ATAC-seq: Tn5 cut-site bigWig, for the TSS enrichment in 03b
#   RNA-seq: Picard CollectRnaSeqMetrics, duplicates are not measured or removed in RNA-seq

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, mapping, data_processed, ...
scratch="${data_processed}/03a_qc_aligned_data"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# BAMs from 02_align_to_hg38.sh: <SRR>.sorted.markdup.bam (duplicates flagged), <SRR>.sorted.markdup.dedup.filtered.bam
# (analysis BAM), <SRR>.sorted.bam (RNA-seq)
bams="${data_processed}/02_align_to_hg38/bam"
# samtools stats of the analysis BAMs, for the read length
stats="${data_processed}/02_align_to_hg38/qc/filtered"

# ================================ PARAMETERS ================================
threads=8
xcor_reads=15000000   # reads used for the cross-correlation (ENCODE)

# ================================ EXPERIMENTAL CODE ================================
# this job's sample: row ${LSB_JOBINDEX} of the sample list (same row as 02)
read -r r layout assay <<< "$(list_samples | sed -n "${LSB_JOBINDEX}p")"
if [ -z "${r}" ]; then echo "[qc_aligned_data] no sample on row ${LSB_JOBINDEX}"; exit 1; fi
if [ -f "${scratch}/logs/done_${r}" ]; then echo "[qc_aligned_data][${r}] already done -- skipped"; exit 0; fi

mkdir -p "${scratch}"/{complexity,fragment_length,blacklist,fingerprint,cross_correlation,bigwig,rnaseq,tmp,logs}
rm -rf "${scratch}/tmp/${r}".*   # temp files left by a killed run

# set +u around activation: conda activation scripts (openjdk, pulled in by picard) may reference unset variables
set +u; micromamba activate 03_qc_aligned_data; set -u

# ---------------- RNA-SEQ ----------------
if [ "${assay}" = "RNA-seq" ]; then
    # where the reads fall, strand and 5'-3' bias; the paper's library kit is reverse-stranded
    picard -Xmx8g CollectRnaSeqMetrics -I "${bams}/${r}.sorted.bam" \
        -O "${scratch}/rnaseq/${r}.rnaseq_metrics.txt" \
        --REF_FLAT "${gencode_refflat}" --RIBOSOMAL_INTERVALS "${gencode_rrna_intervals}" \
        --STRAND_SPECIFICITY SECOND_READ_TRANSCRIPTION_STRAND > "${scratch}/logs/${r}.picard_rnaseq.log" 2>&1

    touch "${scratch}/logs/done_${r}"
    echo "[qc_aligned_data][${r}] Done"
    exit 0
fi

# ---------------- CHIP-SEQ / ATAC-SEQ / CUT&RUN (ChIC) ----------------
markdup="${bams}/${r}.sorted.markdup.bam"
filtered="${bams}/${r}.sorted.markdup.dedup.filtered.bam"

# this sample's labels from the mapping table, for its row in each QC table
cell_type=$(awk -F'\t' -v r="${r}" '$1 == r {print $3}' "${mapping}")
mark=$(awk -F'\t' -v r="${r}" '$1 == r {print $4}' "${mapping}")
condition=$(awk -F'\t' -v r="${r}" '$1 == r {print $5}' "${mapping}")
replicate=$(awk -F'\t' -v r="${r}" '$1 == r {print $6}' "${mapping}")

# 1. FILTERED READS WITH THEIR DUPLICATES KEPT -- temporary BAM, used by steps 2 and 6
# 02's filter without the duplicate flag: -F 2820 in place of -F 3844
with_dups="${scratch}/tmp/${r}.sorted.markdup.filtered.bam"
if [ "${layout}" = "PAIRED" ]; then
    samtools view -@ "${threads}" -b -q 30 -F 2820 -f 2 -e "[MQ] >= 30" -o "${with_dups}" "${markdup}" \
        chr{1..22} chrX chrY
else
    samtools view -@ "${threads}" -b -q 30 -F 2820 -o "${with_dups}" "${markdup}" chr{1..22} chrX chrY
fi

# 2. LIBRARY COMPLEXITY (ENCODE) -- one line per fragment with its position
# paired-end is sorted by read name first, so bedtools sees the two mates together
positions="${scratch}/tmp/${r}.sorted.markdup.filtered.positions.txt"
if [ "${layout}" = "PAIRED" ]; then
    samtools sort -n -u -@ "${threads}" -m 1G -T "${scratch}/tmp/${r}" "${with_dups}" \
        | bedtools bamtobed -bedpe -i stdin \
        | awk -v OFS='\t' '{print $1, $2, $4, $6, $9, $10}' > "${positions}"   # chr, start, chr, end, strands
else
    bedtools bamtobed -i "${with_dups}" \
        | awk -v OFS='\t' '{print $1, $2, $3, $6}' > "${positions}"            # chr, start, end, strand
fi

# NRF = distinct positions / fragments, PBC1 = positions seen once / distinct, PBC2 = seen once / seen twice
mkdir -p "${scratch}/tmp/${r}.sort"
LC_ALL=C sort -S 8G -T "${scratch}/tmp/${r}.sort" "${positions}" | uniq -c \
    | awk -v OFS='\t' -v r="${r}" -v assay="${assay}" -v cell_type="${cell_type}" -v mark="${mark}" \
          -v condition="${condition}" -v replicate="${replicate}" '
        { fragments += $1; distinct++ }
        $1 == 1 { once++ }
        $1 == 2 { twice++ }
        END {
            pbc2 = "NA"
            if (twice > 0) pbc2 = once / twice
            print "srr", "assay", "cell_type", "mark", "condition", "replicate", "fragments", "distinct_positions",
                "positions_1_fragment", "positions_2_fragments", "NRF", "PBC1", "PBC2"
            print r, assay, cell_type, mark, condition, replicate, fragments, distinct, once, twice,
                distinct / fragments, once / distinct, pbc2
        }' > "${scratch}/complexity/${r}.complexity.tsv"
rm -rf "${positions}" "${scratch}/tmp/${r}.sort"

# preseq: distinct fragments expected with deeper sequencing (its own env: it can't be installed next to R 4.4.3)
if [ "${layout}" = "PAIRED" ]; then preseq_layout="-pe"; else preseq_layout=""; fi
micromamba run -n 03_preseq preseq lc_extrap -B ${preseq_layout} -seed 1 \
    -o "${scratch}/complexity/${r}.lc_extrap.txt" "${with_dups}" > "${scratch}/logs/${r}.preseq.log" 2>&1 \
    || echo "[qc_aligned_data][${r}] preseq could not extrapolate -- see ${scratch}/logs/${r}.preseq.log"

# 3. FRAGMENT LENGTH (paired-end samples) -- inward-facing pairs (-M 0.5), histogram out to 2 kb (-W 2000)
if [ "${layout}" = "PAIRED" ]; then
    picard -Xmx4g CollectInsertSizeMetrics -I "${filtered}" \
        -O "${scratch}/fragment_length/${r}.insert_size_metrics.txt" \
        -H "${scratch}/fragment_length/${r}.insert_size_histogram.pdf" \
        -M 0.5 -W 2000 > "${scratch}/logs/${r}.picard.log" 2>&1
fi

# 4. BLACKLIST FRACTION -- fragments of the analysis BAM that overlap the ENCODE blacklist
# -F 128 drops read 2, so a pair is counted once
in_analysis_bam=$(samtools view -c -F 128 "${filtered}")
in_blacklist=$(bedtools intersect -u -ubam -abam "${filtered}" -b "${blacklist}" | samtools view -c -F 128 -)
blacklist_fraction=$(awk -v n="${in_analysis_bam}" -v b="${in_blacklist}" 'BEGIN {print b / n}')
printf "srr\tassay\tcell_type\tmark\tcondition\treplicate\tfragments\tfragments_in_blacklist\tblacklist_fraction\n" \
    > "${scratch}/blacklist/${r}.blacklist.tsv"
# one value per line, joined into one tab-separated row (paste -s)
printf "%s\n" "${r}" "${assay}" "${cell_type}" "${mark}" "${condition}" "${replicate}" \
    "${in_analysis_bam}" "${in_blacklist}" "${blacklist_fraction}" \
    | paste -s - >> "${scratch}/blacklist/${r}.blacklist.tsv"

# 5. FINGERPRINT (ChIP-seq, ChIC)
if [ "${assay}" = "ChIP-seq" ] || [ "${assay}" = "ChIC" ]; then
    input=$(awk -F'\t' -v c="${cell_type}" '$3 == c && $4 == "Input" {print $1}' "${mapping}")
    input_bam="${bams}/${input}.sorted.markdup.dedup.filtered.bam"
    fingerprint="${scratch}/fingerprint/${r}"

    if [ "${assay}" = "ChIC" ]; then
        # ChIC: on its own, and no --skipZeros (the empty bins are CUT&RUN's low background)
        plotFingerprint -b "${filtered}" --labels "${r}" -p "${threads}" --blackListFileName "${blacklist}" \
            -plot "${fingerprint}.fingerprint.pdf" --outRawCounts "${fingerprint}.fingerprint_counts.txt" \
            --outQualityMetrics "${fingerprint}.fingerprint_metrics.txt"
    elif [ "${r}" = "${input}" ]; then
        # the input itself: on its own
        plotFingerprint -b "${filtered}" --labels "${r}" --skipZeros -p "${threads}" \
            --blackListFileName "${blacklist}" \
            -plot "${fingerprint}.fingerprint.pdf" --outRawCounts "${fingerprint}.fingerprint_counts.txt" \
            --outQualityMetrics "${fingerprint}.fingerprint_metrics.txt"
    else
        # ChIP-seq: with the input of its cell type
        plotFingerprint -b "${filtered}" "${input_bam}" --labels "${r}" "${input}" --JSDsample "${input_bam}" \
            --skipZeros -p "${threads}" --blackListFileName "${blacklist}" \
            -plot "${fingerprint}.fingerprint.pdf" --outRawCounts "${fingerprint}.fingerprint_counts.txt" \
            --outQualityMetrics "${fingerprint}.fingerprint_metrics.txt"
    fi
fi

# 6. STRAND CROSS-CORRELATION (ChIP-seq) -- as ENCODE: duplicates kept, read 1 only (-F 128), about 15M reads
if [ "${assay}" = "ChIP-seq" ]; then
    rdata="${scratch}/tmp/${r}.cross_correlation.Rdata"
    tagalign="${scratch}/tmp/${r}.sorted.markdup.filtered.subsampled.tagAlign.gz"

    # fraction of the reads to keep, to end up with about ${xcor_reads} (1 = keep them all)
    reads=$(samtools view -c -F 128 "${with_dups}")
    fraction=$(awk -v n="${reads}" -v target="${xcor_reads}" 'BEGIN {f = target / n; if (f > 1) f = 1; print f}')
    samtools view -u -F 128 --subsample "${fraction}" --subsample-seed 1 "${with_dups}" \
        | bedtools bamtobed -i stdin \
        | awk -v OFS='\t' '{$4 = "N"; $5 = "1000"; print}' \
        | gzip -nc > "${tagalign}"

    # range left out of the fragment-length estimate (ENCODE): -500 to read length + 10, and at least 100 for
    # histone marks (names starting with H2A or H3) or 50 for everything else
    read_length=$(awk -F'\t' '$1 == "SN" && $2 == "maximum length:" {print $3}' "${stats}/${r}.stats")
    if [[ "${mark}" == H2A* || "${mark}" == H3* ]]; then exclusion_max=100; else exclusion_max=50; fi
    if [ $((read_length + 10)) -gt "${exclusion_max}" ]; then exclusion_max=$((read_length + 10)); fi

    rm -f "${scratch}/cross_correlation/${r}.spp.out"   # run_spp.R appends to -out
    Rscript --max-ppsize=500000 "$(which run_spp.R)" -c="${tagalign}" -p="${threads}" -tmpdir="${scratch}/tmp" \
        -x="-500:${exclusion_max}" \
        -savp="${scratch}/cross_correlation/${r}.cross_correlation.pdf" -savd="${rdata}" \
        -out="${scratch}/cross_correlation/${r}.spp.out" -rf > "${scratch}/logs/${r}.spp.log" 2>&1

    # the curve itself (shift, correlation) from run_spp.R's Rdata, as a TSV for 03b's NSC plot
    Rscript -e 'a <- commandArgs(TRUE); load(a[1])
                write.table(crosscorr$cross.correlation, a[2], sep = "\t", quote = FALSE, row.names = FALSE)' \
        "${rdata}" "${scratch}/cross_correlation/${r}.cross_correlation.tsv"
    rm -f "${tagalign}" "${rdata}"
fi

# 7. TN5 CUT SITES (ATAC-seq) -- bigWig of the reads' 5' ends (--Offset 1), raw counts in 10 bp bins
if [ "${assay}" = "ATAC-seq" ]; then
    bamCoverage -b "${filtered}" -o "${scratch}/bigwig/${r}.sorted.markdup.dedup.filtered.cutsites.bw" \
        --Offset 1 --binSize 10 --blackListFileName "${blacklist}" -p "${threads}"
fi

rm -f "${with_dups}"
touch "${scratch}/logs/done_${r}"
echo "[qc_aligned_data][${r}] Done"
