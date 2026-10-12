#!/bin/bash
#BSUB -J 03b_qc_aligned_data_summary
#BSUB -P acc_oscarlr
#BSUB -q premium
#BSUB -n 8
#BSUB -W 06:00
#BSUB -R "rusage[mem=4000]"
#BSUB -R "span[hosts=1]"
#BSUB -o %J.stdout
#BSUB -eo %J.stderr
#BSUB -L /bin/bash

# Summary of the post-alignment QC, run once every 03a_qc_aligned_data.sh job has finished
#   1. Tables, one row per sample, from 03a's and 02's one-row tables and logs
#   2. ATAC TSS profile
#   3. ATAC correlation + PCA
#   4. ChIP-seq + ChIC correlation + PCA, per cell type
#   5. The other tables (03b_qc_tables.py), then the summary tables with a flag per ENCODE standard
#      (03b_qc_summary_table.py)
#   6. MultiQC, one report per assay
#   7. Plots (03b_qc_plots.R)

set -euo pipefail
set -x

# ================================ MODULES ================================
module load micromamba/1.5.3-0
eval "$(micromamba shell hook --shell bash)"

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, mapping, data_processed, ...
scratch="${data_processed}/03b_qc_aligned_data_summary"

# ================================ PREVIOUSLY GENERATED DATA USED IN THIS EXPERIMENT ================================
# 02_align_to_hg38.sh: filtered BAMs (bam/) and alignment QC files (qc/)
alignment="${data_processed}/02_align_to_hg38"
# 03a_qc_aligned_data.sh: per-sample QC
per_sample_qc="${data_processed}/03a_qc_aligned_data"
# 01_qc_raw_data.sh: fastp reports, for the reads before and after trimming
fastp="${data_processed}/01_qc_raw_data/fastp"

# ================================ PARAMETERS ================================
threads=8

# ================================ EXPERIMENTAL CODE ================================
mkdir -p "${scratch}"/{tables,tss_enrichment,atac_correlation,chip_correlation,multiqc,plots}

# set +u around activation: conda activation scripts (openjdk, pulled in by picard) may reference unset variables
set +u; micromamba activate 03_qc_aligned_data; set -u

list_samples > "${scratch}/samples.tsv"

# stop if a 03a job didn't finish
while read -r r layout assay; do
    if [ ! -f "${per_sample_qc}/logs/done_${r}" ]; then
        echo "[qc_summary] no 03a done marker for ${r} -- rerun 03a first"
        exit 1
    fi
done < "${scratch}/samples.tsv"

# 1. TABLES -- the ones bash can stack or look up in one line; the others are made in step 5
# 03a and 02 write a one-row table per sample: keep the header of the first file and the rows of every file
awk 'NR == 1 || FNR > 1' "${per_sample_qc}"/complexity/*.complexity.tsv > "${scratch}/tables/library_complexity.tsv"
awk 'NR == 1 || FNR > 1' "${per_sample_qc}"/blacklist/*.blacklist.tsv > "${scratch}/tables/blacklist_fraction.tsv"
awk 'NR == 1 || FNR > 1' "${alignment}"/qc/spikein/*.counts.tsv > "${scratch}/tables/chip_spikein_dm6.tsv"
awk 'NR == 1 || FNR > 1' "${alignment}"/qc/spikein/*.scale_factor.tsv > "${scratch}/tables/chic_spikein_ecoli.tsv"

# read length, and fragments before and after duplicate removal next to NRF
#   before: the fragments column of library_complexity.tsv
#   after:  02's flagstat of the final BAM (paired-end: the "read1" line; single-end: the "in total" line)
printf "srr\tassay\tcell_type\tmark\tcondition\treplicate\tfragments_before_dedup\tfragments_after_dedup\tNRF\n" \
    > "${scratch}/tables/fragments_before_after_dedup.tsv"
printf "srr\tread_length\n" > "${scratch}/tables/read_length.tsv"

while read -r r layout assay; do
    if [ "${assay}" = "RNA-seq" ]; then continue; fi
    read_length=$(awk -F'\t' '$1 == "SN" && $2 == "maximum length:" {print $3}' \
        "${alignment}/qc/filtered/${r}.stats")
    printf "%s\n" "${r}" "${read_length}" | paste -s - >> "${scratch}/tables/read_length.tsv"
    if [ "${layout}" = "PAIRED" ]; then
        after=$(awk '/ read1$/ {print $1}' "${alignment}/qc/filtered/${r}.flagstat")
    else
        after=$(awk '/ in total / {print $1}' "${alignment}/qc/filtered/${r}.flagstat")
    fi
    awk -F'\t' -v OFS='\t' -v r="${r}" -v after="${after}" '$1 == r {print $1, $2, $3, $4, $5, $6, $7, after, $11}' \
        "${scratch}/tables/library_complexity.tsv" >> "${scratch}/tables/fragments_before_after_dedup.tsv"
done < "${scratch}/samples.tsv"

# 2. ATAC TSS PROFILE
# ATAC samples, each with a name for the plots: cell type_condition(_replicate)
awk -F'\t' -v OFS='\t' '$7 == "ATAC-seq" {
    name = $3 "_" $5
    if ($6 != "") name = name "_" $6
    print $1, name
}' "${mapping}" > "${scratch}/atac_samples.tsv"

atac_bams=()
atac_bigwigs=()
atac_names=()
while read -r r name; do
    atac_bams+=("${alignment}/bam/${r}.sorted.markdup.dedup.filtered.bam")
    atac_bigwigs+=("${per_sample_qc}/bigwig/${r}.sorted.markdup.dedup.filtered.cutsites.bw")
    atac_names+=("${name}")
done < "${scratch}/atac_samples.tsv"

# one TSS per protein-coding gene: the gene's start on the + strand, its end on the - strand
# (the GTF is 1-based, BED is 0-based, so the BED interval starts 1 bp before the TSS)
awk -F'\t' -v OFS='\t' '$3 == "gene" && $9 ~ /gene_type "protein_coding"/ && $1 != "chrM" {
    if ($7 == "+") tss = $4; else tss = $5
    print $1, tss - 1, tss, ".", ".", $7
}' "${gencode_gtf}" > "${scratch}/tss_enrichment/gencode_v50.protein_coding.tss.bed"

# average cut-site profile +/- 2 kb around the TSSs, in 10 bp bins as 03a's bigWigs
# (the TSS enrichment score is read off this profile in step 5)
if [ ! -f "${scratch}/tss_enrichment/atac.tss_matrix.gz" ]; then
    computeMatrix reference-point --referencePoint TSS -S "${atac_bigwigs[@]}" --samplesLabel "${atac_names[@]}" \
        -R "${scratch}/tss_enrichment/gencode_v50.protein_coding.tss.bed" -b 2000 -a 2000 --binSize 10 \
        --missingDataAsZero -p "${threads}" -o "${scratch}/tss_enrichment/atac.tss_matrix.gz"
fi
plotProfile -m "${scratch}/tss_enrichment/atac.tss_matrix.gz" --perGroup \
    -o "${scratch}/tss_enrichment/atac.tss_profile.pdf" \
    --outFileNameData "${scratch}/tss_enrichment/atac.tss_profile.tsv"

# 3. ATAC CORRELATION + PCA -- reads in 10 kb bins across the genome, Spearman (as the paper)
if [ ! -f "${scratch}/atac_correlation/atac.bins.npz" ]; then
    multiBamSummary bins -b "${atac_bams[@]}" --labels "${atac_names[@]}" --blackListFileName "${blacklist}" \
        -p "${threads}" -o "${scratch}/atac_correlation/atac.bins.npz"
fi

plotCorrelation -in "${scratch}/atac_correlation/atac.bins.npz" --corMethod spearman --skipZeros \
    --whatToPlot heatmap --plotNumbers -o "${scratch}/atac_correlation/atac.correlation.pdf" \
    --outFileCorMatrix "${scratch}/atac_correlation/atac.correlation.tsv"
plotPCA -in "${scratch}/atac_correlation/atac.bins.npz" -o "${scratch}/atac_correlation/atac.pca.pdf" \
    --outFileNameData "${scratch}/atac_correlation/atac.pca.tsv"

# 4. CHIP-SEQ + CHIC CORRELATION + PCA -- the same, once per cell type, with its input
for cell_type in NHEM 4L_melanoma; do
    # the cell type's ChIP-seq and ChIC samples, each with a name for the plots: mark(_condition)(_replicate)
    awk -F'\t' -v OFS='\t' -v cell_type="${cell_type}" '($7 == "ChIP-seq" || $7 == "ChIC") && $3 == cell_type {
        name = $4
        if ($5 != "WT") name = name "_" $5
        if ($6 != "") name = name "_" $6
        print $1, name
    }' "${mapping}" > "${scratch}/chip_correlation/${cell_type}.samples.tsv"

    chip_bams=()
    chip_names=()
    while read -r r name; do
        chip_bams+=("${alignment}/bam/${r}.sorted.markdup.dedup.filtered.bam")
        chip_names+=("${name}")
    done < "${scratch}/chip_correlation/${cell_type}.samples.tsv"

    # --samFlagExclude 128: read 1 only, so single-end and paired-end samples are counted the same way
    if [ ! -f "${scratch}/chip_correlation/${cell_type}.bins.npz" ]; then
        multiBamSummary bins -b "${chip_bams[@]}" --labels "${chip_names[@]}" --samFlagExclude 128 \
            --blackListFileName "${blacklist}" -p "${threads}" -o "${scratch}/chip_correlation/${cell_type}.bins.npz"
    fi

    plotCorrelation -in "${scratch}/chip_correlation/${cell_type}.bins.npz" --corMethod spearman --skipZeros \
        --whatToPlot heatmap --plotNumbers -o "${scratch}/chip_correlation/${cell_type}.correlation.pdf" \
        --outFileCorMatrix "${scratch}/chip_correlation/${cell_type}.correlation.tsv"
    plotPCA -in "${scratch}/chip_correlation/${cell_type}.bins.npz" \
        -o "${scratch}/chip_correlation/${cell_type}.pca.pdf" \
        --outFileNameData "${scratch}/chip_correlation/${cell_type}.pca.tsv"
done

# 5. TABLES (PYTHON)
# fragment length, cross-correlation, fingerprint, ATAC TSS enrichment, and the fingerprint table for MultiQC
python "${repo}/scripts/03_qc_aligned_data/03b_qc_tables.py" "${mapping}" "${per_sample_qc}" "${scratch}"
# tables/qc_summary.tsv (ChIP-seq, ChIC, ATAC-seq) and tables/rnaseq_metrics.tsv: every QC number of a sample on one row
python "${repo}/scripts/03_qc_aligned_data/03b_qc_summary_table.py" "${mapping}" "${fastp}" "${alignment}/qc" \
    "${per_sample_qc}" "${scratch}"

# 6. MULTIQC -- one report per assay, each from a list of its own samples' files (--file-list, as in 01)
for assay in $(cut -f3 "${scratch}/samples.tsv" | sort -u); do
    list="${scratch}/multiqc/${assay}_aligned.files.txt"
    while read -r r layout a; do
        if [ "${a}" != "${assay}" ]; then continue; fi
        if [ "${assay}" = "RNA-seq" ]; then
            echo "${alignment}/qc/star/${r}.Log.final.out"
            echo "${alignment}/qc/star/${r}.flagstat"
            echo "${alignment}/qc/star/${r}.idxstats"
            echo "${per_sample_qc}/rnaseq/${r}.rnaseq_metrics.txt"
        else
            # 02's other flagstat and spike-in files are left out: they have the same sample name, so MultiQC
            # would overwrite one with the other
            echo "${alignment}/qc/bowtie2/${r}.log"
            echo "${alignment}/qc/markdup/${r}.picard_markdup_metrics.txt"
            echo "${alignment}/qc/markdup/${r}.idxstats"
            echo "${alignment}/qc/filtered/${r}.flagstat"
            echo "${alignment}/qc/filtered/${r}.stats"
            # 03a: whichever of these the sample has (they depend on its assay and layout)
            for f in "${per_sample_qc}/fragment_length/${r}.insert_size_metrics.txt" \
                     "${per_sample_qc}/cross_correlation/${r}.spp.out" \
                     "${per_sample_qc}/complexity/${r}.lc_extrap.txt"; do
                if [ -f "${f}" ]; then echo "${f}"; fi
            done
            # ChIC only: a ChIP-seq fingerprint file also holds its input, which MultiQC would overwrite
            if [ "${assay}" = "ChIC" ]; then
                echo "${per_sample_qc}/fingerprint/${r}.fingerprint_counts.txt"
                echo "${per_sample_qc}/fingerprint/${r}.fingerprint_metrics.txt"
            fi
        fi
    done < "${scratch}/samples.tsv" > "${list}"
    # ChIP-seq: the fingerprint table 03b_qc_tables.py wrote for MultiQC instead
    if [ "${assay}" = "ChIP-seq" ]; then
        echo "${scratch}/multiqc/ChIP-seq_fingerprint_mqc.tsv" >> "${list}"
    fi
    # ATAC: + the TSS profile, correlation and PCA from steps 2 and 3
    if [ "${assay}" = "ATAC-seq" ]; then
        echo "${scratch}/tss_enrichment/atac.tss_profile.tsv" >> "${list}"
        echo "${scratch}/atac_correlation/atac.correlation.tsv" >> "${list}"
        echo "${scratch}/atac_correlation/atac.pca.tsv" >> "${list}"
    fi
    multiqc -f -o "${scratch}/multiqc" -n "${assay}_aligned" --file-list "${list}"
done

# 7. PLOTS -- library complexity, NSC and fragment length
Rscript "${repo}/scripts/03_qc_aligned_data/03b_qc_plots.R" "${mapping}" "${per_sample_qc}" "${scratch}"

set +u; micromamba deactivate; set -u
echo "[qc_summary] Done -- tables in ${scratch}/tables, reports in ${scratch}/multiqc/<assay>_aligned.html"
