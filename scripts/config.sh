#!/bin/bash

# Shared paths and functions, sourced by every script in scripts/

# repo (git-tracked code, sample sheet, env files)
repo="/sc/arion/work/woodrk03/bings_interview"
mapping="${repo}/data/GSE278549_mapping.tsv"

# data outputs (not tracked): raw/ from 00_download_data.sh, processed/<step>/ from later steps
project_scratch="/sc/arion/scratch/woodrk03/bings_interview"
data_raw="${project_scratch}/data/raw"
data_processed="${project_scratch}/data/processed"
results="${project_scratch}/results"

# shared resources
database="/sc/arion/work/woodrk03/databases"

# hg38: NCBI GRCh38 no-alt analysis set + its prebuilt Bowtie2 index, downloaded by 00_download_data.sh
hg38="${database}/GRCh38_no_alt_analysis_set"
hg38_fasta="${hg38}/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
hg38_bt2="${hg38}/bowtie2/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.bowtie_index"   # Bowtie2 index prefix

# GENCODE v50 gene annotation (genes on chr1-22/X/Y/M, same chr names as the FASTA), downloaded by 00_download_data.sh
gencode_gtf="${hg38}/gencode.v50.annotation.gtf"
# the same annotation in the two formats Picard CollectRnaSeqMetrics reads (RNA-seq QC in 03a), built by
# 00_download_data.sh: every transcript in refFlat format, and the rRNA genes as a Picard interval list
gencode_refflat="${hg38}/gencode.v50.annotation.refFlat.txt"
gencode_rrna_intervals="${hg38}/gencode.v50.rRNA.interval_list"
# the gene annotation of the tasks, built by 00_download_data.sh from the same GTF on chr1-22, X and Y: the TxDb that
# ChIPseeker reads (gencode_v50.txdb.sqlite), genes.tsv, gene_tss.bed and transcript_tss.bed. In scratch, not work
gene_annotation="${project_scratch}/databases/gencode_v50_annotation"

# STAR index of the same FASTA + GENCODE v50 splice junctions, for RNA-seq; built by 00_download_data.sh
# in scratch, not work: ~30 GB, too big for the work quota
hg38_star="${project_scratch}/databases/star_gencode_v50"

# ENCODE hg38 blacklist (ENCFF356LFX, Amemiya et al. 2019), downloaded by 00_download_data.sh; peak calling drops peaks in it
blacklist="${hg38}/ENCFF356LFX.bed.gz"
# its complement: every hg38 contig minus the blacklist, built by 00_download_data.sh
hg38_allowed_regions="${hg38}/GRCh38_no_alt.allowed_regions.bed"

# E. coli K-12 MG1655 (NCBI RefSeq GCF_000005845.2, NC_000913.3) + Bowtie2 index, built by 00_download_data.sh:
# the CUT&RUN spike-in genome (nf-core/cutandrun's default spikein_genome "K12-MG1655")
ecoli="${database}/ecoli_K12_MG1655"
ecoli_fasta="${ecoli}/GCF_000005845.2_ASM584v2_genomic.fna"
ecoli_bt2="${ecoli}/bowtie2/ecoli_K12_MG1655"   # Bowtie2 index prefix

# hg38 + Drosophila dm6 (UCSC, BDGP Release 6) combined reference + Bowtie2 index, built by 00_download_data.sh:
# the ChIP-seq Drosophila spike-in. Fly contigs are prefixed "dm6_" (dm6 has its own chrX/chrY/chrM), so the
# human contig names are unchanged. In scratch, not work: ~8 GB, too big for the work quota
hg38_dm6="${project_scratch}/databases/hg38_dm6"
hg38_dm6_fasta="${hg38_dm6}/hg38_dm6.fa"
hg38_dm6_bt2="${hg38_dm6}/bowtie2/hg38_dm6"   # Bowtie2 index prefix
# fly nuclear chromosomes counted as spike-in; dm6_chrM is left out (mitochondrial copy number varies by sample)
dm6_spikein_chroms=(dm6_chr2L dm6_chr2R dm6_chr3L dm6_chr3R dm6_chr4 dm6_chrX dm6_chrY)

# ================================ SHARED FUNCTIONS ================================
# print SRR<TAB>layout<TAB>assay for every sample in the mapping table (ChIP-seq, ChIC, ATAC-seq, RNA-seq)
# 02_align_to_hg38.sh and 03a_qc_aligned_data.sh run one job per row, so if this list changes, update the [1-61] in
# their #BSUB -J lines
function list_samples {
    awk -F'\t' 'NR > 1 {print $1 "\t" $8 "\t" $7}' "${mapping}"
}

# q-values tested for every ChIP-seq / ChIC peak call (FDR for SICER2), most lenient first: the paper picked its cutoffs
# post-hoc from several q-values (04a_peak_calling_chip_chic.sh and its summary)
peak_qvalues="0.05 0.01 0.001 0.0001 0.00001"

# print SRR<TAB>cell type<TAB>mark<TAB>caller<TAB>q for every ChIP-seq / ChIC peak call (inputs excluded):
#   histone marks (names starting with H2A or H3): SICER2, one call per SRR (q "all": one run gives every island's FDR)
#   everything else (SWI/SNF subunits, TFs, EZH2): macs3, one call per SRR and q-value in ${peak_qvalues}
# 04a_peak_calling_chip_chic.sh runs one job per row, so if this list changes, update the [1-97] in its #BSUB -J line
function list_peak_calls {
    awk -F'\t' -v OFS='\t' -v qvalues="${peak_qvalues}" '
        NR > 1 && ($7 == "ChIP-seq" || $7 == "ChIC") && $4 != "Input" {
            if ($4 ~ /^H2A|^H3/) {
                print $1, $3, $4, "sicer", "all"
            } else {
                n = split(qvalues, q, " ")
                for (i = 1; i <= n; i++) print $1, $3, $4, "macs3", q[i]
            }
        }' "${mapping}"
}

# chosen macs3 / SICER2 q (FDR) for an SRR from data/final_qvalues_chip_chic.tsv
function final_q_for_srr {
    local srr=$1
    awk -F'\t' -v r="${srr}" '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i == "final_q") col = i; next }
        $1 == r { print $col; exit }
    ' "${repo}/data/final_qvalues_chip_chic.tsv"
}

# stop the script if any SRR failed (the per-SRR functions write failed IDs to <dir>/logs/failed.txt)
function stop_if_failed {
    local dir=$1
    if [ -s "${dir}/logs/failed.txt" ]; then
        echo "[check] failed SRRs: $(tr '\n' ' ' < "${dir}/logs/failed.txt")-- see ${dir}/logs, rerun to retry"
        exit 1
    fi
}
