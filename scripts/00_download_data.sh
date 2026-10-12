#!/bin/bash

set -euo pipefail
set -x

# ================================ MODULES ================================
module load sratoolkit/3.1.1 pigz/2.4 micromamba/1.5.3-0

# ================================ DIRECTORIES ================================
source "/sc/arion/work/woodrk03/bings_interview/scripts/config.sh"   # repo, mapping, data_raw, hg38, ...
scratch="${data_raw}"

# ================================ FUNCTIONS ================================
# prefetch -> validate -> fasterq-dump -> gzip -> read-only one SRR; idempotent via logs/done_<SRR>
function download_srr {
    local r=$1 # SRR ID from the mapping table
    [ -f "${scratch}/logs/done_${r}" ] && return 0

    # download --> verify --> convert to fastq --> gzip --> makes files read-only --> done marker
    # || if any error, log the SRR ID as failed
    prefetch "${r}" -O "${scratch}/sra" -X 100G \
        && vdb-validate "${scratch}/sra/${r}" \
        && fasterq-dump "${scratch}/sra/${r}" -O "${scratch}/fastq" -t "${scratch}/tmp" -e 1 --split-3 -f \
        && pigz -f -p 1 "${scratch}/fastq/${r}"*.fastq \
        && chmod a-w "${scratch}/fastq/${r}"*.fastq.gz \
        && chmod -R a-w "${scratch}/sra/${r}" \
        && touch "${scratch}/logs/done_${r}" \
        || echo "${r}" >> "${scratch}/logs/failed.txt"
}

# ================================ EXPERIMENTAL CODE ================================
# DOWNLOAD DATA (GEO)
mkdir -p "${scratch}"/{sra,fastq,tmp,logs}
rm -f "${scratch}/logs/failed.txt"

tail -n +2 "${mapping}" | cut -f1 > "${scratch}/srr.txt"
echo "[download_data] $(wc -l < "${scratch}/srr.txt") SRRs to fetch"

export scratch
export -f download_srr
xargs -a "${scratch}/srr.txt" -P 12 -I{} bash -c 'download_srr {}' 2>&1 \
    | tee "${scratch}/logs/download.log"


# DOWNLOAD REFERENCE from NCBI
if [ ! -f "${hg38}/done" ]; then
    echo "[download_hg38] downloading the NCBI GRCh38 no-alt analysis set to ${hg38}"
    mkdir -p "${hg38}/bowtie2"

    ncbi="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids"
    prefix="GCA_000001405.15_GRCh38_no_alt_analysis_set" # prefix for the ncbi reference files
    curl -fL --retry 3 -o "${hg38}/md5checksums.txt" "${ncbi}/md5checksums.txt"

    # download the three files and check them against NCBI's md5checksums.txt
    for f in "${prefix}.fna.gz" "${prefix}.fna.fai" "${prefix}.fna.bowtie_index.tar.gz"; do
        curl -fL --retry 3 -o "${hg38}/${f}" "${ncbi}/${f}"
        expected=$(awk -v f="./${f}" '$2 == f {print $1}' "${hg38}/md5checksums.txt")
        actual=$(md5sum "${hg38}/${f}" | cut -d' ' -f1)
        if [ "${actual}" != "${expected}" ]; then
            echo "[download_hg38] md5 mismatch: ${f} -- rerun to retry"
            exit 1
        fi
    done

    # index built by NCBI with bowtie2 2.2.2 defaults; the .bt2 format is unchanged through 2.5.x
    tar -xzf "${hg38}/${prefix}.fna.bowtie_index.tar.gz" -C "${hg38}/bowtie2"
    # uncompressed FASTA for later steps (motifs, getfasta); NCBI's .fai indexes this uncompressed file
    gzip -dc "${hg38}/${prefix}.fna.gz" > "${hg38_fasta}"

    # archives are unpacked -> drop them; make the reference read-only
    rm "${hg38}/${prefix}.fna.gz" "${hg38}/${prefix}.fna.bowtie_index.tar.gz"
    chmod -R a-w "${hg38}/bowtie2" "${hg38_fasta}" "${hg38_fasta}.fai"
    touch "${hg38}/done"
fi
echo "[download_hg38] Done -- FASTA ${hg38_fasta}, Bowtie2 index ${hg38_bt2}"


# DOWNLOAD GENE ANNOTATION for the RNA-seq alignment
if [ ! -f "${hg38}/done_gencode" ]; then
    gencode="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50"

    echo "[download_gencode] downloading the GENCODE v50 gene annotation to ${hg38}"
    curl -fL --retry 3 -o "${hg38}/gencode_md5sums.txt" "${gencode}/MD5SUMS"
    curl -fL --retry 3 -o "${gencode_gtf}.gz" "${gencode}/gencode.v50.annotation.gtf.gz"
    expected=$(awk '$2 == "gencode.v50.annotation.gtf.gz" {print $1}' "${hg38}/gencode_md5sums.txt")
    actual=$(md5sum "${gencode_gtf}.gz" | cut -d' ' -f1)
    if [ "${actual}" != "${expected}" ]; then echo "[download_gencode] md5 mismatch -- rerun to retry"; exit 1; fi

    # STAR reads the GTF uncompressed; read-only
    gzip -df "${gencode_gtf}.gz"
    chmod a-w "${gencode_gtf}"
    touch "${hg38}/done_gencode"
fi
echo "[download_gencode] Done -- GTF ${gencode_gtf}"


# BUILD THE RNA-SEQ QC ANNOTATION for Picard CollectRnaSeqMetrics (03a_qc_aligned_data.sh), from the GENCODE GTF:
# every transcript in refFlat format, and the rRNA genes as a Picard interval list
if [ ! -f "${hg38}/done_rnaseq_qc_annotation" ]; then
    echo "[rnaseq_qc_annotation] building ${gencode_refflat} and ${gencode_rrna_intervals} -- LSF job, waiting for it to finish"
    # GTF -> genePred as an LSF job (it reads the whole GTF into memory); awk then moves the gene ID to the front
    bsub -K -J 00_gtf_to_genepred -P acc_oscarlr -q premium -n 1 -W 01:00 \
         -R "rusage[mem=8000]" -R "span[hosts=1]" -o "${scratch}/logs/gtf_to_genepred.%J.log" \
         micromamba run -n 02_alignment gtfToGenePred -genePredExt -ignoreGroupsWithoutExons \
             "${gencode_gtf}" "${hg38}/gencode.v50.annotation.genePred"
    awk -F'\t' -v OFS='\t' '{print $12, $1, $2, $3, $4, $5, $6, $7, $8, $9, $10}' \
        "${hg38}/gencode.v50.annotation.genePred" > "${gencode_refflat}"
    rm "${hg38}/gencode.v50.annotation.genePred"

    # interval list: a SAM header naming every contig, then chr, start, end, strand, gene ID of every rRNA gene
    printf "@HD\tVN:1.6\n" > "${gencode_rrna_intervals}"
    awk -v OFS='\t' '{print "@SQ", "SN:" $1, "LN:" $2}' "${hg38_fasta}.fai" >> "${gencode_rrna_intervals}"
    # gene ID = the text between the first two quotes of column 9
    awk -F'\t' -v OFS='\t' '$3 == "gene" && $9 ~ /gene_type "(rRNA|rRNA_pseudogene|Mt_rRNA)"/ {
        split($9, attribute, "\"")
        print $1, $4, $5, $7, attribute[2]
    }' "${gencode_gtf}" >> "${gencode_rrna_intervals}"

    chmod a-w "${gencode_refflat}" "${gencode_rrna_intervals}"   # read-only
    touch "${hg38}/done_rnaseq_qc_annotation"
fi
echo "[rnaseq_qc_annotation] Done -- refFlat ${gencode_refflat}, rRNA intervals ${gencode_rrna_intervals}"


# BUILD THE GENE ANNOTATION of the tasks, from the GENCODE GTF on chr1-22, X and Y: the TxDb that ChIPseeker reads,
# the gene table and the TSS BED files (00_gene_annotation.R)
if [ ! -f "${gene_annotation}/done" ]; then
    echo "[gene_annotation] building the gene annotation in ${gene_annotation} -- LSF job, waiting for it to finish"
    mkdir -p "${gene_annotation}/tmp"

    # the GTF on chr1-22, X and Y -- drops chrM and the header lines, which start with ##
    filtered_gtf="${gene_annotation}/tmp/gencode.v50.annotation.chr1-22XY.gtf"
    awk -F'\t' '$1 ~ /^chr([0-9]+|X|Y)$/' "${gencode_gtf}" > "${filtered_gtf}"

    # its gene records and its transcript records: chrom, start, end, strand, attributes (GTF columns 1, 4, 5, 7, 9)
    awk -F'\t' -v OFS='\t' '$3 == "gene" {print $1, $4, $5, $7, $9}' "${filtered_gtf}" \
        > "${gene_annotation}/tmp/gene_records.tsv"
    awk -F'\t' -v OFS='\t' '$3 == "transcript" {print $1, $4, $5, $7, $9}' "${filtered_gtf}" \
        > "${gene_annotation}/tmp/transcript_records.tsv"

    # TxDb, gene table and TSS BED files as an LSF job (R reads the whole GTF into memory); its temp files go to scratch
    bsub -K -J 00_gene_annotation -P acc_oscarlr -q premium -n 1 -W 01:00 \
         -R "rusage[mem=16000]" -R "span[hosts=1]" -o "${scratch}/logs/gene_annotation.%J.log" \
         env TMPDIR="${gene_annotation}/tmp" micromamba run -n r_analysis \
             Rscript "${repo}/scripts/00_gene_annotation.R" "${filtered_gtf}" "${gene_annotation}"

    # the filtered GTF was only needed to build the TxDb
    rm "${filtered_gtf}"
    wc -l "${gene_annotation}/genes.tsv" "${gene_annotation}/gene_tss.bed" "${gene_annotation}/transcript_tss.bed"
    touch "${gene_annotation}/done"
fi
echo "[gene_annotation] Done -- ${gene_annotation}"


# DOWNLOAD ENCODE BLACKLIST for peak calling (scripts/04_peak_calling/)
if [ ! -f "${hg38}/done_blacklist" ]; then
    echo "[download_blacklist] downloading the ENCODE hg38 blacklist to ${hg38}"
    curl -fL --retry 3 -o "${blacklist}" "https://www.encodeproject.org/files/ENCFF356LFX/@@download/ENCFF356LFX.bed.gz"
    # md5 from the file's ENCODE portal page (https://www.encodeproject.org/files/ENCFF356LFX/)
    actual=$(md5sum "${blacklist}" | cut -d' ' -f1)
    if [ "${actual}" != "393688b4f06c9ce26165d47433dd8c37" ]; then echo "[download_blacklist] md5 mismatch -- rerun to retry"; exit 1; fi

    chmod a-w "${blacklist}"   # read-only
    touch "${hg38}/done_blacklist"
fi
echo "[download_blacklist] Done -- blacklist ${blacklist}"


# downloads the ENCODE blacklist region list, then creates a BED file to give to samtools
if [ ! -f "${hg38}/done_allowed_regions" ]; then
    echo "[allowed_regions] building ${hg38_allowed_regions}"
    genome="${hg38}/GRCh38_no_alt.genome"   # contig<TAB>length, in FASTA order
    cut -f1,2 "${hg38_fasta}.fai" > "${genome}"
    awk -v OFS='\t' '{print $1, 0, $2}' "${genome}" > "${hg38}/GRCh38_no_alt.contigs.bed"
    tmp_bl="${hg38}/blacklist.on_contigs.sorted.bed"
    micromamba run -n 02_alignment bedtools intersect -a "${blacklist}" -b "${hg38}/GRCh38_no_alt.contigs.bed" > "${tmp_bl}.unsorted"
    micromamba run -n 02_alignment bedtools sort -g "${genome}" -i "${tmp_bl}.unsorted" > "${tmp_bl}"
    micromamba run -n 02_alignment bedtools complement -i "${tmp_bl}" -g "${genome}" > "${hg38_allowed_regions}"
    rm "${tmp_bl}.unsorted" "${tmp_bl}"
    chmod a-w "${hg38_allowed_regions}" "${genome}" "${hg38}/GRCh38_no_alt.contigs.bed"
    touch "${hg38}/done_allowed_regions"
fi
echo "[allowed_regions] Done -- ${hg38_allowed_regions}"


# DOWNLOAD E. COLI SPIKE-IN GENOME + BUILD ITS BOWTIE2 INDEX (CUT&RUN spike-in, nf-core default K-12 MG1655)
# 4.6 Mb genome: bowtie2-build takes about a minute, so it runs here rather than as an LSF job
if [ ! -f "${ecoli}/done" ]; then
    echo "[download_ecoli] downloading E. coli K-12 MG1655 (GCF_000005845.2) to ${ecoli}"
    mkdir -p "${ecoli}/bowtie2"
    ncbi_ecoli="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2"
    f="GCF_000005845.2_ASM584v2_genomic.fna.gz"
    curl -fL --retry 3 -o "${ecoli}/md5checksums.txt" "${ncbi_ecoli}/md5checksums.txt"
    curl -fL --retry 3 -o "${ecoli}/${f}" "${ncbi_ecoli}/${f}"
    expected=$(awk -v f="./${f}" '$2 == f {print $1}' "${ecoli}/md5checksums.txt")
    actual=$(md5sum "${ecoli}/${f}" | cut -d' ' -f1)
    if [ "${actual}" != "${expected}" ]; then echo "[download_ecoli] md5 mismatch -- rerun to retry"; exit 1; fi

    gzip -dc "${ecoli}/${f}" > "${ecoli_fasta}" && rm "${ecoli}/${f}"
    micromamba run -n 02_alignment bowtie2-build --threads 2 "${ecoli_fasta}" "${ecoli_bt2}" > "${ecoli}/bowtie2-build.log" 2>&1
    chmod -R a-w "${ecoli}/bowtie2" "${ecoli_fasta}"
    touch "${ecoli}/done"
fi
echo "[download_ecoli] Done -- Bowtie2 index ${ecoli_bt2}"


# DOWNLOAD DROSOPHILA dm6 + BUILD THE COMBINED hg38 + dm6 BOWTIE2 INDEX (ChIP-seq spike-in)
# One combined reference, so a read from sequence the two genomes share gets a low MAPQ and is dropped, instead of
# being assigned to whichever genome it was aligned to first. Fly contigs get a "dm6_" prefix (dm6 has its own
# chrX/chrY/chrM). The index build (~3.3 Gb) runs as an LSF job that this script waits for
if [ ! -f "${hg38_dm6}/done" ]; then
    echo "[build_hg38_dm6] downloading UCSC dm6 and building the hg38 + dm6 Bowtie2 index in ${hg38_dm6}"
    mkdir -p "${hg38_dm6}/bowtie2"
    ucsc_dm6="https://hgdownload.soe.ucsc.edu/goldenPath/dm6/bigZips"
    curl -fL --retry 3 -o "${hg38_dm6}/dm6_md5sum.txt" "${ucsc_dm6}/md5sum.txt"
    curl -fL --retry 3 -o "${hg38_dm6}/dm6.fa.gz" "${ucsc_dm6}/dm6.fa.gz"
    expected=$(awk '$2 == "dm6.fa.gz" {print $1}' "${hg38_dm6}/dm6_md5sum.txt")
    actual=$(md5sum "${hg38_dm6}/dm6.fa.gz" | cut -d' ' -f1)
    if [ "${actual}" != "${expected}" ]; then echo "[build_hg38_dm6] md5 mismatch -- rerun to retry"; exit 1; fi

    # hg38 first, unchanged, then dm6 with every header prefixed
    cat "${hg38_fasta}" > "${hg38_dm6_fasta}"
    gzip -dc "${hg38_dm6}/dm6.fa.gz" | sed 's/^>/>dm6_/' >> "${hg38_dm6_fasta}"
    rm "${hg38_dm6}/dm6.fa.gz"
    micromamba run -n 02_alignment samtools faidx "${hg38_dm6_fasta}"

    bsub -K -J 00_build_hg38_dm6_index -P acc_oscarlr -q premium -n 8 -W 08:00 \
         -R "rusage[mem=4000]" -R "span[hosts=1]" -o "${scratch}/logs/build_hg38_dm6_index.%J.log" \
         micromamba run -n 02_alignment bowtie2-build --threads 8 "${hg38_dm6_fasta}" "${hg38_dm6_bt2}"
    chmod -R a-w "${hg38_dm6}/bowtie2" "${hg38_dm6_fasta}" "${hg38_dm6_fasta}.fai"
    touch "${hg38_dm6}/done"
fi
echo "[build_hg38_dm6] Done -- Bowtie2 index ${hg38_dm6_bt2}"


# BUILD STAR INDEX for the RNA-seq alignment
if [ ! -f "${hg38_star}.done" ]; then
    echo "[build_star_index] building the STAR index in ${hg38_star} -- LSF job, waiting for it to finish"
    mkdir -p "${hg38_star}"
    bsub -K -J 00_build_star_index -P acc_oscarlr -q premium -n 8 -W 04:00 \
         -R "rusage[mem=6000]" -R "span[hosts=1]" -o "${scratch}/logs/build_star_index.%J.log" \
         micromamba run -n 02_alignment STAR --runMode genomeGenerate --runThreadN 8 \
             --genomeDir "${hg38_star}" --genomeFastaFiles "${hg38_fasta}" \
             --sjdbGTFfile "${gencode_gtf}" --sjdbOverhang 100 \
             --limitGenomeGenerateRAM 40000000000 \
             --outFileNamePrefix "${hg38_star}/"
    chmod -R a-w "${hg38_star}"   # read-only
    touch "${hg38_star}.done"
fi
echo "[build_star_index] Done -- STAR index ${hg38_star}"


# Stop if any SRR failed to download
stop_if_failed "${scratch}"
echo "[download_data] Done -- all SRRs downloaded"
