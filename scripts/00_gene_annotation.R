#!/usr/bin/env Rscript

# Gene annotation files for 00_download_data.sh, from the GENCODE v50 GTF on chr1-22, X and Y
#   1. gencode_v50.txdb.sqlite: the TxDb that ChIPseeker reads
#   2. genes.tsv: one row per gene
#   3. gene_tss.bed and transcript_tss.bed
#   4. checks
# usage: Rscript 00_gene_annotation.R <GTF on chr1-22, X and Y> <output dir>

library(txdbmaker)
library(AnnotationDbi)
options(scipen = 999)   # write 100000, never 1e+05

args <- commandArgs(trailingOnly = TRUE)
gtf <- args[1]
out_dir <- args[2]


# ================================ FUNCTIONS ================================
# the value of one attribute of GTF column 9: gene_id "ENSG00000189079.19"; gives ENSG00000189079.19
gtf_attribute <- function(attributes, name) {
    sub(paste0('.*', name, ' "([^"]+)".*'), "\\1", attributes)
}

# read the records 00_download_data.sh cut out of the GTF: chrom, start, end, strand, attributes
read_records <- function(name) {
    read.delim(file.path(out_dir, "tmp", name), header = FALSE, quote = "",
               col.names = c("chrom", "start", "end", "strand", "attributes"))
}

# write a BED file: no header
write_bed <- function(table, name) {
    write.table(table, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}


# ================================ 1. TXDB ================================
# transcripts, exons and coding sequences of every gene, in the database format ChIPseeker reads
txdb <- makeTxDbFromGFF(gtf, format = "gtf", dataSource = "GENCODE v50")
txdb_file <- file.path(out_dir, "gencode_v50.txdb.sqlite")
# saveDb does not replace a file that is already there
if (file.exists(txdb_file)) file.remove(txdb_file)
saveDb(txdb, txdb_file)


# ================================ 2. GENE TABLE ================================
# start, end and tss count from 1, as in the GTF
records <- read_records("gene_records.tsv")
genes <- data.frame(gene_id = gtf_attribute(records$attributes, "gene_id"),
                    gene_name = gtf_attribute(records$attributes, "gene_name"),
                    gene_type = gtf_attribute(records$attributes, "gene_type"),
                    chrom = records$chrom, start = records$start, end = records$end, strand = records$strand)
# a gene's TSS is its start on the + strand and its end on the - strand
genes$tss <- ifelse(genes$strand == "+", genes$start, genes$end)
write.table(genes, file.path(out_dir, "genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)


# ================================ 3. TSS BED FILES ================================
# BED6 with the gene_id in column 4. BED starts count from 0, so the 1 bp TSS is [tss - 1, tss)
gene_tss <- data.frame(chrom = genes$chrom, start = genes$tss - 1, end = genes$tss, name = genes$gene_id,
                       score = 0, strand = genes$strand)
gene_tss <- gene_tss[order(gene_tss$chrom, gene_tss$start), ]
write_bed(gene_tss, "gene_tss.bed")

# the same for every transcript; transcripts of one gene that start at the same base give one row
records <- read_records("transcript_records.tsv")
transcript_tss <- ifelse(records$strand == "+", records$start, records$end)
transcript_tss <- data.frame(chrom = records$chrom, start = transcript_tss - 1, end = transcript_tss,
                             name = gtf_attribute(records$attributes, "gene_id"), score = 0,
                             strand = records$strand)
transcript_tss <- unique(transcript_tss)
transcript_tss <- transcript_tss[order(transcript_tss$chrom, transcript_tss$start), ]
write_bed(transcript_tss, "transcript_tss.bed")


# ================================ 4. CHECKS ================================
# each line is "what went wrong" = a condition that must be TRUE; the script stops at the first that is not
arid2 <- genes[genes$gene_name == "ARID2", ]
stopifnot(
    "a gene_id is used twice" = !any(duplicated(genes$gene_id)),
    "a gene is off chr1-22, X and Y" = all(genes$chrom %in% paste0("chr", c(1:22, "X", "Y"))),
    "ARID2 is not one gene on chr12 at about 45.7 Mb" =
        nrow(arid2) == 1 && arid2$chrom == "chr12" && abs(arid2$tss - 45700000) < 200000,
    "the TxDb does not hold as many genes as the GTF has gene records" =
        length(keys(txdb, keytype = "GENEID")) == nrow(genes),
    "a gene has no transcript TSS" = all(genes$gene_id %in% transcript_tss$name))

cat("[gene_annotation] Done --", nrow(genes), "genes,", nrow(transcript_tss), "transcript TSSs\n")
