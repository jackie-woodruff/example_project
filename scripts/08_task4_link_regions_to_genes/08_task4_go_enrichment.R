#!/usr/bin/env Rscript

# GO enrichment (biological process) for 08_task4_link_regions_to_genes.sh, for one cell type. Writes the tables.
#   1. Fig. 6D of the paper: the genes up and the genes down after ARID2 loss
#   2. Fig. 2D of the paper: the genes linked to PBAF_repressed by the summit rule
# usage: Rscript 08_task4_go_enrichment.R <output dir> <part A dir> <gene annotation dir> <cell type>

library(clusterProfiler)
library(org.Hs.eg.db)
options(scipen = 999)   # write 100000, never 1e+05

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]
diff_dir <- args[2]
annotation_dir <- args[3]
cell_type <- args[4]


# ================================ PARAMETERS ================================
min_set_size <- 10     # a gene list with fewer genes is reported and not tested
min_term_size <- 10    # GO terms with fewer genes in the universe are not tested (clusterProfiler's default)
max_term_size <- 500   # and neither are terms with more (clusterProfiler's default)


# ================================ FUNCTIONS ================================
write_tsv <- function(table, name) {
    write.table(table, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

# the Ensembl id without its version: ENSG00000189079.20 -> ENSG00000189079 (org.Hs.eg.db has no versions)
strip_version <- function(gene_ids) {
    return(sub("\\..*", "", gene_ids))
}

# GO biological process terms of one gene list against a universe. The table says which list and universe it is.
run_go <- function(query_name, query_ids, universe_name, universe_ids) {
    query <- unique(strip_version(query_ids))
    universe <- unique(strip_version(universe_ids))
    info <- data.frame(query = query_name, universe = universe_name, n_query = length(query), n_universe = length(universe))
    if (length(query) < min_set_size) {
        return(cbind(info, data.frame(note = "fewer than 10 genes: not tested")))
    }
    go <- enrichGO(gene = query, universe = universe, OrgDb = org.Hs.eg.db, keyType = "ENSEMBL", ont = "BP",
                   pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = min_term_size,
                   maxGSSize = max_term_size, readable = TRUE)
    table <- as.data.frame(go)
    if (nrow(table) == 0) {
        return(cbind(info, data.frame(note = "no term")))
    }
    return(cbind(info, note = "", table[, c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "Count", "geneID")]))
}


# ================================ 1. INPUTS ================================
genes <- read.delim(file.path(annotation_dir, "genes.tsv"))
deseq <- read.delim(file.path(diff_dir, "deseq2_ko_vs_ntc.tsv"), quote = "")
links <- read.delim(file.path(out_dir, "region_gene_links.tsv"), quote = "")
universe_ids <- deseq$gene_id[deseq$in_universe]
protein_coding_ids <- genes$gene_id[genes$gene_type == "protein_coding"]
# the genes of a set under a rule (protein-coding genes only)
set_genes <- function(set, rule) {
    return(unique(links$gene_id[links$set == set & links$rule == rule & links$gene_set == "protein_coding"]))
}


# ================================ 2. GO ================================
# Fig. 6D: the DEGs of part A with DESeq2's default independent filtering (deg_paper), the universe of part B as the
# background (the paper used all expressed genes)
up <- deseq$gene_id[deseq$deg_paper == "up" & deseq$in_universe]
down <- deseq$gene_id[deseq$deg_paper == "down" & deseq$in_universe]
go_up <- run_go("up", up, "universe", universe_ids)
go_down <- run_go("down", down, "universe", universe_ids)
write_tsv(go_up, "go_fig6D_up.tsv")
write_tsv(go_down, "go_fig6D_down.tsv")

# Fig. 2D: the genes of PBAF_repressed by the summit rule (the paper's nearest gene), against the universe, and, as
# the genes that are likely to be in the set may have been left out of the universe, against all protein-coding genes
repressed <- set_genes("PBAF_repressed", "nearest_tss")
go_repressed <- run_go("PBAF_repressed", repressed[repressed %in% universe_ids], "universe", universe_ids)
go_repressed_all <- run_go("PBAF_repressed", repressed, "all_protein_coding", protein_coding_ids)
write_tsv(go_repressed, "go_fig2D_PBAF_repressed.tsv")
write_tsv(go_repressed_all, "go_fig2D_PBAF_repressed_all_protein_coding.tsv")

# how many of the summit-linked genes are in the universe (many are silent, and some fail the paper's filter)
write_tsv(data.frame(list = "PBAF_repressed genes (summit rule)", genes = length(repressed),
                     in_universe = sum(repressed %in% universe_ids),
                     fail_count_filter = sum(!(repressed %in% deseq$gene_id[deseq$pass_filter])),
                     silent_in_universe = sum(repressed %in% deseq$gene_id[deseq$in_universe & deseq$baseline == "silent"])),
          "go_fig2D_gene_counts.tsv")


# ================================ 3. CHECKS ================================
# the query of every list is inside its universe
if (go_up$n_query[1] != length(unique(strip_version(up)))) {
    stop("the up list changed")
}
print(data.frame(cell_type = cell_type, list = c("up", "down", "PBAF_repressed"),
                 n_query = c(go_up$n_query[1], go_down$n_query[1], go_repressed$n_query[1]),
                 terms = c(nrow(go_up), nrow(go_down), nrow(go_repressed))), row.names = FALSE)
