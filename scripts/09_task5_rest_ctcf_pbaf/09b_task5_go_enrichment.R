#!/usr/bin/env Rscript

# GO enrichment (biological process) of the genes of REST_only, CTCF_only and neither, for 09b_task5_rest_ctcf_pbaf.sh. Writes
# the full tables, a summary and a dot plot of the terms with p.adjust < 0.05.
#   1. The genes of each group under the promoter rule (the genes of H3; Task 4's links from the region summit)
#   2. Two universes: the genes linked to any PBAF_only region by that rule that are in Task 4's universe (what distinguishes
#      the group within PBAF_only?), and Task 4's whole universe
# Task 4 already tested the nearest-TSS REST list (Fig. 6D, 2D of the paper), so that list is not run again
# usage: Rscript 09b_task5_go_enrichment.R <output dir> <Task 4 DE dir> <Task 4 links dir> <gene annotation dir>

library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
theme_set(theme_bw())
options(scipen = 999)   # write 100000, never 1e+05

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]
diff_dir <- args[2]
links_dir <- args[3]
annotation_dir <- args[4]
plots_dir <- file.path(out_dir, "plots")


# ================================ PARAMETERS ================================
# Task 4's values (08_task4_go_enrichment.R)
min_set_size <- 10     # a gene list with fewer genes is reported and not tested
min_term_size <- 10    # GO terms with fewer genes in the universe are not tested (clusterProfiler's default)
max_term_size <- 500   # and neither are terms with more (clusterProfiler's default)
# this task
groups <- c("REST_only", "CTCF_only", "neither")
alpha <- 0.05          # the dot plot shows the terms below this p.adjust
terms_shown <- 10      # the most significant terms of each list in the dot plot


# ================================ FUNCTIONS ================================
save_plot <- function(plot, name, width, height) {
    ggsave(file.path(plots_dir, paste0(name, ".pdf")), plot, width = width, height = height)
    ggsave(file.path(plots_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
}

write_tsv <- function(table, name) {
    write.table(table, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

# the Ensembl id without its version: ENSG00000189079.20 -> ENSG00000189079 (org.Hs.eg.db has no versions) (Task 4)
strip_version <- function(gene_ids) {
    return(sub("\\..*", "", gene_ids))
}

# GO biological process terms of one gene list against a universe. The table says which list and universe it is. Task 4's
# call: pvalueCutoff = 1 and qvalueCutoff = 1 keep every term in the table (clusterProfiler's defaults, 0.05 and 0.2, drop
# terms), and there is no simplify()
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
deseq <- read.delim(file.path(diff_dir, "deseq2_ko_vs_ntc.tsv"), quote = "")
links4 <- read.delim(file.path(links_dir, "region_gene_links.tsv"), quote = "")
gene_sets <- read.delim(file.path(out_dir, "gene_sets.tsv"))
task4_universe <- deseq$gene_id[deseq$in_universe]
# the genes linked to any PBAF_only region by the promoter rule, inside Task 4's universe
pbaf_linked <- unique(links4$gene_id[links4$set == "PBAF_only" & links4$rule == "promoter_1kb" & links4$gene_set == "protein_coding"])
pbaf_universe <- pbaf_linked[pbaf_linked %in% task4_universe]


# ================================ 2. GO ================================
universes <- list(promoter_linked = pbaf_universe, task4_universe = task4_universe)
summary_rows <- data.frame()
shown <- data.frame()
for (group in groups) {
    group_genes <- gene_sets$gene_id[gene_sets$source == "region_summit" & gene_sets$rule == "promoter_1kb" & gene_sets$set == group]
    for (universe in names(universes)) {
        # the genes of the group that are in the universe
        result <- run_go(group, group_genes[group_genes %in% universes[[universe]]], universe, universes[[universe]])
        write_tsv(result, paste0("go_", group, ".", universe, ".tsv"))
        n_terms <- ifelse("ID" %in% names(result), nrow(result), 0)
        n_below <- ifelse("ID" %in% names(result), sum(result$p.adjust < alpha), 0)
        summary_rows <- rbind(summary_rows, data.frame(group = group, universe = universe, genes_of_group = length(unique(group_genes)),
                                                       n_query = result$n_query[1], n_universe = result$n_universe[1],
                                                       terms_tested = n_terms, terms_below_0.05 = n_below,
                                                       best_term = ifelse(n_terms > 0, result$Description[which.min(result$p.adjust)], NA),
                                                       best_p_adjust = ifelse(n_terms > 0, min(result$p.adjust), NA)))
        if (n_below > 0) {
            significant <- result[result$p.adjust < alpha, ]
            significant <- significant[order(significant$p.adjust), ][1:min(terms_shown, nrow(significant)), ]
            shown <- rbind(shown, data.frame(group = group, universe = universe, Description = significant$Description,
                                             GeneRatio = significant$GeneRatio, Count = significant$Count, p.adjust = significant$p.adjust))
        }
    }
}
write_tsv(summary_rows, "go_summary.tsv")


# ================================ 3. PLOT ================================
# the terms with p.adjust < 0.05 (the 10 best of each list). Nothing is drawn when no list has a term
if (nrow(shown) > 0) {
    dir.create(plots_dir, showWarnings = FALSE)
    ratio <- strsplit(shown$GeneRatio, "/")
    shown$ratio <- sapply(ratio, function(r) as.numeric(r[1]) / as.numeric(r[2]))
    shown$panel <- factor(paste0(shown$group, ", ", shown$universe), levels = paste0(rep(groups, each = 2), ", ", names(universes)))
    # long term names are wrapped; the panels are stacked, each as tall as its number of terms, so that every panel has the
    # full width for its labels
    shown$label <- vapply(as.character(shown$Description), function(d) paste(strwrap(d, 38), collapse = "\n"), "")
    shown$label <- factor(shown$label, levels = unique(shown$label[order(shown$ratio)]))
    plot <- ggplot(shown, aes(x = ratio, y = label, size = Count, colour = p.adjust)) +
        geom_point() +
        facet_grid(panel ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(width = 16)) +
        labs(title = "NHEM: GO biological process of the genes of each group", x = "gene ratio", y = NULL,
             subtitle = "promoter rule; p.adjust < 0.05, best 10 per list") +
        theme(strip.text.y = element_text(angle = 0))
    save_plot(plot, "go_dotplot", 11, 1.5 + 0.45 * nrow(shown))
} else {
    cat("[task5_go_enrichment] no list has a term with p.adjust < 0.05: no dot plot\n")
}


# ================================ 4. CHECKS ================================
# the query of every list is inside its universe, and the main universe is inside Task 4's
if (!all(pbaf_universe %in% task4_universe)) {
    stop("the universe of the PBAF_only genes is not inside Task 4's universe")
}
if (any(summary_rows$n_query > summary_rows$n_universe)) {
    stop("a gene list is larger than its universe")
}
print(summary_rows, row.names = FALSE)
