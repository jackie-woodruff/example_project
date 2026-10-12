#!/usr/bin/env Rscript

# Tables and plots for 08_task4_link_regions_to_genes.sh, for one cell type: do the genes linked to a region class
# go up or down after ARID2 loss? Each plot is saved as a pdf and a png, for the nearest-TSS rule and the promoter rule.
#   1. Inputs: part A's results and the gene links of the bash script
#   2. Gene sets: the nearest TSS, and the promoter rule
#   3. How the nearest gene compares with Task 2's
#   4. Universes and expression bins
#   5. Expression-matched tests of every set (mean Wald statistic, median, DEG fractions), under every rule
#   6. The genes that carry the mean, and the claim for each set
#   7. Sets against each other, and against the comparison sets
#   8. Genes silent at baseline
#   9. Unmatched views: Fisher, Wilcoxon, fgsea
#   10. Plots
#   11. Checks
# usage: Rscript 08_task4_link_regions_to_genes.R <output dir> <part A dir> <Task 1 dir> <Task 2 dir>
#                <gene annotation dir> <cell type>

library(ggplot2)
library(fgsea)
theme_set(theme_bw())
options(scipen = 999)   # write 100000, never 1e+05

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]
diff_dir <- args[2]
task1_dir <- args[3]
task2_dir <- args[4]
annotation_dir <- args[5]
cell_type <- args[6]
tmp_dir <- file.path(out_dir, "tmp")
plots_dir <- file.path(out_dir, "plots")
cell_name <- gsub("_", " ", cell_type)   # "4L_melanoma" -> "4L melanoma"


# ================================ PARAMETERS ================================
n_bins <- 10            # expression bins: quantiles of log2(baseMean + 1) over the universe
n_relabel <- 10000      # relabellings of each set
seed <- 1               # set before every set of relabellings, so a test does not depend on the ones before it
min_set_size <- 10      # a set with fewer genes in the universe is reported and not tested
n_influence <- 10       # genes shown for each set as the ones that carry the mean
n_remove <- 5           # the mean is recomputed without this many of them
alpha <- 0.05           # a test is called at this padj
# one colour per class in every plot of every task. The two parts of PBAF_only are blue and light blue, comparison sets grey
set_colours <- c(PBAF_only = "#2a78d6", shared = "#eb6834", BAF_only = "#1baf7a", PBAF_repressed = "#2a78d6",
                 PBAF_active = "#86b6ef", PBAF_REST = "#86b6ef", open_sites = "#c3c2b7")
point_sets <- c("PBAF_only", "PBAF_repressed", "PBAF_active", "PBAF_REST", "shared", "BAF_only", "open_sites")


# ================================ FUNCTIONS ================================
save_plot <- function(plot, name, width, height) {
    ggsave(file.path(plots_dir, paste0(name, ".pdf")), plot, width = width, height = height)
    ggsave(file.path(plots_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
}

write_tsv <- function(table, name) {
    write.table(table, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

# the name of each gene, from its gene_id
gene_names <- function(gene_ids) {
    return(genes$gene_name[match(gene_ids, genes$gene_id)])
}

# the genes of the links whose point is one of ids
genes_of <- function(links, ids) {
    return(unique(links$gene_id[links$point_id %in% ids]))
}

# two-sided p of an observed value against relabelled values, measured from the centre of the relabelled values:
# (1 + the number at least as far from the centre as the observed value) / (the number of relabellings + 1)
two_sided_p <- function(observed, null) {
    centre <- mean(null)
    return((1 + sum(abs(null - centre) >= abs(observed - centre))) / (length(null) + 1))
}

# the universe table for one set of genes (keep: one TRUE or FALSE for each row of deseq), with the expression bins.
# The bins are the quantiles of log2(baseMean + 1). When low-count genes pile up on one value, two edges of the
# quantiles are equal and make a bin of no width: unique() merges that bin into its neighbour. Bins that only
# touch are not merged.
make_universe <- function(keep) {
    u <- deseq[keep, ]
    breaks <- unique(quantile(log2(u$baseMean + 1), probs = seq(0, 1, length.out = n_bins + 1)))
    u$bin <- as.integer(cut(log2(u$baseMean + 1), breaks = breaks, include.lowest = TRUE))
    # the statistics, one column each: the pooled and the two guides' Wald statistics, and 1 or 0 for an up or down gene
    u$deg_up <- as.numeric(u$deg_nofilter == "up")
    u$deg_down <- as.numeric(u$deg_nofilter == "down")
    return(u)
}
stat_columns <- c("stat", "wald_sg1", "wald_sg5", "deg_up", "deg_down")

# 10,000 relabellings of one set. Each relabelling draws, in every expression bin, as many genes of the universe as
# the set has in that bin. Returns the mean of each statistic and the median of the pooled Wald statistic.
relabel_set <- function(u, in_set) {
    stats <- as.matrix(u[, stat_columns])
    pools <- split(seq_len(nrow(u)), u$bin)
    in_bin <- table(factor(u$bin[in_set], levels = names(pools)))
    bins_used <- names(pools)[in_bin > 0]
    means <- matrix(NA, nrow = n_relabel, ncol = length(stat_columns), dimnames = list(NULL, stat_columns))
    medians <- numeric(n_relabel)
    set.seed(seed)
    for (i in 1:n_relabel) {
        picked <- unlist(lapply(bins_used, function(b) pools[[b]][sample.int(length(pools[[b]]), in_bin[[b]])]))
        means[i, ] <- colMeans(stats[picked, , drop = FALSE])
        medians[i] <- median(stats[picked, 1])
    }
    return(list(means = means, medians = medians))
}

# The mean of a statistic that a set of genes has on average, given only how many genes it has in each bin: the mean of
# the bin means. This is what the relabelled means centre on.
expected_mean <- function(u, genes_in_set, column) {
    bin_means <- tapply(u[[column]], u$bin, mean)
    return(mean(bin_means[as.character(u$bin[u$gene_id %in% genes_in_set])]))
}

# One set against its relabellings: a row for each of the pooled, sg1 and sg5 Wald statistics (with the median on the
# pooled row) and a row for the fraction of up and of down genes. Returns the rows and the relabelled means.
test_set <- function(u, set_genes, set_name, rule, universe_name) {
    in_set <- u$gene_id %in% set_genes
    n_set <- sum(in_set)
    main <- data.frame(rule = rule, universe = universe_name, set = set_name, contrast = c("pooled", "sg1", "sg5"),
                       n_set = n_set, mean_wald = NA, null_mean = NA, difference = NA, p = NA,
                       observed_median = NA, null_median = NA, median_difference = NA, median_p = NA)
    if (n_set < min_set_size) {
        return(list(main = main, deg = NULL, null = NULL))
    }
    null <- relabel_set(u, in_set)
    observed <- unname(colMeans(u[in_set, stat_columns]))
    null_means <- unname(colMeans(null$means))
    main$mean_wald <- observed[1:3]
    main$null_mean <- null_means[1:3]
    main$difference <- main$mean_wald - main$null_mean
    main$p <- sapply(1:3, function(j) two_sided_p(observed[j], null$means[, j]))
    # the median, from the same relabellings, on the pooled row only
    observed_median <- median(u$stat[in_set])
    main$observed_median[1] <- observed_median
    main$null_median[1] <- mean(null$medians)
    main$median_difference[1] <- observed_median - mean(null$medians)
    main$median_p[1] <- two_sided_p(observed_median, null$medians)
    # a gene that is up (down) in the set, as a fraction of the set
    deg <- data.frame(rule = rule, universe = universe_name, set = set_name, direction = c("up", "down"),
                      n_set = n_set, n_deg = c(sum(u$deg_up[in_set]), sum(u$deg_down[in_set])),
                      fraction = observed[4:5], null_fraction = null_means[4:5],
                      p = c(two_sided_p(observed[4], null$means[, 4]), two_sided_p(observed[5], null$means[, 5])))
    return(list(main = main, deg = deg, null = null))
}

# Two groups of genes against each other. The genes in both are dropped. The labels A and B are then shuffled among
# the genes that are left, within each expression bin, keeping the number of A genes in each bin. The statistics are
# the differences of the means (pooled Wald, fraction up, fraction down).
test_pair <- function(u, genes_a, genes_b, label, assignment, family) {
    in_a <- u$gene_id %in% genes_a
    in_b <- u$gene_id %in% genes_b
    keep <- (in_a | in_b) & !(in_a & in_b)
    row <- data.frame(comparison = label, assignment = assignment, family = family,
                      genes_a = length(genes_a), genes_b = length(genes_b),
                      genes_in_both = length(intersect(genes_a, genes_b)))
    sub <- u[keep, ]
    is_a <- in_a[keep]
    row$n_a <- sum(is_a)
    row$n_b <- sum(!is_a)
    columns <- c("stat", "deg_up", "deg_down")
    if (row$n_a < min_set_size || row$n_b < min_set_size) {
        return(row)
    }
    stats <- as.matrix(sub[, columns])
    observed <- colMeans(stats[is_a, , drop = FALSE]) - colMeans(stats[!is_a, , drop = FALSE])
    pools <- split(seq_len(nrow(sub)), sub$bin)
    a_in_bin <- table(factor(sub$bin[is_a], levels = names(pools)))
    bins_used <- names(pools)[a_in_bin > 0]
    totals <- colSums(stats)
    differences <- matrix(NA, nrow = n_relabel, ncol = length(columns))
    set.seed(seed)
    for (i in 1:n_relabel) {
        picked <- unlist(lapply(bins_used, function(b) pools[[b]][sample.int(length(pools[[b]]), a_in_bin[[b]])]))
        sums_a <- colSums(stats[picked, , drop = FALSE])
        differences[i, ] <- sums_a / row$n_a - (totals - sums_a) / row$n_b
    }
    row$mean_wald_a <- mean(sub$stat[is_a])
    row$mean_wald_b <- mean(sub$stat[!is_a])
    row$difference_wald <- observed[1]
    row$null_difference_wald <- mean(differences[, 1])
    row$p_wald <- two_sided_p(observed[1], differences[, 1])
    row$fraction_up_a <- mean(sub$deg_up[is_a])
    row$fraction_up_b <- mean(sub$deg_up[!is_a])
    row$p_up <- two_sided_p(observed[2], differences[, 2])
    row$fraction_down_a <- mean(sub$deg_down[is_a])
    row$fraction_down_b <- mean(sub$deg_down[!is_a])
    row$p_down <- two_sided_p(observed[3], differences[, 3])
    return(row)
}

# Fisher's exact test of a set against the rest of a group of genes: in_set and event are TRUE or FALSE for each gene
fisher_row <- function(in_set, event) {
    table_2x2 <- table(factor(in_set, levels = c(TRUE, FALSE)), factor(event, levels = c(TRUE, FALSE)))
    test <- fisher.test(table_2x2)
    return(data.frame(n_set = sum(in_set), n_event_in_set = sum(in_set & event), n_event_outside = sum(!in_set & event),
                      odds_ratio = unname(test$estimate), ci_low = test$conf.int[1], ci_high = test$conf.int[2],
                      p = test$p.value))
}


# ================================ 1. INPUTS ================================
genes <- read.delim(file.path(annotation_dir, "genes.tsv"))
deseq <- read.delim(file.path(diff_dir, "deseq2_ko_vs_ntc.tsv"), quote = "")
sg1 <- read.delim(file.path(diff_dir, "deseq2_sg1_vs_ntc.tsv"), quote = "")
sg5 <- read.delim(file.path(diff_dir, "deseq2_sg5_vs_ntc.tsv"), quote = "")
regions <- read.delim(file.path(task1_dir, "regions.tsv"))
annotation <- read.delim(file.path(task2_dir, "region_annotation.tsv"), quote = "")
parameters <- read.delim(file.path(out_dir, "parameters.tsv"))
promoter_window <- as.numeric(parameters$value[parameters$parameter == "promoter_window_bp"])

# the Wald statistic of each guide against the control, next to the pooled one
deseq$wald_sg1 <- sg1$stat[match(deseq$gene_id, sg1$gene_id)]
deseq$wald_sg5 <- sg5$stat[match(deseq$gene_id, sg5$gene_id)]
# the pooled Wald statistic is called stat in the tables; a gene in the universe has all three
if (any(deseq$in_universe & (is.na(deseq$wald_sg1) | is.na(deseq$wald_sg5)))) {
    stop("a gene in the universe has no Wald statistic for a guide")
}

# the links of the bash script. A closest row: the point (BED6), the TSS (BED6) and the distance
closest_names <- c("chrom", "start", "end", "point_id", "score", "strand", "tss_chrom", "tss_start", "tss_end",
                   "gene_id", "tss_score", "tss_strand", "distance")
read_closest <- function(name) {
    table <- read.delim(file.path(tmp_dir, name), header = FALSE, col.names = closest_names)
    return(table[, c("point_id", "gene_id", "distance")])
}
links_main <- read_closest("closest.protein_coding.tsv")
if (any(links_main$gene_id == ".")) {
    stop("a point has no TSS on its chromosome")
}
# the promoter rule: bedtools window gives the point (BED6) and the TSS (BED6); the distance is the difference of the two positions
window_table <- read.delim(file.path(tmp_dir, "window.promoter.tsv"), header = FALSE,
                           col.names = closest_names[1:12])
links_promoter <- data.frame(point_id = window_table$point_id, gene_id = window_table$gene_id,
                             distance = abs(window_table$start - window_table$tss_start))


# ================================ 2. GENE SETS ================================
# the ids of the points of each set: region_ids for the sets of regions, CTRL_ ids for the open sites
open_site_ids <- read.delim(file.path(tmp_dir, "open_sites.bed"), header = FALSE)$V4
point_ids <- list(
    PBAF_only = regions$region_id[regions$class == "PBAF_only"],
    shared = regions$region_id[regions$class == "shared"],
    BAF_only = regions$region_id[regions$class == "BAF_only"],
    PBAF_repressed = annotation$region_id[annotation$subset == "PBAF_repressed"],
    PBAF_active = annotation$region_id[annotation$subset == "PBAF_active"],
    # PBAF_only regions whose peak overlaps a REST peak (Task 2's REST_peak column)
    PBAF_REST = annotation$region_id[annotation$class == "PBAF_only" & annotation$REST_peak],
    open_sites = open_site_ids)

# the genes of every point set under each rule
rules <- list(nearest_tss = links_main, promoter_1kb = links_promoter)
gene_sets <- list()
for (rule in names(rules)) {
    gene_sets[[rule]] <- lapply(point_ids, function(ids) genes_of(rules[[rule]], ids))
}

# region_gene_links.tsv: one row per point, set, rule and linked gene (ties kept). A region is in every set it belongs to.
links_rows <- data.frame()
link_sources <- list(list(rule = "nearest_tss", gene_set = "protein_coding", links = links_main),
                     list(rule = "promoter_1kb", gene_set = "protein_coding", links = links_promoter))
for (link_source in link_sources) {
    for (set in point_sets) {
        rows <- link_source$links[link_source$links$point_id %in% point_ids[[set]], ]
        links_rows <- rbind(links_rows, data.frame(id = rows$point_id, set = set, rule = link_source$rule,
                                                   gene_set = link_source$gene_set, gene_id = rows$gene_id,
                                                   gene_name = gene_names(rows$gene_id), distance = rows$distance))
    }
}
write_tsv(links_rows, "region_gene_links.tsv")


# ================================ 3. THE NEAREST GENE AGAINST TASK 2'S ================================
# Task 2's nearest_gene_id is ChIPseeker's: the nearest transcript TSS of any gene type, measured from the peak interval.
# The main rule here is the nearest protein-coding transcript TSS from the summit. A region differs when its
# Task 2 gene is none of its nearest genes (ties kept).
class_regions <- annotation[annotation$class %in% c("PBAF_only", "shared", "BAF_only"), ]
region_key <- paste(class_regions$region_id, class_regions$nearest_gene_id)
class_regions$differs <- !(region_key %in% paste(links_main$point_id, links_main$gene_id))
task2_type <- genes$gene_type[match(class_regions$nearest_gene_id, genes$gene_id)]
class_regions$cause <- "same"
class_regions$cause[class_regions$differs & task2_type != "protein_coding"] <- "task2_gene_not_protein_coding"
class_regions$cause[class_regions$differs & task2_type == "protein_coding"] <- "summit_vs_peak_interval"
# ChIPseeker's feature, without its detail: "Intron (ENST..., intron 2 of 5)" becomes "Intron"
class_regions$feature <- sub(" \\(.*", "", class_regions$annotation)
compare_task2 <- function(rows, label_class, label_feature) {
    data.frame(class = label_class, feature = label_feature, regions = nrow(rows), differs = sum(rows$differs),
               fraction_differs = round(mean(rows$differs), 4),
               task2_gene_not_protein_coding = sum(rows$cause == "task2_gene_not_protein_coding"),
               summit_vs_peak_interval = sum(rows$cause == "summit_vs_peak_interval"))
}
nearest_vs_task2 <- data.frame()
for (class in c("PBAF_only", "shared", "BAF_only")) {
    in_class <- class_regions[class_regions$class == class, ]
    nearest_vs_task2 <- rbind(nearest_vs_task2, compare_task2(in_class, class, "all"))
    for (feature in sort(unique(in_class$feature))) {
        nearest_vs_task2 <- rbind(nearest_vs_task2, compare_task2(in_class[in_class$feature == feature, ], class, feature))
    }
}
write_tsv(nearest_vs_task2, "nearest_gene_vs_task2.tsv")


# ================================ 4. UNIVERSES AND SETS' SIZES ================================
# the main universe is part A's: protein-coding, passing the paper's filter, with a Wald statistic. The others are the
# sensitivity runs: genes with a padj under DESeq2's default independent filtering, expressed genes only,
# and without the Cook's outliers.
universes <- list(
    main = make_universe(deseq$in_universe),
    padj_not_NA = make_universe(deseq$in_universe & !is.na(deseq$padj)),
    expressed_only = make_universe(deseq$in_universe & deseq$baseline == "expressed"),
    without_cooks = make_universe(deseq$in_universe & deseq$na_reason != "cooks"))
u_main <- universes$main

# set_sizes.tsv: each set under each rule, before and after the cut to the main universe, and what the cut removes
size_row <- function(rule, set, set_genes) {
    in_universe <- set_genes %in% u_main$gene_id
    protein_coding <- set_genes[set_genes %in% genes$gene_id[genes$gene_type == "protein_coding"]]
    data.frame(rule = rule, set = set, genes = length(set_genes), genes_in_universe = sum(in_universe),
               removed_by_count_filter = sum(!(protein_coding %in% deseq$gene_id[deseq$pass_filter])),
               cooks_outliers_in_set = sum(set_genes %in% deseq$gene_id[deseq$na_reason == "cooks"]))
}
set_sizes <- data.frame()
for (rule in names(gene_sets)) {
    for (set in names(gene_sets[[rule]])) {
        set_sizes <- rbind(set_sizes, size_row(rule, set, gene_sets[[rule]][[set]]))
    }
}
write_tsv(set_sizes, "set_sizes.tsv")

# set_overlaps.tsv: the genes two sets share, for every pair of sets of a rule, before and after the cut
overlaps <- data.frame()
for (rule in names(gene_sets)) {
    names_in_rule <- names(gene_sets[[rule]])
    for (i in seq_along(names_in_rule)) {
        for (j in seq_along(names_in_rule)) {
            if (i < j) {
                a <- gene_sets[[rule]][[names_in_rule[i]]]
                b <- gene_sets[[rule]][[names_in_rule[j]]]
                shared_genes <- intersect(a, b)
                overlaps <- rbind(overlaps, data.frame(rule = rule, set_a = names_in_rule[i], set_b = names_in_rule[j],
                                                       genes_a = length(a), genes_b = length(b), shared = length(shared_genes),
                                                       shared_in_universe = sum(shared_genes %in% u_main$gene_id)))
            }
        }
    }
}
write_tsv(overlaps, "set_overlaps.tsv")


# ================================ 5. EXPRESSION-MATCHED TESTS OF EVERY SET ================================
# The main test: the mean Wald statistic of a set's genes against 10,000 relabellings within the expression bins.
# The grid: both rules on the main universe, and the nearest-TSS rule on each of the other universes.
grid <- list(
    list(rule = "nearest_tss", universe = "main"),
    list(rule = "promoter_1kb", universe = "main"),
    list(rule = "nearest_tss", universe = "padj_not_NA"),
    list(rule = "nearest_tss", universe = "expressed_only"),
    list(rule = "nearest_tss", universe = "without_cooks"))
main_rows <- data.frame()
deg_rows <- data.frame()
null_store <- list()    # the relabelled means of the two plotted rules, on the main universe
plot_rules <- c("nearest_tss", "promoter_1kb")
for (run in grid) {
    u <- universes[[run$universe]]
    for (set in point_sets) {
        result <- test_set(u, gene_sets[[run$rule]][[set]], set, run$rule, run$universe)
        main_rows <- rbind(main_rows, result$main)
        deg_rows <- rbind(deg_rows, result$deg)
        if (run$universe == "main" && run$rule %in% plot_rules && !is.null(result$null)) {
            null_store[[run$rule]][[set]] <- result$null
        }
    }
    cat("[task4] tests done:", run$rule, run$universe, "\n")
}

# Benjamini-Hochberg within a family of tests: a family is one rule on one universe and one contrast (the sets are
# the tests), so the three contrasts, the rules and the universes are each adjusted on their own. The sets overlap, so
# BH is approximate.
main_rows$padj <- ave(main_rows$p, main_rows$rule, main_rows$universe, main_rows$contrast, FUN = function(p) p.adjust(p, method = "BH"))
main_rows$median_padj <- ave(main_rows$median_p, main_rows$rule, main_rows$universe, FUN = function(p) p.adjust(p, method = "BH"))
# the pooled difference has the same sign as each guide's difference
row_key <- paste(main_rows$rule, main_rows$universe, main_rows$set)
difference_of <- function(contrast) {
    return(main_rows$difference[match(paste(row_key, contrast), paste(row_key, main_rows$contrast))])
}
main_rows$same_sign_guides <- NA
is_pooled <- main_rows$contrast == "pooled"
main_rows$same_sign_guides[is_pooled] <- sign(main_rows$difference[is_pooled]) == sign(difference_of("sg1")[is_pooled]) &
    sign(main_rows$difference[is_pooled]) == sign(difference_of("sg5")[is_pooled])
# the DEG fractions: up and down are in one family
deg_rows$padj <- ave(deg_rows$p, deg_rows$rule, deg_rows$universe, FUN = function(p) p.adjust(p, method = "BH"))


# ================================ 6. THE GENES THAT CARRY THE MEAN, AND THE CLAIM ================================
# For each set under the main rule: its genes ranked by the pooled Wald statistic in the direction of the set's
# difference, the top 10, and the difference again without the top 5. It is a sign check and has no p-value: removing
# the strongest genes always pulls the mean toward zero. The null of the shorter set is the mean of the bin means.
influence <- data.frame()
for (set in point_sets) {
        pooled <- main_rows[main_rows$rule == "nearest_tss" & main_rows$universe == "main" & main_rows$set == set &
                            main_rows$contrast == "pooled", ]
        if (is.na(pooled$difference)) {
            next
        }
        direction <- sign(pooled$difference)
        members <- u_main[u_main$gene_id %in% gene_sets[["nearest_tss"]][[set]], ]
        ranked <- members[order(-direction * members$stat), ]
        remaining <- ranked$gene_id[(n_remove + 1):nrow(ranked)]
        difference_without_top <- mean(u_main$stat[u_main$gene_id %in% remaining]) - expected_mean(u_main, remaining, "stat")
        top <- ranked[1:n_influence, ]
        influence <- rbind(influence, data.frame(rule = "nearest_tss", set = set, rank = 1:n_influence, gene_id = top$gene_id,
                                                 gene_name = top$gene_name, wald = round(top$stat, 3),
                                                 difference_full_set = pooled$difference,
                                                 difference_without_top5 = difference_without_top,
                                                 sign_holds = sign(difference_without_top) == direction))
}
write_tsv(influence, "de_influence.tsv")

# The claim. A set is called up or down only when the main test has padj < 0.05 and the difference of each guide and of
# the set without its top 5 genes all have the sign of the pooled difference. The rerun without Cook's outliers and the
# median are reported beside it and do not have to pass.
claims <- data.frame()
for (set in point_sets) {
        pick <- function(universe, contrast) {
            main_rows[main_rows$rule == "nearest_tss" & main_rows$universe == universe & main_rows$set == set &
                      main_rows$contrast == contrast, ]
        }
        pooled <- pick("main", "pooled")
        if (is.na(pooled$difference)) {
            claims <- rbind(claims, data.frame(rule = "nearest_tss", set = set, n_set = pooled$n_set, difference_pooled = NA,
                                               padj_pooled = NA, difference_sg1 = NA, difference_sg5 = NA,
                                               difference_without_top5 = NA, claim = "not tested (fewer than 10 genes)",
                                               cooks_rerun_difference = NA, cooks_rerun_padj = NA, median_difference = NA,
                                               median_padj = NA, mean_moves_median_does_not = NA))
            next
        }
        top_row <- influence[influence$rule == "nearest_tss" & influence$set == set, ][1, ]
        direction <- sign(pooled$difference)
        passes <- pooled$padj < alpha && isTRUE(pooled$same_sign_guides) && isTRUE(top_row$sign_holds)
        claim <- "none"
        if (passes) {
            claim <- ifelse(direction > 0, "up", "down")
        }
        cooks <- pick("without_cooks", "pooled")
        claims <- rbind(claims, data.frame(rule = "nearest_tss", set = set, n_set = pooled$n_set,
                                           difference_pooled = pooled$difference, padj_pooled = pooled$padj,
                                           difference_sg1 = pick("main", "sg1")$difference,
                                           difference_sg5 = pick("main", "sg5")$difference,
                                           difference_without_top5 = top_row$difference_without_top5,
                                           claim = claim,
                                           cooks_rerun_difference = if (nrow(cooks) == 1) cooks$difference else NA,
                                           cooks_rerun_padj = if (nrow(cooks) == 1) cooks$padj else NA,
                                           median_difference = pooled$median_difference, median_padj = pooled$median_padj,
                                           mean_moves_median_does_not = pooled$padj < alpha && pooled$median_padj >= alpha))
}
main_rows$claim <- NA
for (i in seq_len(nrow(claims))) {
    main_rows$claim[main_rows$rule == claims$rule[i] & main_rows$universe == "main" & main_rows$set == claims$set[i] &
                    main_rows$contrast == "pooled"] <- claims$claim[i]
}
write_tsv(claims, "claims.tsv")
write_tsv(main_rows, "de_enrichment_main.tsv")


# ================================ 7. SETS AGAINST EACH OTHER AND AGAINST THE COMPARISON SETS ================================
# The classes against each other, and each of the three classes against the open sites.
nearest <- gene_sets$nearest_tss
pairs <- list(
    list("PBAF_only vs BAF_only", nearest$PBAF_only, nearest$BAF_only, "nearest_tss", "class_pairs"),
    list("PBAF_only vs shared", nearest$PBAF_only, nearest$shared, "nearest_tss", "class_pairs"),
    list("shared vs BAF_only", nearest$shared, nearest$BAF_only, "nearest_tss", "class_pairs"),
    list("PBAF_only vs open_sites", nearest$PBAF_only, nearest$open_sites, "nearest_tss", "comparison_sets"),
    list("shared vs open_sites", nearest$shared, nearest$open_sites, "nearest_tss", "comparison_sets"),
    list("BAF_only vs open_sites", nearest$BAF_only, nearest$open_sites, "nearest_tss", "comparison_sets"))
class_vs_class <- data.frame()
for (pair in pairs) {
    class_vs_class <- rbind(class_vs_class, test_pair(u_main, pair[[2]], pair[[3]], pair[[1]], pair[[4]], pair[[5]]))
}
for (column in c("p_wald", "p_up", "p_down")) {
    class_vs_class[[sub("^p_", "padj_", column)]] <- ave(class_vs_class[[column]], class_vs_class$family,
                                                         FUN = function(p) p.adjust(p, method = "BH"))
}
write_tsv(class_vs_class, "class_vs_class.tsv")


# ================================ 8. GENES SILENT AT BASELINE ================================
# The main test keeps the silent genes. Here: how many of each set are silent and switch on, and a Fisher test of
# switched-on among the silent genes, with no expression bins (for a gene silent in both controls baseMean is mostly
# the KO expression, which is the switched-on call).
silent <- u_main$baseline == "silent"
silent_rows <- data.frame()
for (set in point_sets) {
        in_set <- u_main$gene_id %in% gene_sets[["nearest_tss"]][[set]]
        row <- data.frame(test = "set_vs_other_silent_genes", set = set, comparison = NA, rule = "nearest_tss",
                          n_in_universe = sum(in_set), n_silent = sum(in_set & silent),
                          fraction_silent = sum(in_set & silent) / sum(in_set),
                          n_switched_on = sum(in_set & u_main$switched_on),
                          fraction_of_silent_switched_on = sum(in_set & u_main$switched_on) / sum(in_set & silent),
                          n_silent_padj_na_independent_filtering = sum(in_set & silent & u_main$na_reason == "independent_filtering"),
                          n_silent_cooks = sum(in_set & silent & u_main$na_reason == "cooks"), n_silent_comparison = NA)
        if (sum(in_set) >= min_set_size && sum(in_set & silent) > 0) {
            fisher <- fisher_row(in_set[silent], u_main$switched_on[silent])
            row <- cbind(row, fisher[, c("odds_ratio", "ci_low", "ci_high", "p")])
        } else {
            row <- cbind(row, data.frame(odds_ratio = NA, ci_low = NA, ci_high = NA, p = NA))
        }
        silent_rows <- rbind(silent_rows, row)
}
# a set against its comparison set, among the silent genes, after dropping the genes in both
silent_pairs <- list(
    list("PBAF_only", "open_sites", nearest$PBAF_only, nearest$open_sites),
    list("shared", "open_sites", nearest$shared, nearest$open_sites),
    list("BAF_only", "open_sites", nearest$BAF_only, nearest$open_sites))
for (pair in silent_pairs) {
    in_a <- u_main$gene_id %in% pair[[3]]
    in_b <- u_main$gene_id %in% pair[[4]]
    only_a <- in_a & !in_b
    only_b <- in_b & !in_a
    row <- data.frame(test = "set_vs_comparison_silent_genes", set = pair[[1]], comparison = pair[[2]], rule = NA,
                      n_in_universe = sum(only_a), n_silent = sum(only_a & silent),
                      fraction_silent = sum(only_a & silent) / sum(only_a),
                      n_switched_on = sum(only_a & u_main$switched_on),
                      fraction_of_silent_switched_on = sum(only_a & u_main$switched_on) / sum(only_a & silent),
                      n_silent_padj_na_independent_filtering = sum(only_a & silent & u_main$na_reason == "independent_filtering"),
                      n_silent_cooks = sum(only_a & silent & u_main$na_reason == "cooks"),
                      n_silent_comparison = sum(only_b & silent))
    # the Fisher test is among the silent genes of one side or the other
    keep <- silent & (only_a | only_b)
    if (sum(only_a & silent) >= min_set_size && sum(only_b & silent) >= min_set_size) {
        fisher <- fisher_row(only_a[keep], u_main$switched_on[keep])
        row <- cbind(row, fisher[, c("odds_ratio", "ci_low", "ci_high", "p")])
    } else {
        row <- cbind(row, data.frame(odds_ratio = NA, ci_low = NA, ci_high = NA, p = NA))
    }
    silent_rows <- rbind(silent_rows, row)
}
silent_rows$padj <- ave(silent_rows$p, silent_rows$test, FUN = function(p) p.adjust(p, method = "BH"))
write_tsv(silent_rows, "silent_genes.tsv")


# ================================ 9. UNMATCHED VIEWS: FISHER, WILCOXON AND FGSEA ================================
# Not matched on expression, so they are not used on their own: a set against the rest of the universe.
fisher_rows <- data.frame()
for (set in point_sets) {
        in_set <- u_main$gene_id %in% gene_sets[["nearest_tss"]][[set]]
        if (sum(in_set) < min_set_size) {
            next
        }
        # DEG calls without independent filtering, and any gene with padj < 0.05 whatever its fold change
        padj_up <- !is.na(u_main$padj_nofilter) & u_main$padj_nofilter < alpha & u_main$log2FoldChange > 0
        padj_down <- !is.na(u_main$padj_nofilter) & u_main$padj_nofilter < alpha & u_main$log2FoldChange < 0
        events <- list(list("deg_nofilter", "up", u_main$deg_up == 1), list("deg_nofilter", "down", u_main$deg_down == 1),
                       list("padj_0.05", "up", padj_up), list("padj_0.05", "down", padj_down))
        for (event in events) {
            fisher <- fisher_row(in_set, event[[3]])
            fisher_rows <- rbind(fisher_rows, cbind(data.frame(rule = "nearest_tss", set = set, test = "fisher", threshold = event[[1]],
                                                               direction = event[[2]]), fisher,
                                                    data.frame(median_wald_set = NA, median_wald_rest = NA)))
        }
        wilcoxon <- wilcox.test(u_main$stat[in_set], u_main$stat[!in_set])
        fisher_rows <- rbind(fisher_rows, data.frame(rule = "nearest_tss", set = set, test = "wilcoxon", threshold = NA, direction = NA,
                                                     n_set = sum(in_set), n_event_in_set = NA, n_event_outside = NA,
                                                     odds_ratio = NA, ci_low = NA, ci_high = NA, p = wilcoxon$p.value,
                                                     median_wald_set = median(u_main$stat[in_set]),
                                                     median_wald_rest = median(u_main$stat[!in_set])))
}
fisher_rows$padj <- ave(fisher_rows$p, fisher_rows$rule, fisher_rows$test, fisher_rows$threshold, fisher_rows$direction,
                        FUN = function(p) p.adjust(p, method = "BH"))
write_tsv(fisher_rows, "de_enrichment_fisher.tsv")

# Direction among the DEGs: of the genes called up or down (deg_nofilter), the fraction that are up, the set against the
# other DEGs of the universe. Both counts are in the table.
direction_rows <- data.frame()
is_deg <- u_main$deg_up == 1 | u_main$deg_down == 1
for (set in point_sets) {
        in_set <- u_main$gene_id %in% gene_sets[["nearest_tss"]][[set]]
        if (sum(in_set) < min_set_size) {
            next
        }
        fisher <- fisher_row(in_set[is_deg], u_main$deg_up[is_deg] == 1)
        direction_rows <- rbind(direction_rows, data.frame(rule = "nearest_tss", universe = "main", set = set,
                                                           test = "fisher_direction_among_degs",
                                                           n_set = sum(in_set), n_deg_in_set = sum(in_set & is_deg),
                                                           up_in_set = sum(in_set & u_main$deg_up == 1),
                                                           down_in_set = sum(in_set & u_main$deg_down == 1),
                                                           up_outside = sum(!in_set & u_main$deg_up == 1),
                                                           down_outside = sum(!in_set & u_main$deg_down == 1),
                                                           odds_ratio = fisher$odds_ratio, p = fisher$p))
}
direction_rows$padj <- ave(direction_rows$p, direction_rows$rule, FUN = function(p) p.adjust(p, method = "BH"))
deg_rows$test <- "matched_fraction"
# one table: the matched fractions and the direction tests have different columns, the missing ones are empty
for (column in setdiff(names(direction_rows), names(deg_rows))) deg_rows[[column]] <- NA
for (column in setdiff(names(deg_rows), names(direction_rows))) direction_rows[[column]] <- NA
write_tsv(rbind(deg_rows, direction_rows[, names(deg_rows)]), "de_enrichment_deg.tsv")

# fgsea on the pooled Wald statistic of the universe, minimum size 10
stats_by_gene <- setNames(u_main$stat, u_main$gene_id)
pathways <- list()
for (set in point_sets) pathways[[set]] <- intersect(nearest[[set]], u_main$gene_id)
set.seed(seed)
fgsea_result <- fgsea(pathways = pathways, stats = stats_by_gene, minSize = min_set_size, maxSize = length(stats_by_gene))
fgsea_table <- data.frame(rule = "nearest_tss", set = fgsea_result$pathway,
                          size = fgsea_result$size, ES = fgsea_result$ES, NES = fgsea_result$NES, p = fgsea_result$pval,
                          padj = fgsea_result$padj,
                          leading_edge = sapply(fgsea_result$leadingEdge, function(g) paste(gene_names(g), collapse = ";")))
write_tsv(fgsea_table, "de_enrichment_fgsea.tsv")


# ================================ 10. PLOTS ================================
# The same four figures for the nearest-TSS rule and the promoter rule (TSS within 1 kb). A class has the same
# colour in every plot. The file name ends with the rule.
dir.create(plots_dir, showWarnings = FALSE)
rule_label <- c(nearest_tss = "nearest transcript TSS", promoter_1kb = "promoter, TSS within 1 kb")
for (rule in plot_rules) {
    tested_sets <- point_sets[point_sets %in% names(null_store[[rule]])]

    # each set's mean Wald statistic (pooled and for each guide) against the distribution of its relabelled means
    null_long <- data.frame()
    observed_long <- data.frame()
    for (set in tested_sets) {
        for (contrast in c("pooled", "sg1", "sg5")) {
            column <- c(pooled = 1, sg1 = 2, sg5 = 3)[[contrast]]
            # 500 of the 10,000 relabelled means are enough to draw their distribution
            null_long <- rbind(null_long, data.frame(set = set, contrast = contrast, value = null_store[[rule]][[set]]$means[1:500, column]))
            row <- main_rows[main_rows$rule == rule & main_rows$universe == "main" & main_rows$set == set & main_rows$contrast == contrast, ]
            observed_long <- rbind(observed_long, data.frame(set = set, contrast = contrast, value = row$mean_wald))
        }
    }
    null_long$set <- factor(null_long$set, levels = rev(tested_sets))
    observed_long$set <- factor(observed_long$set, levels = rev(tested_sets))
    null_plot <- ggplot() +
        geom_violin(data = null_long, aes(value, set), fill = "grey85", colour = "grey60", scale = "width", orientation = "y") +
        geom_point(data = observed_long, aes(value, set, fill = set), shape = 21, size = 3) +
        scale_fill_manual(values = set_colours, guide = "none") +
        facet_wrap(~ contrast, nrow = 1) +
        labs(x = "mean Wald statistic (KO / control)", y = NULL,
             title = paste0(cell_name, ": mean Wald statistic of each set"),
             subtitle = paste0(rule_label[rule], ". Dot: the set; grey: its 10,000 relabellings within expression bins (500 drawn)"))
    save_plot(null_plot, paste0("mean_wald_vs_relabelled.", rule), 11, 5)

    # the median, from the same relabellings
    median_long <- data.frame()
    median_observed <- data.frame()
    for (set in tested_sets) {
        median_long <- rbind(median_long, data.frame(set = set, value = null_store[[rule]][[set]]$medians[1:500]))
        row <- main_rows[main_rows$rule == rule & main_rows$universe == "main" & main_rows$set == set & main_rows$contrast == "pooled", ]
        median_observed <- rbind(median_observed, data.frame(set = set, value = row$observed_median))
    }
    median_long$set <- factor(median_long$set, levels = rev(tested_sets))
    median_observed$set <- factor(median_observed$set, levels = rev(tested_sets))
    median_plot <- ggplot() +
        geom_violin(data = median_long, aes(value, set), fill = "grey85", colour = "grey60", scale = "width", orientation = "y") +
        geom_point(data = median_observed, aes(value, set, fill = set), shape = 21, size = 3) +
        scale_fill_manual(values = set_colours, guide = "none") +
        labs(x = "median Wald statistic (KO / control)", y = NULL, title = paste0(cell_name, ": median Wald statistic"),
             subtitle = paste0(rule_label[rule], ". Dot: the set; grey: the same relabellings as the mean"))
    save_plot(median_plot, paste0("median_wald_vs_relabelled.", rule), 6.5, 5)

    # the median Wald statistic of each set against read count. Both lines use the median of one expression
    # bin, drawn at the median read count of all genes in that bin. A bin with fewer than 10 genes of the
    # set is left out: its median would be one or a few genes.
    line_rows <- data.frame()
    for (set in tested_sets) {
        in_set <- u_main$gene_id %in% gene_sets[[rule]][[set]]
        for (bin in sort(unique(u_main$bin))) {
            in_bin <- u_main$bin == bin
            reads <- median(u_main$baseMean[in_bin])
            line_rows <- rbind(line_rows, data.frame(set = set, group = "universe", reads = reads,
                                                     wald = median(u_main$stat[in_bin])))
            if (sum(in_bin & in_set) >= min_set_size) {
                line_rows <- rbind(line_rows, data.frame(set = set, group = "set", reads = reads,
                                                         wald = median(u_main$stat[in_bin & in_set])))
            }
        }
    }
    line_rows$set <- factor(line_rows$set, levels = tested_sets)
    line_rows$group <- factor(line_rows$group, levels = c("universe", "set"))
    line_rows$series <- interaction(line_rows$group, line_rows$set)
    line_colours <- c(setNames(rep("grey60", length(point_sets)), paste0("universe.", point_sets)),
                      setNames(set_colours[point_sets], paste0("set.", point_sets)))
    reads_plot <- ggplot(line_rows, aes(reads, wald, colour = series, group = series)) +
        geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
        geom_line(linewidth = 0.6) +
        geom_point(size = 1.6) +
        scale_x_log10(breaks = c(10, 100, 1000)) +
        scale_colour_manual(values = line_colours, guide = "none") +
        facet_wrap(~ set, ncol = 2) +
        labs(x = "Reads per gene", y = "Median Wald statistic (KO / control)",
             title = paste0(cell_name, ": median Wald statistic by read count"),
             subtitle = paste0(rule_label[rule], ". Grey: all genes; colour: the set. A bin with fewer than ",
                               min_set_size, " genes of the set is left out."))
    save_plot(reads_plot, paste0("median_wald_by_reads.", rule), 9, 11)

    # the fraction of each set that is up or down, with the fraction the relabellings give
    deg_plot_rows <- deg_rows[deg_rows$rule == rule & deg_rows$universe == "main" & deg_rows$test == "matched_fraction", ]
    deg_plot_rows$set <- factor(deg_plot_rows$set, levels = rev(tested_sets))
    deg_plot_rows$label <- paste0(deg_plot_rows$n_deg, " of ", deg_plot_rows$n_set)
    deg_plot <- ggplot(deg_plot_rows, aes(fraction, set, fill = set)) +
        geom_col() +
        geom_point(aes(null_fraction, set), shape = 124, size = 4) +
        geom_text(aes(label = label), hjust = -0.1, size = 3) +
        scale_fill_manual(values = set_colours, guide = "none") +
        scale_x_continuous(expand = expansion(mult = c(0, 0.3))) +
        facet_wrap(~ direction, nrow = 1) +
        theme(panel.spacing.x = unit(1, "cm")) +
        labs(x = "fraction of the set's genes called up or down (no independent filtering)", y = NULL,
             title = paste0(cell_name, ": DEGs in each set"),
             subtitle = paste0(rule_label[rule], ". Bar: the set; tick: the mean of its relabellings"))
    save_plot(deg_plot, paste0("deg_fractions.", rule), 10, 5)
}


# ================================ 11. CHECKS ================================
# every region of every class is linked under the main rule (ties add rows, so a region can have several)
class_ids <- regions$region_id
if (!all(class_ids %in% links_main$point_id)) {
    stop("a region has no gene under the main rule")
}
if (!all(links_main$gene_id %in% genes$gene_id[genes$gene_type == "protein_coding"])) {
    stop("a linked gene of the main rule is not protein-coding")
}
if (nrow(u_main) != sum(deseq$in_universe)) {
    stop("the universe is not part A's")
}
# every set is tested, or has fewer than 10 genes in the universe
tested <- main_rows[main_rows$universe == "main" & main_rows$contrast == "pooled" & main_rows$rule == "nearest_tss", ]
if (any(is.na(tested$p) & tested$n_set >= min_set_size)) {
    stop("a set with enough genes has no test")
}
# the test statistic's relabelled mean is close to the mean of the bin means, for each plotted rule
for (rule in plot_rules) {
    for (set in names(null_store[[rule]])) {
        in_set <- u_main$gene_id %in% gene_sets[[rule]][[set]]
        gap <- abs(mean(null_store[[rule]][[set]]$means[, 1]) - expected_mean(u_main, u_main$gene_id[in_set], "stat"))
        if (gap > 0.01) {
            stop("the relabelled mean of ", rule, " ", set, " is not the mean of the bin means (gap ", gap, ")")
        }
    }
}
print(claims, row.names = FALSE)
print(class_vs_class[, c("comparison", "genes_a", "genes_b", "genes_in_both", "n_a", "n_b", "difference_wald", "p_wald", "padj_wald")], row.names = FALSE)
