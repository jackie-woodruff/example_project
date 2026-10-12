#!/usr/bin/env Rscript

# Tables, tests and plots for 09b_task5_rest_ctcf_pbaf.sh (NHEM): are the PBAF_only regions bound by REST and those bound
# by CTCF two kinds of region? Each plot is saved as a pdf and a png.
#   1. Inputs
#   2. Groups: REST_only, CTCF_only, REST_and_CTCF and neither, by the WT factor summit +/- 100 bp (and the motif groups)
#   3. H1: do REST and CTCF co-occur in PBAF_only less often than expected?
#   4. H2: are the REST-bound regions in an H3K27me3 island more often than the CTCF-bound ones?
#   5. ChromHMM states of the groups
#   6. H3: do the genes at the promoters respond differently to ARID2 loss? (Task 4's test)
#   7. Summit distances
#   8. Plots
#   9. Checks
# usage: Rscript 09b_task5_rest_ctcf_pbaf.R <output dir> <Task 1 dir> <Task 2 dir> <Task 2 states dir> <Task 3 dir>
#                <Task 4 DE dir> <Task 4 links dir> <gene annotation dir>      (each the NHEM folder of its task)

library(ggplot2)
theme_set(theme_bw())
options(scipen = 999)   # write 100000, never 1e+05

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]
task1_dir <- args[2]
task2_dir <- args[3]
states_dir <- args[4]
task3_dir <- args[5]
diff_dir <- args[6]
links_dir <- args[7]
annotation_dir <- args[8]
tmp_dir <- file.path(out_dir, "tmp")
plots_dir <- file.path(out_dir, "plots")


# ================================ PARAMETERS ================================
# Task 4's gene tests (08_task4_link_regions_to_genes.R): the same values, so the sets are tested the same way
n_bins <- 10            # expression bins: quantiles of log2(baseMean + 1) over the universe
n_relabel <- 10000      # relabellings of each set
seed <- 1               # set before every set of relabellings
min_set_size <- 10      # a set with fewer genes in the universe, or a test with fewer on a side, is reported and not tested
n_influence <- 10       # genes shown for each set as the ones that carry the mean
n_remove <- 5           # the mean is recomputed without this many of them
alpha <- 0.05           # a test is called at this padj
# this task
min_expected <- 5       # CMH and chi-squared tests need every expected count at least this (the usual rule)
distance_bin <- 10      # summit-distance histogram: bins of this many bp, up to distance_max
distance_max <- 500
# one colour per group in every plot of this task (Jackie, 2026-10-11): blue, orange, green and magenta. The blue, orange and
# green are the class colours of Tasks 1 to 4, which mean the groups here
group_levels <- c("REST_only", "CTCF_only", "REST_and_CTCF", "neither")
group_colours <- c(REST_only = "#2a78d6", CTCF_only = "#eb6834", REST_and_CTCF = "#1baf7a", neither = "#c2338f")
# the groups that are tested; REST_and_CTCF (about 37 regions) is described only
tested_groups <- c("REST_only", "CTCF_only", "neither")
# the names the paper gives the ChromHMM states (Fig. 1C) and one colour for each, as Task 2 (06c)
state_levels <- c("Active Prom", "Inactive Prom", "Strong Enh", "Weak Enh", "H3K27me3", "H3K9me3", "Low signal")
state_colours <- c("#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948", "#8f8e85", "#deddd6")
# the definitions of the groups: the name in the tables, and the column of pbaf that holds it
definitions <- c(summit_window = "group", motif = "group_motif")


# ================================ FUNCTIONS ================================
# save a plot as a pdf and a 300-dpi png (size in inches)
save_plot <- function(plot, name, width, height) {
    ggsave(file.path(plots_dir, paste0(name, ".pdf")), plot, width = width, height = height)
    ggsave(file.path(plots_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
}

# write a table to the output directory as a TSV with a header
write_tsv <- function(table, name) {
    write.table(table, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

# rbind for tables with different columns: a missing column is NA
rbind_fill <- function(tables) {
    columns <- unique(unlist(lapply(tables, names)))
    for (i in seq_along(tables)) {
        for (column in setdiff(columns, names(tables[[i]]))) {
            tables[[i]][[column]] <- NA
        }
        tables[[i]] <- tables[[i]][, columns]
    }
    return(do.call(rbind, tables))
}

# the ids in a one-column text file of the bash script (character(0) for an empty file)
read_ids <- function(name) {
    return(readLines(file.path(tmp_dir, name)))
}

# the group of each region from two yes/no vectors: a REST flag and a CTCF flag
assign_group <- function(has_rest, has_ctcf) {
    group <- rep("neither", length(has_rest))
    group[has_rest & !has_ctcf] <- "REST_only"
    group[!has_rest & has_ctcf] <- "CTCF_only"
    group[has_rest & has_ctcf] <- "REST_and_CTCF"
    return(group)
}

# every expected count of a 2 x 2 table is at least min_expected
expected_ok <- function(table_2x2) {
    expected <- outer(rowSums(table_2x2), colSums(table_2x2)) / sum(table_2x2)
    return(all(expected >= min_expected))
}

# ---- tests of one column between two groups ----
# one row of group_tests.tsv: the values of one column on the two sides (TRUE or FALSE for a yes/no column, numbers
# otherwise). Fisher's exact test for yes/no (the effect is the odds ratio of side a over side b); Mann-Whitney U for
# numbers (the effect is the Hodges-Lehmann shift, the estimate that goes with the test). A side with fewer than 10
# regions is not tested
test_row <- function(contrast, data_source, definition, family, column, stratum, type, group_a, group_b, values_a, values_b) {
    values_a <- values_a[!is.na(values_a)]
    values_b <- values_b[!is.na(values_b)]
    row <- data.frame(contrast = contrast, data_source = data_source, definition = definition, family = family, column = column,
                      stratum = stratum, test = ifelse(type == "yes_no", "Fisher", "Mann-Whitney"), group_a = group_a,
                      group_b = group_b, n_a = length(values_a), n_b = length(values_b),
                      value_a = ifelse(type == "yes_no", mean(values_a), median(values_a)),
                      value_b = ifelse(type == "yes_no", mean(values_b), median(values_b)),
                      statistic = NA, effect = NA, ci_low = NA, ci_high = NA, p = NA, p_holm = NA)
    if (length(values_a) < min_set_size || length(values_b) < min_set_size) {
        return(row)
    }
    if (type == "yes_no") {
        test <- fisher.test(matrix(c(sum(values_a), sum(values_b), sum(!values_a), sum(!values_b)), nrow = 2))
        row$effect <- unname(test$estimate)
    } else {
        test <- suppressWarnings(wilcox.test(values_a, values_b, conf.int = TRUE))
        row$statistic <- unname(test$statistic)
        row$effect <- unname(test$estimate)
    }
    row$ci_low <- test$conf.int[1]
    row$ci_high <- test$conf.int[2]
    row$p <- test$p.value
    return(row)
}

# the Cochran-Mantel-Haenszel test of a yes/no column over promoter and distal: the common odds ratio of side a over
# side b. Only when every expected count of both strata is at least min_expected; otherwise the row has no test
cmh_row <- function(contrast, data_source, definition, family, column, group_a, group_b, data, group_column) {
    row <- data.frame(contrast = contrast, data_source = data_source, definition = definition, family = family, column = column,
                      stratum = "CMH over promoter and distal", test = "CMH", group_a = group_a, group_b = group_b,
                      n_a = sum(data[[group_column]] == group_a), n_b = sum(data[[group_column]] == group_b),
                      value_a = NA, value_b = NA, statistic = NA, effect = NA, ci_low = NA, ci_high = NA, p = NA, p_holm = NA)
    tables <- list()
    for (position in c(TRUE, FALSE)) {
        a <- data[[column]][data[[group_column]] == group_a & data$promoter == position]
        b <- data[[column]][data[[group_column]] == group_b & data$promoter == position]
        tables[[length(tables) + 1]] <- matrix(c(sum(a), sum(b), sum(!a), sum(!b)), nrow = 2)
    }
    if (!all(sapply(tables, expected_ok))) {
        return(row)
    }
    # counts as numbers: the test multiplies them, and integer products overflow
    test <- mantelhaen.test(array(as.numeric(unlist(tables)), dim = c(2, 2, 2)))
    row$statistic <- unname(test$statistic)
    row$effect <- unname(test$estimate)
    row$ci_low <- test$conf.int[1]
    row$ci_high <- test$conf.int[2]
    row$p <- test$p.value
    return(row)
}

# the rows of the columns of one family for one pair of groups, within promoter, within distal and pooled (and the CMH
# test of each yes/no column). data has the columns promoter and group_column and the columns tested. types: "yes_no"
# or "numeric", one for each column
run_contrast <- function(data, group_column, data_source, definition, contrast, group_a, group_b, family, columns, types) {
    rows <- list()
    for (i in seq_along(columns)) {
        for (stratum in c("promoter", "distal", "pooled")) {
            in_stratum <- rep(TRUE, nrow(data))
            if (stratum == "promoter") in_stratum <- data$promoter
            if (stratum == "distal") in_stratum <- !data$promoter
            # promoter is the stratum, so it is only compared pooled
            if (columns[i] == "promoter" && stratum != "pooled") next
            values_a <- data[[columns[i]]][in_stratum & data[[group_column]] == group_a]
            values_b <- data[[columns[i]]][in_stratum & data[[group_column]] == group_b]
            rows[[length(rows) + 1]] <- test_row(contrast, data_source, definition, family, columns[i], stratum, types[i],
                                                 group_a, group_b, values_a, values_b)
        }
        if (types[i] == "yes_no" && columns[i] != "promoter") {
            rows[[length(rows) + 1]] <- cmh_row(contrast, data_source, definition, family, columns[i], group_a, group_b, data,
                                                 group_column)
        }
    }
    return(do.call(rbind, rows))
}

# the primary test of H2 for one definition of the groups: H3K27me3_island, group a against group b (REST_only against
# CTCF_only is H2), within promoters and within distal regions (the two raw p-values), pooled and CMH beside them.
# p_holm: Holm across the two strata
primary_h2 <- function(data, group_column, definition, group_a = "REST_only", group_b = "CTCF_only") {
    rows <- run_contrast(data, group_column, "region", definition, paste(group_a, "vs", group_b), group_a, group_b,
                         "H2_primary", "H3K27me3_island", "yes_no")
    in_pair <- rows$stratum %in% c("promoter", "distal")
    rows$p_holm[in_pair] <- p.adjust(rows$p[in_pair], method = "holm")
    return(rows)
}

# one 2 x 2 row of cooccurrence.tsv: REST (yes/no) by CTCF (yes/no) over some regions, with Fisher's exact test. Odds
# ratio below 1: REST and CTCF are together less often than expected. expected_both = n_REST x n_CTCF / n
cooccurrence_row <- function(class, definition, stratum, has_rest, has_ctcf) {
    n <- length(has_rest)
    table_2x2 <- matrix(c(sum(has_rest & has_ctcf), sum(!has_rest & has_ctcf), sum(has_rest & !has_ctcf),
                          sum(!has_rest & !has_ctcf)), nrow = 2)
    row <- data.frame(class = class, definition = definition, stratum = stratum, test = "Fisher", regions = n,
                      REST = sum(has_rest), CTCF = sum(has_ctcf), both = sum(has_rest & has_ctcf),
                      expected_both = sum(has_rest) * sum(has_ctcf) / n, odds_ratio = NA, ci_low = NA, ci_high = NA, p = NA,
                      expected_counts_ok = n > 0 && expected_ok(table_2x2))
    if (n > 0 && all(rowSums(table_2x2) > 0) && all(colSums(table_2x2) > 0)) {
        test <- fisher.test(table_2x2)
        row$odds_ratio <- unname(test$estimate)
        row$ci_low <- test$conf.int[1]
        row$ci_high <- test$conf.int[2]
        row$p <- test$p.value
    }
    return(row)
}

# H1 for one set of regions: the table of all of them, of the promoter regions and of the distal ones, and the CMH test over
# the last two when both have every expected count of at least 5. promoter: TRUE or FALSE for each region
cooccurrence_rows <- function(class, definition, has_rest, has_ctcf, promoter) {
    rows <- rbind(cooccurrence_row(class, definition, "all", has_rest, has_ctcf),
                  cooccurrence_row(class, definition, "promoter", has_rest[promoter], has_ctcf[promoter]),
                  cooccurrence_row(class, definition, "distal", has_rest[!promoter], has_ctcf[!promoter]))
    cmh <- data.frame(class = class, definition = definition, stratum = "CMH over promoter and distal", test = "CMH",
                      regions = length(has_rest), REST = sum(has_rest), CTCF = sum(has_ctcf),
                      both = sum(has_rest & has_ctcf), expected_both = NA, odds_ratio = NA, ci_low = NA, ci_high = NA,
                      p = NA, expected_counts_ok = FALSE)
    tables <- list()
    for (position in c(TRUE, FALSE)) {
        with_rest <- has_rest[promoter == position]
        with_ctcf <- has_ctcf[promoter == position]
        tables[[length(tables) + 1]] <- matrix(c(sum(with_rest & with_ctcf), sum(!with_rest & with_ctcf),
                                                 sum(with_rest & !with_ctcf), sum(!with_rest & !with_ctcf)), nrow = 2)
    }
    cmh$expected_counts_ok <- all(sapply(tables, expected_ok))
    if (cmh$expected_counts_ok) {
        test <- mantelhaen.test(array(as.numeric(unlist(tables)), dim = c(2, 2, 2)))
        cmh$odds_ratio <- unname(test$estimate)
        cmh$ci_low <- test$conf.int[1]
        cmh$ci_high <- test$conf.int[2]
        cmh$p <- test$p.value
    }
    return(rbind(rows, cmh))
}

# the counts and fractions of the states of each group (state: the state name of each region or site)
state_counts <- function(data_source, stratum, group, state) {
    rows <- data.frame()
    for (g in unique(group)) {
        for (s in state_levels) {
            n <- sum(group == g & state == s)
            rows <- rbind(rows, data.frame(data_source = data_source, stratum = stratum, group = g, state = s, regions = n,
                                           group_size = sum(group == g), fraction = n / sum(group == g)))
        }
    }
    return(rows)
}

# the chi-squared test of group x state for some groups; the p-value is simulated when an expected count is below 5
state_test_row <- function(data_source, stratum, group, state, groups) {
    keep <- group %in% groups
    counts <- table(factor(group[keep], levels = groups), factor(state[keep], levels = state_levels))
    # a group or a state with nobody in it is left out of the test
    counts <- counts[rowSums(counts) > 0, colSums(counts) > 0, drop = FALSE]
    row <- data.frame(data_source = data_source, stratum = stratum, groups = paste(groups, collapse = " vs "), test = "chi-squared",
                      n = sum(counts), degrees_of_freedom = NA, statistic = NA, simulated_p = NA, p = NA)
    if (nrow(counts) < 2 || ncol(counts) < 2) {
        return(row)
    }
    row$simulated_p <- any(outer(rowSums(counts), colSums(counts)) / sum(counts) < min_expected)
    set.seed(seed)
    test <- suppressWarnings(chisq.test(counts, simulate.p.value = row$simulated_p, B = 10000))
    row$degrees_of_freedom <- ifelse(row$simulated_p, NA, unname(test$parameter))
    row$statistic <- unname(test$statistic)
    row$p <- test$p.value
    return(row)
}

# ---- gene tests: Task 4's functions (08_task4_link_regions_to_genes.R), unchanged ----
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

# ---- gene tests: new in this task ----
# The signs behind the claim for a pair of gene sets (the difference is a minus b): the difference of each guide, and the
# pooled difference without the 5 genes of each side that push it furthest in its direction (a sign check, no p-value)
pair_signs <- function(u, genes_a, genes_b) {
    in_a <- u$gene_id %in% genes_a
    in_b <- u$gene_id %in% genes_b
    a <- u[in_a & !in_b, ]
    b <- u[in_b & !in_a, ]
    direction <- sign(mean(a$stat) - mean(b$stat))
    a_rest <- a[order(-direction * a$stat), ][-(1:n_remove), ]
    b_rest <- b[order(direction * b$stat), ][-(1:n_remove), ]
    return(data.frame(difference_sg1 = mean(a$wald_sg1) - mean(b$wald_sg1), difference_sg5 = mean(a$wald_sg5) - mean(b$wald_sg5),
                      difference_without_top5 = mean(a_rest$stat) - mean(b_rest$stat)))
}

# the words of a claim. Not significant: "no detectable shift" (not "does not respond"). Significant: up or down when the
# guides and the set without its top genes have the sign of the pooled difference, and "none (a check failed)" if not
claim_text <- function(padj, direction, checks_pass) {
    if (is.na(padj) || padj >= alpha) {
        return("no detectable shift")
    }
    if (!checks_pass) {
        return("none (a check failed)")
    }
    return(ifelse(direction > 0, "up", "down"))
}

# each set's mean Wald statistic (pooled, and each guide) against the distribution of its relabelled means (Task 4's
# figure), one row of panels per linking rule. rules: names are the rule ids, values are the facet labels.
# open_sets are drawn as open circles in their group's colour
wald_plot <- function(source, rules, sets, colours, open_sets, name, title, subtitle) {
    null_long <- data.frame()
    observed_long <- data.frame()
    for (rule in names(rules)) {
        for (set in sets) {
            store <- null_store[[paste(source, rule, set)]]
            if (is.null(store)) next
            for (contrast in c("pooled", "sg1", "sg5")) {
                column <- c(pooled = 1, sg1 = 2, sg5 = 3)[[contrast]]
                # 500 of the 10,000 relabelled means are enough to draw their distribution
                null_long <- rbind(null_long, data.frame(rule = unname(rules[rule]), set = set, contrast = contrast,
                                                         value = store$means[1:500, column]))
                row <- main_rows[main_rows$source == source & main_rows$rule == rule & main_rows$set == set &
                                 main_rows$contrast == contrast, ]
                observed_long <- rbind(observed_long, data.frame(rule = unname(rules[rule]), set = set, contrast = contrast,
                                                                 value = row$mean_wald))
            }
        }
    }
    shown <- sets[sets %in% null_long$set]
    null_long$set <- factor(null_long$set, levels = rev(shown))
    observed_long$set <- factor(observed_long$set, levels = rev(shown))
    null_long$rule <- factor(null_long$rule, levels = unname(rules))
    observed_long$rule <- factor(observed_long$rule, levels = unname(rules))
    is_open <- observed_long$set %in% open_sets
    plot <- ggplot() +
        geom_violin(data = null_long, aes(value, set), fill = "grey85", colour = "grey60", scale = "width", orientation = "y") +
        geom_point(data = observed_long[!is_open, ], aes(value, set, fill = set), shape = 21, size = 3) +
        geom_point(data = observed_long[is_open, ], aes(value, set, colour = set), shape = 1, size = 3, stroke = 1.2) +
        scale_fill_manual(values = colours, guide = "none") +
        scale_colour_manual(values = colours, guide = "none") +
        facet_grid(rule ~ contrast) +
        labs(x = "mean Wald statistic (KO / control)", y = NULL, title = title, subtitle = subtitle)
    save_plot(plot, name, 11, 7)
}


# ================================ 1. INPUTS ================================
regions <- read.delim(file.path(task1_dir, "regions.tsv"))
enrichment <- read.delim(file.path(task1_dir, "enrichment_by_class.tsv"))
annotation <- read.delim(file.path(task2_dir, "region_annotation.tsv"), quote = "")
region_states <- read.delim(file.path(states_dir, "region_states.tsv"))
motifs <- read.delim(file.path(task3_dir, "region_motifs.tsv"))
genes <- read.delim(file.path(annotation_dir, "genes.tsv"))
deseq <- read.delim(file.path(diff_dir, "deseq2_ko_vs_ntc.tsv"), quote = "")
sg1 <- read.delim(file.path(diff_dir, "deseq2_sg1_vs_ntc.tsv"), quote = "")
sg5 <- read.delim(file.path(diff_dir, "deseq2_sg5_vs_ntc.tsv"), quote = "")
links4 <- read.delim(file.path(links_dir, "region_gene_links.tsv"), quote = "")
claims4 <- read.delim(file.path(links_dir, "claims.tsv"))
main4 <- read.delim(file.path(links_dir, "de_enrichment_main.tsv"))
# Task 4's links call the point of a link its id (a region_id here)
names(links4)[names(links4) == "id"] <- "point_id"

# the Wald statistic of each guide against the control, next to the pooled one (as Task 4)
deseq$wald_sg1 <- sg1$stat[match(deseq$gene_id, sg1$gene_id)]
deseq$wald_sg5 <- sg5$stat[match(deseq$gene_id, sg5$gene_id)]
if (any(deseq$in_universe & (is.na(deseq$wald_sg1) | is.na(deseq$wald_sg5)))) {
    stop("a gene in the universe has no Wald statistic for a guide")
}


# ================================ 2. GROUPS ================================
# one row per PBAF_only region. The binding groups: the region's peak overlaps a REST or CTCF summit +/- 100 bp.
# The motif groups use Task 3's flags. The 1 bp overlap with the whole WT REST peak is Task 4's rule and is used
# only for the check against Task 4. REST is the WT library, the same experiment as the ARID2 peaks
pbaf <- regions[regions$class == "PBAF_only", c("region_id", "chrom", "start", "end", "summit", "minus_log10_q", "fold_enrichment")]
pbaf$rest_peak <- pbaf$region_id %in% read_ids("PBAF_only.in_REST_summit_window.txt")
pbaf$ctcf_peak <- pbaf$region_id %in% read_ids("PBAF_only.in_CTCF_summit_window.txt")
pbaf$group <- assign_group(pbaf$rest_peak, pbaf$ctcf_peak)
motif_row <- match(pbaf$region_id, motifs$region_id)
pbaf$group_motif <- assign_group(motifs$REST_motif[motif_row], motifs$CTCF_motif[motif_row])
pbaf$rest_peak_1bp <- pbaf$region_id %in% read_ids("PBAF_only.in_REST_peak_1bp.txt")

# the columns of Tasks 1 to 3 (the ARID2 peak)
region_row <- match(pbaf$region_id, annotation$region_id)
for (column in c("annotation", "promoter", "distance_to_tss", "nearest_gene_id", "nearest_gene_name", "H3K27me3_island", "subset")) {
    pbaf[[column]] <- annotation[[column]][region_row]
}
enrichment_row <- match(pbaf$region_id, enrichment$region_id)
for (column in c("arid2_log2_enrichment", "ss18_log2_enrichment", "other_like_shared")) {
    pbaf[[column]] <- enrichment[[column]][enrichment_row]
}
# the state names of the ChromHMM model, by their codes (E1, E2, ...)
state_names <- unique(region_states[, c("state", "state_name")])
pbaf$state <- region_states$state_name[match(pbaf$region_id, region_states$region_id)]
pbaf$PBAF_repressed <- pbaf$subset == "PBAF_repressed"

# distance from the summit of each region to the nearest REST and CTCF summit (bedtools closest; -1: no peak on the chromosome)
for (factor_name in c("REST", "CTCF")) {
    closest <- read.delim(file.path(tmp_dir, paste0("PBAF_only.", factor_name, "_summit_distance.tsv")), header = FALSE)
    distance <- closest$V13[match(pbaf$region_id, closest$V4)]
    distance[distance < 0] <- NA
    pbaf[[paste0("distance_to_", factor_name, "_summit")]] <- distance
}

# group_sizes.tsv: each group under each definition, and the binding groups against the motif groups
group_sizes <- data.frame()
for (definition in names(definitions)) {
    for (group in group_levels) {
        group_sizes <- rbind(group_sizes, data.frame(definition = definition, group = group,
                                                     regions = sum(pbaf[[definitions[[definition]]]] == group)))
    }
}
write_tsv(group_sizes, "group_sizes.tsv")
write_tsv(as.data.frame(table(binding = factor(pbaf$group, levels = group_levels), motif = factor(pbaf$group_motif, levels = group_levels))),
          "group_sizes_motif_vs_binding.tsv")


# ================================ 3. H1: CO-OCCURRENCE ================================
# REST by CTCF within PBAF_only. The promoter table and the distal table are H1. The pooled table is reported with them
# because the two strata can differ. Secondary: the same for shared and BAF_only, for the motif flags, and for the
# regions where the summit window and the motif agree
agree <- pbaf$group == pbaf$group_motif
cooccurrence <- cooccurrence_rows("PBAF_only", "summit_window", pbaf$rest_peak, pbaf$ctcf_peak, pbaf$promoter)
cooccurrence <- rbind(cooccurrence, cooccurrence_rows("PBAF_only", "motif", motifs$REST_motif[motif_row], motifs$CTCF_motif[motif_row], pbaf$promoter))
cooccurrence <- rbind(cooccurrence, cooccurrence_rows("PBAF_only", "summit_window_and_motif_agree", pbaf$rest_peak[agree], pbaf$ctcf_peak[agree],
                                                      pbaf$promoter[agree]))
for (class in c("shared", "BAF_only")) {
    class_ids <- regions$region_id[regions$class == class]
    class_promoter <- annotation$promoter[match(class_ids, annotation$region_id)]
    class_motif_row <- match(class_ids, motifs$region_id)
    cooccurrence <- rbind(cooccurrence, cooccurrence_rows(class, "summit_window", class_ids %in% read_ids(paste0(class, ".in_REST_summit_window.txt")),
                                                          class_ids %in% read_ids(paste0(class, ".in_CTCF_summit_window.txt")), class_promoter))
    cooccurrence <- rbind(cooccurrence, cooccurrence_rows(class, "motif", motifs$REST_motif[class_motif_row],
                                                          motifs$CTCF_motif[class_motif_row], class_promoter))
}
cooccurrence$p_text <- formatC(cooccurrence$p, format = "e", digits = 2)
write_tsv(cooccurrence, "cooccurrence.tsv")

# ================================ 4. H2: THE H3K27me3 ISLAND ================================
# 4a. the measurements (they are the inputs of the tests)
region_columns <- c("region_id", "chrom", "start", "end", "summit", "rest_peak", "ctcf_peak", "group", "group_motif",
                    "rest_peak_1bp", "annotation", "promoter", "distance_to_tss", "nearest_gene_id",
                    "nearest_gene_name", "subset", "H3K27me3_island", "state", "arid2_log2_enrichment",
                    "ss18_log2_enrichment", "other_like_shared", "fold_enrichment", "minus_log10_q",
                    "distance_to_REST_summit", "distance_to_CTCF_summit")
write_tsv(pbaf[, region_columns], "region_groups.tsv")

# 4b. per group: counts and fractions of the yes/no columns, medians and quartiles of the others, pooled and by stratum
yes_no_columns <- c("promoter", "PBAF_repressed", "H3K27me3_island", "other_like_shared")
numeric_columns <- c("arid2_log2_enrichment", "ss18_log2_enrichment", "fold_enrichment", "minus_log10_q",
                     "distance_to_REST_summit", "distance_to_CTCF_summit")
describe <- function(data, data_source, group_names) {
    rows <- list()
    for (group in group_names) {
        for (stratum in c("pooled", "promoter", "distal")) {
            in_stratum <- rep(TRUE, nrow(data))
            if (stratum == "promoter") in_stratum <- data$promoter
            if (stratum == "distal") in_stratum <- !data$promoter
            keep <- in_stratum & data$group == group
            for (column in c(yes_no_columns, numeric_columns)) {
                if (!(column %in% names(data))) next
                values <- data[[column]][keep]
                values <- values[!is.na(values)]
                row <- data.frame(data_source = data_source, group = group, stratum = stratum, column = column,
                                  type = ifelse(column %in% yes_no_columns, "yes_no", "numeric"), n = sum(keep),
                                  n_with_value = length(values), count = NA, fraction = NA, median = NA, q1 = NA, q3 = NA)
                if (length(values) > 0 && column %in% yes_no_columns) {
                    row$count <- sum(values)
                    row$fraction <- mean(values)
                }
                if (length(values) > 0 && !(column %in% yes_no_columns)) {
                    row$median <- median(values)
                    row$q1 <- unname(quantile(values, 0.25))
                    row$q3 <- unname(quantile(values, 0.75))
                }
                rows[[length(rows) + 1]] <- row
            }
        }
    }
    return(do.call(rbind, rows))
}
write_tsv(describe(pbaf, "region", group_levels), "group_characteristics.tsv")

# 4c. the tests. The families: H2_primary (the island) and peak_strength (is one group made of stronger ARID2 peaks?).
# Benjamini-Hochberg within each contrast, definition, family and stratum
region_contrasts <- list(c("REST_only", "CTCF_only"), c("REST_only", "neither"), c("CTCF_only", "neither"))
group_tests <- list()
for (contrast in region_contrasts) {
    name <- paste(contrast[1], "vs", contrast[2])
    group_tests[[length(group_tests) + 1]] <- primary_h2(pbaf, "group", "summit_window", contrast[1], contrast[2])
    group_tests[[length(group_tests) + 1]] <- run_contrast(pbaf, "group", "region", "summit_window", name, contrast[1], contrast[2],
                                                           "peak_strength", c("other_like_shared", "arid2_log2_enrichment", "fold_enrichment"),
                                                           c("yes_no", "numeric", "numeric"))
}
# the other_like_shared check: if the two groups differ on the flag, the primary test is repeated inside each level
for (level in c(TRUE, FALSE)) {
    repeated <- primary_h2(pbaf[pbaf$other_like_shared %in% level, ], "group", paste0("summit_window, other_like_shared = ", level))
    repeated$family <- "H2_primary_within_other_like_shared"
    group_tests[[length(group_tests) + 1]] <- repeated
}
# the primary test under the motif groups, and where the summit window and the motif agree
group_tests[[length(group_tests) + 1]] <- primary_h2(pbaf, definitions[["motif"]], "motif")
group_tests[[length(group_tests) + 1]] <- primary_h2(pbaf[agree, ], "group", "summit_window_and_motif_agree")
group_tests <- do.call(rbind, group_tests)

group_tests$padj <- ave(group_tests$p, group_tests$contrast, group_tests$data_source, group_tests$definition, group_tests$family,
                        group_tests$stratum, FUN = function(p) p.adjust(p, method = "BH"))
group_tests$p_text <- formatC(group_tests$p, format = "e", digits = 2)
group_tests$padj_text <- formatC(group_tests$padj, format = "e", digits = 2)
write_tsv(group_tests, "group_tests.tsv")

# whether the motif definition agrees with the summit-window groups on H1 and on the primary H2 test:
# the same side of 1 and the same call at alpha
sensitivity <- data.frame()
for (definition in c("motif", "summit_window_and_motif_agree")) {
    for (stratum in c("promoter", "distal")) {
        h1_main <- cooccurrence[cooccurrence$class == "PBAF_only" & cooccurrence$definition == "summit_window" & cooccurrence$stratum == stratum, ]
        h1_other <- cooccurrence[cooccurrence$class == "PBAF_only" & cooccurrence$definition == definition & cooccurrence$stratum == stratum, ]
        sensitivity <- rbind(sensitivity, data.frame(hypothesis = "H1", definition = definition, stratum = stratum,
                                                     odds_ratio = h1_other$odds_ratio, p = h1_other$p,
                                                     main_odds_ratio = h1_main$odds_ratio, main_p = h1_main$p,
                                                     agrees = isTRUE(sign(log(h1_other$odds_ratio)) == sign(log(h1_main$odds_ratio)) &&
                                                                     (h1_other$p < alpha) == (h1_main$p < alpha))))
        h2_rows <- group_tests[group_tests$family == "H2_primary" & group_tests$contrast == "REST_only vs CTCF_only" &
                               group_tests$stratum == stratum, ]
        h2_main <- h2_rows[h2_rows$definition == "summit_window", ]
        h2_other <- h2_rows[h2_rows$definition == definition, ]
        sensitivity <- rbind(sensitivity, data.frame(hypothesis = "H2_primary", definition = definition, stratum = stratum,
                                                     odds_ratio = h2_other$effect, p = h2_other$p,
                                                     main_odds_ratio = h2_main$effect, main_p = h2_main$p,
                                                     agrees = isTRUE(sign(log(h2_other$effect)) == sign(log(h2_main$effect)) &&
                                                                     (h2_other$p < alpha) == (h2_main$p < alpha))))
    }
}
write_tsv(sensitivity, "sensitivity.tsv")


# ================================ 5. CHROMHMM STATES OF THE GROUPS ================================
# the state at the centre of the region's peak (Task 2), for all regions, promoters and distal.
# One chi-squared test of group x state per table (the groups that are tested); the per-state Fisher tests are descriptive
# and are not a second family
state_rows <- rbind(state_counts("region", "all", pbaf$group, pbaf$state),
                    state_counts("region", "promoter", pbaf$group[pbaf$promoter], pbaf$state[pbaf$promoter]),
                    state_counts("region", "distal", pbaf$group[!pbaf$promoter], pbaf$state[!pbaf$promoter]))
write_tsv(state_rows, "state_by_group.tsv")
state_tests <- rbind(state_test_row("region", "all", pbaf$group, pbaf$state, tested_groups),
                     state_test_row("region", "promoter", pbaf$group[pbaf$promoter], pbaf$state[pbaf$promoter], tested_groups),
                     state_test_row("region", "distal", pbaf$group[!pbaf$promoter], pbaf$state[!pbaf$promoter], tested_groups))
state_tests$family <- "composition"
# the per-state Fisher tests: REST_only against CTCF_only, one state against the rest (descriptive)
for (stratum in c("all", "promoter", "distal")) {
    keep <- pbaf$group %in% c("REST_only", "CTCF_only")
    if (stratum == "promoter") keep <- keep & pbaf$promoter
    if (stratum == "distal") keep <- keep & !pbaf$promoter
    for (s in state_levels) {
        in_state <- pbaf$state[keep] == s
        is_rest <- pbaf$group[keep] == "REST_only"
        if (sum(in_state) > 0 && sum(!in_state) > 0) {
            test <- fisher.test(matrix(c(sum(is_rest & in_state), sum(!is_rest & in_state), sum(is_rest & !in_state),
                                         sum(!is_rest & !in_state)), nrow = 2))
            state_tests <- rbind(state_tests, data.frame(data_source = "region", stratum = stratum, groups = "REST_only vs CTCF_only",
                                                         test = paste("Fisher, state:", s), n = sum(keep), degrees_of_freedom = NA,
                                                         statistic = NA, simulated_p = NA, p = test$p.value,
                                                         family = "per-state tests (descriptive)"))
        }
    }
}
state_tests$p_text <- formatC(state_tests$p, format = "e", digits = 2)
write_tsv(state_tests, "state_tests.tsv")


# ================================ 6. H3: GENE RESPONSE ================================
# Task 4's test: the mean Wald statistic of a set's genes against 10,000 relabellings within 10 expression bins, on the
# main universe. The links are Task 4's, from the region summit. The promoter rule (protein-coding TSS within 1 kb) is
# the test; the nearest TSS is the check
u_main <- make_universe(deseq$in_universe)

# 6a. the gene sets: the region_ids of each group and Task 4's links of the PBAF_only regions under each rule
region_links <- list(promoter_1kb = links4[links4$set == "PBAF_only" & links4$rule == "promoter_1kb", ],
                     nearest_tss = links4[links4$set == "PBAF_only" & links4$rule == "nearest_tss", ])
region_sets <- list()
for (rule in names(region_links)) {
    region_sets[[rule]] <- list()
    for (group in group_levels) {
        region_sets[[rule]][[group]] <- genes_of(region_links[[rule]], pbaf$region_id[pbaf$group == group])
    }
}
# Task 4's PBAF_REST set is a 1 bp overlap with the WT REST peaks, not this task's summit window. The check uses that rule
region_sets$nearest_tss$REST_regions <- genes_of(region_links$nearest_tss, pbaf$region_id[pbaf$rest_peak_1bp])
task4_rest_genes <- unique(links4$gene_id[links4$set == "PBAF_REST" & links4$rule == "nearest_tss"])

# 6b. each set against its relabellings
set_runs <- list()
for (rule in names(region_links)) {
    for (group in tested_groups) {
        set_runs[[length(set_runs) + 1]] <- list(source = "region_summit", rule = rule, set = group, genes = region_sets[[rule]][[group]],
                                                 family = ifelse(rule == "promoter_1kb", "H3_region_groups", "H3_sensitivity"))
    }
}
set_runs[[length(set_runs) + 1]] <- list(source = "region_summit", rule = "nearest_tss", set = "REST_regions",
                                         genes = region_sets$nearest_tss$REST_regions, family = "Task4_check")
main_rows <- list()
deg_rows <- list()
null_store <- list()
for (run in set_runs) {
    result <- test_set(u_main, run$genes, run$set, run$rule, "main")
    result$main$source <- run$source
    result$main$family <- run$family
    main_rows[[length(main_rows) + 1]] <- result$main
    if (!is.null(result$deg)) {
        result$deg$source <- run$source
        result$deg$family <- run$family
        deg_rows[[length(deg_rows) + 1]] <- result$deg
    }
    if (!is.null(result$null)) {
        null_store[[paste(run$source, run$rule, run$set)]] <- result$null
    }
    cat("[task5] tests done:", run$source, run$rule, run$set, "\n")
}
main_rows <- do.call(rbind, main_rows)
deg_rows <- do.call(rbind, deg_rows)
# Benjamini-Hochberg within a family of tests: one family, one rule and one contrast (the sets are the tests)
main_rows$padj <- ave(main_rows$p, main_rows$family, main_rows$rule, main_rows$contrast, FUN = function(p) p.adjust(p, method = "BH"))
main_rows$median_padj <- ave(main_rows$median_p, main_rows$family, main_rows$rule, FUN = function(p) p.adjust(p, method = "BH"))
# the pooled difference has the same sign as each guide's difference
row_key <- paste(main_rows$source, main_rows$rule, main_rows$set)
difference_of <- function(contrast) {
    return(main_rows$difference[match(paste(row_key, contrast), paste(row_key, main_rows$contrast))])
}
main_rows$same_sign_guides <- NA
is_pooled <- main_rows$contrast == "pooled"
main_rows$same_sign_guides[is_pooled] <- sign(main_rows$difference[is_pooled]) == sign(difference_of("sg1")[is_pooled]) &
    sign(main_rows$difference[is_pooled]) == sign(difference_of("sg5")[is_pooled])
deg_rows$padj <- ave(deg_rows$p, deg_rows$family, deg_rows$rule, FUN = function(p) p.adjust(p, method = "BH"))
write_tsv(main_rows, "expression_tests.tsv")
write_tsv(deg_rows, "expression_deg.tsv")

# the check against Task 4: the nearest-TSS genes of the regions with a 1 bp REST-peak overlap are Task 4's
# PBAF_REST genes, and the test gives Task 4's difference and p. This is not the summit-window group
if (!setequal(region_sets$nearest_tss$REST_regions, task4_rest_genes)) {
    stop("the nearest-TSS genes of the 1 bp REST peaks are not Task 4's PBAF_REST genes")
}
this_row <- main_rows[main_rows$set == "REST_regions" & main_rows$contrast == "pooled", ]
task4_row <- main4[main4$rule == "nearest_tss" & main4$universe == "main" & main4$set == "PBAF_REST" & main4$contrast == "pooled", ]
task4_claim <- claims4[claims4$rule == "nearest_tss" & claims4$set == "PBAF_REST", ]
task4_check <- data.frame(genes_here = length(region_sets$nearest_tss$REST_regions), genes_in_task4 = length(task4_rest_genes),
                          genes_in_universe = this_row$n_set, task4_genes_in_universe = task4_row$n_set,
                          difference_here = this_row$difference, difference_task4 = task4_row$difference, p_here = this_row$p,
                          p_task4 = task4_row$p, padj_task4 = task4_row$padj, claim_task4 = task4_claim$claim)
write_tsv(task4_check, "task4_check.tsv")

# 6c. the genes that carry the mean, and the claim for each set (Task 4's rule): padj < 0.05 for the pooled difference, and the
# difference of each guide and of the set without its top 5 genes with the sign of the pooled difference
influence <- list()
claims <- list()
for (run in set_runs) {
    pooled <- main_rows[main_rows$source == run$source & main_rows$rule == run$rule & main_rows$set == run$set & main_rows$contrast == "pooled", ]
    claim <- data.frame(source = run$source, rule = run$rule, set = run$set, family = run$family, n_set = pooled$n_set,
                        difference_pooled = pooled$difference, padj_pooled = pooled$padj, difference_sg1 = NA, difference_sg5 = NA,
                        difference_without_top5 = NA, claim = "not tested (fewer than 10 genes)",
                        median_difference = pooled$median_difference, median_padj = pooled$median_padj)
    if (!is.na(pooled$difference)) {
        direction <- sign(pooled$difference)
        members <- u_main[u_main$gene_id %in% run$genes, ]
        ranked <- members[order(-direction * members$stat), ]
        remaining <- ranked$gene_id[(n_remove + 1):nrow(ranked)]
        difference_without_top <- mean(u_main$stat[u_main$gene_id %in% remaining]) - expected_mean(u_main, remaining, "stat")
        top <- ranked[1:min(n_influence, nrow(ranked)), ]
        influence[[length(influence) + 1]] <- data.frame(source = run$source, rule = run$rule, set = run$set, rank = seq_len(nrow(top)),
                                                         gene_id = top$gene_id, gene_name = top$gene_name, wald = round(top$stat, 3),
                                                         difference_full_set = pooled$difference,
                                                         difference_without_top5 = difference_without_top,
                                                         sign_holds = sign(difference_without_top) == direction)
        guide <- function(contrast) {
            main_rows$difference[main_rows$source == run$source & main_rows$rule == run$rule & main_rows$set == run$set &
                                 main_rows$contrast == contrast]
        }
        claim$difference_sg1 <- guide("sg1")
        claim$difference_sg5 <- guide("sg5")
        claim$difference_without_top5 <- difference_without_top
        claim$claim <- claim_text(pooled$padj, direction, isTRUE(pooled$same_sign_guides) && sign(difference_without_top) == direction)
    }
    claims[[length(claims) + 1]] <- claim
}
influence <- do.call(rbind, influence)
claims <- do.call(rbind, claims)
write_tsv(influence, "de_influence.tsv")

# 6d. sets against each other. The genes in both are dropped; the labels are shuffled within the expression bins. The
# promoter-rule pair of REST_only against CTCF_only is H3; the nearest TSS is the check
pair_runs <- list(
    list("REST_only vs CTCF_only", region_sets$promoter_1kb$REST_only, region_sets$promoter_1kb$CTCF_only, "promoter_1kb", "H3"),
    list("REST_only vs neither", region_sets$promoter_1kb$REST_only, region_sets$promoter_1kb$neither, "promoter_1kb", "vs_neither"),
    list("CTCF_only vs neither", region_sets$promoter_1kb$CTCF_only, region_sets$promoter_1kb$neither, "promoter_1kb", "vs_neither"),
    list("REST_only vs CTCF_only", region_sets$nearest_tss$REST_only, region_sets$nearest_tss$CTCF_only, "nearest_tss", "H3_sensitivity"))
pairs_table <- list()
for (pair_run in pair_runs) {
    row <- test_pair(u_main, pair_run[[2]], pair_run[[3]], pair_run[[1]], pair_run[[4]], pair_run[[5]])
    if (!is.null(row$p_wald)) {
        row <- cbind(row, pair_signs(u_main, pair_run[[2]], pair_run[[3]]))
    }
    pairs_table[[length(pairs_table) + 1]] <- row
}
pairs_table <- rbind_fill(pairs_table)
for (column in c("p_wald", "p_up", "p_down")) {
    pairs_table[[sub("^p_", "padj_", column)]] <- ave(pairs_table[[column]], pairs_table$family, FUN = function(p) p.adjust(p, method = "BH"))
}
# the claim of a pair: a higher (up) or lower (down) pooled Wald statistic in the first set than in the second
pairs_table$claim <- NA
for (i in seq_len(nrow(pairs_table))) {
    if (!is.na(pairs_table$difference_wald[i])) {
        direction <- sign(pairs_table$difference_wald[i])
        checks_pass <- sign(pairs_table$difference_sg1[i]) == direction && sign(pairs_table$difference_sg5[i]) == direction &&
            sign(pairs_table$difference_without_top5[i]) == direction
        pairs_table$claim[i] <- claim_text(pairs_table$padj_wald[i], direction, checks_pass)
    }
}
write_tsv(pairs_table, "expression_pairs.tsv")

# 6e. how many genes each set holds, and what part of the universe
set_sizes <- data.frame()
for (run in set_runs) {
    set_sizes <- rbind(set_sizes, data.frame(source = run$source, rule = run$rule, set = run$set, family = run$family,
                                             genes = length(run$genes), genes_in_universe = sum(run$genes %in% u_main$gene_id),
                                             universe_genes = nrow(u_main), universe_fraction = sum(run$genes %in% u_main$gene_id) / nrow(u_main)))
}
both_genes <- region_sets$promoter_1kb$REST_and_CTCF
set_sizes <- rbind(set_sizes, data.frame(source = "region_summit", rule = "promoter_1kb", set = "REST_and_CTCF", family = "described only",
                                         genes = length(both_genes), genes_in_universe = sum(both_genes %in% u_main$gene_id),
                                         universe_genes = nrow(u_main), universe_fraction = sum(both_genes %in% u_main$gene_id) / nrow(u_main)))
set_sizes$sites <- NA
for (i in seq_len(nrow(set_sizes))) {
    if (set_sizes$set[i] %in% group_levels) {
        set_sizes$sites[i] <- sum(pbaf$group == set_sizes$set[i])
    }
}
write_tsv(set_sizes, "expression_sets.tsv")
# the genes of the sets under the promoter rule, for the GO script
gene_set_rows <- data.frame()
for (run in set_runs[sapply(set_runs, function(r) r$rule == "promoter_1kb")]) {
    gene_set_rows <- rbind(gene_set_rows, data.frame(source = run$source, rule = run$rule, set = run$set, gene_id = run$genes))
}
write_tsv(gene_set_rows, "gene_sets.tsv")
write_tsv(claims, "claims.tsv")

# 6f. genes silent at baseline (Task 4, section 8): the fraction of a set's genes that are silent in the controls and switched
# on after the knockout, and Fisher's exact test of switched-on among the silent genes (no expression bins: for a gene
# silent in both controls baseMean is mostly the KO expression, which is the switched-on call itself)
silent <- u_main$baseline == "silent"
silent_rows <- list()
for (run in set_runs[sapply(set_runs, function(r) r$rule == "promoter_1kb")]) {
    in_set <- u_main$gene_id %in% run$genes
    row <- data.frame(test = "set_vs_other_silent_genes", source = run$source, set = run$set, comparison = NA, n_in_universe = sum(in_set),
                      n_silent = sum(in_set & silent), fraction_silent = sum(in_set & silent) / sum(in_set),
                      n_switched_on = sum(in_set & u_main$switched_on),
                      fraction_of_silent_switched_on = sum(in_set & u_main$switched_on) / sum(in_set & silent),
                      n_silent_comparison = NA)
    if (sum(in_set) >= min_set_size && sum(in_set & silent) > 0) {
        row <- cbind(row, fisher_row(in_set[silent], u_main$switched_on[silent])[, c("odds_ratio", "ci_low", "ci_high", "p")])
    } else {
        row <- cbind(row, data.frame(odds_ratio = NA, ci_low = NA, ci_high = NA, p = NA))
    }
    silent_rows[[length(silent_rows) + 1]] <- row
}
# a set against another set, among the silent genes, after dropping the genes in both
silent_pairs <- list(list("REST_only", "CTCF_only", "region_summit", region_sets$promoter_1kb$REST_only, region_sets$promoter_1kb$CTCF_only))
for (pair in silent_pairs) {
    in_a <- u_main$gene_id %in% pair[[4]]
    in_b <- u_main$gene_id %in% pair[[5]]
    only_a <- in_a & !in_b
    only_b <- in_b & !in_a
    row <- data.frame(test = "set_vs_comparison_silent_genes", source = pair[[3]], set = pair[[1]], comparison = pair[[2]],
                      n_in_universe = sum(only_a), n_silent = sum(only_a & silent), fraction_silent = sum(only_a & silent) / sum(only_a),
                      n_switched_on = sum(only_a & u_main$switched_on),
                      fraction_of_silent_switched_on = sum(only_a & u_main$switched_on) / sum(only_a & silent),
                      n_silent_comparison = sum(only_b & silent))
    keep <- silent & (only_a | only_b)
    if (sum(only_a & silent) >= min_set_size && sum(only_b & silent) >= min_set_size) {
        row <- cbind(row, fisher_row(only_a[keep], u_main$switched_on[keep])[, c("odds_ratio", "ci_low", "ci_high", "p")])
    } else {
        row <- cbind(row, data.frame(odds_ratio = NA, ci_low = NA, ci_high = NA, p = NA))
    }
    silent_rows[[length(silent_rows) + 1]] <- row
}
silent_rows <- do.call(rbind, silent_rows)
silent_rows$padj <- ave(silent_rows$p, silent_rows$test, FUN = function(p) p.adjust(p, method = "BH"))
write_tsv(silent_rows, "silent_genes.tsv")


# ================================ 7. SUMMIT DISTANCES ================================
# ARID2 summit to the summit of the nearest REST (or CTCF) peak, in the groups bound by that factor: if the factor sits on the
# ARID2 summit the distances pile up near 0; if it sits at the edge of a broad ARID2 peak they spread out. Bins of 10 bp up to
# 500 bp; the regions further away, and the chromosomes with no peak (-1), are counted apart
distance_rows <- data.frame()
distance_pairs <- list(c("REST_only", "REST"), c("REST_and_CTCF", "REST"), c("CTCF_only", "CTCF"), c("REST_and_CTCF", "CTCF"))
for (pair in distance_pairs) {
    distance <- pbaf[[paste0("distance_to_", pair[2], "_summit")]][pbaf$group == pair[1]]
    n_regions <- length(distance)
    distance <- distance[!is.na(distance)]
    for (start in seq(0, distance_max - distance_bin, by = distance_bin)) {
        distance_rows <- rbind(distance_rows, data.frame(group = pair[1], factor = pair[2], bin_start = start,
                                                         bin_end = start + distance_bin, regions = sum(distance >= start & distance < start + distance_bin),
                                                         group_size = n_regions, median_distance = median(distance), beyond_500 = sum(distance >= distance_max),
                                                         no_peak_on_chromosome = n_regions - length(distance)))
    }
}
write_tsv(distance_rows, "summit_distances.tsv")


# ================================ 8. PLOTS ================================
dir.create(plots_dir, showWarnings = FALSE)

# 8a. group sizes: the binding groups and the motif groups side by side
size_rows <- group_sizes[group_sizes$definition %in% c("summit_window", "motif"), ]
size_rows$group <- factor(size_rows$group, levels = group_levels)
size_rows$definition <- factor(size_rows$definition, levels = c("summit_window", "motif"),
                               labels = c("binding: summit +/- 100 bp", "motif in the 200 bp"))
plot <- ggplot(size_rows, aes(x = group, y = regions, fill = group)) +
    geom_col() +
    geom_text(aes(label = regions), vjust = -0.3, size = 3) +
    scale_fill_manual(values = group_colours) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    facet_wrap(~ definition) +
    labs(title = "NHEM: PBAF_only regions by REST and CTCF", x = NULL, y = "PBAF_only regions",
         subtitle = "binding: factor summit +/- 100 bp; motif: Task 3's match at the summit") +
    theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(plot, "group_sizes", 8, 5)

# 8b. the slide figure: the H3K27me3 island, REST_only against CTCF_only and each against the unbound regions,
# within promoters and within distal regions. Above 0: the island is more common in the first group of the pair
forest <- group_tests[group_tests$contrast %in% c("REST_only vs CTCF_only", "REST_only vs neither", "CTCF_only vs neither") &
                      group_tests$definition == "summit_window" &
                      group_tests$stratum %in% c("promoter", "distal") & group_tests$family == "H2_primary", ]
forest$contrast <- factor(forest$contrast, levels = c("CTCF_only vs neither", "REST_only vs neither", "REST_only vs CTCF_only"),
                          labels = c("CTCF_only vs neither", "REST_only vs neither", "REST_only vs CTCF_only"))
forest$stratum <- factor(forest$stratum, levels = c("distal", "promoter"))
for (column in c("effect", "ci_low", "ci_high")) {
    forest[[column]] <- log2(forest[[column]])
    forest[[column]][is.infinite(forest[[column]])] <- NA
}
plot <- ggplot(forest, aes(x = effect, y = contrast, shape = stratum)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_pointrange(aes(xmin = ci_low, xmax = ci_high), position = position_dodge(width = 0.5)) +
    labs(title = "NHEM: H3K27me3 island",
         x = "log2 odds ratio (above 0: more often in the first group)", y = NULL, shape = NULL,
         subtitle = "95% confidence intervals, within promoters and within distal regions")
save_plot(plot, "characteristics_forest", 8, 4)

# 8c. ChromHMM states: the state at the ARID2 peak centre of the regions of each group (as Task 2's states plot)
rows <- state_rows
rows$state <- factor(rows$state, levels = state_levels)
rows$stratum <- factor(rows$stratum, levels = c("all", "promoter", "distal"))
rows$group <- factor(rows$group, levels = rev(group_levels))
plot <- ggplot(rows, aes(x = group, y = fraction, fill = state)) +
    geom_col(colour = "white", position = position_stack(reverse = TRUE)) +
    scale_fill_manual(values = state_colours, drop = FALSE) +
    coord_flip() +
    facet_wrap(~ stratum, nrow = 1) +
    labs(title = "NHEM: chromatin states of the groups (ARID2 peak centre)",
         x = NULL, y = "fraction of the group", fill = NULL, subtitle = "ChromHMM, 7 states, Task 2's model")
save_plot(plot, "states_by_group", 11, 4.5)

# 8d. summit distance
distance_rows$panel <- paste0(distance_rows$group, ": distance to the nearest ", distance_rows$factor, " summit")
distance_rows$panel <- factor(distance_rows$panel, levels = unique(distance_rows$panel))
plot <- ggplot(distance_rows, aes(x = bin_start + distance_bin / 2, y = regions, fill = group)) +
    geom_col(width = distance_bin) +
    scale_fill_manual(values = group_colours) +
    facet_wrap(~ panel, nrow = 2, scales = "free_y") +
    labs(title = "NHEM: ARID2 summit to the nearest factor summit", x = "distance (bp)", y = "regions",
         subtitle = "bins of 10 bp up to 500 bp; further regions are counted in summit_distances.tsv") +
    theme(legend.position = "none")
save_plot(plot, "summit_distance", 9, 6)

# 8e. the mean Wald statistic of the groups against their relabellings (Task 4's figure), for both linking rules
rule_label <- c(promoter_1kb = "promoter, TSS within 1 kb", nearest_tss = "nearest transcript TSS")
wald_plot("region_summit", rule_label, tested_groups, group_colours, character(0), "mean_wald_vs_relabelled",
          "NHEM: mean Wald statistic of the genes of each group",
          "Dot: the group; grey: its relabellings within expression bins")


# ================================ 9. CHECKS ================================
# each region is in exactly one group, and the groups are Task 1's PBAF_only regions
if (any(duplicated(pbaf$region_id)) || !all(pbaf$group %in% group_levels) || nrow(pbaf) != sum(regions$class == "PBAF_only")) {
    stop("the four groups are not the PBAF_only regions of Task 1, once each")
}
for (group in group_levels) {
    bed_ids <- read.delim(file.path(tmp_dir, paste0(group, ".peaks.bed")), header = FALSE)$V4
    if (!setequal(bed_ids, pbaf$region_id[pbaf$group == group])) {
        stop("the ids of the ", group, " BED are not the ids of the ", group, " group")
    }
}
# the universe is Task 4's
if (nrow(u_main) != sum(deseq$in_universe)) {
    stop("the universe is not Task 4's")
}
if (any(is.na(pbaf$state)) || any(is.na(pbaf$promoter))) {
    stop("a PBAF_only region has no state or promoter call")
}
# every pair has genes_in_both; every set has its universe fraction
if (any(is.na(pairs_table$genes_in_both))) {
    stop("a pair has no genes_in_both")
}
if (any(is.na(set_sizes$universe_fraction))) {
    stop("a set has no universe fraction")
}
# every test with both sides of at least 10 has a p-value
untested <- group_tests[is.na(group_tests$p) & group_tests$n_a >= min_set_size & group_tests$n_b >= min_set_size &
                        group_tests$test != "CMH", ]
if (nrow(untested) > 0) {
    print(untested[, c("contrast", "family", "column", "stratum", "n_a", "n_b")])
    stop("a test with both sides of at least 10 has no p-value")
}
# the relabelled mean is close to the mean of the bin means (Task 4's check)
for (name in names(null_store)) {
    run <- set_runs[[which(sapply(set_runs, function(r) paste(r$source, r$rule, r$set) == name))]]
    gap <- abs(mean(null_store[[name]]$means[, 1]) - expected_mean(u_main, u_main$gene_id[u_main$gene_id %in% run$genes], "stat"))
    if (gap > 0.01) {
        stop("the relabelled mean of ", name, " is not the mean of the bin means (gap ", gap, ")")
    }
}
print(claims[, c("source", "rule", "set", "n_set", "difference_pooled", "padj_pooled", "claim")], row.names = FALSE)
print(pairs_table[, c("comparison", "assignment", "genes_a", "genes_b", "genes_in_both", "n_a", "n_b", "difference_wald", "p_wald", "padj_wald", "claim")], row.names = FALSE)
print(task4_check, row.names = FALSE)
cat("[task5_rest_ctcf_pbaf] Done -- tables in", out_dir, "and plots in", plots_dir, "\n")
