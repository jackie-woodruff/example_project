#!/usr/bin/env Rscript

# Tables and plots for 05_task1_define_regions.sh, one cell type. Each plot is a pdf and a png.
# usage: Rscript 05_task1_define_regions.R <03b tables dir> <04 peak calling dir> <task 1 output dir> <cell type> <window bp> <density quantile> <summit distance bp>

library(ggplot2)
theme_set(theme_bw())
options(scipen = 999)   # write 100000, never 1e+05

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7) {
    stop("usage: Rscript 05_task1_define_regions.R <03b tables dir> <04 peak calling dir> <task 1 output dir> <cell type> <window bp> <density quantile> <summit distance bp>")
}
qc_tables_dir <- args[1]
peak_calling_dir <- args[2]
out_dir <- args[3]
cell_type <- args[4]
window <- as.integer(args[5])
density_quantile <- as.numeric(args[6])
summit_distance <- as.integer(args[7])
if (is.na(window)) stop("window must be a whole number of bp")
if (is.na(density_quantile) || density_quantile <= 0 || density_quantile >= 1) {
    stop("density quantile must be a number between 0 and 1")
}
if (is.na(summit_distance) || summit_distance < 0) stop("summit distance must be a whole number of bp")
plots_dir <- file.path(out_dir, "plots")
cell_name <- gsub("_", " ", cell_type)


# ================================ PARAMETERS ================================
classes <- c("PBAF_only", "shared", "BAF_only")
class_colors <- c(PBAF_only = "#2a78d6", shared = "#eb6834", BAF_only = "#1baf7a")
# lighter tint of each "only" class, for the density-flag split
class_colors_light <- c(PBAF_only = "#86b6ef", shared = "#eb6834", BAF_only = "#8fd4b8")
# ARID2 in the PBAF color, SS18 in the BAF color
mark_colors <- c(ARID2 = "#2a78d6", SS18 = "#1baf7a")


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

# log2 enrichment of a library over the input in a window, each divided by its library's total reads
# (+1 so a window with no reads stays finite)
log2_enrichment <- function(reads, total, input_reads, input_total) {
    round(log2(((reads + 1) / total) / ((input_reads + 1) / input_total)), 4)
}

# ================================ 1. THE TWO LIBRARIES AND THEIR Q-VALUES ================================
# q kept as text so 0.00001 is not read as 1e-05
libraries <- read.delim(file.path(out_dir, "libraries.tsv"), colClasses = c(chosen_q = "character"))
factors <- libraries[libraries$mark != "Input", ]
# deeper: peaks from the downsampled library. shallower: the other factor
deeper <- factors$mark[factors$peak_call != "full_depth"]
shallower <- factors$mark[factors$peak_call == "full_depth"]
used_q <- paste0("ARID2 q ", factors$chosen_q[factors$mark == "ARID2"], ", SS18 q ",
                 factors$chosen_q[factors$mark == "SS18"])
depth_note <- paste0(deeper, " downsampled to ", shallower, "'s depth, peaks in 2 of 3 seeds")

# 03b: reads, duplication rate, NRF and NSC of each library. 04b: peaks, FRiP and fold enrichment at each q
qc <- read.delim(file.path(qc_tables_dir, "qc_summary.tsv"))
qvalues <- read.delim(file.path(peak_calling_dir, "qvalue_table.tsv"), colClasses = c(q = "character"))
choice <- merge(factors[, c("mark", "srr", "chosen_q")],
                qc[, c("srr", "fragments_final", "duplication_rate", "NRF", "NSC")], by = "srr")
choice <- merge(choice, qvalues[, c("srr", "q", "peaks", "frip", "median_fold_enrichment")], by = "srr")
choice$chosen <- as.numeric(choice$q) == as.numeric(choice$chosen_q)
# q-score = -log10 q, the scale of macs3's cutoff analysis
choice$qscore <- -log10(as.numeric(choice$q))
choice <- choice[order(choice$mark, choice$qscore), ]
write_tsv(choice[, c("mark", "srr", "q", "chosen", "fragments_final", "duplication_rate", "NRF", "NSC", "peaks",
                     "frip", "median_fold_enrichment")], "qvalue_choice.tsv")

# peaks, FRiP and fold enrichment at each q: one panel per number, one line per factor, a circle on the chosen q
labels <- data.frame(mark = choice$mark, q = factor(choice$q, levels = unique(choice$q)), chosen = choice$chosen)
metrics <- rbind(data.frame(labels, metric = "peaks", value = choice$peaks),
                 data.frame(labels, metric = "FRiP", value = choice$frip),
                 data.frame(labels, metric = "median fold enrichment", value = choice$median_fold_enrichment))
metrics$metric <- factor(metrics$metric, levels = c("peaks", "FRiP", "median fold enrichment"))
plot <- ggplot(metrics, aes(x = q, y = value, color = mark, group = mark)) +
    geom_line() +
    geom_point() +
    geom_point(data = metrics[metrics$chosen, ], shape = 1, size = 5) +
    scale_color_manual(values = mark_colors) +
    facet_wrap(~ metric, scales = "free_y") +
    labs(title = paste0(cell_name, ": ARID2 and SS18 peaks at each q-value (macs3, one call per q)"),
         subtitle = paste0("step 04's peak calls, at full depth\n",
                           "circle: the q the classes are made with (", used_q, ")"),
         x = "q-value cutoff", y = NULL, color = NULL)
save_plot(plot, "qvalue_choice", 11, 4)

# macs3's cutoff analysis, written by the q 0.05 job of 04a
curves <- data.frame()
for (i in 1:nrow(factors)) {
    curve <- read.delim(file.path(peak_calling_dir, "macs3", paste0(factors$srr[i], ".q0.05_cutoff_analysis.txt")))
    curve$mark <- factors$mark[i]
    curves <- rbind(curves, curve)
}
# below a q-score of 0.5 (q above 0.32) the peak count runs into the millions and hides the rest of the curve
curves <- curves[curves$qscore >= 0.5, ]
panels <- rbind(data.frame(mark = curves$mark, qscore = curves$qscore, metric = "peaks", value = curves$npeaks),
                data.frame(mark = curves$mark, qscore = curves$qscore, metric = "average peak length (bp)",
                           value = curves$avelpeak))
panels$metric <- factor(panels$metric, levels = c("peaks", "average peak length (bp)"))
plot <- ggplot(panels, aes(x = qscore, y = value)) +
    geom_line() +
    geom_vline(data = choice, aes(xintercept = qscore), linetype = "dotted") +
    geom_vline(data = choice[choice$chosen, ], aes(xintercept = qscore), color = "red") +
    facet_grid(metric ~ mark, scales = "free_y") +
    labs(title = paste0(cell_name, ": macs3 cutoff analysis, at full depth"),
         subtitle = paste0("dotted lines: the q-values called (0.05 to 0.00001)\n",
                           "red line: the q the classes are made with (", used_q, ")"),
         x = "q-score (-log10 q)", y = NULL)
save_plot(plot, "cutoff_analysis", 9, 6)


# ================================ 2. FRAGMENT LENGTH AND PEAK WIDTH (STEP 3B) ================================
xcor <- read.delim(file.path(qc_tables_dir, "chip_cross_correlation.tsv"), colClasses = c(est_frag_len = "character"))
# est_frag_len lists up to 3 candidates, best first: keep what is before the first comma
xcor$cross_correlation_fragment_length <- as.numeric(sub(",.*", "", xcor$est_frag_len))
fragment_length <- merge(factors[, c("mark", "srr", "macs3_fragment_length")],
                         xcor[, c("srr", "cross_correlation_fragment_length")], by = "srr")
fragment_length <- fragment_length[order(fragment_length$mark), c("mark", "srr", "macs3_fragment_length",
                                                                  "cross_correlation_fragment_length")]
# narrowPeak, no header: column 2 is the start, column 3 the end
for (i in 1:nrow(fragment_length)) {
    peaks <- read.delim(file.path(out_dir, "tmp", paste0(fragment_length$mark[i], ".peaks.narrowPeak")),
                        header = FALSE)
    fragment_length$median_peak_width[i] <- median(peaks$V3 - peaks$V2)
}
write_tsv(fragment_length, "fragment_length.tsv")


# ================================ 3. ARID2 AND SS18 SIGNAL AT EVERY REGION (STEP 3C) ================================
regions <- read.delim(file.path(out_dir, "regions.tsv"))
region_counts <- read.delim(file.path(out_dir, "tmp", "region_windows.counts.tsv"))
enrichment <- merge(regions[, c("region_id", "class")],
                    region_counts[, c("region_id", "arid2_reads", "ss18_reads", "input_reads")], by = "region_id")
enrichment$class <- factor(enrichment$class, levels = classes)
enrichment <- enrichment[order(enrichment$class, enrichment$region_id), ]

# log2 enrichment over the input
arid2_total <- libraries$reads[libraries$mark == "ARID2"]
ss18_total <- libraries$reads[libraries$mark == "SS18"]
input_total <- libraries$reads[libraries$mark == "Input"]
enrichment$arid2_log2_enrichment <- log2_enrichment(enrichment$arid2_reads, arid2_total, enrichment$input_reads, input_total)
enrichment$ss18_log2_enrichment <- log2_enrichment(enrichment$ss18_reads, ss18_total, enrichment$input_reads, input_total)

# flag the deeper factor's "only" class when the other factor's enrichment is at least
# the density_quantile of shared (shared is the empirical positive set). The shallower
# factor's "only" class is not tested. regions.tsv is unchanged.
if (length(deeper) != 1) stop("expected one downsampled factor in libraries.tsv")
if (deeper == "ARID2") {
    checked_class <- "PBAF_only"
    other_mark <- "SS18"
    other_col <- "ss18_log2_enrichment"
} else if (deeper == "SS18") {
    checked_class <- "BAF_only"
    other_mark <- "ARID2"
    other_col <- "arid2_log2_enrichment"
} else {
    stop("downsampled factor must be ARID2 or SS18")
}
shared_other <- enrichment[enrichment$class == "shared", other_col]
if (length(shared_other) == 0) stop("no shared regions to set the density floor")
density_threshold <- as.numeric(quantile(shared_other, density_quantile, names = FALSE, type = 7))
enrichment$other_like_shared <- NA
checked <- enrichment$class == checked_class
enrichment$other_like_shared[checked] <- enrichment[checked, other_col] >= density_threshold
write_tsv(enrichment, "enrichment_by_class.tsv")

n_checked <- sum(checked)
n_like_shared <- sum(enrichment$other_like_shared[checked], na.rm = TRUE)
n_not_like_shared <- n_checked - n_like_shared
write_tsv(data.frame(
    cell_type = cell_type,
    checked_class = checked_class,
    other_mark = other_mark,
    density_quantile = density_quantile,
    density_threshold = round(density_threshold, 4),
    regions_checked = n_checked,
    other_like_shared = n_like_shared,
    other_not_like_shared = n_not_like_shared,
    fraction_like_shared = round(n_like_shared / n_checked, 4)
), "only_class_density_flag.tsv")

# enrichment_medians.tsv: the median enrichment of each factor in each class
medians <- data.frame()
for (class_name in classes) {
    rows <- enrichment[enrichment$class == class_name, ]
    medians <- rbind(medians, data.frame(class = class_name, regions = nrow(rows),
                                         median_arid2_log2_enrichment = round(median(rows$arid2_log2_enrichment), 4),
                                         median_ss18_log2_enrichment = round(median(rows$ss18_log2_enrichment), 4)))
}
write_tsv(medians, "enrichment_medians.tsv")

# violins: the enrichment of each factor by class. One row per region and factor.
violins <- rbind(data.frame(class = enrichment$class, mark = "ARID2", value = enrichment$arid2_log2_enrichment),
                 data.frame(class = enrichment$class, mark = "SS18", value = enrichment$ss18_log2_enrichment))
violins$class <- factor(violins$class, levels = classes)
violins$mark <- factor(violins$mark, levels = c("ARID2", "SS18"))

# one Mann-Whitney U per pair of classes, within each factor. Unpaired: a class is a different set of
# regions. exact = FALSE: thousands of regions, and tied enrichments, have no exact null
class_pairs <- data.frame(class_1 = c("PBAF_only", "shared", "PBAF_only"),
                          class_2 = c("shared", "BAF_only", "BAF_only"))
tests <- data.frame()
for (mark_name in levels(violins$mark)) {
    rows <- violins[violins$mark == mark_name, ]
    for (i in 1:nrow(class_pairs)) {
        values_1 <- rows$value[rows$class == class_pairs$class_1[i]]
        values_2 <- rows$value[rows$class == class_pairs$class_2[i]]
        test <- wilcox.test(values_1, values_2, exact = FALSE)
        tests <- rbind(tests, data.frame(mark = mark_name, class_1 = class_pairs$class_1[i],
                                         class_2 = class_pairs$class_2[i], test = "Mann-Whitney U",
                                         n_1 = length(values_1), n_2 = length(values_2),
                                         median_1 = round(median(values_1), 4),
                                         median_2 = round(median(values_2), 4),
                                         statistic = unname(test$statistic), p = test$p.value))
    }
}
# three pairs within a factor, so the adjustment is within the factor and not across both panels
tests$p_adjusted <- NA
for (mark_name in unique(tests$mark)) {
    in_mark <- tests$mark == mark_name
    tests$p_adjusted[in_mark] <- p.adjust(tests$p[in_mark], method = "holm")
}
tests$p_adjustment <- "Holm within mark"
# p-values written as text: a fixed-notation 1e-40 is not readable, and scipen is set to avoid 1e+05
written_tests <- tests[, c("mark", "class_1", "class_2", "test", "n_1", "n_2", "median_1", "median_2",
                           "statistic", "p", "p_adjusted", "p_adjustment")]
written_tests$p <- ifelse(tests$p < 1e-16, "<1e-16", formatC(tests$p, format = "e", digits = 2))
written_tests$p_adjusted <- ifelse(tests$p_adjusted < 1e-16, "<1e-16",
                                   formatC(tests$p_adjusted, format = "e", digits = 2))
write_tsv(written_tests, "enrichment_class_tests.tsv")

plot <- ggplot(violins, aes(x = class, y = value, fill = class)) +
    geom_violin() +
    geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA) +
    scale_fill_manual(values = class_colors) +
    facet_wrap(~ mark) +
    labs(title = paste0(cell_name, ": ARID2 and SS18 enrichment over input"),
         subtitle = paste0("full-depth reads, ", window, " bp on each side of each summit\n",
                           "the classes themselves are the depth-matched peaks\n",
                           "Mann-Whitney U, Holm-adjusted within each factor, in enrichment_class_tests.tsv"),
         x = NULL, y = "log2 enrichment over input") +
    theme(legend.position = "none")
save_plot(plot, "enrichment_violins", 11, 6.5)

# override.aes: the legend keys would otherwise be as small and transparent as the points
rho <- cor(enrichment$arid2_log2_enrichment, enrichment$ss18_log2_enrichment, method = "spearman")
plot <- ggplot(enrichment, aes(x = arid2_log2_enrichment, y = ss18_log2_enrichment, color = class)) +
    geom_point(size = 0.3, alpha = 0.2) +
    scale_color_manual(values = class_colors) +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(title = paste0(cell_name, ": ARID2 against SS18 enrichment, Spearman ", round(rho, 2)),
         subtitle = "one point per region, across all classes",
         x = "ARID2 log2 enrichment over input", y = "SS18 log2 enrichment over input", color = NULL)
save_plot(plot, "enrichment_scatter", 9, 7)
# the classes cover each other in one panel
save_plot(plot + facet_wrap(~ class) + theme(legend.position = "none"), "enrichment_scatter_by_class", 12, 4.5)


# ================================ 4. CLASS SIZES ================================
# the rule the classes were made with, for the subtitles
rule <- paste0(used_q, ", at least 1 bp of overlap\n", depth_note)

# expand_limits leaves room for the count above the tallest bar
n_pbaf_only <- sum(regions$class == "PBAF_only")
n_shared <- sum(regions$class == "shared")
n_baf_only <- sum(regions$class == "BAF_only")
sizes <- data.frame(class = factor(classes, levels = classes), regions = c(n_pbaf_only, n_shared, n_baf_only))
plot <- ggplot(sizes, aes(x = class, y = regions, fill = class)) +
    geom_col() +
    geom_text(aes(label = regions), vjust = -0.3) +
    expand_limits(y = 1.06 * max(sizes$regions)) +
    scale_fill_manual(values = class_colors) +
    labs(title = paste("PBAF and BAF regions in", cell_name), subtitle = rule, x = NULL, y = "regions") +
    theme(legend.position = "none")
save_plot(plot, "class_sizes", 6, 5)

# stacked class sizes: the deeper factor's "only" class split by the density flag (3c)
like_label <- paste0(other_mark, " like shared")
not_label <- paste0(other_mark, " not like shared")
stack_rows <- data.frame()
for (class_name in classes) {
    n_class <- sum(enrichment$class == class_name)
    if (class_name == checked_class) {
        stack_rows <- rbind(stack_rows,
                            data.frame(class = class_name, stack = not_label, regions = n_not_like_shared),
                            data.frame(class = class_name, stack = like_label, regions = n_like_shared))
    } else {
        stack_rows <- rbind(stack_rows,
                            data.frame(class = class_name, stack = class_name, regions = n_class))
    }
}
stack_rows$class <- factor(stack_rows$class, levels = classes)
stack_levels <- c(not_label, like_label, setdiff(classes, checked_class))
stack_rows$stack <- factor(stack_rows$stack, levels = stack_levels)
stack_colors <- c(class_colors, setNames(class_colors[checked_class], not_label),
                  setNames(class_colors_light[checked_class], like_label))
stack_totals <- data.frame(class = factor(classes, levels = classes),
                           regions = c(n_pbaf_only, n_shared, n_baf_only))
quantile_pct <- paste0(round(100 * density_quantile), "th")
plot <- ggplot(stack_rows, aes(x = class, y = regions, fill = stack)) +
    geom_col() +
    geom_text(aes(label = ifelse(regions == 0, "", regions)),
              position = position_stack(vjust = 0.5), size = 3) +
    geom_text(data = stack_totals, aes(x = class, y = regions, label = regions),
              vjust = -0.3, inherit.aes = FALSE) +
    expand_limits(y = 1.08 * max(stack_totals$regions)) +
    scale_fill_manual(values = stack_colors) +
    labs(title = paste("PBAF and BAF regions in", cell_name),
         subtitle = paste0(rule, "\n", checked_class, " split: ", other_mark,
                           " enrichment at or above the ", quantile_pct,
                           " percentile of shared (", round(density_threshold, 2), ")"),
         x = NULL, y = "regions", fill = NULL)
save_plot(plot, "class_sizes_density_flag", 8, 5.5)

# summit rule (step 3b): the same classes when an overlap also has to have its two summits close
overlap_rules <- read.delim(file.path(out_dir, "class_sizes_overlap_rules.tsv"))
if (nrow(overlap_rules) != 2 || !("at_least_1bp" %in% overlap_rules$rule)) {
    stop("class_sizes_overlap_rules.tsv should have the 1 bp rule and one summit rule")
}
summit_rule <- overlap_rules$rule[overlap_rules$rule != "at_least_1bp"]
expected_rule <- paste0("at_least_1bp_and_summits_within_", summit_distance, "bp")
if (summit_rule != expected_rule) {
    stop("the summit rule in class_sizes_overlap_rules.tsv is not ", expected_rule)
}
main_rule <- overlap_rules[overlap_rules$rule == "at_least_1bp", ]
summit_row <- overlap_rules[overlap_rules$rule == summit_rule, ]
rule_labels <- c("at least 1 bp\n(the classes)",
                paste0("1 bp, and summits\nwithin ", summit_distance, " bp"))
sizes_by_rule <- rbind(data.frame(rule = overlap_rules$rule, class = "PBAF_only", regions = overlap_rules$PBAF_only),
                       data.frame(rule = overlap_rules$rule, class = "shared", regions = overlap_rules$shared),
                       data.frame(rule = overlap_rules$rule, class = "BAF_only", regions = overlap_rules$BAF_only))
sizes_by_rule$rule <- factor(sizes_by_rule$rule, levels = c("at_least_1bp", summit_rule), labels = rule_labels)
sizes_by_rule$class <- factor(sizes_by_rule$class, levels = classes)
plot <- ggplot(sizes_by_rule, aes(x = rule, y = regions, fill = class)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_text(aes(label = regions), position = position_dodge(width = 0.8), vjust = -0.3, size = 3) +
    expand_limits(y = 1.1 * max(sizes_by_rule$regions)) +
    scale_fill_manual(values = class_colors) +
    labs(title = paste0(cell_name, ": class sizes with the summit rule added"),
         subtitle = paste0(used_q, "\n", depth_note,
                           "\nsensitivity: a shared call also needs the two summits within ", summit_distance, " bp"),
         x = NULL, y = "regions", fill = NULL)
save_plot(plot, "class_sizes_summit_rule", 8, 5.5)

# q-value grid (step 3a): one heatmap per class, the chosen cell outlined. One row per cell and class
grid <- read.delim(file.path(out_dir, "class_sizes_qgrid.tsv"),
                   colClasses = c(arid2_q = "character", ss18_q = "character"))
grid$chosen <- as.numeric(grid$arid2_q) == as.numeric(factors$chosen_q[factors$mark == "ARID2"]) &
    as.numeric(grid$ss18_q) == as.numeric(factors$chosen_q[factors$mark == "SS18"])
# axis order is the order of the table, lenient q to strict
cell <- data.frame(arid2_q = factor(grid$arid2_q, levels = unique(grid$arid2_q)),
                   ss18_q = factor(grid$ss18_q, levels = unique(grid$ss18_q)), chosen = grid$chosen)
cells <- rbind(data.frame(cell, class = "PBAF_only", regions = grid$PBAF_only),
               data.frame(cell, class = "shared", regions = grid$shared),
               data.frame(cell, class = "BAF_only", regions = grid$BAF_only))
cells$class <- factor(cells$class, levels = classes)
plot <- ggplot(cells, aes(x = ss18_q, y = arid2_q, fill = regions)) +
    geom_tile() +
    geom_tile(data = cells[cells$chosen, ], fill = NA, color = "black", linewidth = 1) +
    geom_text(aes(label = regions), size = 3) +
    scale_fill_gradient(low = "white", high = "steelblue") +
    facet_wrap(~ class) +
    labs(title = paste0(cell_name, ": class sizes at every combination of q-values (at least 1 bp of overlap)"),
         subtitle = paste0("outlined: the q-values the classes are made with (", used_q, ")\n", depth_note),
         x = "SS18 q-value cutoff", y = "ARID2 q-value cutoff", fill = "regions")
save_plot(plot, "class_sizes_qgrid", 13, 4.5)

# depth and seed (step 3d): the class sizes of each run, and each "only" class as a fraction of its factor's peaks
depth <- read.delim(file.path(out_dir, "class_sizes_depth_matched.tsv"))
depth$run_name <- paste("downsampled, seed", depth$seed)
depth$run_name[depth$run == "full_depth"] <- "full depth"
depth$run_name[depth$run == "master"] <- "downsampled, 2 of 3 seeds (the classes)"
run <- factor(depth$run_name, levels = depth$run_name)
fractions <- "PBAF_only / ARID2 peaks, BAF_only / SS18 peaks"
bars <- rbind(data.frame(run, panel = "regions", class = "PBAF_only", value = depth$PBAF_only),
              data.frame(run, panel = "regions", class = "shared", value = depth$shared),
              data.frame(run, panel = "regions", class = "BAF_only", value = depth$BAF_only),
              data.frame(run, panel = fractions, class = "PBAF_only", value = depth$PBAF_only_fraction),
              data.frame(run, panel = fractions, class = "BAF_only", value = depth$BAF_only_fraction))
bars$class <- factor(bars$class, levels = classes)
bars$panel <- factor(bars$panel, levels = c("regions", fractions))
plot <- ggplot(bars, aes(x = run, y = value, fill = class)) +
    geom_col(position = "dodge") +
    geom_text(aes(label = value), position = position_dodge(width = 0.9), vjust = -0.3, size = 2.5) +
    scale_fill_manual(values = class_colors) +
    facet_wrap(~ panel, scales = "free_y") +
    labs(title = paste0(cell_name, ": classes with ", deeper, " at full depth, and downsampled to ", shallower,
                        "'s number of reads"),
         x = NULL, y = NULL, fill = NULL) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(plot, "class_sizes_depth_matched", 14, 5)


# ================================ 5. CHECKS ================================
if (!all(regions$chrom %in% paste0("chr", c(1:22, "X", "Y")))) {
    stop("a region is off chr1-22, X and Y")
}

# shared is counted from the ARID2 peaks, so the SS18 side is shared_ss18_side
if (n_pbaf_only + n_shared != main_rule$arid2_peaks) {
    stop("PBAF_only + shared is not the number of ARID2 peaks")
}
if (n_baf_only + main_rule$shared_ss18_side != main_rule$ss18_peaks) {
    stop("BAF_only + the SS18 peaks that are shared is not the number of SS18 peaks")
}
# the summit rule only drops pairs, so it cannot move peaks into shared
if (summit_row$PBAF_only + summit_row$shared != summit_row$arid2_peaks) {
    stop("under the summit rule, PBAF_only + shared is not the number of ARID2 peaks")
}
if (summit_row$BAF_only + summit_row$shared_ss18_side != summit_row$ss18_peaks) {
    stop("under the summit rule, BAF_only + the SS18 peaks that are shared is not the number of SS18 peaks")
}
if (summit_row$shared > main_rule$shared || summit_row$shared_ss18_side > main_rule$shared_ss18_side) {
    stop("the summit rule moved peaks into shared")
}

# the q-grid and the depth table should match the classes
chosen_cell <- grid[grid$chosen, ]
if (chosen_cell$PBAF_only != n_pbaf_only || chosen_cell$shared != n_shared || chosen_cell$BAF_only != n_baf_only) {
    stop("the chosen cell of the q-grid is not the main classification")
}
main_run <- depth[depth$run == "master", ]
if (main_run$PBAF_only != n_pbaf_only || main_run$shared != n_shared || main_run$BAF_only != n_baf_only) {
    stop("the master row of the depth table is not the main classification")
}

# samtools --subsample is close to the target, not exact (within 1%)
shallower_total <- min(arid2_total, ss18_total)
seed_reads <- depth$deeper_mark_reads[depth$run == "depth_matched"]
if (any(abs(seed_reads - shallower_total) / shallower_total >= 0.01)) {
    stop("a downsampled BAM is more than 1% off the shallower library's number of reads")
}

# the density flag is only on the deeper factor's "only" class, and the two parts add up
if (any(!is.na(enrichment$other_like_shared[enrichment$class != checked_class]))) {
    stop("the density flag was set on a class that is not the checked class")
}
if (any(is.na(enrichment$other_like_shared[enrichment$class == checked_class]))) {
    stop("a region in the checked class has no density flag")
}
if (n_like_shared + n_not_like_shared != n_checked) {
    stop("other_like_shared + other_not_like_shared is not the checked class")
}
if ((checked_class == "PBAF_only" && n_checked != n_pbaf_only) ||
        (checked_class == "BAF_only" && n_checked != n_baf_only)) {
    stop("the checked class count does not match the class sizes")
}

cat(paste0("[task1_define_regions][", cell_type, "]"), "Done -- tables in", out_dir, "and plots in", plots_dir, "\n")
