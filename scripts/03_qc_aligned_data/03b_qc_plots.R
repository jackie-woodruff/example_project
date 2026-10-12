#!/usr/bin/env Rscript

# QC plots for 03b_qc_aligned_data_summary.sh, each saved as a pdf and a png
#   1. library_complexity: NRF, PBC1 and PBC2 of every ChIP-seq, ChIC and ATAC-seq sample
#   2. chip_nsc: the cross-correlation curve of every ChIP-seq sample, with its NSC calculation
#   3. atac_fragment_length, atac_fragment_length_log: fragment-length distribution of every ATAC sample
#   4. chic_chip_fragment_length: the same for the ChIC and paired-end ChIP-seq samples
# usage: Rscript 03b_qc_plots.R <mapping table> <03a output dir> <03b output dir>

library(ggplot2)
theme_set(theme_bw())

args <- commandArgs(trailingOnly = TRUE)
mapping_file <- args[1]
per_sample_dir <- args[2]
summary_dir <- args[3]
tables_dir <- file.path(summary_dir, "tables")
plots_dir <- file.path(summary_dir, "plots")


# ================================ FUNCTIONS ================================
# Picard's insert-size histograms of several samples, stacked: sample, fragment length, and the % of the
# sample's fragments at that length (so samples of different depth share a scale)
# the histogram is in the same file as Picard's metrics, from the line that starts with "insert_size"
read_histograms <- function(samples) {
    histograms <- data.frame()
    for (i in 1:nrow(samples)) {
        path <- file.path(per_sample_dir, "fragment_length", paste0(samples$srr[i], ".insert_size_metrics.txt"))
        first_line <- grep("^insert_size", readLines(path))
        histogram <- read.delim(path, skip = first_line - 1)[, 1:2]
        colnames(histogram) <- c("length", "fragments")
        histogram$percent <- 100 * histogram$fragments / sum(histogram$fragments)
        histogram$srr <- samples$srr[i]
        histograms <- rbind(histograms, histogram)
    }
    merge(histograms, samples, by = "srr")
}

# save a plot as a pdf and a 300-dpi png (size in inches)
save_plot <- function(plot, name, width, height) {
    ggsave(file.path(plots_dir, paste0(name, ".pdf")), plot, width = width, height = height)
    ggsave(file.path(plots_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
}


# ================================ SAMPLES ================================
mapping <- read.delim(mapping_file, colClasses = "character")
colnames(mapping)[colnames(mapping) == "SRA_ID"] <- "srr"

# name of a sample in the plots, e.g. "NHEM ARID2", "NHEM REST sgNTC 1", "4L ATAC BRM014_1h 2"
mapping$cell <- ifelse(mapping$cell_type == "4L_melanoma", "4L", mapping$cell_type)
mapping$name <- paste(mapping$cell, mapping$mark)
not_wt <- mapping$condition != "WT"
mapping$name[not_wt] <- paste(mapping$name[not_wt], mapping$condition[not_wt])
has_replicate <- mapping$replicate != ""
mapping$name[has_replicate] <- paste(mapping$name[has_replicate], mapping$replicate[has_replicate])
mapping$sample <- paste0(mapping$name, " (", mapping$srr, ")")

# sample order in every plot: NHEM before 4L, then by name
mapping$cell_order <- ifelse(mapping$cell_type == "NHEM", 1, 2)
mapping <- mapping[, c("srr", "cell", "mark", "condition", "replicate", "assay", "layout", "name", "sample",
                       "cell_order")]


# ================================ 1. LIBRARY COMPLEXITY ================================
# one panel per metric, one bar per sample, a dashed line at ENCODE's value
# ENCODE: NRF > 0.9, PBC1 > 0.9, PBC2 > 10 (ChIP-seq; ChIC is read against it too) or > 3 (ATAC-seq)
complexity <- read.delim(file.path(tables_dir, "library_complexity.tsv"))
complexity <- merge(mapping, complexity[, c("srr", "NRF", "PBC1", "PBC2")], by = "srr")
# SE / PE in the label: single-end NRF and PBC run lower than paired-end at equal complexity
complexity$label <- paste(complexity$name, ifelse(complexity$layout == "PAIRED", "(PE)", "(SE)"))
# samples of one assay next to each other; a factor keeps the bars and the legend in this order
complexity$assay <- factor(complexity$assay, levels = c("ChIP-seq", "ChIC", "ATAC-seq"))
complexity <- complexity[order(complexity$assay, complexity$cell_order, complexity$name), ]
complexity$label <- factor(complexity$label, levels = unique(complexity$label))

# one row per sample and metric
samples <- complexity[, c("label", "assay")]
metrics <- rbind(data.frame(samples, metric = "NRF", value = complexity$NRF),
                 data.frame(samples, metric = "PBC1", value = complexity$PBC1),
                 data.frame(samples, metric = "PBC2", value = complexity$PBC2))
encode <- data.frame(metric = c("NRF", "PBC1", "PBC2", "PBC2"), value = c(0.9, 0.9, 10, 3))

plot <- ggplot(metrics, aes(x = label, y = value, fill = assay)) +
    geom_col() +
    geom_hline(data = encode, aes(yintercept = value), linetype = "dashed") +
    facet_grid(metric ~ ., scales = "free_y") +
    labs(title = "Library complexity (ENCODE NRF / PBC1 / PBC2), filtered reads before duplicate removal",
         subtitle = "dashed lines: ENCODE's values (NRF and PBC1: 0.9; PBC2: 10 for ChIP-seq, 3 for ATAC-seq)",
         x = NULL, y = NULL, fill = NULL) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
save_plot(plot, "library_complexity", 14, 9)


# ================================ 2. NSC OF EVERY CHIP-SEQ SAMPLE ================================
# NSC = cross-correlation at the fragment length / its minimum (ENCODE: > 1.05)
cc <- read.delim(file.path(tables_dir, "chip_cross_correlation.tsv"))
cc <- merge(mapping, cc, by = "srr")
# corr_est_frag_len lists up to 3 candidates, best first: keep what is before the first comma
cc$corr_frag_len <- as.numeric(sub(",.*", "", cc$corr_est_frag_len))
cc$nsc <- cc$corr_frag_len / cc$min_corr
cc$encode <- ifelse(cc$nsc > 1.05, "NSC > 1.05", "NSC at or below 1.05")
# panel title: the sample and its NSC calculation
cc$panel <- paste0(cc$sample, "\n", sprintf("NSC = %.4f / %.4f = %.3f", cc$corr_frag_len, cc$min_corr, cc$nsc))
# panel order: the input first in each cell type
cc <- cc[order(cc$cell_order, cc$mark != "Input", cc$name), ]
cc$panel <- factor(cc$panel, levels = cc$panel)

# every sample's curve (strand shift x, correlation y), stacked
curves <- data.frame()
for (i in 1:nrow(cc)) {
    curve <- read.delim(file.path(per_sample_dir, "cross_correlation", paste0(cc$srr[i], ".cross_correlation.tsv")))
    curve$srr <- cc$srr[i]
    curves <- rbind(curves, curve)
}
curves <- merge(curves, cc[, c("srr", "panel", "encode")], by = "srr")

n_columns <- 5
n_rows <- ceiling(nrow(cc) / n_columns)
plot <- ggplot(curves, aes(x = x, y = y)) +
    geom_line(aes(colour = encode)) +
    geom_hline(data = cc, aes(yintercept = corr_frag_len), colour = "orange", linetype = "dashed") +
    geom_hline(data = cc, aes(yintercept = min_corr), colour = "blue", linetype = "dashed") +
    scale_colour_manual(values = c("NSC > 1.05" = "black", "NSC at or below 1.05" = "red")) +
    facet_wrap(~ panel, ncol = n_columns, scales = "free_y") +
    labs(title = "Strand cross-correlation of every ChIP-seq sample",
         subtitle = paste("NSC = correlation at the fragment length (orange line) / minimum correlation (blue line).",
                          "ENCODE: NSC > 1.05"),
         x = "strand shift (bp)", y = "cross-correlation", colour = NULL) +
    theme(legend.position = "top")
save_plot(plot, "chip_nsc", 18, 3 * n_rows)


# ================================ 3. ATAC FRAGMENT LENGTH ================================
# one colour per cell type + condition, dashed line for replicate 2
# grey: the ranges ENCODE's pipeline looks for the nucleosome-free, mono- and di-nucleosome peaks in
atac <- mapping[mapping$assay == "ATAC-seq", ]
atac$group <- paste(atac$cell, atac$condition)
atac$replicate[atac$replicate == ""] <- "1"
fragments <- read_histograms(atac)

plot <- ggplot(fragments, aes(x = length, y = percent, colour = group, linetype = replicate, group = srr)) +
    annotate("rect", xmin = 20, xmax = 90, ymin = 0, ymax = Inf, fill = "grey85") +
    annotate("rect", xmin = 120, xmax = 250, ymin = 0, ymax = Inf, fill = "grey85") +
    annotate("rect", xmin = 300, xmax = 500, ymin = 0, ymax = Inf, fill = "grey85") +
    geom_line() +
    coord_cartesian(xlim = c(0, 1000)) +
    labs(title = "ATAC-seq fragment length (filtered, deduplicated pairs)",
         subtitle = paste("grey: ENCODE's ranges for the nucleosome-free (20-90 bp), mono- (120-250)",
                          "and di-nucleosome (300-500) peaks"),
         x = "fragment length (bp)", y = "% of fragments", colour = NULL)
save_plot(plot, "atac_fragment_length", 10, 5)
# the same on a log y-axis, which shows the di- and tri-nucleosome peaks
# (R warns about infinite values: lengths with 0 fragments have no logarithm and are left out of the lines)
save_plot(plot + scale_y_log10(), "atac_fragment_length_log", 10, 5)


# ================================ 4. CHIC AND PAIRED-END CHIP-SEQ FRAGMENT LENGTH ================================
# x-axis to 500 bp: Bowtie2's default maximum fragment length, which 02 keeps for ChIP-seq and ChIC
paired <- mapping[mapping$layout == "PAIRED" & mapping$assay != "ATAC-seq", ]
paired$panel <- ifelse(paired$assay == "ChIC", "ChIC (CUT&RUN)", "paired-end ChIP-seq")
fragments <- read_histograms(paired)

plot <- ggplot(fragments, aes(x = length, y = percent, colour = sample)) +
    geom_line() +
    facet_wrap(~ panel, ncol = 1, scales = "free_y") +
    coord_cartesian(xlim = c(0, 500)) +
    labs(title = "Fragment length (filtered, deduplicated pairs)",
         x = "fragment length (bp)", y = "% of fragments", colour = NULL)
save_plot(plot, "chic_chip_fragment_length", 10, 8)

cat("[qc_plots] Done -- plots in", plots_dir, "\n")
