#!/usr/bin/env Rscript

# Elbow plots for 04b_peak_calling_chip_chic_summary.sh, saved as a pdf and a png
#   cutoff_analysis: macs3's cutoff analysis of every macs3 sample (peak count and average peak length at each
#   cutoff), with the q-values called and the sample's final q marked
# usage: Rscript 04b_cutoff_analysis_plots.R <mapping table> <04 ChIP-seq / ChIC peak calling dir>

library(ggplot2)
theme_set(theme_bw())
options(scipen = 999)   # write 100000, never 1e+05

args <- commandArgs(trailingOnly = TRUE)
mapping_file <- args[1]
peak_calling_dir <- args[2]
plots_dir <- file.path(peak_calling_dir, "plots")


# ================================ SAMPLES ================================
mapping <- read.delim(mapping_file, colClasses = "character")
colnames(mapping)[colnames(mapping) == "SRA_ID"] <- "srr"

# name of a sample in the plot, e.g. "NHEM ARID2 (SRR29904057)", "NHEM REST sgNTC 1 (SRR29904075)"
mapping$cell <- ifelse(mapping$cell_type == "4L_melanoma", "4L", mapping$cell_type)
mapping$name <- paste(mapping$cell, mapping$mark)
not_wt <- mapping$condition != "WT"
mapping$name[not_wt] <- paste(mapping$name[not_wt], mapping$condition[not_wt])
has_replicate <- mapping$replicate != ""
mapping$name[has_replicate] <- paste(mapping$name[has_replicate], mapping$replicate[has_replicate])
mapping$sample <- paste0(mapping$name, " (", mapping$srr, ")")
mapping$cell_order <- ifelse(mapping$cell_type == "NHEM", 1, 2)

# the macs3 calls, one row per SRR and q called (SICER2 has no cutoff analysis, so the histone marks have no plot)
calls <- read.delim(file.path(peak_calling_dir, "qvalue_table.tsv"))
calls <- calls[calls$caller == "macs3", c("srr", "q")]
# the final q of each SRR, as 04b used it for peaks/final/
final_q <- read.delim(file.path(peak_calling_dir, "final_qvalues_used.tsv"))
calls <- merge(calls, final_q, by = "srr")
calls$chosen <- calls$q == calls$final_q
# q-score = -log10 q, the scale of macs3's cutoff analysis
calls$qscore <- -log10(calls$q)

# sample order in the plot: NHEM before 4L, then by name
calls <- merge(calls, mapping[, c("srr", "name", "sample", "cell_order")], by = "srr")
calls <- calls[order(calls$cell_order, calls$name), ]
samples <- unique(calls[, c("srr", "sample")])


# ================================ CUTOFF ANALYSIS ================================
# macs3's cutoff analysis, written by the q 0.05 job of 04a: peak count and average peak length at each cutoff
curves <- data.frame()
for (i in 1:nrow(samples)) {
    curve <- read.delim(file.path(peak_calling_dir, "macs3", paste0(samples$srr[i], ".q0.05_cutoff_analysis.txt")))
    curve$sample <- samples$sample[i]
    curves <- rbind(curves, curve)
}
# below a q-score of 0.5 (q above 0.32) the peak count runs into the millions and hides the rest of the curve
curves <- curves[curves$qscore >= 0.5, ]

# two panels per sample, side by side: peaks, then average peak length
panels <- rbind(data.frame(sample = curves$sample, qscore = curves$qscore, metric = "peaks", value = curves$npeaks),
                data.frame(sample = curves$sample, qscore = curves$qscore, metric = "average peak length (bp)",
                           value = curves$avelpeak))
# factors keep the samples and the two panels in this order
panels$sample <- factor(panels$sample, levels = samples$sample)
panels$metric <- factor(panels$metric, levels = c("peaks", "average peak length (bp)"))
calls$sample <- factor(calls$sample, levels = samples$sample)

plot <- ggplot(panels, aes(x = qscore, y = value)) +
    geom_line() +
    geom_vline(data = calls, aes(xintercept = qscore), linetype = "dotted") +
    geom_vline(data = calls[calls$chosen, ], aes(xintercept = qscore), colour = "red") +
    facet_wrap(~ sample + metric, ncol = 4, scales = "free_y") +
    labs(title = "macs3 cutoff analysis of every macs3 sample",
         subtitle = "dotted lines: the q-values called (0.05 to 0.00001); red line: the sample's final q",
         x = "q-score (-log10 q)", y = NULL)
ggsave(file.path(plots_dir, "cutoff_analysis.pdf"), plot, width = 16, height = 18)
ggsave(file.path(plots_dir, "cutoff_analysis.png"), plot, width = 16, height = 18, dpi = 300)
