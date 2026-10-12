#!/usr/bin/env Rscript

# Tables, statistics and plots for 06b_task2_characterize_regions.sh, for one cell type; each plot is saved as a pdf
# and a png
#   1. every region and control site with the signal of each track around its peak centre
#   2. promoter or distal (ChIPseeker): feature_distribution.tsv, plot feature_distribution
#   3. signal by class: plots signal_core, signal_extra, signal_H3K27me3 and signal_ATAC, and the Mann-Whitney U
#      tests of tests.tsv (raw p, fold change, and Benjamini-Hochberg within each family)
#   4. the repressed subset of PBAF_only: repressed_by_class.tsv, island_by_tss.tsv, subset_summary.tsv
#   5. the null check (not in the paper): null_check.tsv, null_check_matches.tsv, plot null_check
#   6. region_annotation.tsv, tests.tsv
#   7. average profiles (plots profile_classes, profile_subsets) and the colour scales of the heatmaps
#   8. checks: every region has a signal and an annotation
# usage: Rscript 06b_task2_characterize_regions.R <task 1 output dir of the cell type> <gene annotation dir>
#        <task 2 output dir of the cell type> <bp on each side of a peak centre in the matrices> <cell type>

library(ggplot2)
library(GenomicRanges)
library(AnnotationDbi)
library(ChIPseeker)
theme_set(theme_bw())
options(scipen = 999)   # write 100000, never 1e+05

args <- commandArgs(trailingOnly = TRUE)
task1_dir <- args[1]
annotation_dir <- args[2]
out_dir <- args[3]
flank <- as.numeric(args[4])
cell_type <- args[5]
tmp_dir <- file.path(out_dir, "tmp")
plots_dir <- file.path(out_dir, "plots")
# the cell type as it is written in the plot titles: "NHEM", "4L melanoma"
cell_name <- gsub("_", " ", cell_type)


# ================================ PARAMETERS ================================
classes <- c("PBAF_only", "shared", "BAF_only")
# one colour per class, the same in every plot of every task (blue, orange, green); the control sites are grey
class_colours <- c(PBAF_only = "#2a78d6", shared = "#eb6834", BAF_only = "#1baf7a", CTRL = "#c3c2b7")
# the two parts of PBAF_only are both blue: PBAF_active is the lighter step Task 1 uses for a part of PBAF_only
subset_colours <- c(PBAF_repressed = "#2a78d6", PBAF_active = "#86b6ef")
# the four histone marks of the exercise's table
core_marks <- c("H3K27ac", "H3K4me3", "H3K4me1", "H3K27me3")
# added to the signal before the log2, so a region without signal stays on the plot (paper)
pseudocount <- 1
# promoter: within this many bp of a transcript's TSS (paper)
promoter_distance <- 1000
# the colour scale of a heatmap track ends at this many times the track's highest average signal
heatmap_zmax_factor <- 2
# null check: a region and its control site are in the same bin of GC content (steps of this width) ...
gc_step <- 0.05
# ... and in the same bin of ATAC signal: the regions' ATAC signal cut into this many equal groups (deciles)
atac_bins <- 10
seed <- 1
# null check: a class is in islands more than its control sites when the odds ratio is above 1 and p is below this
alpha <- 0.05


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

# one row of tests.tsv: Mann-Whitney U test of the signal of two groups (the paper's test). The fold change is the
# mean signal of group 1 over the mean signal of group 2, as in the paper's Fig. 1E. p is the raw p-value;
# p_bh is added once every test of a family exists
mann_whitney_row <- function(family, measure, group_1, group_2, values_1, values_2) {
    test <- wilcox.test(values_1, values_2)
    data.frame(family, measure, test = "Mann-Whitney U", group_1, group_2, n_1 = length(values_1),
               n_2 = length(values_2), median_1 = median(values_1), median_2 = median(values_2),
               mean_1 = round(mean(values_1), 2), mean_2 = round(mean(values_2), 2),
               fold_change = round(mean(values_1) / mean(values_2), 4),
               statistic = unname(test$statistic), p = test$p.value)
}

# plotProfile's table (two header lines, then one row per track and group of regions: the average signal in
# every bin) as one row per track, group and bin
read_profile <- function(name) {
    wide <- read.delim(file.path(out_dir, "matrices", paste0(name, ".profile.tsv")), skip = 2, header = FALSE)
    n_bins <- ncol(wide) - 2
    bin_width <- 2 * flank / n_bins
    long <- data.frame()
    for (i in 1:nrow(wide)) {
        long <- rbind(long, data.frame(track = wide$V1[i], group = wide$V2[i],
                                       position = -flank + bin_width * (1:n_bins - 0.5),
                                       signal = unlist(wide[i, 3:ncol(wide)])))
    }
    # the tracks and the groups keep the order of the table
    long$track <- factor(long$track, levels = unique(wide$V1))
    long$group <- factor(long$group, levels = unique(wide$V2))
    long
}


# ================================ 1. REGIONS, CONTROL SITES AND THEIR SIGNAL ================================
# samples.tsv (written by the bash script): mark, srr, role
samples <- read.delim(file.path(out_dir, "samples.tsv"))
marks <- samples$mark[samples$mark != "Input"]
# the supporting samples of this cell type (4L melanoma has no CTCF sample)
extra_marks <- samples$mark[samples$role == "extra"]

regions <- read.delim(file.path(task1_dir, "regions.tsv"))
# the paper's CTRL sites: the ATAC-seq peaks that overlap no region (bash script)
control <- read.delim(file.path(out_dir, "control_sites.bed"), header = FALSE,
                      col.names = c("chrom", "start", "end", "id", "score", "strand"))

# sites: one row per region (chrom / start / end are its anchor peak), then one row per control site
sites <- rbind(
    data.frame(id = regions$region_id, group = regions$class, chrom = regions$chrom, start = regions$start,
               end = regions$end),
    data.frame(id = control$id, group = "CTRL", chrom = control$chrom, start = control$start, end = control$end))
sites$group <- factor(sites$group, levels = c(classes, "CTRL"))
is_control <- sites$group == "CTRL"

# signal.matrix.gz (deepTools computeMatrix): one header line, then one row per region or control site. A row is 6
# columns that describe the site (the 4th is its id), then two numbers per track in the order of samples.tsv: the
# RPGC signal added up over the bases before the peak centre, and over the bases after it
signal_matrix <- read.delim(gzfile(file.path(out_dir, "matrices", "signal.matrix.gz")), skip = 1, header = FALSE)
row <- match(sites$id, signal_matrix$V4)
for (i in 1:nrow(samples)) {
    before <- signal_matrix[row, 6 + 2 * i - 1]
    after <- signal_matrix[row, 6 + 2 * i]
    sites[[paste0(samples$mark[i], "_signal")]] <- round(before + after, 2)
}


# ================================ 2. PROMOTER OR DISTAL ================================
# ChIPseeker on the anchor peaks, as the paper annotated its peaks. One annotatePeak call per class, so that
# ChIPseeker's own bar plot (the paper's Fig. S1B) shows the classes next to each other
txdb <- loadDb(file.path(annotation_dir, "gencode_v50.txdb.sqlite"))
genes <- read.delim(file.path(annotation_dir, "genes.tsv"))
annotations <- list()
annotated <- data.frame()
features <- data.frame()
for (class in classes) {
    rows <- regions[regions$class == class, ]
    # BED starts count from 0 and GRanges starts from 1
    peaks <- GRanges(seqnames = rows$chrom, ranges = IRanges(start = rows$start + 1, end = rows$end),
                     id = rows$region_id)
    annotations[[class]] <- annotatePeak(peaks, TxDb = txdb, tssRegion = c(-promoter_distance, promoter_distance),
                                         verbose = FALSE)
    annotated <- rbind(annotated, as.data.frame(annotations[[class]]))
    # annoStat: ChIPseeker's own count of the features, as the percentage of the peaks
    stat <- annotations[[class]]@annoStat
    features <- rbind(features, data.frame(class, regions = nrow(rows), feature = stat$Feature,
                                           percent = round(stat$Frequency, 2)))
}
write_tsv(features, "feature_distribution.tsv")

plot <- plotAnnoBar(annotations) +
    labs(title = paste0(cell_name, ": where the regions of each class lie"),
         subtitle = "ChIPseeker on the anchor peaks, GENCODE v50\npromoter = within 1 kb of a TSS")
save_plot(plot, "feature_distribution", 9, 4)

# ChIPseeker's annotation without the detail in brackets: "Intron (ENST.../ENSG..., intron 1 of 5)" -> "Intron"
annotated$annotation <- sub(" \\(.*", "", annotated$annotation)
row <- match(sites$id, annotated$id)
sites$annotation <- annotated$annotation[row]
sites$distance_to_tss <- annotated$distanceToTSS[row]
sites$nearest_gene_id <- annotated$geneId[row]
sites$nearest_gene_name <- genes$gene_name[match(sites$nearest_gene_id, genes$gene_id)]
# ChIPseeker calls a peak "Promoter" when the nearest transcript TSS is within tssRegion of it
sites$promoter <- sites$annotation == "Promoter"


# ================================ 3. SIGNAL BY CLASS ================================
# the paper plotted the computeMatrix scores of its regions on a log2 scale with a pseudocount, and tested the
# groups with the Mann-Whitney U test
in_class <- sites[!is_control, ]

# violins: the signal of each mark in the three classes. One row per region and mark
signal <- data.frame()
for (mark in c(core_marks, extra_marks)) {
    signal <- rbind(signal, data.frame(group = in_class$group, mark = mark,
                                       value = log2(in_class[[paste0(mark, "_signal")]] + pseudocount)))
}
signal$mark <- factor(signal$mark, levels = c(core_marks, extra_marks))

for (panel in c("core", "extra")) {
    if (panel == "core") {
        panel_marks <- core_marks
        plot_name <- "signal_core"
        plot_title <- paste0(cell_name, ": histone marks by class")
        plot_width <- 12
    } else {
        panel_marks <- extra_marks
        plot_name <- "signal_extra"
        plot_title <- paste0(cell_name, ": the other marks and factors, by class")
        plot_width <- 14
    }
    plot <- ggplot(signal[signal$mark %in% panel_marks, ], aes(x = group, y = value, fill = group)) +
        geom_violin() +
        geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
        scale_fill_manual(values = class_colours) +
        facet_wrap(~ mark, nrow = 1, scales = "free_y") +
        labs(title = plot_title,
             subtitle = paste0("RPGC signal added up over the peak centre +/- ", flank / 1000, " kb"),
             x = NULL, y = "log2(signal + 1)") +
        theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
    save_plot(plot, plot_name, plot_width, 5)
}

# Mann-Whitney U: class against class, for every mark
class_pairs <- list(c("PBAF_only", "shared"), c("PBAF_only", "BAF_only"), c("shared", "BAF_only"))
tests <- data.frame()
for (mark in c(core_marks, extra_marks)) {
    column <- paste0(mark, "_signal")
    for (pair in class_pairs) {
        tests <- rbind(tests, mann_whitney_row("classes", paste(mark, "signal"), pair[1], pair[2],
                                               sites[sites$group == pair[1], column],
                                               sites[sites$group == pair[2], column]))
    }
}

# H3K27me3 (paper, Fig. 1E and S1H): the regions that overlap an H3K27me3 island (their ids are written by the
# bash script), and all regions
sites$H3K27me3_island <- sites$id %in% readLines(file.path(tmp_dir, "all_peaks.in_H3K27me3_island.txt"))
in_island <- sites[!is_control & sites$H3K27me3_island, ]
h3k27me3 <- rbind(
    data.frame(group = in_island$group, regions = "regions that overlap an H3K27me3 island",
               value = log2(in_island$H3K27me3_signal + pseudocount)),
    data.frame(group = in_class$group, regions = "all regions", value = log2(in_class$H3K27me3_signal + pseudocount)))
h3k27me3$regions <- factor(h3k27me3$regions, levels = unique(h3k27me3$regions))
plot <- ggplot(h3k27me3, aes(x = group, y = value, fill = group)) +
    geom_violin() +
    geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
    scale_fill_manual(values = class_colours) +
    facet_wrap(~ regions) +
    labs(title = paste0(cell_name, ": H3K27me3 by class"),
         subtitle = paste0("RPGC signal added up over the peak centre +/- ", flank / 1000, " kb"),
         x = NULL, y = "log2(H3K27me3 signal + 1)") +
    theme(legend.position = "none")
save_plot(plot, "signal_H3K27me3", 9, 5)

# the same three pairs of classes, on the regions that overlap an island. A pair is left out when one of its
# classes has no such region
for (pair in class_pairs) {
    values_1 <- in_island$H3K27me3_signal[in_island$group == pair[1]]
    values_2 <- in_island$H3K27me3_signal[in_island$group == pair[2]]
    if (length(values_1) > 0 && length(values_2) > 0) {
        tests <- rbind(tests, mann_whitney_row("regions in an H3K27me3 island", "H3K27me3 signal", pair[1], pair[2],
                                               values_1, values_2))
    }
}

# ATAC (paper, Fig. 2B): the three classes next to the control sites
atac <- data.frame(group = factor(sites$group, levels = c("CTRL", classes)),
                   value = log2(sites$ATAC_signal + pseudocount))
plot <- ggplot(atac, aes(x = group, y = value, fill = group)) +
    geom_boxplot(outlier.size = 0.2) +
    scale_fill_manual(values = class_colours) +
    labs(title = paste0(cell_name, ": ATAC signal by class"),
         subtitle = paste0("CTRL: ATAC-seq peaks that overlap no region\n",
                           "RPGC signal added up over the peak centre +/- ", flank / 1000, " kb"),
         x = NULL, y = "log2(ATAC signal + 1)") +
    theme(legend.position = "none")
save_plot(plot, "signal_ATAC", 7, 5)

for (class in classes) {
    tests <- rbind(tests, mann_whitney_row("ATAC against the control sites", "ATAC signal", class, "CTRL",
                                           sites$ATAC_signal[sites$group == class], sites$ATAC_signal[is_control]))
}


# ================================ 4. THE REPRESSED SUBSET OF PBAF_ONLY ================================
# repressed PBAF regions are the PBAF regions whose peak overlaps an H3K27me3 peak (paper, Fig. 1F and S2B). The
# bash script made the overlap: PBAF_repressed.peaks.bed holds the PBAF_only regions with one
repressed_ids <- read.delim(file.path(out_dir, "PBAF_repressed.peaks.bed"), header = FALSE)$V4
sites$subset <- NA
sites$subset[sites$group == "PBAF_only"] <- "PBAF_active"
sites$subset[sites$id %in% repressed_ids] <- "PBAF_repressed"
sites$REST_peak <- sites$id %in% readLines(file.path(tmp_dir, "all_peaks.in_REST_peak.txt"))

# how many regions of each class overlap an H3K27me3 island
repressed_by_class <- data.frame()
for (class in classes) {
    rows <- sites[sites$group == class, ]
    repressed_by_class <- rbind(repressed_by_class, data.frame(
        class, regions = nrow(rows), in_H3K27me3_island = sum(rows$H3K27me3_island),
        fraction = round(mean(rows$H3K27me3_island), 4)))
}
write_tsv(repressed_by_class, "repressed_by_class.tsv")

# the same island rate, split in two: regions whose peak is within promoter_distance of a TSS (ChIPseeker's
# Promoter call) and the rest. This is a count, not a matched test: the null check is still unmatched for
# distance to a TSS
island_by_tss <- data.frame()
for (class in classes) {
    rows <- sites[sites$group == class, ]
    for (position in c("within_1kb", "distal")) {
        # which() drops a region whose promoter call is missing; the check below then stops
        keep <- if (position == "within_1kb") which(rows$promoter) else which(!rows$promoter)
        chosen <- rows[keep, ]
        island_by_tss <- rbind(island_by_tss, data.frame(
            class, position, tss_cutoff_bp = promoter_distance, regions = nrow(chosen),
            in_H3K27me3_island = sum(chosen$H3K27me3_island),
            fraction = if (nrow(chosen) == 0) NA else round(mean(chosen$H3K27me3_island), 4)))
    }
}
by_class <- tapply(island_by_tss$regions, island_by_tss$class, sum)
if (any(by_class[classes] != repressed_by_class$regions)) {
    stop("the within-1kb and distal counts do not add up to the class")
}
write_tsv(island_by_tss, "island_by_tss.tsv")

island_by_tss$position <- factor(island_by_tss$position, levels = c("within_1kb", "distal"))
position_colours <- c(within_1kb = "#2a78d6", distal = "#c3c2b7")
plot <- ggplot(island_by_tss, aes(x = class, y = fraction, fill = position)) +
    geom_col(position = "dodge") +
    geom_text(aes(label = sprintf("%.3f", fraction)), position = position_dodge(width = 0.9), vjust = -0.3) +
    expand_limits(y = 1.08 * max(island_by_tss$fraction)) +
    scale_fill_manual(values = position_colours, labels = c("within 1 kb of a TSS", "distal")) +
    labs(title = paste0(cell_name, ": regions in an H3K27me3 island, by distance to a TSS"),
         subtitle = paste0("within 1 kb: ChIPseeker promoter (TSS +/- ", promoter_distance / 1000, " kb)\n",
                           "distal: the other regions of the class"),
         x = NULL, y = "fraction in an H3K27me3 island", fill = NULL)
save_plot(plot, "island_by_tss", 8, 5)

# the two subsets: their size, and how many of their regions are at a promoter or overlap a REST peak
n_pbaf_only <- sum(sites$group == "PBAF_only")
subset_summary <- data.frame()
for (subset in names(subset_colours)) {
    rows <- sites[which(sites$subset == subset), ]
    subset_summary <- rbind(subset_summary, data.frame(
        subset, regions = nrow(rows), fraction_of_PBAF_only = round(nrow(rows) / n_pbaf_only, 4),
        at_promoter = sum(rows$promoter), fraction_at_promoter = round(mean(rows$promoter), 4),
        in_REST_peak = sum(rows$REST_peak), fraction_in_REST_peak = round(mean(rows$REST_peak), 4)))
}
write_tsv(subset_summary, "subset_summary.tsv")

# Mann-Whitney U: PBAF_repressed against PBAF_active, for every track
repressed <- sites[which(sites$subset == "PBAF_repressed"), ]
active <- sites[which(sites$subset == "PBAF_active"), ]
for (mark in marks) {
    column <- paste0(mark, "_signal")
    tests <- rbind(tests, mann_whitney_row("subsets", paste(mark, "signal"), "PBAF_repressed", "PBAF_active",
                                           repressed[[column]], active[[column]]))
}


# ================================ 5. THE NULL CHECK ================================
# not in the paper: are the regions of a class in an H3K27me3 island more often than control sites that are as
# accessible and have the same GC content? The control sites are open chromatin without ARID2 or SS18: the paper's
# CTRL sites that overlap no peak of either factor at q 0.05 (bash script)
candidate_ids <- read.delim(file.path(tmp_dir, "null_candidates.bed"), header = FALSE)$V4
sites$candidate <- sites$id %in% candidate_ids
# GC content of the window the signal is taken from, for every region and candidate (bash script)
gc <- read.delim(file.path(tmp_dir, "site_windows.gc.tsv"))
sites$gc <- gc$gc[match(sites$id, gc$id)]

# a region and its control site are in the same bin of GC content (steps of gc_step) and of ATAC signal. The cut
# points of the ATAC signal are the deciles of the regions; two deciles with the same value are one cut point.
# atac_bin is 0 below the first cut point, 1 from the first to the second, and so on
sites$gc_bin <- floor(sites$gc / gc_step)
atac_cuts <- unique(quantile(sites$ATAC_signal[!is_control], probs = (1:(atac_bins - 1)) / atac_bins))
sites$atac_bin <- findInterval(sites$ATAC_signal, atac_cuts)
sites$bin <- paste(sites$gc_bin, sites$atac_bin)

# the draw: one control site per region, from the candidates of the region's bin. Each class draws on its own, so
# a control site can serve two classes but never two regions of one class. In a bin with fewer candidates than
# regions every candidate is used, and the regions that get one are drawn at random too
set.seed(seed)
matches <- data.frame()
for (class in classes) {
    for (bin in sort(unique(sites$bin[sites$group == class]))) {
        region_ids <- sites$id[sites$group == class & sites$bin == bin]
        candidate_ids <- sites$id[sites$candidate & sites$bin == bin]
        n <- min(length(region_ids), length(candidate_ids))
        if (n > 0) {
            matches <- rbind(matches, data.frame(class, region_id = sample(region_ids, n),
                                                 control_id = sample(candidate_ids, n)))
        }
    }
}
if (!all(classes %in% matches$class)) {
    stop("a class has no region with a matched control site")
}
# the rows of sites that hold each matched region and its control site
matches$region_row <- match(matches$region_id, sites$id)
matches$control_row <- match(matches$control_id, sites$id)

# a control site is asked the region's question: does a window as wide as the region's peak, around the centre of
# the control site, overlap an H3K27me3 island? An overlap of 1 bp counts, as for the regions
islands <- read.delim(file.path(tmp_dir, "H3K27me3_islands.bed"), header = FALSE,
                      col.names = c("chrom", "start", "end"))
islands <- GRanges(seqnames = islands$chrom, ranges = IRanges(start = islands$start + 1, end = islands$end))
peak_width <- sites$end[matches$region_row] - sites$start[matches$region_row]
control_centre <- floor((sites$start[matches$control_row] + sites$end[matches$control_row]) / 2)
# the window as a BED start and end; a window that would start before the chromosome starts at 0
window_start <- control_centre - floor(peak_width / 2)
window_start[window_start < 0] <- 0
window_end <- window_start + peak_width
control_windows <- GRanges(seqnames = sites$chrom[matches$control_row],
                           ranges = IRanges(start = window_start + 1, end = window_end))
matches$region_in_island <- sites$H3K27me3_island[matches$region_row]
matches$control_in_island <- overlapsAny(control_windows, islands)

# one row per class: Fisher's exact test of the regions that have a control site against those control sites.
# more_than_null is yes when the odds ratio is above 1 and p is below alpha. The medians show how well the control
# sites match the regions
null_check <- data.frame()
for (class in classes) {
    rows <- matches[matches$class == class, ]
    test <- fisher.test(matrix(c(sum(rows$region_in_island), sum(!rows$region_in_island),
                                 sum(rows$control_in_island), sum(!rows$control_in_island)), nrow = 2))
    odds_ratio <- unname(test$estimate)
    null_check <- rbind(null_check, data.frame(
        class, regions = sum(sites$group == class), matched = nrow(rows),
        fraction_matched = round(nrow(rows) / sum(sites$group == class), 4),
        in_island = sum(rows$region_in_island), fraction = round(mean(rows$region_in_island), 4),
        control_in_island = sum(rows$control_in_island),
        control_fraction = round(mean(rows$control_in_island), 4),
        odds_ratio = round(odds_ratio, 3), ci_low = round(test$conf.int[1], 3),
        ci_high = round(test$conf.int[2], 3), p = test$p.value,
        more_than_null = ifelse(odds_ratio > 1 & test$p.value < alpha, "yes", "no"),
        median_atac_regions = median(sites$ATAC_signal[rows$region_row]),
        median_atac_controls = median(sites$ATAC_signal[rows$control_row]),
        median_gc_regions = round(median(sites$gc[rows$region_row]), 4),
        median_gc_controls = round(median(sites$gc[rows$control_row]), 4)))
}

# bars: the fraction of each class's regions in an island, next to the fraction of their control sites
bars <- rbind(data.frame(class = null_check$class, group = null_check$class, fraction = null_check$fraction),
              data.frame(class = null_check$class, group = "CTRL", fraction = null_check$control_fraction))
bars$class <- factor(bars$class, levels = classes)
bars$group <- factor(bars$group, levels = c(classes, "CTRL"))
plot <- ggplot(bars, aes(x = class, y = fraction, fill = group)) +
    geom_col(position = "dodge") +
    geom_text(aes(label = sprintf("%.3f", fraction)), position = position_dodge(width = 0.9), vjust = -0.3) +
    expand_limits(y = 1.08 * max(bars$fraction)) +
    scale_fill_manual(values = class_colours) +
    labs(title = paste0(cell_name, ": regions in an H3K27me3 island"),
         subtitle = "regions that have a matched control site\ngrey: those control sites (open, no ARID2 or SS18)",
         x = NULL, y = "fraction in an H3K27me3 island", fill = NULL)
save_plot(plot, "null_check", 8, 5)

# null_check_matches.tsv: every matched region with its control site
write_tsv(matches[, c("region_id", "class", "control_id", "region_in_island", "control_in_island")],
          "null_check_matches.tsv")


# ================================ 6. TABLES ================================
# region_annotation.tsv: one row per region, keyed by Task 1's region_id
region_annotation <- sites[!is_control, c("id", "group", "chrom", "start", "end", "annotation", "promoter",
                                          "distance_to_tss", "nearest_gene_id", "nearest_gene_name",
                                          paste0(samples$mark, "_signal"), "H3K27me3_island", "REST_peak",
                                          "subset")]
names(region_annotation)[1:2] <- c("region_id", "class")
write_tsv(region_annotation, "region_annotation.tsv")

# Benjamini-Hochberg within each family. The families are separate questions, so the three ATAC tests are not
# adjusted for the class-against-class tests. p stays the raw p-value; fold_change is already on the row
# adjust within each family, not across the whole table
tests$p_bh <- NA
for (family_name in unique(tests$family)) {
    in_family <- tests$family == family_name
    tests$p_bh[in_family] <- p.adjust(tests$p[in_family], method = "BH")
}
# the p-values are written as 1.23e-45: with scipen set, R would write out every zero
tests$p <- formatC(tests$p, format = "e", digits = 2)
tests$p_bh <- formatC(tests$p_bh, format = "e", digits = 2)
write_tsv(tests, "tests.tsv")

null_check$p <- formatC(null_check$p, format = "e", digits = 2)
write_tsv(null_check, "null_check.tsv")


# ================================ 7. AVERAGE PROFILES AND HEATMAP COLOUR SCALES ================================
# the average signal of each class in every bin around the peak centre (deepTools plotProfile's table). Each
# track has its own y-axis: the tracks differ too much in height to share one
profile <- read_profile("classes")
plot <- ggplot(profile, aes(x = position, y = signal, colour = group)) +
    geom_line() +
    scale_colour_manual(values = class_colours) +
    facet_wrap(~ track, ncol = 4, scales = "free_y") +
    labs(title = paste0(cell_name, ": average signal around the peak centres of each class"),
         x = "distance from the peak centre (bp)", y = "average signal (RPGC)", colour = NULL)
save_plot(plot, "profile_classes", 12, 8)

# the same for the two subsets of PBAF_only
subset_profile <- read_profile("subsets")
plot <- ggplot(subset_profile, aes(x = position, y = signal, colour = group)) +
    geom_line() +
    scale_colour_manual(values = subset_colours) +
    facet_wrap(~ track, ncol = 4, scales = "free_y") +
    labs(title = paste0(cell_name, ": average signal around the PBAF_only peak centres"),
         subtitle = "PBAF_repressed: the peak overlaps an H3K27me3 island\nPBAF_active: the other PBAF_only regions",
         x = "distance from the peak centre (bp)", y = "average signal (RPGC)", colour = NULL)
save_plot(plot, "profile_subsets", 12, 8)

# the top of each track's colour scale in the two heatmaps: a multiple of the highest average signal of the track
# in any class, so every track uses its whole scale. One line, in the order of the tracks, for plotHeatmap --zMax
zmax <- heatmap_zmax_factor * tapply(profile$signal, profile$track, max)
writeLines(paste(round(zmax, 2), collapse = " "), file.path(tmp_dir, "heatmap_zmax.txt"))


# ================================ 8. CHECKS ================================
# the signal matrix is read by column number: 6 columns for the site, then two per sample
if (ncol(signal_matrix) != 6 + 2 * nrow(samples)) {
    stop("the signal matrix does not have two columns per sample")
}
# a region that is not in the signal matrix, or that ChIPseeker dropped, would be NA here
if (any(is.na(sites[, paste0(samples$mark, "_signal")]))) {
    stop("a region or a control site has no signal for a sample")
}
if (any(is.na(sites$annotation[!is_control]))) {
    stop("ChIPseeker did not annotate every region")
}
# plotProfile's table is read by position too: one row per track and class
if (nlevels(profile$track) != nrow(samples) || nlevels(profile$group) != 3) {
    stop("the profile table of the classes does not have one row per track and class")
}

cat(paste0("[task2_characterize_regions][", cell_type, "]"), "Done -- tables in", out_dir, "and plots in", plots_dir,
    "\n")
