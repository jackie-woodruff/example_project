#!/usr/bin/env Rscript

# Tables and plots for 07_task3_motifs.sh, for one cell type. Each plot is saved as a pdf and a png.
#   1. comparisons.tsv, known_motifs.tsv, known_motifs_top.tsv, and the two top_motifs plots
#   2. denovo_motifs.tsv
#   3. selected_motifs.tsv and its plot
#   4. two_pass_motifs.tsv, and the plots motif_volcano and motif_dotplot
#   5. region_motifs.tsv
#   6. motif_spacing.tsv
#   7. checks that the counts in those tables agree
# usage: Rscript 07_task3_motifs.R <task 3 output dir> <cell type> <selected motifs table> <window bp>

library(ggplot2)
library(ggrepel)
theme_set(theme_bw())
options(scipen = 999)   # write 100000, never 1e+05

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]
cell_type <- args[2]
selected_path <- args[3]
motif_window <- as.numeric(args[4])
plots_dir <- file.path(out_dir, "plots")
cell_name <- gsub("_", " ", cell_type)   # "4L_melanoma" -> "4L melanoma"


# ================================ PARAMETERS ================================
classes <- c("PBAF_only", "shared", "BAF_only")
subsets <- c("PBAF_repressed", "PBAF_active")
target_sets <- c(classes, subsets)
# the pairs of sets that pass 2 compares, each in both directions. The first set is drawn on the right of the volcano.
set_pairs <- data.frame(first = c("PBAF_only", "PBAF_only", "shared", "PBAF_repressed"),
                        second = c("BAF_only", "shared", "BAF_only", "PBAF_active"))
# same class colors as the other tasks. Both parts of PBAF_only are blue. Background bars are grey.
set_colors <- c(PBAF_only = "#2a78d6", shared = "#eb6834", BAF_only = "#1baf7a", PBAF_repressed = "#2a78d6",
                 PBAF_active = "#86b6ef", background = "#c3c2b7")
q_cutoff <- 0.05          # enriched: HOMER's Benjamini q-value below this
n_top <- 10               # known motifs drawn for each run
n_label <- 5              # calls drawn for each run of the dot plot
n_volcano_label <- 5      # calls named on each side of a volcano panel, the smallest pass-2 p-values
max_log2_fold <- 3        # color scale stops at 8-fold (2^3)
max_minus_log10_p <- 400  # the volcano's y axis stops here; HOMER's -log10 p go past 2,500
# two matches closer than this are the same site ("same bases") in motif_spacing.tsv
min_distance <- 4


# ================================ FUNCTIONS ================================
save_plot <- function(plot, name, width, height) {
    ggsave(file.path(plots_dir, paste0(name, ".pdf")), plot, width = width, height = height)
    ggsave(file.path(plots_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
}

write_tsv <- function(table, name) {
    write.table(table, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

# column 4 of a BED in sets/ is the region id
read_ids <- function(set) {
    read.delim(file.path(out_dir, "sets", paste0(set, ".bed")), header = FALSE)$V4
}

# the rows of the regions table (section 5) that are in a set: a class, or one of the two parts of PBAF_only
set_rows <- function(set) {
    if (set %in% classes) {
        return(regions[regions$class == set, ])
    }
    return(regions[which(regions$subset == set), ])
}

# "T:17638.0(39.31%)" -> 39.31. Drop everything through "(", then drop from "%" on.
percent_in_brackets <- function(text) {
    as.numeric(sub("%.*", "", sub(".*\\(", "", text)))
}

# How many sequences HOMER actually used, from the run's log. The log lists them by GC bin:
#     bin    targets    background    weight
# and, further down, "100000 total sequences read".
count_sequences <- function(run) {
    log <- readLines(file.path(out_dir, "logs", paste0(run, ".log")))
    # a bin line is a tab and four numbers. The header row has words, so it does not match.
    bin_lines <- log[grepl("^\t[0-9]+\t[0-9]+\t[0-9]+\t[0-9.]+$", log)]
    bin_lines <- sub("^\t", "", bin_lines)
    bins <- read.delim(text = bin_lines, header = FALSE)
    read_line <- grep("total sequences read", log, value = TRUE)[1]
    data.frame(target_sequences = sum(bins$V2), background_sequences = sum(bins$V3),
               sequences_read = as.numeric(sub(" total sequences read", "", read_line)))
}


# ================================ 1. THE RUNS AND THEIR KNOWN MOTIFS ================================
runs <- read.delim(file.path(out_dir, "runs.tsv"), header = FALSE, col.names = c("targets", "background"))
runs$run <- paste0(runs$targets, ".vs_", runs$background)
# pass 1: a set against all ATAC-seq peaks. Pass 2: a set against the other set of a pair.
runs$pass <- 2
runs$pass[runs$background == "atac_peaks"] <- 1

# knownResults.txt: one row per library motif, best p-value first.
# Columns, by position: name, consensus, p-value, natural log of p, q-value,
# number and percent of targets with the motif, number and percent of background sequences with it.
# The "number of sequences" in the column title is back-calculated from a rounded percent, so it can be wrong.
# The sequence counts below come from the log instead.
comparisons <- data.frame()
known_motifs <- data.frame()
for (i in 1:nrow(runs)) {
    known <- read.delim(file.path(out_dir, "homer", runs$run[i], "knownResults.txt"), check.names = FALSE,
                        quote = "")
    target_percent <- as.numeric(sub("%", "", known[[7]]))
    background_percent <- as.numeric(sub("%", "", known[[9]]))
    # times more often in the targets than in the background. Empty when the background has none.
    fold_enrichment <- round(target_percent / background_percent, 2)
    fold_enrichment[background_percent == 0] <- NA
    known_motifs <- rbind(known_motifs, data.frame(
        run = runs$run[i], targets = runs$targets[i], background = runs$background[i],
        pass = runs$pass[i], rank = 1:nrow(known),
        motif = sub("/.*", "", known[[1]]), homer_name = known[[1]], consensus = known[[2]],
        # natural log to log10. The p-value itself (1e-3000) is too small for R to store.
        minus_log10_p = round(-known[[4]] / log(10), 1), q = known[[5]],
        target_percent, background_percent, fold_enrichment))
    comparisons <- rbind(comparisons, data.frame(
        run = runs$run[i], targets = runs$targets[i], background = runs$background[i],
        pass = runs$pass[i],
        target_regions = length(read_ids(runs$targets[i])), count_sequences(runs$run[i]),
        known_motifs_tested = nrow(known), known_motifs_enriched = sum(known[[5]] < q_cutoff)))
}
known_motifs$enriched <- known_motifs$q < q_cutoff
write_tsv(known_motifs, "known_motifs.tsv")
write_tsv(known_motifs[known_motifs$rank <= n_top, ], "known_motifs_top.tsv")

# one plot per pass: top motifs of each target set, targets in the set color and background in grey
pass_titles <- c("pass 1, background: all ATAC-seq peaks", "pass 2, background: the other set of the pair")
pass_file_names <- c("atac_peaks", "contrasting_set")
for (k in 1:2) {
    top <- known_motifs[known_motifs$pass == k & known_motifs$rank <= n_top, ]
    top$panel <- top$targets
    if (k == 2) {
        top$panel <- paste(top$targets, "against", top$background)
    }
    # two bars per motif
    bars <- rbind(
        data.frame(targets = top$targets, panel = top$panel, rank = top$rank, motif = top$motif,
                   bar = top$targets, percent = top$target_percent),
        data.frame(targets = top$targets, panel = top$panel, rank = top$rank, motif = top$motif,
                   bar = "background", percent = top$background_percent))
    # ggplot would sort the names. factor() keeps the set order, and puts rank 1 at the top
    # (the first level is drawn at the bottom).
    bars$panel <- factor(bars$panel, levels = unique(bars$panel[order(match(bars$targets, target_sets))]))
    bars$label <- paste0(bars$rank, ". ", bars$motif)
    bars$label <- factor(bars$label, levels = unique(bars$label[order(-bars$rank)]))
    bars$bar <- factor(bars$bar, levels = c("background", rev(target_sets)))
    plot <- ggplot(bars, aes(x = percent, y = label, fill = bar)) +
        geom_col(position = "dodge") +
        scale_fill_manual(values = set_colors) +
        facet_wrap(~ panel, nrow = 2, scales = "free") +
        labs(title = paste0(cell_name, ": top ", n_top, " known motifs, ", pass_titles[k]),
             subtitle = paste0("colored bar: the targets, grey bar: the background\nHOMER, ", motif_window,
                               " bp around each summit, motifs ranked by p-value"),
             x = "% of sequences with the motif", y = NULL) +
        theme(legend.position = "none")
    save_plot(plot, paste0("top_motifs.vs_", pass_file_names[k]), 5 * ceiling(nlevels(bars$panel) / 2), 8)
}


# ================================ 2. DE NOVO MOTIFS ================================
# Each homerResults/motif<n>.motif starts with one header line:
# consensus, the closest known motif ("BestGuess:<name>(<score>)"), the natural log of p,
# and "T:<n>(<percent>%),B:<n>(<percent>%),P:<p-value>".
denovo_motifs <- data.frame()
for (i in 1:nrow(runs)) {
    motif_dir <- file.path(out_dir, "homer", runs$run[i], "homerResults")
    motif_files <- list.files(motif_dir, pattern = "^motif[0-9]+\\.motif$")
    if (length(motif_files) == 0) {
        next
    }
    for (n in 1:length(motif_files)) {
        header <- strsplit(readLines(file.path(motif_dir, paste0("motif", n, ".motif")), n = 1), "\t")[[1]]
        best_guess <- sub(".*BestGuess:", "", header[2])
        pieces <- strsplit(header[6], ",")[[1]]
        denovo_motifs <- rbind(denovo_motifs, data.frame(
            run = runs$run[i], targets = runs$targets[i], background = runs$background[i],
            pass = runs$pass[i], rank = n, consensus = sub(">", "", header[1]),
            best_match = sub("\\([^(]*\\)$", "", best_guess),
            similarity = as.numeric(sub("\\)", "", sub(".*\\(", "", best_guess))),
            minus_log10_p = round(-as.numeric(header[4]) / log(10), 1),
            target_percent = percent_in_brackets(pieces[1]),
            background_percent = percent_in_brackets(pieces[2])))
    }
}
write_tsv(denovo_motifs, "denovo_motifs.tsv")

comparisons$denovo_motifs <- 0
for (i in 1:nrow(comparisons)) {
    comparisons$denovo_motifs[i] <- sum(denovo_motifs$run == comparisons$run[i])
}
write_tsv(comparisons, "comparisons.tsv")

# HOMER drops a target when its GC bin has no background sequence. Say so when that is more than 1% of the set.
left_out <- comparisons$target_regions - comparisons$target_sequences
for (i in which(left_out > 0.01 * comparisons$target_regions)) {
    cat(paste0("[task3_motifs][", cell_type, "]"), "HOMER left out", left_out[i], "of the",
        comparisons$target_regions[i], "targets of", comparisons$run[i], "\n")
}


# ================================ 3. THE SELECTED MOTIFS ================================
motif_table <- read.delim(selected_path, quote = "")
selected <- known_motifs[known_motifs$homer_name %in% motif_table$homer_name, ]
selected$label <- motif_table$label[match(selected$homer_name, motif_table$homer_name)]
write_tsv(selected[, c("label", "run", "targets", "background", "pass", "rank", "minus_log10_p", "q",
                       "enriched", "target_percent", "background_percent", "fold_enrichment")],
          "selected_motifs.tsv")

# Color is the log2 fold, and only for an enriched motif. Cap at max_log2_fold.
# No background sequence means no fold; those cells get the darkest color. Everything else is white.
selected$log2_fold <- log2(selected$fold_enrichment)
selected$log2_fold[is.na(selected$log2_fold)] <- max_log2_fold
selected$log2_fold[selected$log2_fold > max_log2_fold] <- max_log2_fold
selected$log2_fold[!selected$enriched] <- 0
selected$cell <- paste0(round(selected$target_percent, 1), "%", ifelse(selected$enriched, " *", ""))
# one panel per target set, one column per background of that set
selected$targets <- factor(selected$targets, levels = target_sets)
selected$background <- factor(selected$background, levels = c("atac_peaks", target_sets))
selected$label <- factor(selected$label, levels = rev(motif_table$label))   # ggplot draws the first level at the bottom
plot <- ggplot(selected, aes(x = background, y = label, fill = log2_fold)) +
    geom_tile(color = "white") +
    geom_text(aes(label = cell), size = 3) +
    scale_fill_gradient(low = "white", high = "#e34948", limits = c(0, max_log2_fold)) +
    scale_x_discrete(labels = c(atac_peaks = "all ATAC-seq peaks")) +
    facet_grid(. ~ targets, scales = "free_x", space = "free_x") +
    labs(title = paste0(cell_name, ": the motifs the paper names, in each run"),
         subtitle = paste0("panel: the target set, column: its background (pass 1: all ATAC-seq peaks, ",
                           "pass 2: the other set of a pair)\nnumber: % of the targets with the motif; ",
                           "* and color: enriched, HOMER q < ", q_cutoff),
         x = NULL, y = NULL, fill = paste0("log2 fold\nenrichment\n(0 to ", max_log2_fold, ")")) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank())
save_plot(plot, "selected_motifs", 14, 5.5)


# ================================ 4. THE TWO PASSES ================================
# A motif is called for a set against another set when HOMER's q-value is below q_cutoff in pass 1 (the set against
# all ATAC-seq peaks) and in pass 2 (the set against the other set). Motifs are matched between the passes by
# HOMER's full name: the short names are not all different. One motif (RORgt) is in the library twice with the same
# numbers, so its second row is dropped.
two_pass_motifs <- data.frame()
for (i in which(runs$pass == 2)) {
    pass2 <- known_motifs[known_motifs$run == runs$run[i], ]
    pass2 <- pass2[!duplicated(pass2$homer_name), ]
    pass1 <- known_motifs[known_motifs$run == paste0(runs$targets[i], ".vs_atac_peaks"), ]
    pass1 <- pass1[match(pass2$homer_name, pass1$homer_name), ]
    two_pass_motifs <- rbind(two_pass_motifs, data.frame(
        targets = runs$targets[i], other_set = runs$background[i], motif = pass2$motif, homer_name = pass2$homer_name,
        pass1_target_percent = pass1$target_percent, pass1_background_percent = pass1$background_percent,
        pass1_fold_enrichment = pass1$fold_enrichment, pass1_minus_log10_p = pass1$minus_log10_p, pass1_q = pass1$q,
        pass2_target_percent = pass2$target_percent, pass2_background_percent = pass2$background_percent,
        pass2_fold_enrichment = pass2$fold_enrichment, pass2_minus_log10_p = pass2$minus_log10_p, pass2_q = pass2$q,
        called = pass1$q < q_cutoff & pass2$q < q_cutoff))
}
write_tsv(two_pass_motifs, "two_pass_motifs.tsv")

# the number of calls of each pass 2 run
for (i in which(runs$pass == 2)) {
    in_run <- two_pass_motifs$targets == runs$targets[i] & two_pass_motifs$other_set == runs$background[i]
    cat(paste0("[task3_motifs][", cell_type, "]"), runs$run[i], ":", sum(two_pass_motifs$called[in_run]),
        "calls of", sum(in_run), "motifs\n")
}

# The volcano: one panel per pair, every motif once. HOMER tests one direction, so each pair was run both ways and
# a motif is drawn from the direction in which its p-value is smaller (the first set when they are equal).
volcano <- data.frame()
for (k in 1:nrow(set_pairs)) {
    first <- set_pairs$first[k]
    second <- set_pairs$second[k]
    in_first <- two_pass_motifs[two_pass_motifs$targets == first & two_pass_motifs$other_set == second, ]
    in_second <- two_pass_motifs[two_pass_motifs$targets == second & two_pass_motifs$other_set == first, ]
    in_second <- in_second[match(in_first$homer_name, in_second$homer_name), ]
    # a motif enriched in both directions: not hidden, but named here
    both_ways <- in_first$motif[in_first$pass2_q < q_cutoff & in_second$pass2_q < q_cutoff]
    if (length(both_ways) > 0) {
        cat(paste0("[task3_motifs][", cell_type, "]"), "enriched in both directions of", first, "and", second, ":",
            both_ways, "\n")
    }
    first_wins <- in_first$pass2_minus_log10_p >= in_second$pass2_minus_log10_p
    point <- in_first
    point[!first_wins, ] <- in_second[!first_wins, ]
    point$winner <- ifelse(first_wins, first, second)
    # times more often in the winning set than in the other set, to the right for the first set and to the left
    # for the second. No sequence of the other set with the motif: the largest fold. In none of the two: 1.
    fold <- point$pass2_target_percent / point$pass2_background_percent
    fold[is.nan(fold)] <- 1
    log2_fold <- pmin(pmax(log2(fold), -max_log2_fold), max_log2_fold)
    point$x <- ifelse(first_wins, log2_fold, -log2_fold)
    point$y <- pmin(point$pass2_minus_log10_p, max_minus_log10_p)
    # the title reads in the same order as the plot: the left-hand set, then the right-hand set
    point$panel <- paste0(second, " (left) and ", first, " (right)")
    # outline: the color of the set when enriched in pass 2, grey when not. Filled: also enriched in pass 1, a call.
    point$outline <- ifelse(point$pass2_q < q_cutoff, point$winner, "background")
    point$filling <- ifelse(point$called, point$winner, NA)
    # named: calls only, the ones with the smallest pass-2 p-values, five on each side
    paper_label <- motif_table$label[match(point$homer_name, motif_table$homer_name)]
    point$label <- ifelse(is.na(paper_label), point$motif, paper_label)
    point$named <- FALSE
    for (side in c(first, second)) {
        side_i <- which(point$called & point$winner == side)
        side_i <- side_i[order(-point$pass2_minus_log10_p[side_i])]
        point$named[head(side_i, n_volcano_label)] <- TRUE
    }
    volcano <- rbind(volcano, point)
}
volcano$panel <- factor(volcano$panel, levels = unique(volcano$panel))
plot <- ggplot(volcano, aes(x = x, y = y, color = outline, fill = filling)) +
    geom_vline(xintercept = 0, color = "grey60", linewidth = 0.3) +
    geom_point(shape = 21, size = 1.8, stroke = 0.6) +
    geom_text_repel(data = volcano[volcano$named, ], aes(label = label), color = "black", size = 2.8,
                    max.overlaps = Inf, min.segment.length = 0, segment.size = 0.2, box.padding = 0.3) +
    scale_color_manual(values = set_colors) +
    scale_fill_manual(values = set_colors, na.value = NA) +
    facet_wrap(~ panel, nrow = 2) +
    labs(title = paste0(cell_name, ": which motifs tell two sets apart (pass 2)"),
         subtitle = paste0("one point per known motif, from the direction of the pair with the smaller p-value\n",
                           "colored: HOMER q < ", q_cutoff, " in pass 2; filled: also q < ", q_cutoff,
                           " against the ATAC-seq peaks (a call)\nnamed: the ",
                           n_volcano_label, " calls with the smallest p-value on each side; the fold stops at ", 2^max_log2_fold,
                           " times and -log10 p at ", max_minus_log10_p),
         x = "log2 (% of the set with the motif / % of the other set)", y = "HOMER -log10 p") +
    theme(legend.position = "none")
save_plot(plot, "motif_volcano", 14, 11)

# The dot plot: the calls only. Rows: the paper's motifs, then the first calls of each pass 2 run.
calls <- two_pass_motifs[two_pass_motifs$called, ]
dot_rows <- motif_table$homer_name
for (i in which(runs$pass == 2)) {
    in_run <- calls[calls$targets == runs$targets[i] & calls$other_set == runs$background[i], ]
    in_run <- in_run[order(-in_run$pass2_minus_log10_p), ]
    dot_rows <- c(dot_rows, head(in_run$homer_name, n_label))
}
dot_rows <- unique(dot_rows)
# the name of a row: the paper's label, or HOMER's short name for a motif the paper does not name
row_names <- known_motifs$motif[match(dot_rows, known_motifs$homer_name)]
paper_label <- motif_table$label[match(dot_rows, motif_table$homer_name)]
row_names[!is.na(paper_label)] <- paper_label[!is.na(paper_label)]
names(row_names) <- dot_rows
dots <- calls[calls$homer_name %in% dot_rows, ]
# color: the fold over the other set. No sequence of the other set with the motif: the darkest.
dots$log2_fold <- log2(dots$pass2_fold_enrichment)
dots$log2_fold[is.na(dots$log2_fold)] <- max_log2_fold
dots$log2_fold[dots$log2_fold > max_log2_fold] <- max_log2_fold
dots$targets <- factor(dots$targets, levels = target_sets)
dots$other_set <- factor(dots$other_set, levels = target_sets)
# ggplot draws the first level at the bottom. drop = FALSE keeps a motif of the paper that is not called anywhere.
dots$homer_name <- factor(dots$homer_name, levels = rev(dot_rows))
plot <- ggplot(dots, aes(x = other_set, y = homer_name, size = pass2_target_percent, color = log2_fold)) +
    geom_point() +
    scale_color_gradient(low = "#f7c4c3", high = "#e34948", limits = c(0, max_log2_fold)) +
    scale_y_discrete(labels = row_names, drop = FALSE) +
    facet_wrap(~ targets, nrow = 1, scales = "free_x") +
    labs(title = paste0(cell_name, ": the motifs called for each set (pass 2)"),
         subtitle = paste0("panel: the set the motif is called for, column: the set it is compared with\n",
                           "a dot is a call: q < ", q_cutoff, " in pass 2 and in pass 1\n",
                           "rows: the paper's motifs, then the first ", n_label, " calls of each run"),
         x = "against", y = NULL, size = "% of the set's\nregions with\nthe motif",
         color = paste0("log2 fold\nover the other set\n(0 to ", max_log2_fold, ")")) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(plot, "motif_dotplot", 11, 1.5 + 0.22 * length(dot_rows))


# ================================ 5. REGION MOTIFS ================================
regions <- data.frame()
for (class in classes) {
    regions <- rbind(regions, data.frame(region_id = read_ids(class), class))
}
regions$subset <- NA
for (subset in subsets) {
    regions$subset[regions$region_id %in% read_ids(subset)] <- subset
}

# one row per match. A region has the motif when it has at least one match.
matches <- read.delim(file.path(out_dir, "motif_matches.tsv"), check.names = FALSE, quote = "")
for (i in 1:nrow(motif_table)) {
    with_motif <- matches$PositionID[matches[["Motif Name"]] == motif_table$homer_name[i]]
    regions[[paste0(motif_table$label[i], "_motif")]] <- regions$region_id %in% with_motif
}
write_tsv(regions, "region_motifs.tsv")


# ================================ 6. SPACING ================================
# The 21 pairs of the seven selected motifs, in the order of the table. HOMER's names are the full names.
motif_pairs <- data.frame()
for (i in 1:(nrow(motif_table) - 1)) {
    for (j in (i + 1):nrow(motif_table)) {
        motif_pairs <- rbind(motif_pairs, data.frame(
            motif_1 = motif_table$label[i], motif_2 = motif_table$label[j],
            name_1 = motif_table$homer_name[i], name_2 = motif_table$homer_name[j]))
    }
}
motif_pairs$pair <- paste(motif_pairs$motif_1, "+", motif_pairs$motif_2)

# The middle of each match, in bp from the summit (Offset 0 is the summit base). A match on the plus strand starts at
# its Offset and one on the minus strand ends there; Sequence is the plus strand in both cases.
match_length <- nchar(matches$Sequence)
left_end <- ifelse(matches$Strand == "+", matches$Offset, matches$Offset - (match_length - 1))
matches$middle <- left_end + floor(match_length / 2)

# The distance between two motifs in a region: the smallest distance between a match of one and a match of the other
# that is at least min_distance. A region where every distance is smaller is in the first bin, "same bases".
# Bins: same bases, 4 to 9 bp, then 10 bp bins up to 199 bp, the longest distance two matches in the window can have.
bin_starts <- c(min_distance, seq(10, 190, by = 10))
bin_names <- c("same bases", "4-9", paste0(seq(10, 190, by = 10), "-", seq(19, 199, by = 10)))
spacing <- data.frame()
for (set in target_sets) {
    set_matches <- matches[matches$PositionID %in% read_ids(set), ]
    for (p in 1:nrow(motif_pairs)) {
        match_1 <- set_matches[set_matches[["Motif Name"]] == motif_pairs$name_1[p], c("PositionID", "middle")]
        match_2 <- set_matches[set_matches[["Motif Name"]] == motif_pairs$name_2[p], c("PositionID", "middle")]
        # every match of motif 1 next to every match of motif 2, in the same region
        together <- merge(match_1, match_2, by = "PositionID", suffixes = c("_1", "_2"))
        together$distance <- abs(together$middle_1 - together$middle_2)
        far <- together[together$distance >= min_distance, ]
        smallest <- as.vector(tapply(far$distance, far$PositionID, min))
        if (any(smallest >= 200)) stop("two matches of ", motif_pairs$pair[p], " are 200 bp or more apart")
        in_bin <- table(factor(findInterval(smallest, bin_starts), levels = 1:length(bin_starts)))
        n_same_bases <- length(unique(together$PositionID)) - length(smallest)
        spacing <- rbind(spacing, data.frame(
            targets = set, motif_1 = motif_pairs$motif_1[p], motif_2 = motif_pairs$motif_2[p],
            distance_bin = bin_names, regions = c(n_same_bases, as.vector(in_bin))))
    }
}
write_tsv(spacing, "motif_spacing.tsv")


# ================================ 7. CHECKS ================================
# percent of a class with a selected motif, counted from the matches, next to the percent HOMER reports in pass 1
class_check <- selected[selected$pass == 1 & selected$targets %in% classes, ]
class_check$from_matches <- NA
for (i in 1:nrow(class_check)) {
    column <- paste0(class_check$label[i], "_motif")
    class_check$from_matches[i] <- 100 * mean(regions[regions$class == class_check$targets[i], column])
}

# pass 1 is every target set once. Pass 2 is every pair in both directions once.
pass_1_sets <- runs$targets[runs$pass == 1]
if (length(pass_1_sets) != length(target_sets) || !setequal(pass_1_sets, target_sets)) {
    stop("pass 1 is not every target set against the ATAC-seq peaks once")
}
pair_runs <- c(paste0(set_pairs$first, ".vs_", set_pairs$second), paste0(set_pairs$second, ".vs_", set_pairs$first))
if (sum(runs$pass == 2) != length(pair_runs) || !setequal(runs$run[runs$pass == 2], pair_runs)) {
    stop("pass 2 is not every pair of sets in both directions once")
}
if (length(unique(comparisons$known_motifs_tested)) != 1) stop("the runs did not test the same number of known motifs")
same_total <- comparisons$target_sequences + comparisons$background_sequences == comparisons$sequences_read
if (!all(same_total)) stop("the targets and the background of a run do not add up to the sequences HOMER read")
if (!all(comparisons$target_sequences <= comparisons$target_regions)) {
    stop("HOMER used more target sequences than a set has regions")
}
if (nrow(selected) != nrow(motif_table) * nrow(runs)) {
    stop("a selected motif is not in HOMER's library, or is there twice")
}
# every pass 2 run has each known motif once in two_pass_motifs.tsv, and every volcano panel has one point for each
n_motifs <- length(unique(known_motifs$homer_name))
for (i in which(runs$pass == 2)) {
    in_run <- two_pass_motifs$targets == runs$targets[i] & two_pass_motifs$other_set == runs$background[i]
    if (sum(in_run) != n_motifs) stop(runs$run[i], " does not have every known motif once in two_pass_motifs.tsv")
}
if (!all(table(volcano$panel) == n_motifs)) stop("a volcano panel does not have one point for every known motif")
if (any(duplicated(regions$region_id))) stop("a region is in the table twice")
if (sum(!is.na(regions$subset)) != sum(regions$class == "PBAF_only")) {
    stop("PBAF_repressed + PBAF_active is not PBAF_only")
}
if (!all(regions$class[!is.na(regions$subset)] == "PBAF_only")) {
    stop("a region outside PBAF_only is in a subset")
}
if (!all(matches$PositionID %in% regions$region_id)) stop("a match of motif_matches.tsv is not in a region")
if (!all(abs(class_check$from_matches - class_check$target_percent) < 0.5)) {
    stop("the matches and HOMER disagree on the percent of regions with a motif")
}
# the bins of a pair add up to the regions of the set that have both motifs
for (set in target_sets) {
    rows <- set_rows(set)
    for (p in 1:nrow(motif_pairs)) {
        both <- sum(rows[[paste0(motif_pairs$motif_1[p], "_motif")]] & rows[[paste0(motif_pairs$motif_2[p], "_motif")]])
        bins <- spacing$regions[spacing$targets == set & spacing$motif_1 == motif_pairs$motif_1[p] &
                                spacing$motif_2 == motif_pairs$motif_2[p]]
        if (sum(bins) != both) {
            stop("the bins of motif_spacing.tsv do not add up to the regions with both motifs of ", set,
                 ", ", motif_pairs$pair[p])
        }
    }
}

cat(paste0("[task3_motifs][", cell_type, "]"), "Done -- tables in", out_dir, "and plots in", plots_dir, "\n")
