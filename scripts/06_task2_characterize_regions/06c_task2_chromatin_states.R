#!/usr/bin/env Rscript

# Tables and plots for 06c_task2_chromatin_states.sh, for one cell type; each plot is saved as a pdf and a png
#   1. the emissions of the model: emissions.tsv, plot emissions (the paper's Fig. S1C)
#   2. the names of the states, from data/chromhmm_state_labels.tsv. Without them the script ends here
#   3. the state of every region: region_states.tsv
#   4. the states of each class and of the genome: state_by_class.tsv, plot states (the paper's Fig. 1C)
# usage: Rscript 06c_task2_chromatin_states.R <task 1 output dir of the cell type> <output dir of the cell type>
#        <number of states> <cell type> <table of state labels>

library(ggplot2)
theme_set(theme_bw())
options(scipen = 999)   # write 100000, never 1e+05

args <- commandArgs(trailingOnly = TRUE)
task1_dir <- args[1]
out_dir <- args[2]
n_states <- as.numeric(args[3])
cell_type <- args[4]
labels_path <- args[5]
plots_dir <- file.path(out_dir, "plots")
# the cell type as it is written in the plot titles: "NHEM", "4L melanoma"
cell_name <- gsub("_", " ", cell_type)


# ================================ PARAMETERS ================================
classes <- c("PBAF_only", "shared", "BAF_only")
# the marks from top to bottom, as in the paper's Fig. S1C
mark_levels <- c("H3K4me1", "H3K27ac", "H3K4me3", "H3K27me3", "H3K9me3")
# the names the paper gives its states (Fig. 1C), and one colour for each. These are not the class colours; the
# last two are greys
state_levels <- c("Active Prom", "Inactive Prom", "Strong Enh", "Weak Enh", "H3K27me3", "H3K9me3", "Low signal")
state_colours <- c("#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948", "#8f8e85", "#deddd6")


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


# ================================ 1. EMISSIONS ================================
# emissions_<states>.txt (ChromHMM LearnModel): one row per state and one column per mark. A number is the
# probability that the mark is present in a bin of that state. The states are E1, E2, ... in the segments file
emissions <- read.delim(file.path(out_dir, "model", paste0("emissions_", n_states, ".txt")), check.names = FALSE)
names(emissions)[1] <- "state"
emissions$state <- paste0("E", emissions$state)
emissions[, mark_levels] <- round(emissions[, mark_levels], 4)

# the names of this cell type's states, if they have been written yet
labels <- read.delim(labels_path)
labels <- labels[labels$cell_type == cell_type, ]
emissions$label <- labels$label[match(emissions$state, labels$state)]
write_tsv(emissions[, c("state", "label", mark_levels)], "emissions.tsv")

# one row per state and mark for the plot. A state is written with its name once it has one
emission_rows <- data.frame()
for (mark in mark_levels) {
    emission_rows <- rbind(emission_rows, data.frame(state = emissions$state, label = emissions$label, mark = mark,
                                                     probability = emissions[[mark]]))
}
emission_rows$column <- ifelse(is.na(emission_rows$label), emission_rows$state,
                               paste0(emission_rows$state, "\n", emission_rows$label))
emission_rows$column <- factor(emission_rows$column, levels = unique(emission_rows$column))
# rev: ggplot draws the first level at the bottom
emission_rows$mark <- factor(emission_rows$mark, levels = rev(mark_levels))
plot <- ggplot(emission_rows, aes(x = column, y = mark, fill = probability)) +
    geom_tile(colour = "white") +
    scale_fill_gradient(low = "white", high = "#184f95", limits = c(0, 1)) +
    labs(title = paste0(cell_name, ": emissions of the ChromHMM model, ", n_states, " states"),
         subtitle = "probability that a mark is present in a 200 bp bin of the state",
         x = NULL, y = NULL, fill = "probability")
save_plot(plot, "emissions", 9, 4)


# ================================ 2. THE NAMES OF THE STATES ================================
# the states are named by hand from the emissions. Until every state has a name, the script ends here
if (any(is.na(emissions$label))) {
    cat(paste0("[task2_chromatin_states][", cell_type, "]"), "no name yet for", sum(is.na(emissions$label)),
        "states: write them in", labels_path, "\n")
    quit(status = 0)
}
if (!all(emissions$label %in% state_levels)) {
    stop("a state has a name that is not one of state_levels")
}


# ================================ 3. THE STATE OF EVERY REGION ================================
# region_states.tsv of the bash script: the state of the bin that holds the centre of each region's peak
regions <- read.delim(file.path(task1_dir, "regions.tsv"))
centre_states <- read.delim(file.path(out_dir, "tmp", "region_states.tsv"))
regions$state <- centre_states$state[match(regions$region_id, centre_states$region_id)]
regions$state_name <- labels$label[match(regions$state, labels$state)]
# a region on a contig that is not chr1-22, X or Y has no state: the model is not learned there
write_tsv(regions[, c("region_id", "class", "chrom", "start", "end", "state", "state_name")], "region_states.tsv")
with_state <- regions[!is.na(regions$state), ]


# ================================ 4. STATES BY CLASS ================================
# the regions of each class in each state, as a count and as a percentage of the class's regions that have a state
state_by_class <- data.frame()
for (class in classes) {
    rows <- with_state[with_state$class == class, ]
    for (state in state_levels) {
        n <- sum(rows$state_name == state)
        state_by_class <- rbind(state_by_class, data.frame(group = class, counted = "regions", state, n,
                                                           percent = round(100 * n / nrow(rows), 2)))
    }
}

# the genome: the bases of chr1-22, X and Y in each state. <cell type>_<states>_segments.bed (ChromHMM): chrom,
# start, end, state
segments <- read.delim(file.path(out_dir, "model", paste0(cell_type, "_", n_states, "_segments.bed")),
                       header = FALSE, col.names = c("chrom", "start", "end", "state"))
segments$state_name <- labels$label[match(segments$state, labels$state)]
if (any(is.na(segments$state_name))) {
    stop("a state of the segments file has no name")
}
# as.numeric: the genome has more bases than R's largest integer
segments$bases <- as.numeric(segments$end - segments$start)
for (state in state_levels) {
    n <- sum(segments$bases[segments$state_name == state])
    state_by_class <- rbind(state_by_class, data.frame(group = "genome", counted = "bases", state, n,
                                                       percent = round(100 * n / sum(segments$bases), 2)))
}
write_tsv(state_by_class, "state_by_class.tsv")

# horizontal bars: the groups from top to bottom, and the states from left to right in the order of the legend
# (reverse = TRUE: the first state of the legend is drawn first, at the left)
groups <- c(classes, "genome")
state_by_class$state <- factor(state_by_class$state, levels = state_levels)
plot <- ggplot(state_by_class, aes(x = percent, y = group, fill = state)) +
    geom_col(colour = "white", position = position_stack(reverse = TRUE)) +
    scale_y_discrete(limits = rev(groups)) +
    scale_fill_manual(values = state_colours, drop = FALSE) +
    labs(title = paste0(cell_name, ": chromatin states by class"),
         subtitle = "classes: the state at the centre of each peak\ngenome: the bases in each state",
         x = "% in the state", y = NULL, fill = NULL)
save_plot(plot, "states", 9, 4)

cat(paste0("[task2_chromatin_states][", cell_type, "]"), nrow(regions) - nrow(with_state),
    "regions have no state (not on chr1-22, X or Y)\n")
cat(paste0("[task2_chromatin_states][", cell_type, "]"), "Done -- tables in", out_dir, "and plots in", plots_dir, "\n")
