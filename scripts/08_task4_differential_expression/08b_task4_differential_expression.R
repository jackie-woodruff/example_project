#!/usr/bin/env Rscript

# Differential expression for 08b_task4_differential_expression.sh, for one cell type: ARID2 knockout against the
# non-targeting control, with DESeq2. Each plot is saved as a pdf and a png.
#   1. Counts, samples and TPM
#   2. The main model (KO against NTC), the paper's filter and DEG calls
#   3. The two guides on their own
#   4. Baseline expression: silent and switched-on genes
#   5. QC: batch, ARID2, PCA, sample distances, dispersions
#   6. Tables, summary and plots
#   7. Checks
# usage: Rscript 08b_task4_differential_expression.R <output dir> <counts> <genes.tsv> <samples.tsv> <mapping table>
#                <fastq headers> <cell type>

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)
theme_set(theme_bw())
options(scipen = 999)   # write 100000, never 1e+05

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]
counts_path <- args[2]
genes_path <- args[3]
samples_path <- args[4]
mapping_path <- args[5]
headers_path <- args[6]
cell_type <- args[7]
plots_dir <- file.path(out_dir, "plots")
cell_name <- gsub("_", " ", cell_type)   # "4L_melanoma" -> "4L melanoma"


# ================================ PARAMETERS ================================
min_count_sum <- 10     # a gene is expressed if its raw counts over all samples are above this (paper)
alpha <- 0.05           # adjusted p-value of a DEG (paper); also the alpha of DESeq2's independent filtering
min_log2fc <- 0.75      # |log2 fold change| of a DEG (paper)
guide_alpha <- 0.1      # the guide tables are checked at this padj; independent filtering is tuned to it
silent_tpm <- 1         # silent: TPM below this in both controls
on_tpm <- 1             # switched on: a silent gene whose mean TPM is at least this in each guide
# DEGs the paper reports for this cell type (Fig. 6A, B); NA where the paper has none to compare with
if (cell_type == "NHEM") {
    paper_up <- 70
    paper_down <- 370
} else {
    paper_up <- 459
    paper_down <- 480
}


# ================================ FUNCTIONS ================================
save_plot <- function(plot, name, width, height) {
    ggsave(file.path(plots_dir, paste0(name, ".pdf")), plot, width = width, height = height)
    ggsave(file.path(plots_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
}

write_tsv <- function(table, name) {
    write.table(table, file.path(out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

# one row of summary.tsv
summary_rows <- data.frame()
add_summary <- function(metric, value, note = "") {
    summary_rows <<- rbind(summary_rows, data.frame(metric = metric, value = as.character(value), note = note))
}

# up, down or ns: padj at most alpha and |log2 fold change| at least min_log2fc. A missing padj is ns.
call_deg <- function(padj, log2fc) {
    call <- rep("ns", length(padj))
    significant <- !is.na(padj) & padj <= alpha & abs(log2fc) >= min_log2fc
    call[significant & log2fc > 0] <- "up"
    call[significant & log2fc < 0] <- "down"
    return(call)
}

# the columns of a DESeq2 results table that the guide files keep
guide_table <- function(res) {
    table <- data.frame(gene_id = rownames(res), baseMean = res$baseMean, log2FoldChange = res$log2FoldChange,
                        lfcSE = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj)
    table$gene_name <- genes$gene_name[match(table$gene_id, genes$gene_id)]
    table$in_universe <- table$gene_id %in% universe_ids
    return(table[, c("gene_id", "gene_name", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
                     "in_universe")])
}


# ================================ 1. COUNTS, SAMPLES AND TPM ================================
counts <- read.delim(counts_path, check.names = FALSE)
genes <- read.delim(genes_path)
samples <- read.delim(samples_path)
mapping <- read.delim(mapping_path)

# the samples must be RNA-seq samples of this cell type, with the replicate the job script gave them
mapping_rows <- mapping[match(samples$srr, mapping$SRA_ID), ]
if (any(is.na(mapping_rows$SRA_ID)) || any(mapping_rows$cell_type != cell_type) || any(mapping_rows$assay != "RNA-seq")) {
    stop("a sample is missing from the mapping table, is not RNA-seq or is not ", cell_type)
}
if (any(mapping_rows$replicate != samples$replicate)) {
    stop("a replicate in samples.tsv differs from the mapping table")
}
if (nrow(samples) != 6 || sum(samples$group == "NTC") != 2 || sum(samples$group == "KO") != 4) {
    stop("expected 2 NTC and 4 KO samples")
}
if (!all(samples$srr %in% colnames(counts))) {
    stop("a sample has no column in the count matrix")
}
samples$condition <- mapping_rows$condition

count_matrix <- as.matrix(counts[, samples$srr])
rownames(count_matrix) <- counts$gene_id
gene_length <- counts$Length

# TPM from all the genes of the count matrix, before any gene is dropped: TPM divides by the sum over genes, so
# dropping genes first would raise every value. Reads per base, then scaled so each sample sums to 1 million.
reads_per_base <- count_matrix / gene_length
tpm <- t(t(reads_per_base) / colSums(reads_per_base)) * 1000000

# DESeq2 runs on the genes of the annotation (chr1-22, X, Y; the chrM genes of the count matrix are left out)
in_annotation <- rownames(count_matrix) %in% genes$gene_id
passes_filter <- in_annotation & rowSums(count_matrix) > min_count_sum
coldata <- data.frame(row.names = samples$srr,
                      group = factor(samples$group, levels = c("NTC", "KO")),
                      guide = factor(samples$guide, levels = c("NTC", "sg1", "sg5")),
                      replicate = samples$replicate)
protein_coding_ids <- genes$gene_id[genes$gene_type == "protein_coding"]


# ================================ 2. THE MAIN MODEL ================================
# KO (4 samples, two guides) against NTC (2 samples). NTC is the reference level.
dds <- DESeqDataSetFromMatrix(countData = count_matrix[passes_filter, ], colData = coldata, design = ~ group)
dds <- DESeq(dds)

# the same Wald test twice. Independent filtering (the default) sets padj to NA for the genes with the lowest mean
# counts. Without it every gene with a p-value gets a padj.
res_paper <- results(dds, contrast = c("group", "KO", "NTC"), alpha = alpha)
res_nofilter <- results(dds, contrast = c("group", "KO", "NTC"), alpha = alpha, independentFiltering = FALSE)
filter_cutoff <- metadata(res_paper)$filterThreshold

# shrunken fold changes (apeglm), for ranking and plots only
res_shrunk <- lfcShrink(dds, coef = "group_KO_vs_NTC", type = "apeglm")

# why a number is missing. With 6 samples, Cook's distance sets the p-value to NA for a gene with one outlying
# sample; the Wald statistic stays. Independent filtering sets only the padj to NA.
na_reason <- rep("none", nrow(res_paper))
na_reason[is.na(res_paper$padj) & !is.na(res_paper$pvalue)] <- "independent_filtering"
na_reason[is.na(res_paper$pvalue)] <- "cooks"

# the universe of Part B: protein-coding genes that pass the paper's filter and have a Wald statistic.
has_stat <- rownames(res_paper)[!is.na(res_paper$stat)]
universe_ids <- intersect(has_stat, protein_coding_ids)


# ================================ 3. THE TWO GUIDES ON THEIR OWN ================================
# the same genes, with the guide as the factor. Each level has 2 samples, and DESeq2 flags Cook's outliers only in
# groups of 3 or more, so these tables keep a p-value for the genes the main model flags.
dds_guide <- DESeqDataSetFromMatrix(countData = count_matrix[passes_filter, ], colData = coldata, design = ~ guide)
dds_guide <- DESeq(dds_guide)
res_sg1 <- results(dds_guide, contrast = c("guide", "sg1", "NTC"), alpha = guide_alpha)
res_sg5 <- results(dds_guide, contrast = c("guide", "sg5", "NTC"), alpha = guide_alpha)
res_sg1_sg5 <- results(dds_guide, contrast = c("guide", "sg1", "sg5"), alpha = alpha)


# ================================ 4. BASELINE EXPRESSION ================================
# the mean TPM of each group, for every gene of the count matrix
mean_tpm <- data.frame(gene_id = rownames(tpm),
                       mean_tpm_NTC = rowMeans(tpm[, samples$srr[samples$guide == "NTC"]]),
                       mean_tpm_sg1 = rowMeans(tpm[, samples$srr[samples$guide == "sg1"]]),
                       mean_tpm_sg5 = rowMeans(tpm[, samples$srr[samples$guide == "sg5"]]),
                       mean_tpm_KO = rowMeans(tpm[, samples$srr[samples$group == "KO"]]))
# silent: below silent_tpm in both controls
ntc_tpm <- tpm[, samples$srr[samples$guide == "NTC"]]
mean_tpm$baseline <- "expressed"
mean_tpm$baseline[ntc_tpm[, 1] < silent_tpm & ntc_tpm[, 2] < silent_tpm] <- "silent"
# switched on: silent, and on in each guide on its own (the mean of the four KO samples can pass because of one guide)
mean_tpm$switched_on <- mean_tpm$baseline == "silent" & mean_tpm$mean_tpm_sg1 >= on_tpm & mean_tpm$mean_tpm_sg5 >= on_tpm


# ================================ 5. QC ================================
# the sequencing batch from the first read name of each FASTQ: instrument:run:flow cell:lane
headers <- read.delim(headers_path)
parts <- strsplit(headers$read_name, ":")
batch <- data.frame(srr = headers$srr,
                    instrument = sapply(parts, function(x) x[1]),
                    run = sapply(parts, function(x) x[2]),
                    flowcell = sapply(parts, function(x) x[3]),
                    lane = sapply(parts, function(x) x[4]))
batch <- merge(samples[, c("srr", "guide", "group")], batch, by = "srr")
ntc_flowcells <- unique(paste(batch$flowcell, batch$lane)[batch$group == "NTC"])
ko_flowcells <- unique(paste(batch$flowcell, batch$lane)[batch$group == "KO"])
batch_confounded <- length(intersect(ntc_flowcells, ko_flowcells)) == 0

# ARID2: normalized counts in each sample. CRISPR indels in the coding sequence do not always lower the mRNA.
arid2_id <- genes$gene_id[genes$gene_name == "ARID2"]
normalized <- counts(dds, normalized = TRUE)
arid2 <- data.frame(srr = samples$srr, guide = samples$guide, group = samples$group,
                    normalized_count = round(normalized[arid2_id, samples$srr], 1),
                    tpm = round(tpm[arid2_id, samples$srr], 2))

# VST counts for the PCA and the sample distances (blind to the design)
vsd <- vst(dds, blind = TRUE)
pca <- plotPCA(vsd, intgroup = "group", returnData = TRUE)
pca$guide <- coldata$guide[match(pca$name, rownames(coldata))]
percent_variance <- round(100 * attr(pca, "percentVar"))
distances <- as.matrix(dist(t(assay(vsd))))


# ================================ 6. TABLES, SUMMARY AND PLOTS ================================
dir.create(plots_dir, showWarnings = FALSE)

# deseq2_ko_vs_ntc.tsv: one row per gene of the annotation. A gene that fails the paper's filter has no DESeq2 columns.
tested <- match(genes$gene_id, rownames(res_paper))
deseq <- data.frame(gene_id = genes$gene_id, gene_name = genes$gene_name, gene_type = genes$gene_type,
                    pass_filter = genes$gene_id %in% rownames(res_paper),
                    baseMean = res_paper$baseMean[tested],
                    log2FoldChange = res_paper$log2FoldChange[tested],
                    lfcSE = res_paper$lfcSE[tested],
                    stat = res_paper$stat[tested],
                    pvalue = res_paper$pvalue[tested],
                    padj = res_paper$padj[tested],
                    padj_nofilter = res_nofilter$padj[tested],
                    na_reason = na_reason[tested],
                    in_universe = genes$gene_id %in% universe_ids,
                    log2FC_shrunk = res_shrunk$log2FoldChange[tested])
deseq$na_reason[!deseq$pass_filter] <- "not_tested"
deseq <- cbind(deseq, mean_tpm[match(deseq$gene_id, mean_tpm$gene_id), -1])
deseq$deg_paper <- call_deg(deseq$padj, deseq$log2FoldChange)
deseq$deg_nofilter <- call_deg(deseq$padj_nofilter, deseq$log2FoldChange)
write_tsv(deseq, "deseq2_ko_vs_ntc.tsv")

write_tsv(guide_table(res_sg1), "deseq2_sg1_vs_ntc.tsv")
write_tsv(guide_table(res_sg5), "deseq2_sg5_vs_ntc.tsv")
write_tsv(guide_table(res_sg1_sg5), "deseq2_sg1_vs_sg5.tsv")

write_tsv(cbind(gene_id = rownames(normalized), as.data.frame(normalized)), "normalized_counts.tsv")
write_tsv(cbind(gene_id = rownames(vsd), as.data.frame(assay(vsd))), "vst.tsv")
write_tsv(cbind(gene_id = rownames(tpm), as.data.frame(tpm)), "tpm.tsv")
write_tsv(samples, "samples.tsv")
write_tsv(batch, "batch.tsv")
write_tsv(arid2, "arid2_expression.tsv")
write_tsv(data.frame(srr = names(sizeFactors(dds)), size_factor = round(sizeFactors(dds), 3)), "size_factors.tsv")

# the assignment rate of each sample, from featureCounts' summary (the count matrix sits in the same folder)
assign_summary <- read.delim(file.path(dirname(counts_path), "featurecounts.txt.summary"), check.names = FALSE)
colnames(assign_summary) <- sub(".*/", "", sub("\\.sorted\\.bam$", "", colnames(assign_summary)))
assigned <- as.numeric(assign_summary[assign_summary$Status == "Assigned", samples$srr])
all_reads <- colSums(assign_summary[, samples$srr])
write_tsv(data.frame(srr = samples$srr, assigned = assigned, all_reads = all_reads,
                     assigned_fraction = round(assigned / all_reads, 3)), "assignment_rate.tsv")

# ---- the summary
n_up <- sum(deseq$deg_paper == "up")
n_down <- sum(deseq$deg_paper == "down")
add_summary("cell_type", cell_name)
add_summary("samples", nrow(samples), "2 NTC and 4 KO (2 per guide)")
add_summary("control", paste(unique(samples$condition[samples$group == "NTC"]), collapse = ", "),
            "the samples called NTC in every table: sgNTC in NHEM, untransduced WT in 4L melanoma")
add_summary("genes_in_count_matrix", nrow(count_matrix))
add_summary("genes_in_annotation", sum(in_annotation), "chr1-22, X, Y; the chrM genes are left out")
add_summary("genes_passing_filter", sum(passes_filter), paste0("raw counts over the 6 samples above ", min_count_sum, " (paper)"))
add_summary("genes_in_universe", length(universe_ids), "protein-coding, passing the filter, with a Wald statistic")
add_summary("mean_count_cutoff", round(filter_cutoff, 2), "DESeq2's independent filtering: genes with a baseMean below this get padj NA")
add_summary("padj_na_independent_filtering", sum(na_reason == "independent_filtering"), "p-value present, padj NA")
add_summary("pvalue_na_cooks", sum(na_reason == "cooks"), "Cook's distance; the Wald statistic stays, so these genes stay in the universe")
add_summary("deg_paper_up", n_up, paste0("padj <= ", alpha, " and log2FC >= ", min_log2fc, ", DESeq2's default independent filtering"))
add_summary("deg_paper_down", n_down)
add_summary("deg_nofilter_up", sum(deseq$deg_nofilter == "up"), "the same without independent filtering (used by Part B)")
add_summary("deg_nofilter_down", sum(deseq$deg_nofilter == "down"))
add_summary("paper_deg_up", paper_up, "SANITY CHECK ONLY: the design, the filter and the power differ from the paper's, so a different count is not a failure and a matching count is not a validation")
add_summary("paper_deg_down", paper_down)
add_summary("down_to_up_ratio", round(n_down / n_up, 2), paste0("the paper's ratio is ", round(paper_down / paper_up, 2)))

# ---- the guides
deg_ids <- deseq$gene_id[deseq$deg_paper != "ns"]
direction <- ifelse(deseq$deg_paper[match(deg_ids, deseq$gene_id)] == "up", 1, -1)
same_sg1 <- !is.na(res_sg1[deg_ids, "padj"]) & res_sg1[deg_ids, "padj"] < guide_alpha & sign(res_sg1[deg_ids, "log2FoldChange"]) == direction
same_sg5 <- !is.na(res_sg5[deg_ids, "padj"]) & res_sg5[deg_ids, "padj"] < guide_alpha & sign(res_sg5[deg_ids, "log2FoldChange"]) == direction
add_summary("deg_paper_same_direction_both_guides", round(mean(same_sg1 & same_sg5), 3),
            paste0("fraction of the deg_paper genes with the same direction and padj < ", guide_alpha, " under sg1 and under sg5"))
add_summary("deg_paper_same_direction_both_guides_up", round(mean((same_sg1 & same_sg5)[direction == 1]), 3))
add_summary("deg_paper_same_direction_both_guides_down", round(mean((same_sg1 & same_sg5)[direction == -1]), 3))
add_summary("spearman_sg1_sg5_log2fc_universe",
            round(cor(res_sg1[universe_ids, "log2FoldChange"], res_sg5[universe_ids, "log2FoldChange"], method = "spearman"), 3),
            "Spearman correlation of the two guides' log2 fold changes, over the universe")
add_summary("spearman_sg1_sg5_log2fc_deg",
            round(cor(res_sg1[deg_ids, "log2FoldChange"], res_sg5[deg_ids, "log2FoldChange"], method = "spearman"), 3),
            "over the deg_paper genes")
add_summary("sg1_vs_sg5_genes_differ", sum(!is.na(res_sg1_sg5$padj) & res_sg1_sg5$padj <= alpha),
            paste0("genes with padj <= ", alpha, " between the two guides"))
add_summary("sg1_vs_sg5_genes_differ_in_deg_paper", sum(!is.na(res_sg1_sg5[deg_ids, "padj"]) & res_sg1_sg5[deg_ids, "padj"] <= alpha),
            "of the deg_paper genes")
add_summary("guide_limits", "see note",
            "Each guide has 2 samples, so a low overlap can be low power. Both guide tests share the same 2 controls, so their errors are correlated and some agreement is built in.")

# ---- ARID2 and batch
arid2_row <- deseq[deseq$gene_id == arid2_id, ]
arid2_lower <- !is.na(arid2_row$padj) && arid2_row$padj <= alpha && arid2_row$log2FoldChange < 0
add_summary("ARID2_log2FC", round(arid2_row$log2FoldChange, 2), paste0("padj ", signif(arid2_row$padj, 2)))
add_summary("ARID2_mean_normalized_count_NTC", round(mean(arid2$normalized_count[arid2$group == "NTC"]), 1))
add_summary("ARID2_mean_normalized_count_KO", round(mean(arid2$normalized_count[arid2$group == "KO"]), 1))
if (arid2_lower) {
    add_summary("ARID2_mRNA", "lower in KO", "the mRNA falls, as expected when the edit leads to decay")
} else {
    add_summary("ARID2_mRNA", "not clearly lower in KO", "CRISPR indels do not always lower the mRNA, so this does not rule out a protein knockout")
}
add_summary("batch", ifelse(batch_confounded, "controls and KO samples on different flow cells", "controls and KO samples share a flow cell and lane"),
            paste0("from the FASTQ read names (batch.tsv); NTC: ", paste(ntc_flowcells, collapse = ", "),
                   "; KO: ", paste(ko_flowcells, collapse = ", "),
                   ". The library-prep batch is not in the files or the mapping table; GEO was not checked. No batch term is added with 2 controls."))
if (cell_type == "NHEM") {
    add_summary("design", "pooled CRISPR populations", "not clones, so some cells may still be unedited")
} else {
    add_summary("design", "KO clones", "sg1.17 and sg5.11 are clones: no unedited cells, but a clone can differ for reasons other than ARID2")
}
write_tsv(summary_rows, "summary.tsv")

# ---- plots
group_colours <- c(NTC = "grey40", KO = "#d6604d")
pca_plot <- ggplot(pca, aes(PC1, PC2, colour = group, label = guide)) +
    geom_point(size = 3) + geom_text_repel(show.legend = FALSE) +
    scale_colour_manual(values = group_colours) +
    labs(x = paste0("PC1: ", percent_variance[1], "% of variance"),
         y = paste0("PC2: ", percent_variance[2], "% of variance"),
         title = paste0(cell_name, ": PCA"), subtitle = "VST counts; labels are the guides")
save_plot(pca_plot, "pca", 6, 5)

annotation <- data.frame(group = coldata$group, guide = coldata$guide, row.names = rownames(coldata))
for (format in c("pdf", "png")) {
    pheatmap(distances, annotation_col = annotation, annotation_row = annotation, main = paste0(cell_name, ": sample distances"),
             filename = file.path(plots_dir, paste0("sample_distances.", format)), width = 7, height = 6)
}

for (format in c("pdf", "png")) {
    if (format == "pdf") {
        pdf(file.path(plots_dir, "dispersions.pdf"), width = 6, height = 5)
    } else {
        png(file.path(plots_dir, "dispersions.png"), width = 6, height = 5, units = "in", res = 300)
    }
    # the axis labels of this base plot need scipen back at its default
    options(scipen = 0)
    plotDispEsts(dds, main = paste0(cell_name, ": dispersions"))
    options(scipen = 999)
    dev.off()
}

plot_data <- deseq[deseq$pass_filter, ]
deg_colours <- c(down = "#4575b4", ns = "grey75", up = "#d73027")
volcano_data <- plot_data[!is.na(plot_data$padj), ]
volcano_data$deg_paper <- factor(volcano_data$deg_paper, levels = c("down", "ns", "up"))
volcano <- ggplot(volcano_data, aes(log2FoldChange, -log10(padj), colour = deg_paper)) +
    geom_point(size = 0.6) +
    geom_vline(xintercept = c(-min_log2fc, min_log2fc), linetype = "dashed") +
    geom_hline(yintercept = -log10(alpha), linetype = "dashed") +
    geom_text_repel(data = volcano_data[volcano_data$gene_name == "ARID2", ], aes(label = gene_name), colour = "black") +
    scale_colour_manual(values = deg_colours, drop = FALSE) +
    labs(x = "log2 fold change (KO / NTC)", y = "-log10 padj", colour = "deg_paper",
         title = paste0(cell_name, ": ARID2 KO vs NTC"),
         subtitle = paste0(n_down, " down and ", n_up, " up (padj <= 0.05, |log2FC| >= 0.75)"))
save_plot(volcano, "volcano", 6.5, 5)

ma_data <- plot_data
ma_data$deg_paper <- factor(ma_data$deg_paper, levels = c("down", "ns", "up"))
ma <- ggplot(ma_data, aes(baseMean + 1, log2FoldChange, colour = deg_paper)) +
    geom_point(size = 0.6) + scale_x_log10() +
    geom_hline(yintercept = 0) +
    scale_colour_manual(values = deg_colours, drop = FALSE) +
    labs(x = "baseMean + 1", y = "log2 fold change (KO / NTC)", colour = "deg_paper",
         title = paste0(cell_name, ": MA plot"), subtitle = "unshrunken log2 fold change")
save_plot(ma, "ma", 6.5, 5)

guide_data <- data.frame(gene_id = universe_ids, sg1 = res_sg1[universe_ids, "log2FoldChange"],
                         sg5 = res_sg5[universe_ids, "log2FoldChange"],
                         deg_paper = deseq$deg_paper[match(universe_ids, deseq$gene_id)])
guide_data$deg_paper <- factor(guide_data$deg_paper, levels = c("down", "ns", "up"))
guide_plot <- ggplot(guide_data, aes(sg1, sg5, colour = deg_paper)) +
    geom_point(size = 0.6) +
    geom_abline(slope = 1, intercept = 0) +
    scale_colour_manual(values = deg_colours, drop = FALSE) +
    labs(x = "log2 fold change, sg1 / NTC", y = "log2 fold change, sg5 / NTC", colour = "deg_paper",
         title = paste0(cell_name, ": the two guides"),
         subtitle = paste0("Spearman ", summary_rows$value[summary_rows$metric == "spearman_sg1_sg5_log2fc_universe"],
                           " over ", length(universe_ids), " genes"))
save_plot(guide_plot, "guide_vs_guide", 6, 5.5)


# ================================ 7. CHECKS ================================
# the three results tables of the main model have one Wald statistic
if (!all(res_paper$stat == res_nofilter$stat, na.rm = TRUE)) {
    stop("the two results() calls give different Wald statistics")
}
# a Cook's gene has a statistic and no p-value
if (any(is.na(res_paper$stat[na_reason == "cooks"]))) {
    stop("a Cook's outlier has no Wald statistic")
}
# without independent filtering every gene with a p-value has a padj
if (any(is.na(res_nofilter$padj[!is.na(res_nofilter$pvalue)]))) {
    stop("padj_nofilter is missing for a gene with a p-value")
}
if (length(arid2_id) != 1 || genes$chrom[genes$gene_id == arid2_id] != "chr12") {
    stop("ARID2 is not one gene on chr12")
}
if (!identical(rownames(res_sg1), rownames(res_paper)) || !identical(rownames(res_sg5), rownames(res_paper))) {
    stop("the guide results do not have the genes of the main model")
}
if (nrow(deseq) != nrow(genes) || sum(deseq$pass_filter) != sum(passes_filter)) {
    stop("deseq2_ko_vs_ntc.tsv does not have every gene of the annotation")
}
print(summary_rows[, 1:2], row.names = FALSE)
