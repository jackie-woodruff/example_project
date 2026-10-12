#!/usr/bin/env python3

# QC tables for 03b_qc_aligned_data_summary.sh, one row per sample, from 03a's per-sample files
#   1. fragment_length.tsv: median, mean and sd of the fragment length of every paired-end sample (Picard)
#   2. chip_cross_correlation.tsv: NSC and RSC of every ChIP-seq sample (run_spp.R), with a flag
#   3. fingerprint.tsv: fingerprint metrics of every ChIP-seq and ChIC sample (deepTools)
#   4. atac_tss_enrichment.tsv: TSS enrichment score of every ATAC sample
#   5. multiqc/ChIP-seq_fingerprint_mqc.tsv: the ChIP-seq rows of table 3, for the ChIP-seq MultiQC report
# usage: 03b_qc_tables.py <mapping table> <03a output dir> <03b output dir>

import glob
import os
import sys

import pandas as pd

mapping_file = sys.argv[1]
per_sample_dir = sys.argv[2]
summary_dir = sys.argv[3]
tables_dir = summary_dir + "/tables"


# ================================ FUNCTIONS ================================
# SRR ID from a file name, e.g. /path/SRR29904055.spp.out -> SRR29904055
def srr_of(path):
    return os.path.basename(path).split(".")[0]


# ENCODE: NSC > 1.05; RSC > 0.8 is only checked when NSC passes
def xcor_flag(row):
    if float(row["NSC"]) <= 1.05:
        return "low_NSC"
    if float(row["RSC"]) < 0.8:
        return "low_RSC"
    return "pass"


# ================================ 1. FRAGMENT LENGTH ================================
# Picard metrics file: lines starting with # are skipped, then come the column names and one line of values
# dtype=str (here and below): numbers are read as text, so they are written back exactly as the tool wrote them
rows = []
for path in sorted(glob.glob(per_sample_dir + "/fragment_length/*.insert_size_metrics.txt")):
    metrics = pd.read_csv(path, sep="\t", comment="#", nrows=1, dtype=str)
    rows.append({"srr": srr_of(path),
                 "median_bp": metrics["MEDIAN_INSERT_SIZE"][0],
                 "mean_bp": metrics["MEAN_INSERT_SIZE"][0],
                 "sd_bp": metrics["STANDARD_DEVIATION"][0]})
fragment_length = pd.DataFrame(rows)
fragment_length.to_csv(tables_dir + "/fragment_length.tsv", sep="\t", index=False)


# ================================ 2. CROSS-CORRELATION ================================
# run_spp.R writes one line and no header: the column names are from the phantompeakqualtools README
# its first column is the tagAlign file name, replaced by the SRR ID
spp_columns = ["srr", "num_reads", "est_frag_len", "corr_est_frag_len", "phantom_peak", "corr_phantom_peak",
               "argmin_corr", "min_corr", "NSC", "RSC", "quality_tag"]
samples = []
for path in sorted(glob.glob(per_sample_dir + "/cross_correlation/*.spp.out")):
    sample = pd.read_csv(path, sep="\t", names=spp_columns, dtype=str)
    sample["srr"] = srr_of(path)
    samples.append(sample)
cross_correlation = pd.concat(samples)
cross_correlation["encode_flag"] = cross_correlation.apply(xcor_flag, axis=1)

# the read length next to RSC (read_length.tsv is written by 03b before this script runs)
read_length = pd.read_csv(tables_dir + "/read_length.tsv", sep="\t", dtype=str)
cross_correlation = cross_correlation.merge(read_length, on="srr", how="left")
cross_correlation.to_csv(tables_dir + "/chip_cross_correlation.tsv", sep="\t", index=False)


# ================================ 3. FINGERPRINT ================================
# only the sample's own row of its file is kept (a ChIP-seq file also has a row for the input)
# the last 4 columns are against the input, so only ChIP-seq files have them: NA for ChIC and the inputs
fingerprint_columns = ["AUC", "X-intercept", "Elbow Point", "JS Distance", "% genome enriched", "diff. enrichment",
                       "CHANCE divergence"]
samples = []
for path in sorted(glob.glob(per_sample_dir + "/fingerprint/*.fingerprint_metrics.txt")):
    metrics = pd.read_csv(path, sep="\t", dtype=str)
    metrics = metrics.rename(columns={"Sample": "srr"})
    samples.append(metrics[metrics["srr"] == srr_of(path)])
fingerprint = pd.concat(samples)
fingerprint = fingerprint.reindex(columns=["srr"] + fingerprint_columns)
fingerprint.to_csv(tables_dir + "/fingerprint.tsv", sep="\t", index=False, na_rep="NA")


# ================================ 4. ATAC TSS ENRICHMENT ================================
# ENCODE's score = highest bin / background, where the background is the mean of the outermost 100 bp on each
# side of the TSS (the first and last 10 bins)
# plotProfile's table: two header lines, then one row per sample (its name, the region set, then the 400 bins)
profile = pd.read_csv(summary_dir + "/tss_enrichment/atac.tss_profile.tsv", sep="\t", skiprows=2, header=None)
atac_samples = pd.read_csv(summary_dir + "/atac_samples.tsv", sep="\t", names=["srr", "sample"], dtype=str)

rows = []
for _, sample in atac_samples.iterrows():
    bins = profile[profile[0] == sample["sample"]].iloc[0, 2:].astype(float)
    background = (bins.iloc[:10].sum() + bins.iloc[-10:].sum()) / 20
    rows.append({"srr": sample["srr"], "sample": sample["sample"],
                 "tss_enrichment": round(bins.max() / background, 4)})
tss_enrichment = pd.DataFrame(rows)
tss_enrichment.to_csv(tables_dir + "/atac_tss_enrichment.tsv", sep="\t", index=False)


# ================================ 5. FINGERPRINT TABLE FOR MULTIQC ================================
# MultiQC adds a file ending in _mqc.tsv to the report as a table, and reads its settings from the "# key: value"
# lines at the top
mapping = pd.read_csv(mapping_file, sep="\t", dtype=str)
chip_srrs = mapping[mapping["assay"] == "ChIP-seq"]["SRA_ID"]
chip_fingerprint = fingerprint[fingerprint["srr"].isin(chip_srrs)]

mqc_file = open(summary_dir + "/multiqc/ChIP-seq_fingerprint_mqc.tsv", "w")
mqc_file.write("# id: 'fingerprint_metrics'\n")
mqc_file.write("# section_name: 'deepTools fingerprint metrics'\n")
mqc_file.write("# description: 'from tables/fingerprint.tsv; JS Distance and the CHANCE columns are against the "
               "input of the same cell type'\n")
mqc_file.write("# plot_type: 'table'\n")
chip_fingerprint.to_csv(mqc_file, sep="\t", index=False, na_rep="NA")
mqc_file.close()

print("[qc_tables] Done -- tables in " + tables_dir)
