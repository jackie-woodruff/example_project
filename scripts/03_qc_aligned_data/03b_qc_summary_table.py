#!/usr/bin/env python3

# Summary tables for 03b_qc_aligned_data_summary.sh: every QC number of a sample on one row
#   1. qc_summary.tsv: one row per ChIP-seq, ChIC and ATAC-seq sample, with a pass / warn / fail flag where ENCODE
#      has a standard (NA where it has none)
#   2. rnaseq_metrics.tsv: one row per RNA-seq sample
# usage: 03b_qc_summary_table.py <mapping table> <01 fastp dir> <02 qc dir> <03a output dir> <03b output dir>

import json
import sys

import numpy as np
import pandas as pd
from scipy.signal import find_peaks_cwt

mapping_file = sys.argv[1]
fastp_dir = sys.argv[2]
alignment_qc_dir = sys.argv[3]
per_sample_dir = sys.argv[4]
summary_dir = sys.argv[5]
tables_dir = summary_dir + "/tables"

# ================================ PARAMETERS ================================
# ENCODE depth targets, in fragments of the analysis BAM
depth_narrow = 20000000   # transcription factors and narrow histone marks
depth_broad = 45000000    # broad histone marks
depth_atac = 25000000
broad_marks = ["H3K27me3", "H3K4me1", "H3K9me3", "H2AK119ub"]


# ================================ FUNCTIONS: READING FILES ================================
# Picard metrics file -> its row of values, as text
# (lines starting with # are skipped, then come the column names and one line of values)
def read_picard_metrics(path):
    metrics = pd.read_csv(path, sep="\t", comment="#", nrows=1, dtype=str)
    return metrics.iloc[0]


# Picard's insert-size histogram of a sample: fragment length, number of fragments
# (in the same file, after the metrics: its column names are the 3rd line that doesn't start with #)
def read_histogram(srr):
    path = per_sample_dir + "/fragment_length/" + srr + ".insert_size_metrics.txt"
    hist = pd.read_csv(path, sep="\t", comment="#", header=2, usecols=[0, 1])
    hist.columns = ["length", "fragments"]
    return hist


# samtools idxstats as a table, without its last row ("*", the reads with no contig)
def read_idxstats(path):
    idxstats = pd.read_csv(path, sep="\t", names=["contig", "length", "mapped", "unmapped"])
    return idxstats[idxstats["contig"] != "*"]


# one of 03b's tables, with the SRR IDs as text
def read_table(name):
    return pd.read_csv(tables_dir + "/" + name, sep="\t", dtype={"srr": str})


# ================================ FUNCTIONS: QC CHECKS ================================
# ENCODE's fragment-length checks for one ATAC sample (atac-seq-pipeline v2.2.3, encode_task_fraglen_stat_pe.py)
def nucleosome_qc(srr):
    hist = read_histogram(srr)
    hist = hist[hist["length"] <= 1000]   # ENCODE's histogram stops at 1 kb

    # nucleosome-free: under 150 bp; mono-nucleosome: over 150 and up to 300 bp
    nfr = hist[hist["length"] < 150]["fragments"].sum()
    mono = hist[(hist["length"] > 150) & (hist["length"] <= 300)]["fragments"].sum()
    # fragment lengths at the peaks of the distribution
    peaks = hist["length"].values[find_peaks_cwt(hist["fragments"].values, np.array([25]))]
    return {"srr": srr,
            "nfr_fraction": nfr / hist["fragments"].sum(),
            "nfr_to_mono_ratio": nfr / mono,
            "nfr_peak": any((peaks >= 20) & (peaks <= 90)),
            "mono_nuc_peak": any((peaks >= 120) & (peaks <= 250)),
            "di_nuc_peak": any((peaks >= 300) & (peaks <= 500))}


# ENCODE has no depth standard for ChIC or the inputs
def depth_target(row):
    if row["assay"] == "ATAC-seq":
        return depth_atac
    if row["assay"] == "ChIC" or row["mark"] == "Input":
        return None
    if row["mark"] in broad_marks:
        return depth_broad
    return depth_narrow


# pass = at the target, warn = at least half of it
def depth_flag(row):
    if pd.isna(row["depth_target"]):
        return "NA"
    if row["fragments_final"] >= row["depth_target"]:
        return "pass"
    if row["fragments_final"] >= row["depth_target"] / 2:
        return "warn"
    return "fail"


# ENCODE: NRF > 0.9, PBC1 > 0.9, PBC2 > 10 (ChIP-seq, also used for ChIC) or > 3 (ATAC-seq)
def complexity_flag(row):
    pbc2_target = 10
    if row["assay"] == "ATAC-seq":
        pbc2_target = 3
    # PBC2 is NA when no position had exactly 2 fragments: not a failure
    pbc2_ok = pd.isna(row["PBC2"]) or row["PBC2"] > pbc2_target
    if row["NRF"] > 0.9 and row["PBC1"] > 0.9 and pbc2_ok:
        return "pass"
    return "warn"


# ENCODE, hg38: > 7 ideal, 5-7 acceptable, < 5 concerning
def tss_flag(row):
    if pd.isna(row["tss_enrichment"]):
        return "NA"
    if row["tss_enrichment"] > 7:
        return "pass"
    if row["tss_enrichment"] >= 5:
        return "warn"
    return "fail"


# ENCODE's standard: a nucleosome-free and a mono-nucleosome peak must be present (fail without them)
# its pipeline also checks NFR fraction >= 0.4, NFR / mono >= 2.5 and a di-nucleosome peak (warn)
def nucleosome_flag(row):
    if pd.isna(row["nfr_fraction"]):
        return "NA"
    if not (row["nfr_peak"] and row["mono_nuc_peak"]):
        return "fail"
    if row["nfr_fraction"] >= 0.4 and row["nfr_to_mono_ratio"] >= 2.5 and row["di_nuc_peak"]:
        return "pass"
    return "warn"


mapping = pd.read_csv(mapping_file, sep="\t", dtype=str).fillna("")
mapping = mapping.rename(columns={"SRA_ID": "srr"})
mapping = mapping[["srr", "assay", "cell_type", "mark", "condition", "replicate", "layout"]]


# ================================ 1. CHIP-SEQ / CHIC / ATAC-SEQ ================================
summary = mapping[mapping["assay"] != "RNA-seq"]

# numbers from 01's and 02's per-sample QC files
rows = []
for _, sample in summary.iterrows():
    srr = sample["srr"]

    # reads before and after fastp; a paired-end fragment is two reads
    fastp = json.load(open(fastp_dir + "/" + srr + ".fastp.json"))
    raw = fastp["summary"]["before_filtering"]["total_reads"]
    trimmed = fastp["summary"]["after_filtering"]["total_reads"]
    if sample["layout"] == "PAIRED":
        raw = raw // 2
        trimmed = trimmed // 2

    # Bowtie2's last log line, e.g. "97.52% overall alignment rate"
    for line in open(alignment_qc_dir + "/bowtie2/" + srr + ".log"):
        if "overall alignment rate" in line:
            alignment_rate = float(line.split("%")[0]) / 100

    markdup = read_picard_metrics(alignment_qc_dir + "/markdup/" + srr + ".picard_markdup_metrics.txt")

    # chrM reads / reads on human contigs, before filtering (ChIP-seq's fly contigs, dm6_*, are left out)
    idxstats = read_idxstats(alignment_qc_dir + "/markdup/" + srr + ".idxstats")
    human = idxstats[~idxstats["contig"].str.startswith("dm6_")]
    chrM = human[human["contig"] == "chrM"]["mapped"].sum()

    rows.append({"srr": srr, "fragments_raw": raw, "fragments_trimmed": trimmed, "alignment_rate": alignment_rate,
                 "duplication_rate": float(markdup["PERCENT_DUPLICATION"]),
                 "chrM_fraction": chrM / human["mapped"].sum()})
summary = summary.merge(pd.DataFrame(rows), on="srr")

# 03b's tables: each adds its columns to the samples it has (NA for the others)
summary = summary.merge(read_table("read_length.tsv"), on="srr", how="left")
dedup = read_table("fragments_before_after_dedup.tsv").rename(columns={"fragments_after_dedup": "fragments_final"})
summary = summary.merge(dedup[["srr", "fragments_final"]], on="srr", how="left")
summary = summary.merge(read_table("blacklist_fraction.tsv")[["srr", "blacklist_fraction"]], on="srr", how="left")
summary = summary.merge(read_table("library_complexity.tsv")[["srr", "NRF", "PBC1", "PBC2"]], on="srr", how="left")
cross_correlation = read_table("chip_cross_correlation.tsv").rename(columns={"encode_flag": "xcor_flag"})
summary = summary.merge(cross_correlation[["srr", "NSC", "RSC", "xcor_flag"]], on="srr", how="left")
fingerprint = read_table("fingerprint.tsv").rename(columns={"JS Distance": "js_distance"})
summary = summary.merge(fingerprint[["srr", "js_distance"]], on="srr", how="left")
summary = summary.merge(read_table("atac_tss_enrichment.tsv")[["srr", "tss_enrichment"]], on="srr", how="left")
summary = summary.merge(read_table("chip_spikein_dm6.tsv")[["srr", "dm6_fraction"]], on="srr", how="left")
ecoli = read_table("chic_spikein_ecoli.tsv").rename(columns={"scale_factor": "ecoli_scale_factor"})
summary = summary.merge(ecoli[["srr", "ecoli_scale_factor"]], on="srr", how="left")

# ATAC nucleosome checks, also written as their own table
rows = []
for srr in summary[summary["assay"] == "ATAC-seq"]["srr"]:
    rows.append(nucleosome_qc(srr))
nucleosome = pd.DataFrame(rows)
nucleosome.round({"nfr_fraction": 4, "nfr_to_mono_ratio": 2}).to_csv(
    tables_dir + "/atac_nucleosome_qc.tsv", sep="\t", index=False)
summary = summary.merge(nucleosome, on="srr", how="left")

summary["PBC2"] = pd.to_numeric(summary["PBC2"], errors="coerce")   # "NA" when no position had 2 fragments
summary["pct_of_raw_kept"] = 100 * summary["fragments_final"] / summary["fragments_raw"]

# flags
summary["depth_target"] = summary.apply(depth_target, axis=1).astype("Int64")
summary["depth_flag"] = summary.apply(depth_flag, axis=1)
summary["complexity_flag"] = summary.apply(complexity_flag, axis=1)
summary["tss_flag"] = summary.apply(tss_flag, axis=1)
summary["nucleosome_flag"] = summary.apply(nucleosome_flag, axis=1)
summary["xcor_flag"] = summary["xcor_flag"].fillna("NA")

# input: every ChIP-seq and ChIC sample is compared with the ChIP-seq input of its cell type
# input_flag: pass = the input has the sample's layout and read length (what ENCODE asks of a control)
summary["input_srr"] = "NA"
summary["input_fragments"] = pd.NA
summary["ip_to_input_ratio"] = pd.NA
summary["input_flag"] = "NA"
for i, row in summary.iterrows():
    if row["assay"] == "ATAC-seq" or row["mark"] == "Input":
        continue
    input_row = summary[(summary["cell_type"] == row["cell_type"]) & (summary["mark"] == "Input")].iloc[0]
    summary.loc[i, "input_srr"] = input_row["srr"]
    summary.loc[i, "input_fragments"] = input_row["fragments_final"]
    summary.loc[i, "ip_to_input_ratio"] = round(row["fragments_final"] / input_row["fragments_final"], 3)
    if row["layout"] == input_row["layout"] and row["read_length"] == input_row["read_length"]:
        summary.loc[i, "input_flag"] = "pass"
    else:
        summary.loc[i, "input_flag"] = "warn"

summary = summary[["srr", "assay", "cell_type", "mark", "condition", "replicate", "layout", "read_length",
                   "fragments_raw", "fragments_trimmed", "alignment_rate", "duplication_rate", "chrM_fraction",
                   "fragments_final", "pct_of_raw_kept", "depth_target", "depth_flag", "blacklist_fraction",
                   "NRF", "PBC1", "PBC2", "complexity_flag", "NSC", "RSC", "xcor_flag", "js_distance",
                   "tss_enrichment", "tss_flag", "nfr_fraction", "nfr_to_mono_ratio",
                   "nfr_peak", "mono_nuc_peak", "di_nuc_peak", "nucleosome_flag",
                   "input_srr", "input_fragments", "ip_to_input_ratio", "input_flag",
                   "dm6_fraction", "ecoli_scale_factor"]]
summary = summary.round({"alignment_rate": 4, "duplication_rate": 4, "chrM_fraction": 4, "pct_of_raw_kept": 1,
                         "blacklist_fraction": 4, "NRF": 3, "PBC1": 3, "PBC2": 2, "js_distance": 4, "tss_enrichment": 2,
                         "nfr_fraction": 4, "nfr_to_mono_ratio": 2, "dm6_fraction": 5})
summary.to_csv(tables_dir + "/qc_summary.tsv", sep="\t", index=False, na_rep="NA")


# ================================ 2. RNA-SEQ ================================
# STAR's columns are percentages (0-100); Picard's PCT_ columns are fractions (0-1) and keep Picard's names
# rdna_scaffold_fraction: reads on chrUn_GL000220v1, which carries a copy of the 45S rDNA repeat
picard_columns = ["PCT_CODING_BASES", "PCT_UTR_BASES", "PCT_INTRONIC_BASES", "PCT_INTERGENIC_BASES",
                  "PCT_RIBOSOMAL_BASES", "PCT_MRNA_BASES", "PCT_CORRECT_STRAND_READS", "MEDIAN_5PRIME_TO_3PRIME_BIAS"]
rna = mapping[mapping["assay"] == "RNA-seq"]

rows = []
for _, sample in rna.iterrows():
    srr = sample["srr"]

    # STAR's Log.final.out: "name |<TAB>value" lines
    star = {}
    for line in open(alignment_qc_dir + "/star/" + srr + ".Log.final.out"):
        if "|" in line:
            name, value = line.split("|")
            star[name.strip()] = value.strip().rstrip("%")
    row = {"srr": srr,
           "input_reads": int(star["Number of input reads"]),
           "uniquely_mapped_pct": float(star["Uniquely mapped reads %"]),
           "multi_mapped_pct": float(star["% of reads mapped to multiple loci"]),
           "unmapped_too_short_pct": float(star["% of reads unmapped: too short"])}

    rnaseq_metrics = read_picard_metrics(per_sample_dir + "/rnaseq/" + srr + ".rnaseq_metrics.txt")
    for column in picard_columns:
        row[column] = rnaseq_metrics[column]

    idxstats = read_idxstats(alignment_qc_dir + "/star/" + srr + ".idxstats")
    mapped = idxstats["mapped"].sum()
    row["rdna_scaffold_fraction"] = idxstats[idxstats["contig"] == "chrUn_GL000220v1"]["mapped"].sum() / mapped
    row["chrM_fraction"] = idxstats[idxstats["contig"] == "chrM"]["mapped"].sum() / mapped
    rows.append(row)

rna = rna[["srr", "cell_type", "condition", "replicate"]].merge(pd.DataFrame(rows), on="srr")
for column in picard_columns:
    rna[column] = pd.to_numeric(rna[column], errors="coerce")   # empty when Picard has no data
rna = rna.round(4)
rna.to_csv(tables_dir + "/rnaseq_metrics.tsv", sep="\t", index=False, na_rep="NA")

print("[qc_summary_table] Done -- " + tables_dir + "/qc_summary.tsv, " + tables_dir + "/rnaseq_metrics.tsv")
