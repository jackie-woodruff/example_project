**Candidate Exercise: PBAF and BAF regions in human melanocytes**

**Background**

ARID2 is a subunit exclusive to the PBAF chromatin remodeling complex and is frequently mutated in melanoma. SS18 marks the related BAF complexes. Grossi et al. (*Mol Cell* 2025, PMID 40252649\) report that PBAF, unlike BAF, binds a subset of Polycomb-repressed regions on its own, and that ARID2 loss derepresses neuronal genes. Melanocytes arise from the neural crest, so keeping these genes silent may help maintain melanocyte identity.

Read the paper carefully. Your task is to define PBAF and BAF regions from primary data in normal human melanocytes (NHEM), characterize them, and test how they relate to gene expression changes after ARID2 loss.

**Central question:** What distinguishes PBAF-only regions from BAF regions, and are they linked to the genes that change when ARID2 is lost?

**Data (GEO SuperSeries GSE278549)**

| Purpose | Samples |
| :---- | :---- |
| Input | GSM8409484 |
| PBAF / BAF | ARID2 GSM8409485, SS18 GSM8409486 |
| Repressive mark | H3K27me3 GSM8409489 |
| Active marks | H3K27ac GSM8409487, H3K4me3 GSM8409490, H3K4me1 GSM8409491 |
| RNA-seq, ARID2 WT vs KO | GSM8476629–GSM8476634 |

Start from raw reads. Choose your own tools and genome build, and justify them briefly.

**Tasks**

1\. **Define PBAF and BAF regions.** Classify regions as PBAF-only, shared, or BAF-only, using ARID2 and SS18. Explain your overlap rules and how sensitive the class sizes are to them.

2\. **Characterize the region classes.** Profile the histone marks across classes (active vs repressed, promoter vs enhancer) and identify a Polycomb-repressed subset of PBAF-only regions, if one exists.

3\. **Motif analysis.** Call enriched motifs in each region class, and in the repressed PBAF subset. Choose appropriate backgrounds and explain them. Interpret which transcription factors might recruit, or depend on, each complex.

4\. **Link regions to differential expression.** Run differential expression in ARID2 WT vs KO. Test whether genes associated with each region class are preferentially up- or downregulated. Consider how you assign regions to genes, and how you handle genes that are silent at baseline.

5\. **Your own analysis.** Add one new piece of analysis. It can improve on a method used in the paper or in Tasks 1–4, or extend the results in a new direction. You may use additional public data if it helps. Explain what question it answers, why you chose it, and what it adds.

6\. **Assess the evidence.** Say how well your results support the paper’s model, where the data are weak or underpowered, and which of your choices most affect the conclusions.

**Deliverables**

• **A PowerPoint presentation** (about 20–25 minutes, 12–18 slides): your plan, key results and decisions for each task, any differences from the paper, your assessment, and QC in backup slides. About 30 minutes of discussion follows.

• **Your code:** scripts or notebooks in whatever form you normally work, with enough notes to follow the order they were run in.

**Notes**

• Call peaks only for ARID2 and SS18. No need to do for the histone marks.

• LLM use is allowed, but you are fully responsible for understanding and justifying every decision and parameter you use.

• Reasoning and documented choices matter more than matching the paper’s figures.

• Where the design limits your conclusions, say so.

• Timeline: 2 weeks.

