# RNA-seq Analysis Pipeline (mm10)

This repository contains an end-to-end RNA-seq analysis workflow in **R** for the GSE60450 mouse mammary gland dataset. The pipeline demonstrates read alignment QC, gene-level counting, filtering, exploratory data analysis, differential expression, and functional enrichment.

---

## Dataset

* **Source:** GEO accession [GSE60450](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60450)
* **Organism:** *Mus musculus* (mm10 genome build)
* **Samples:** Basal vs luminal epithelial cell types under virgin, pregnant, and lactating conditions
* **Files required:**

  * Raw FASTQ files (optional, if performing alignment)
  * Processed count matrix (`GSE60450_Lactation-GenewiseCounts.txt`)
  * Sample metadata (`SampleInfo.txt` / `SampleInfo_Corrected.txt`)

---

## Dependencies

This pipeline is implemented in **R (≥4.2)** and requires the following Bioconductor and CRAN packages:

* **Core RNA-seq analysis**
  `Rsubread`, `edgeR`, `limma`, `Glimma`
* **Visualization**
  `ggplot2`, `ggbio`, `gplots`, `RColorBrewer`
* **Annotation**
  `org.Mm.eg.db`, `AnnotationDbi`,
  `TxDb.Mmusculus.UCSC.mm10.knownGene`
* **Functional analysis**
  `goseq`, `fgsea`

Ensure Bioconductor is installed, then install missing packages with:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c(
  "Rsubread", "edgeR", "limma", "Glimma",
  "org.Mm.eg.db", "TxDb.Mmusculus.UCSC.mm10.knownGene",
  "goseq", "fgsea", "ggbio"
))
install.packages(c("gplots", "RColorBrewer", "ggplot2"))
```

---

## Workflow Overview

1. **Input preparation**

   * Identify FASTQs (`data/*.fastq.gz`) and/or BAMs (`bam/*.bam`).
   * Load sample metadata from `SampleInfo.txt`.

2. **Alignment (optional)**

   * `Rsubread::align()` against mm10 index.
   * QC via `qualityScores()` and mapping rates (`propmapped()`).

3. **Counting**

   * `featureCounts()` with inbuilt `mm10` annotation.
   * Alternatively, import pre-computed count matrix (GSE60450).

4. **Pre-filtering**

   * Retain genes with >0.5 CPM in ≥2 samples.
   * Rationale: reduces low-information genes, stabilises variance estimates.

5. **Exploratory Data Analysis (EDA)**

   * Library size distributions, logCPM boxplots.
   * Multidimensional scaling (MDS) plots coloured by cell type and condition.
   * Heatmap of top 500 variable genes.

6. **Differential Expression (DE)**

   * Model design: `~ CellType + Status` (additive).
   * Dispersion estimation with **edgeR**.
   * Contrasts:

     * Luminal vs basal
     * Pregnant vs virgin
   * Results visualised via smear plots, volcano plots, and Glimma interactive plots.

7. **Annotation**

   * Map Entrez IDs to gene symbols and names (`org.Mm.eg.db`).
   * Export annotated results to CSV.

8. **Genomic Context**

   * Retrieve exon coordinates from `TxDb`.
   * Construct BED file of significant hits (`topHits.bed`) for IGV/UCSC.
   * Coverage and gene model plots with `ggbio`.

9. **Functional Enrichment**

   * **GO analysis** with `goseq` (bias-corrected for gene length).
   * **Pathway analysis** with `fgsea` using MSigDB Hallmarks.
   * **Gene set testing** with `camera`/`roast` on C2 collections.

---

## Usage

Run the pipeline from the project root:

```r
source("rnaseq_mm10_pipeline.R")
```

---

## Notes and Customisation

* **Gene of interest plots**: Replace the Entrez ID in `gene_of_interest <- "110308"` with any valid mouse Entrez ID.
* **BAM visualisation**: Ensure `.bam` files are coordinate-sorted and indexed (`.bai`). Harmonise `seqlevelsStyle` between BAM and TxDb (e.g. `chr1` vs `1`).
* **Contrasts**: Modify `makeContrasts()` calls in Section 7 to test other biological hypotheses.
* **Species support**: To adapt for human RNA-seq, swap annotation packages to `org.Hs.eg.db` and `TxDb.Hsapiens.UCSC.hg38.knownGene`.

---

## References:

* Liao Y, Smyth GK, Shi W. (2019). *The R package Rsubread is easier, faster, cheaper and better for alignment and quantification of RNA-seq reads*. **Nucleic Acids Research**.
* Robinson MD, McCarthy DJ, Smyth GK. (2010). *edgeR: a Bioconductor package for differential expression analysis of digital gene expression data*. **Bioinformatics**.
* Liberzon A, et al. (2015). *The Molecular Signatures Database (MSigDB) hallmark gene set collection*. **Cell Systems**.