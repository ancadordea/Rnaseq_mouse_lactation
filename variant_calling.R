# RNA-seq (mm10): alignment, QC, counting, filtering, EDA, DE, GSEA, and RNA-seq-aware variant calling + annotation

suppressPackageStartupMessages({
  library(Rsubread)         # alignments, featureCounts, qualityScores
  library(edgeR)            # DGEList, CPMs, dispersion, GLMs
  library(limma)            # design/contrasts, camera/roast helpers
  library(Glimma)           # interactive MDS/volcano
  library(gplots)           # heatmap.2
  library(RColorBrewer)     # palettes
  library(AnnotationDbi)    # select(), keys()
  library(org.Mm.eg.db)     # mouse gene annotations
  library(GenomicRanges)    # ranges tooling
  library(GenomicAlignments)# readGAlignments, coverage
  library(ggplot2)          # quick plots
  library(ggbio)            # genome tracks
  library(rtracklayer)      # export BED
  library(goseq)            # GO over-representation (length bias aware)
  library(fgsea)            # fast GSEA
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)  # mm10 gene models
  library(VariantAnnotation) # readVcf, simple variant ops
})

set.seed(1)

# 0) CONFIG: paths and external tool settings

# I/O directories
data_dir   <- "data"
bam_dir    <- "bam"
rdata_dir  <- "Robjects"
out_dir    <- "outputs"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Reference genome (mm10) — REQUIRED for alignment and variant calling
# Provide a FASTA file path (unzipped) for mm10 reference
ref_fa     <- Sys.getenv("MM10_FASTA", unset = "path/to/mm10.fa")
idx_base   <- Sys.getenv("RSUBREAD_INDEX", unset = file.path(out_dir, "mm10_index"))

# External tools (required for variant calling steps)
SAMTOOLS   <- Sys.getenv("SAMTOOLS", unset = "samtools")
GATK       <- Sys.getenv("GATK",     unset = "gatk")
BCFTOOLS   <- Sys.getenv("BCFTOOLS", unset = "bcftools")

# Variant calling mode: "gatk" (recommended for RNA-seq) or "bcftools"
vcall_mode <- Sys.getenv("VCALL_MODE", unset = "gatk")

# Flags (auto-detected, but you can force TRUE/FALSE if needed)
auto_align_if_fastq_no_bam <- TRUE
run_variant_calling         <- TRUE  # set FALSE to skip

# Preloaded objects (optional)
if (file.exists(file.path(rdata_dir, "preprocessing.Rdata"))) {
  load(file.path(rdata_dir, "preprocessing.Rdata"))
}


# 1) Discover inputs and quick alignment QC


fastq.files <- list.files(data_dir, pattern = "\\.fastq\\.gz$", full.names = TRUE)
cat("# FASTQs:\n"); print(fastq.files)

# Look for BAMs both under data/ and bam/, case-insensitive:
bam.files <- unique(c(
  list.files(data_dir, pattern = "(?i)\\.bam$", full.names = TRUE),
  if (dir.exists(bam_dir)) list.files(bam_dir, pattern = "(?i)\\.bam$", full.names = TRUE)
))
cat("# BAMs:\n"); print(bam.files)


# 1A) OPTIONAL: Align FASTQ -> BAM with Rsubread


need_alignment <- length(fastq.files) > 0 && (length(bam.files) == 0) && auto_align_if_fastq_no_bam

if (need_alignment) {
  message("[align] No BAMs found; FASTQs detected. Proceeding to build index (if missing) and align with Rsubread::align().")

  # Build index if absent (Rsubread creates 6 files with this basename)
  idx_files <- paste0(idx_base, c(".00.b.array", ".00.b.tab", ".00.sa", ".01.b.array", ".01.b.tab", ".01.sa"))
  if (!all(file.exists(idx_files))) {
    stopifnot(file.exists(ref_fa))
    message("[align] Building Rsubread index at ", idx_base)
    Rsubread::buildindex(basename = idx_base, reference = ref_fa)
  } else {
    message("[align] Found existing Rsubread index at ", idx_base)
  }

  # Align single-end FASTQs (extend for paired-end as needed)
  out_bams <- file.path(bam_dir, gsub("\\.fastq\\.gz$", ".bam", basename(fastq.files)))
  if (!dir.exists(bam_dir)) dir.create(bam_dir, recursive = TRUE)

  aln <- Rsubread::align(index = idx_base,
                         readfile1 = fastq.files,
                         input_format = "gzFASTQ",
                         output_file = out_bams,
                         nthreads = max(1, parallel::detectCores() - 1))
  print(head(aln))

  bam.files <- out_bams
}

# Quick mapping proportion if BAMs exist
if (length(bam.files)) {
  props <- propmapped(files = bam.files)
  cat("# Proportion mapped (per BAM):\n"); print(props)
}

# Peek at base quality distribution on one FASTQ (spot-check)
fq_example <- if (length(fastq.files)) fastq.files[1] else NA
if (is.finite(fq_example)) {
  qs <- qualityScores(filename = fq_example, nreads = 100)
  cat("# qualityScores dims: "); print(dim(qs))
  try(boxplot(qs, main = "Per-cycle base qualities (first 100 reads)"))
}

# 2) Counting with featureCounts (if BAMs available)

if (length(bam.files)) {
  fc <- featureCounts(bam.files, annot.inbuilt = "mm10")
  cat("# featureCounts stats:\n"); print(fc$stat)
  cat("# featureCounts counts dims (genes x samples): "); print(dim(fc$counts))
}


# 3) Load sample metadata and public count matrix (GSE60450)

sampleinfo <- read.delim(file.path(data_dir, "SampleInfo.txt"), stringsAsFactors = FALSE)
print(sampleinfo)

seqdata <- read.delim(file.path(data_dir, "GSE60450_Lactation-GenewiseCounts.txt"),
                      stringsAsFactors = FALSE)
cat("# raw genewise counts dims: "); print(dim(seqdata))

# Keep counts, park gene IDs as rownames (Entrez IDs):
countdata <- seqdata[, -(1:2)]
rownames(countdata) <- seqdata[, 1]

# Make sample names match metadata: trim to first 7 chars as in the course
colnames(countdata) <- substr(colnames(countdata), 1, 7)
stopifnot(all(colnames(countdata) == sampleinfo$SampleName))


# 4) Pre-filtering: keep genes with minimal expression

myCPM  <- cpm(countdata)
thresh <- myCPM > 0.5
cat("# table of TRUEs per gene (how many samples > 0.5 CPM):\n")
print(table(rowSums(thresh)))

keep <- rowSums(thresh) >= 2
counts.keep <- countdata[keep, ]
cat("# kept genes: "); print(dim(counts.keep)[1])

# Sanity check plot
try({
  plot(myCPM[, 1], countdata[, 1],
       xlab = "CPM (sample 1)", ylab = "Raw counts (sample 1)",
       main = "Counts vs CPM (sanity check)")
  abline(v = 0.5, lty = 2)
})


# 5) DGE object, library sizes, logCPM, MDS

dge <- DGEList(counts.keep)
dge <- calcNormFactors(dge)  # TMM normalisation

# Library sizes
try(barplot(dge$samples$lib.size, names = colnames(dge), las = 2,
        main = "Library sizes"))

# LogCPM distribution
logcounts <- cpm(dge, log = TRUE)
try({
  boxplot(logcounts, las = 2, ylab = "log2 CPM", main = "logCPM (unnormalised)")
  abline(h = median(logcounts), col = "blue")
})

# Basic MDS
try(plotMDS(dge, main = "MDS (default)"))

# Colour by biology 
col.cell   <- c("purple","pink")[factor(sampleinfo$CellType)]
col.status <- c("blue","red","darkgreen")[factor(sampleinfo$Status)]

try({
  par(mfrow = c(1, 2))
  plotMDS(dge, col = col.cell);   legend("topleft", fill = c("purple","orange"),
                                       legend = levels(factor(sampleinfo$CellType)))
  title("By cell type")

  plotMDS(dge, col = col.status); legend("topleft", fill = c("blue","red","darkgreen"),
                                       legend = levels(factor(sampleinfo$Status)), cex = 0.8)
  title("By status")
  par(mfrow = c(1, 1))
})

# Interactive view
labels <- paste(sampleinfo$SampleName, sampleinfo$CellType, sampleinfo$Status)
group  <- factor(paste(sampleinfo$CellType, sampleinfo$Status, sep = "."))
try(glMDSPlot(dge, labels = labels, groups = group, folder = file.path(out_dir, "mds_html")))


# 6) Highly variable genes heatmap

var_genes <- apply(logcounts, 1, var)
select_var <- names(sort(var_genes, decreasing = TRUE))[1:500]
hv_lcpm <- logcounts[select_var, ]

mypalette <- brewer.pal(11, "RdYlBu")
morecols  <- colorRampPalette(mypalette)
col.cell  <- c("purple","orange")[factor(sampleinfo$CellType)]

try({
  heatmap.2(hv_lcpm,
            col = rev(morecols(50)),
            trace = "none",
            main = "Top 500 most variable genes (row-scaled)",
            ColSideColors = col.cell, scale = "row")

  png(file = file.path(out_dir, "High_var_genes.heatmap.png"), width = 1200, height = 1000, res = 150)
  heatmap.2(hv_lcpm, col = rev(morecols(50)), trace = "none",
            main = "Top 500 most variable genes (row-scaled)",
            ColSideColors = col.cell, scale = "row")
  dev.off()
})

# MD plots pre/post normalisation (spot differences)
try({
  par(mfrow = c(1, 2))
  plotMD(logcounts, column = 7);  abline(h = 0, col = "grey")
  plotMD(dge,       column = 7);  abline(h = 0, col = "grey")
  par(mfrow = c(1, 1))
})

# Persist for reuse
if (!dir.exists(rdata_dir)) dir.create(rdata_dir, recursive = TRUE)
save(group, dge, sampleinfo, file = file.path(rdata_dir, "preprocessing.Rdata"))


# 7) Design, dispersion, GLM fit, and contrasts

# Encode design as additive: type + status
type   <- factor(sampleinfo$CellType)   # basal / luminal
status <- factor(sampleinfo$Status)     # lactate / pregnant / virgin

design <- model.matrix(~ type + status)
rownames(design) <- colnames(dge)

dge  <- estimateDisp(dge, design)
fit  <- glmFit(dge, design)

# Contrast: luminal vs basal (this is just the 'typeluminal' coefficient)
coef_luminal <- "typeluminal"
stopifnot(coef_luminal %in% colnames(design))
lrt.BvsL <- glmLRT(fit, coef = which(colnames(design) == coef_luminal))

# Contrast: pregnant vs virgin within status (difference of coefficients)
PvsV <- makeContrasts(statuspregnant - statusvirgin, levels = design)
lrt.PvsV <- glmLRT(fit, contrast = PvsV)

save(lrt.BvsL, lrt.PvsV, dge, group, file = file.path(rdata_dir, "DE.Rdata"))


# 8) DE tables, visuals, and annotation (org.Mm.eg.db)

results <- as.data.frame(topTags(lrt.BvsL, n = Inf))
cat("# DE table dims (BvsL): "); print(dim(results))

de_call <- decideTestsDGE(lrt.BvsL)  # -1/0/1 calls
detags  <- rownames(dge)[as.logical(de_call)]
try(plotSmear(lrt.BvsL, de.tags = detags, main = "Smear plot (BvsL)"))

# Annotate with Entrez/Symbol/Name
ann <- AnnotationDbi::select(org.Mm.eg.db,
                             keys = rownames(results),
                             keytype = "ENTREZID",
                             columns = c("ENTREZID", "SYMBOL", "GENENAME"))
# Keep a single row per ENTREZID (first hit)
ann <- ann[!duplicated(ann$ENTREZID), ]
results.annotated <- cbind(results, ann[match(rownames(results), ann$ENTREZID), ])
write.csv(results.annotated, file = file.path(out_dir, "BvsL_results_annotated.csv"), row.names = TRUE)

# Volcano-like scatter
try({
  signif <- -log10(results.annotated$FDR)
  plot(results.annotated$logFC, signif, pch = 16,
       xlab = "logFC (BvsL)", ylab = "-log10(FDR)")
  points(results.annotated[detags, "logFC"],
         -log10(results.annotated[detags, "FDR"]),
         pch = 16, col = "red")
})

# Quick per-group view for a marker gene (e.g., 110308/Krt5 in this dataset)
try({
  normCounts <- cpm(dge, log = TRUE, prior.count = 2)
  nice.col <- brewer.pal(6, name = "Dark2")
  stripchart(normCounts["110308", ] ~ group, vertical = TRUE, las = 2,
             pch = 16, cex = 1.2, col = nice.col,
             ylab = "Normalised log2 expression", main = "Krt5 (110308)")
})

# Glimma volcano with linked counts
try({
  group2 <- group
  levels(group2) <- c("basal.lactate","basal.preg","basal.virgin",
                      "lum.lactate","lum.preg","lum.virgin")
  glXYPlot(x = results$logFC, y = -log10(results$FDR),
           xlab = "logFC", ylab = "-log10(FDR)", main = "BvsL (glmLRT)",
           counts = dge$counts, groups = group2, status = de_call,
           anno = results.annotated, id.column = "ENTREZID", folder = file.path(out_dir, "volcano_html"))
})


# 9) Genomic context for significant hits (TxDb + ggbio)

tx  <- TxDb.Mmusculus.UCSC.mm10.knownGene
exo <- exonsBy(tx, "gene")

# Build a BED of significant regions with colors by logFC
sigGenes   <- results.annotated[detags, ]
exoRanges  <- unlist(range(exo))  # exon ranges collapsed per gene
sigRegions <- exoRanges[na.omit(match(sigGenes$ENTREZID, names(exoRanges)))]

mcols(sigRegions) <- sigGenes[match(names(sigRegions), rownames(sigGenes)), ]
Score <- -log10(sigRegions$FDR)

rbPal <- colorRampPalette(c("red", "blue"))
logfc <- pmax(pmin(sigRegions$logFC, 5), -5)
Col   <- rbPal(10)[as.numeric(cut(logfc, breaks = 10))]

mcols(sigRegions)$score   <- Score
mcols(sigRegions)$itemRgb <- Col
sigRegions <- keepSeqlevels(sigRegions, paste0("chr", c(1:19, "X", "Y")), pruning.mode = "coarse")

export(sigRegions, con = file.path(out_dir, "topHits.bed"))  # easy to browse in IGV/UCSC

# Optional: inspect coverage over a gene 
if (length(bam.files)) {
  gene_of_interest <- "110308"  # Entrez ID; or map from SYMBOL
  if (gene_of_interest %in% names(exo)) {
    bam_to_view <- bam.files[1]
    generegion <- range(exo[[gene_of_interest]])
    bf <- Rsamtools::BamFile(bam_to_view)
    GenomeInfoDb::seqlevelsStyle(generegion) <- GenomeInfoDb::seqlevelsStyle(bf)
    if (!file.exists(paste0(bam_to_view, ".bai"))) Rsamtools::indexBam(bam_to_view)

    try(autoplot(bf, which = generegion, stat = "coverage"))
    try(autoplot(tx, which = generegion))
  }
}


# 10) GO (goseq) and GSEA (fgsea)

# Binary DEG list (FDR < 0.01):
deg_flag <- results$FDR < 0.01
names(deg_flag) <- rownames(results)

pwf <- nullp(deg_flag, "mm10", "knownGene")
go.results <- goseq(pwf, "mm10", "knownGene")
utils::write.csv(go.results, file = file.path(out_dir, "GO_goseq_results.csv"), row.names = FALSE)

# GSEA on ranked logFC:
results.ord <- results[order(-results$logFC), ]
ranks <- results.ord$logFC; names(ranks) <- rownames(results.ord)

# Load mouse MSigDB Hallmarks (object 'Mm.H' expected)
# Provide this file under data_dir
if (file.exists(file.path(data_dir, "mouse_H_v5.rdata"))) {
  load(file.path(data_dir, "mouse_H_v5.rdata"))  # provides Mm.H
  pathways <- Mm.H

  fgseaRes <- fgsea(pathways, ranks, minSize = 15, maxSize = 500, nperm = 1000)
  fgseaRes <- fgseaRes[order(fgseaRes$padj), ]
  utils::write.csv(as.data.frame(fgseaRes), file = file.path(out_dir, "fgsea_results.csv"), row.names = FALSE)

  # Example: top sets table plot (if interactive device available)
  topUp   <- fgseaRes[fgseaRes$ES > 0][head(order(fgseaRes[fgseaRes$ES > 0]$pval), 10), ]$pathway
  topDown <- fgseaRes[fgseaRes$ES < 0][head(order(fgseaRes[fgseaRes$ES < 0]$pval), 10), ]$pathway
  topPath <- c(topUp, rev(topDown))
  if (length(topPath)) {
    try(plotGseaTable(pathways[topPath], ranks, fgseaRes, gseaParam = 0.5))
  }
}


# 11) Gene-set testing with camera/roast (C2 example)

if (file.exists(file.path(data_dir, "mouse_c2_v5.rdata"))) {
  load(file.path(data_dir, "mouse_c2_v5.rdata"))
  c2.ind <- ids2indices(Mm.c2, rownames(dge$counts))

  gst.camera <- camera.DGEList(dge, index = c2.ind, design = design,
                               contrast = which(colnames(design) == coef_luminal),
                               inter.gene.cor = 0.05)
  utils::write.csv(gst.camera, file = file.path(out_dir, "gst_LumVsBas.csv"))

  myc_idx <- grep("MYC_", names(c2.ind))
  if (length(myc_idx)) {
    myc.rst <- roast(dge, index = c2.ind[myc_idx], design = design,
                     contrast = which(colnames(design) == coef_luminal), nrot = 999)
    utils::write.csv(as.data.frame(myc.rst), file = file.path(out_dir, "roast_MYC_sets.csv"))
  }
}


# 12) RNA-seq VARIANT CALLING (splice-aware) + basic annotation

# This block uses external tools (samtools, GATK or bcftools). Provide ref_fa.
# Output: per-sample VCFs in outputs/vcf/

vcf_dir <- file.path(out_dir, "vcf")
if (!dir.exists(vcf_dir)) dir.create(vcf_dir, recursive = TRUE)

can_run_vcalling <- run_variant_calling && length(bam.files) > 0 && file.exists(ref_fa)

if (can_run_vcalling) {
  message("[variants] Starting RNA-seq-aware variant calling using ", vcall_mode)

  for (bam in bam.files) {
    sample <- sub("\\.bam$", "", basename(bam))
    sorted_bam <- file.path(vcf_dir, paste0(sample, ".sorted.bam"))
    split_bam  <- file.path(vcf_dir, paste0(sample, ".split.bam"))
    vcf_gz     <- file.path(vcf_dir, paste0(sample, ".vcf.gz"))

    # Sort and index
    cmd_sort  <- sprintf("%s sort -o %s %s", SAMTOOLS, shQuote(sorted_bam), shQuote(bam))
    cmd_index <- sprintf("%s index %s", SAMTOOLS, shQuote(sorted_bam))
    message("[variants] ", cmd_sort);  system(cmd_sort)
    message("[variants] ", cmd_index); system(cmd_index)

    if (vcall_mode == "gatk") {
      # Split N-cigar (RNA-seq specific) and call with HaplotypeCaller
      cmd_split <- sprintf("%s SplitNCigarReads -R %s -I %s -O %s",
                           GATK, shQuote(ref_fa), shQuote(sorted_bam), shQuote(split_bam))
      message("[variants] ", cmd_split); system(cmd_split)

      gvcf_gz <- file.path(vcf_dir, paste0(sample, ".g.vcf.gz"))
      cmd_hc  <- sprintf("%s HaplotypeCaller -R %s -I %s -O %s -ERC GVCF",
                         GATK, shQuote(ref_fa), shQuote(split_bam), shQuote(gvcf_gz))
      message("[variants] ", cmd_hc); system(cmd_hc)

      cmd_geno <- sprintf("%s GenotypeGVCFs -R %s -V %s -O %s",
                          GATK, shQuote(ref_fa), shQuote(gvcf_gz), shQuote(vcf_gz))
      message("[variants] ", cmd_geno); system(cmd_geno)

    } else if (vcall_mode == "bcftools") {
      # bcftools pipeline (not RNA-specific, but fast). Use split BAM anyway.
      cmd_split <- sprintf("%s SplitNCigarReads -R %s -I %s -O %s",
                           GATK, shQuote(ref_fa), shQuote(sorted_bam), shQuote(split_bam))
      message("[variants] ", cmd_split); system(cmd_split)

      cmd_mpile <- sprintf("%s mpileup -f %s %s | %s call -mv -Oz -o %s",
                           BCFTOOLS, shQuote(ref_fa), shQuote(split_bam), BCFTOOLS, shQuote(vcf_gz))
      message("[variants] ", cmd_mpile); system(cmd_mpile)
      system(sprintf("%s index %s", BCFTOOLS, shQuote(vcf_gz)))
    }

    # Simple in-R inspection/annotation scaffold
    if (file.exists(vcf_gz)) {
      vcf <- try(readVcf(vcf_gz, genome = "mm10"), silent = TRUE)
      if (!inherits(vcf, "try-error")) {
        # Extract a small summary table
        vr <- as.data.frame(rowRanges(vcf))
        info <- as.data.frame(VariantAnnotation::info(vcf))
        tb <- cbind(vr[, c("seqnames","start","REF","ALT")], info)
        utils::write.csv(tb, file = file.path(vcf_dir, paste0(sample, "_vcf_summary.csv")), row.names = FALSE)
      }
    }
  }

  message("[variants] Variant calling finished. VCFs and summaries in ", vcf_dir)

  message("[variants] For rich functional effect annotation, run Ensembl VEP (offline) on the VCFs,\n",
          "then re-import into R with VariantAnnotation for downstream joins with DE results.")
}

# Save session info for reproducibility
utils::writeLines(capture.output(sessionInfo()), con = file.path(out_dir, "sessionInfo.txt"))

message("All done. Key outputs in ", normalizePath(out_dir))
