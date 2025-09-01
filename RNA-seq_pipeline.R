# RNA-seq (mm10): alignment QC, counting, filtering, EDA, DE, GSEA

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
})

set.seed(1)

# 0) Paths & optional preloaded objects

data_dir <- "data"
bam_dir  <- "bam"
rdata_dir <- "Robjects"

if (file.exists(file.path(rdata_dir, "preprocessing.Rdata"))) {
  load(file.path(rdata_dir, "preprocessing.Rdata"))
}

# 1) Input discovery and quick alignment QC

fastq.files <- list.files(data_dir, pattern = "\\.fastq\\.gz$", full.names = TRUE)
cat("# FASTQs:\n"); print(fastq.files)

# Look for BAMs both under data/ and bam/, case-insensitive:
bam.files <- unique(c(
  list.files(data_dir, pattern = "(?i)\\.bam$", full.names = TRUE),
  if (dir.exists(bam_dir)) list.files(bam_dir, pattern = "(?i)\\.bam$", full.names = TRUE)
))
cat("# BAMs:\n"); print(bam.files)

# If I have BAMs, sanity-check mapping proportion:
if (length(bam.files)) {
  props <- propmapped(files = bam.files)
  cat("# Proportion mapped (per BAM):\n"); print(props)
}

# Peek at base quality distribution on one FASTQ (spot-check):
fq_example <- if (length(fastq.files)) fastq.files[1] else NA
if (is.finite(fq_example)) {
  qs <- qualityScores(filename = fq_example, nreads = 100)
  cat("# qualityScores dims: "); print(dim(qs))
  # Base quality boxplot: useful for quick eyeballing in an interactive session
  boxplot(qs, main = "Per-cycle base qualities (first 100 reads)")
}


# 2) Counting with featureCounts (if BAMs available)

# If I’ve aligned to mm10, built-in annotation is handy:
if (length(bam.files)) {
  fc <- featureCounts(bam.files, annot.inbuilt = "mm10")
  cat("# featureCounts stats:\n"); print(fc$stat)
  cat("# featureCounts counts dims (genes x samples): "); print(dim(fc$counts))
  # fc$counts and fc$annotation are available if I want to proceed from BAMs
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
#   use 0.5 CPM in at least 2 samples -> pragmatic and standard.

myCPM  <- cpm(countdata)
thresh <- myCPM > 0.5
cat("# table of TRUEs per gene (how many samples > 0.5 CPM):\n")
print(table(rowSums(thresh)))

keep <- rowSums(thresh) >= 2
counts.keep <- countdata[keep, ]
cat("# kept genes: "); print(dim(counts.keep)[1])

# Quick check: does ~0.5 CPM ~ 10–15 counts at typical lib sizes?
plot(myCPM[, 1], countdata[, 1],
     xlab = "CPM (sample 1)", ylab = "Raw counts (sample 1)",
     main = "Counts vs CPM (sanity check)")
abline(v = 0.5, lty = 2)


# 5) DGE object, library sizes, logCPM distribution, MDS

dge <- DGEList(counts.keep)
dge <- calcNormFactors(dge)  # TMM normalisation

# Library sizes
barplot(dge$samples$lib.size, names = colnames(dge), las = 2,
        main = "Library sizes")

# LogCPM distribution
logcounts <- cpm(dge, log = TRUE)
boxplot(logcounts, las = 2, ylab = "log2 CPM", main = "logCPM (unnormalised)")
abline(h = median(logcounts), col = "blue")

# Basic MDS
plotMDS(dge, main = "MDS (default)")

# Colour by biology 
col.cell   <- c("purple","pink")[factor(sampleinfo$CellType)]
col.status <- c("blue","red","darkgreen")[factor(sampleinfo$Status)]

par(mfrow = c(1, 2))
plotMDS(dge, col = col.cell);   legend("topleft", fill = c("purple","orange"),
                                       legend = levels(factor(sampleinfo$CellType)))
title("By cell type")

plotMDS(dge, col = col.status); legend("topleft", fill = c("blue","red","darkgreen"),
                                       legend = levels(factor(sampleinfo$Status)), cex = 0.8)
title("By status")
par(mfrow = c(1, 1))

# Interactive view:
labels <- paste(sampleinfo$SampleName, sampleinfo$CellType, sampleinfo$Status)
group  <- factor(paste(sampleinfo$CellType, sampleinfo$Status, sep = "."))
glMDSPlot(dge, labels = labels, groups = group, folder = "mds_html")


# 6) Highly variable genes heatmap (top 500 by variance on logCPM)

var_genes <- apply(logcounts, 1, var)
select_var <- names(sort(var_genes, decreasing = TRUE))[1:500]
hv_lcpm <- logcounts[select_var, ]

mypalette <- brewer.pal(11, "RdYlBu")
morecols  <- colorRampPalette(mypalette)
col.cell  <- c("purple","orange")[factor(sampleinfo$CellType)]

heatmap.2(hv_lcpm,
          col = rev(morecols(50)),
          trace = "none",
          main = "Top 500 most variable genes (row-scaled)",
          ColSideColors = col.cell, scale = "row")

# Save a copy to file
png(file = "High_var_genes.heatmap.png", width = 1200, height = 1000, res = 150)
heatmap.2(hv_lcpm, col = rev(morecols(50)), trace = "none",
          main = "Top 500 most variable genes (row-scaled)",
          ColSideColors = col.cell, scale = "row")
dev.off()

# MD plots pre/post normalisation (spot differences)
par(mfrow = c(1, 2))
plotMD(logcounts, column = 7);  abline(h = 0, col = "grey")
plotMD(dge,       column = 7);  abline(h = 0, col = "grey")
par(mfrow = c(1, 1))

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


# 8) DE tables, basic visuals, and annotation (org.Mm.eg.db)

results <- as.data.frame(topTags(lrt.BvsL, n = Inf))
cat("# DE table dims (BvsL): "); print(dim(results))

de_call <- decideTestsDGE(lrt.BvsL)  # -1/0/1 calls
detags  <- rownames(dge)[as.logical(de_call)]
plotSmear(lrt.BvsL, de.tags = detags, main = "Smear plot (BvsL)")

# Annotate with Entrez/Symbol/Name
ann <- AnnotationDbi::select(org.Mm.eg.db,
                             keys = rownames(results),
                             keytype = "ENTREZID",
                             columns = c("ENTREZID", "SYMBOL", "GENENAME"))
# Keep a single row per ENTREZID (first hit)
ann <- ann[!duplicated(ann$ENTREZID), ]
results.annotated <- cbind(results, ann[match(rownames(results), ann$ENTREZID), ])
write.csv(results.annotated, file = "BvsL_results_annotated.csv", row.names = TRUE)

# Volcano-like scatter
signif <- -log10(results.annotated$FDR)
plot(results.annotated$logFC, signif, pch = 16,
     xlab = "logFC (BvsL)", ylab = "-log10(FDR)")
points(results.annotated[detags, "logFC"],
       -log10(results.annotated[detags, "FDR"]),
       pch = 16, col = "red")

# Quick per-group view for a marker gene (e.g., 110308/Krt5 in this dataset)
normCounts <- cpm(dge, log = TRUE, prior.count = 2)
nice.col <- brewer.pal(6, name = "Dark2")
stripchart(normCounts["110308", ] ~ group, vertical = TRUE, las = 2,
           pch = 16, cex = 1.2, col = nice.col,
           ylab = "Normalised log2 expression", main = "Krt5 (110308)")

# Glimma volcano with linked counts
group2 <- group
levels(group2) <- c("basal.lactate","basal.preg","basal.virgin",
                    "lum.lactate","lum.preg","lum.virgin")
glXYPlot(x = results$logFC, y = -log10(results$FDR),
         xlab = "logFC", ylab = "-log10(FDR)", main = "BvsL (glmLRT)",
         counts = dge$counts, groups = group2, status = de_call,
         anno = results.annotated, id.column = "ENTREZID", folder = "volcano_html")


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

export(sigRegions, con = "topHits.bed")  # easy to browse in IGV/UCSC

# Optional: inspect coverage over a gene (replace with BAM)
if (length(bam.files)) {
  # Choose gene (Entrez ID) and BAM of interest
  gene_of_interest <- "110308"  # or map from SYMBOL
  stopifnot(gene_of_interest %in% names(exo))
  bam_to_view <- bam.files[1]

  # Harmonise seqlevels and ensure BAM index
  generegion <- range(exo[[gene_of_interest]])
  bf <- Rsamtools::BamFile(bam_to_view)
  GenomeInfoDb::seqlevelsStyle(generegion) <- GenomeInfoDb::seqlevelsStyle(bf)
  if (!file.exists(paste0(bam_to_view, ".bai"))) Rsamtools::indexBam(bam_to_view)

  # Option A: show read alignments
  ga <- readGAlignments(file = bam_to_view,
                        param = ScanBamParam(which = generegion,
                                             what = c("seq","mapq","flag")))
  autoplot(ga, which = generegion)

  # Option B: show coverage track (often more useful at a glance)
  autoplot(bf, which = generegion, stat = "coverage")

  # Gene model for context
  autoplot(tx, which = generegion)
}

# 10) GO (goseq) and GSEA (fgsea)

# Binary DEG list (FDR < 0.01):
deg_flag <- results$FDR < 0.01
names(deg_flag) <- rownames(results)

pwf <- nullp(deg_flag, "mm10", "knownGene")
go.results <- goseq(pwf, "mm10", "knownGene")
head(go.results)

# GSEA on ranked logFC:
results.ord <- results[order(-results$logFC), ]
ranks <- results.ord$logFC; names(ranks) <- rownames(results.ord)

# Load mouse MSigDB Hallmarks (object 'Mm.H' expected)
load(file.path(data_dir, "mouse_H_v5.rdata"))  # provides Mm.H
pathways <- Mm.H

fgseaRes <- fgsea(pathways, ranks, minSize = 15, maxSize = 500, nperm = 1000)
fgseaRes <- fgseaRes[order(fgseaRes$padj), ]
head(fgseaRes)

# Example: mark HALLMARK_MYOGENESIS membership along the ranked list
if ("HALLMARK_MYOGENESIS" %in% names(pathways)) {
  idx <- match(pathways[["HALLMARK_MYOGENESIS"]], names(ranks))
  idx <- idx[!is.na(idx)]
  ranks2 <- rep(0, length(ranks)); ranks2[idx] <- ranks[idx]
  barplot(ranks2, main = "Membership bars: HALLMARK_MYOGENESIS")
  plotEnrichment(pathways[["HALLMARK_MYOGENESIS"]], ranks)
}

# Show top 10 up/down sets in a GSEA summary table plot
topUp   <- fgseaRes[fgseaRes$ES > 0][head(order(fgseaRes[fgseaRes$ES > 0]$pval), 10), ]$pathway
topDown <- fgseaRes[fgseaRes$ES < 0][head(order(fgseaRes[fgseaRes$ES < 0]$pval), 10), ]$pathway
topPath <- c(topUp, rev(topDown))
if (length(topPath)) {
  plotGseaTable(pathways[topPath], ranks, fgseaRes, gseaParam = 0.5)
}


# 11) Gene-set testing with camera/roast (C2 example)

# Load mouse C2 collection (list 'Mm.c2' of Entrez IDs per set)
load(file.path(data_dir, "mouse_c2_v5.rdata"))
c2.ind <- ids2indices(Mm.c2, rownames(dge$counts))

# Reuse the design; test type (luminal vs basal) as in coef 2:
gst.camera <- camera.DGEList(dge, index = c2.ind, design = design,
                             contrast = which(colnames(design) == coef_luminal),
                             inter.gene.cor = 0.05)
head(gst.camera); table(gst.camera$FDR < 0.05)
write.csv(gst.camera, file = "gst_LumVsBas.csv")

# Narrow to MYC-related sets with roast (rotation tests)
myc_idx <- grep("MYC_", names(c2.ind))
if (length(myc_idx)) {
  myc.rst <- roast(dge, index = c2.ind[myc_idx], design = design,
                   contrast = which(colnames(design) == coef_luminal), nrot = 999)
  head(myc.rst, 15)
}


