# ============================================================
# 13 - GSE154778 single-cell RNA-seq: loading, QC, clustering and cell-type labels
#
# Dataset: Lin et al. 2020 (Genome Medicine). 10x Genomics 3' scRNA-seq of 10 primary PDAC
# (surgical resection) and 6 metastases (19G core-needle biopsies of living patients:
# MET01, 02, 04, 05, 06 = liver; MET03 = omentum).
#
# Key decisions (see wiki for reasoning):
#   - Samples were processed with three Cell Ranger references, so genes are matched by
#     Ensembl ID (30,358 shared) rather than by name (20,283 shared). Names come from P01's
#     (newest) features file.
#   - MET02-MET06 contain no mitochondrial reads (removed upstream), so % mitochondrial is
#     only a filter where it exists; MT and haemoglobin genes are excluded from variable genes.
#   - QC: 300-7000 genes, >= 1000 UMIs, < 20% mitochondrial, < 5% haemoglobin.
#     P02 (dying cells), P04 (shallow library) and MET03 (red blood cells) lose most cells.
#
# Output: data/processed/gse154778_samples.rds, gse154778_labelled.rds
#         results/tables/GSE154778_qc_per_sample.csv, GSE154778_cluster_markers.csv,
#                        GSE154778_celltype_composition.csv
#         results/figures/GSE154778_qc_violin.png, GSE154778_elbow.png,
#                         GSE154778_umap_clusters.png, GSE154778_umap_sample.png,
#                         GSE154778_umap_celltype.png, GSE154778_marker_dotplot.png
# ============================================================

setwd("C:/Sanjay/mPDAC Project")

library(GEOquery)
library(Seurat)
library(ggplot2)
options(timeout = 3600)

# 1. Download (sample table + raw 10x files; cached after the first run)
gse3 <- getGEO("GSE154778", GSEMatrix = TRUE, destdir = "data/raw/GEO")
pd3  <- pData(gse3[[1]])
if (!file.exists("data/raw/GSE154778/GSE154778_RAW.tar")) {
  getGEOSuppFiles("GSE154778", baseDir = "data/raw", filter_regex = "RAW")
}
if (!dir.exists("data/raw/GSE154778/raw")) {
  untar("data/raw/GSE154778/GSE154778_RAW.tar", exdir = "data/raw/GSE154778/raw")
}

pd3$sample <- sub(":.*", "", pd3$title)                       # P01 ... MET06
pd3$tissue <- pd3$`tissue type:ch1`
pd3$site   <- ifelse(pd3$tissue == "Primary", "Pancreas",
              ifelse(pd3$sample == "MET03", "Omentum", "Liver"))   # sites: Lin et al. Table 1
saveRDS(pd3, "data/processed/gse154778_samples.rds")

# 2. Read counts with Ensembl IDs and keep IDs present in all 16 samples
files     <- list.files("data/raw/GSE154778/raw", full.names = TRUE)
feat_file <- function(gsm) grep(paste0(gsm, "_.*(features|genes)"), files, value = TRUE)
mats <- list()
for (gsm in rownames(pd3)) {
  mats[[pd3[gsm, "sample"]]] <- ReadMtx(
    mtx      = grep(paste0(gsm, "_.*matrix"),   files, value = TRUE),
    cells    = grep(paste0(gsm, "_.*barcodes"), files, value = TRUE),
    features = feat_file(gsm), feature.column = 1)
}
shared_ids <- Reduce(intersect, lapply(mats, rownames))
length(shared_ids)                                            # 30,358

p01    <- read.delim(feat_file("GSM4679532"), header = FALSE)
id2sym <- setNames(p01$V2, p01$V1)
sym    <- make.unique(gsub("_", "-", id2sym[shared_ids]))

objs <- list()
for (gsm in rownames(pd3)) {
  nm <- pd3[gsm, "sample"]
  m  <- mats[[nm]][shared_ids, ]
  rownames(m) <- sym
  o <- CreateSeuratObject(counts = m, project = nm)
  o$sample <- nm; o$tissue <- pd3[gsm, "tissue"]; o$site <- pd3[gsm, "site"]
  objs[[nm]] <- o
}
pdac <- merge(objs[[1]], y = objs[-1], add.cell.ids = names(objs), project = "GSE154778")
pdac <- JoinLayers(pdac)
rm(mats, objs); gc()
pdac                                                           # 30,358 genes x 17,086 cells

# 3. QC metrics
hb_genes <- grep("^HB[ABDGEMQZ][0-9]?$", rownames(pdac), value = TRUE)
pdac[["percent.mt"]] <- PercentageFeatureSet(pdac, pattern = "^MT-")
pdac[["percent.hb"]] <- PercentageFeatureSet(pdac, features = hb_genes)
pdac$sample <- factor(pdac$sample, levels = c(sprintf("P%02d", 1:10), paste0("MET0", 1:6)))
round(tapply(pdac$percent.mt, pdac$sample, median), 2)        # MET02-06 = 0 (removed upstream)

p_qc <- VlnPlot(pdac, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.hb"),
                group.by = "sample", pt.size = 0, ncol = 2, layer = "counts")
ggsave("results/figures/GSE154778_qc_violin.png", p_qc, width = 14, height = 9, dpi = 300)

pass <- with(pdac@meta.data, nFeature_RNA >= 300 & nFeature_RNA <= 7000 &
                             nCount_RNA >= 1000 & percent.mt < 20 & percent.hb < 5)
qc <- data.frame(total = as.vector(table(pdac$sample)),
                 kept  = as.vector(tapply(pass, pdac$sample, sum)),
                 row.names = levels(pdac$sample))
qc$pct_kept <- round(100 * qc$kept / qc$total)
qc                                                             # 14,070 of 17,086 kept
write.csv(qc, "results/tables/GSE154778_qc_per_sample.csv")

# 4. Filter, normalise, variable genes (without MT/HB), PCA
pdac <- subset(pdac, subset = nFeature_RNA >= 300 & nFeature_RNA <= 7000 &
                              nCount_RNA >= 1000 & percent.mt < 20 & percent.hb < 5)
pdac <- NormalizeData(pdac)
pdac <- FindVariableFeatures(pdac, nfeatures = 2000)
vf   <- VariableFeatures(pdac)
VariableFeatures(pdac) <- vf[!(grepl("^MT-", vf) | vf %in% hb_genes)]    # 15 removed
pdac <- ScaleData(pdac)
pdac <- RunPCA(pdac, npcs = 50, verbose = FALSE)
print(pdac[["pca"]], dims = 1:5, nfeatures = 6)
ggsave("results/figures/GSE154778_elbow.png", ElbowPlot(pdac, ndims = 50),
       width = 7, height = 5, dpi = 300)

# 5. Clusters (20 PCs, resolution 0.5) and UMAP
pdac <- FindNeighbors(pdac, dims = 1:20)
pdac <- FindClusters(pdac, resolution = 0.5)
pdac <- RunUMAP(pdac, dims = 1:20)
table(Idents(pdac))                                            # 17 clusters, 0 = 2,479 cells ... 16 = 259
table(cluster = Idents(pdac), sample = pdac$sample)

ggsave("results/figures/GSE154778_umap_clusters.png",
       DimPlot(pdac, label = TRUE, repel = TRUE) + NoLegend(), width = 8, height = 7, dpi = 300)
ggsave("results/figures/GSE154778_umap_sample.png",
       DimPlot(pdac, group.by = "sample"), width = 9, height = 7, dpi = 300)

# 6. Markers
markers <- c("KRT19", "EPCAM", "KRT8", "TFF1", "KRT5", "S100A2", "PRSS1", "CPA1",
             "CHGA", "INS", "COL1A1", "DCN", "LUM", "RGS5", "ACTA2", "VWF",
             "PTPRC", "CD3D", "CD8A", "NKG7", "MS4A1", "JCHAIN", "CD68", "CD14",
             "C1QA", "TPSAB1", "ALB", "APOA1", "MKI67")
ggsave("results/figures/GSE154778_marker_dotplot.png",
       DotPlot(pdac, features = markers) + RotatedAxis(), width = 14, height = 7, dpi = 300)

all_markers <- FindAllMarkers(pdac, only.pos = TRUE, min.pct = 0.25,
                              logfc.threshold = 0.5, max.cells.per.ident = 300)
write.csv(all_markers, "results/tables/GSE154778_cluster_markers.csv", row.names = FALSE)

# Check clusters 8 and 11 against classical (4) and basal (1) cancer and MET05 (0)
DotPlot(pdac, features = c("KRT19", "CEACAM6", "TFF1", "MUC5AC", "CFTR", "SLC4A4", "PRSS1", "CPA1"),
        idents = c("0", "8", "11", "4", "1")) + RotatedAxis()

# 7. Labels. Cluster numbers come from step 5: if a rerun gives different cluster sizes,
#    check the markers before reusing these labels.
labels <- c("0"  = "Cancer MET05 (acinar-like)", "1"  = "Cancer MET06 (basal-like)",
            "2"  = "Macrophages",                "3"  = "Cancer P10",
            "4"  = "Cancer P08 (classical)",     "5"  = "Cancer MET02",
            "6"  = "Fibroblasts (C7+)",          "7"  = "Fibroblasts (LRRC15+)",
            "8"  = "Cancer, shared state",       "9"  = "T/NK cells",
            "10" = "Cancer P03",                 "11" = "Ductal P06 (uncertain)",
            "12" = "Endothelial",                "13" = "Cancer MET01",
            "14" = "Cancer P01",                 "15" = "Cancer MET05 (dividing)",
            "16" = "Cancer MET06 (dividing)")
broad  <- c("0" = "Cancer", "1" = "Cancer", "2" = "Macrophage", "3" = "Cancer", "4" = "Cancer",
            "5" = "Cancer", "6" = "Fibroblast", "7" = "Fibroblast", "8" = "Cancer", "9" = "T/NK",
            "10" = "Cancer", "11" = "Ductal (uncertain)", "12" = "Endothelial", "13" = "Cancer",
            "14" = "Cancer", "15" = "Cancer", "16" = "Cancer")
pdac$label    <- unname(labels[as.character(pdac$seurat_clusters)])
pdac$celltype <- unname(broad[as.character(pdac$seurat_clusters)])
table(pdac$celltype)       # Cancer 9,726; Macrophage 1,564; Fibroblast 1,472; T/NK 563; Ductal 397; Endothelial 348

ggsave("results/figures/GSE154778_umap_celltype.png",
       DimPlot(pdac, group.by = "celltype", label = TRUE, repel = TRUE) + NoLegend(),
       width = 8, height = 7, dpi = 300)

# 8. Cell-type composition per patient (reflects sampling: resection vs needle biopsy)
comp <- round(100 * prop.table(table(pdac$sample, pdac$celltype), 1), 1)
comp
write.csv(as.data.frame.matrix(comp), "results/tables/GSE154778_celltype_composition.csv")

saveRDS(pdac, "data/processed/gse154778_labelled.rds")
