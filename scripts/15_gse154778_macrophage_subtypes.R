# ============================================================
# 15 - GSE154778: macrophage subclusters - is lower MHC-II in metastases a change in
#      macrophage TYPE (composition) or the SAME type expressing less?
#
# Approach: take the 1,564 macrophages from script 14, re-find variable genes and PCs
# within macrophages only, cluster (12 PCs, resolution 0.3), label subclusters with
# literature markers, then compare the MHC-II score across subclusters.
#
# Subclusters (cells; main source; markers -> label; median MHC-II score):
#   0  600  P07 (536)            APOE, C1QA/C, TREM2   -> C1Q+ APOE+ TAM            2.27
#   1  388  P09 (253)            LYZ, S100A8/9, VCAN   -> Monocyte-like (primary)   1.63
#   2  213  many primaries       HLA-DR, CD74 highest  -> Antigen-presenting        3.05
#   3  163  MET06, MET04, MET03  S100A8/9, FCN1, LYZ   -> Monocyte-like (metastatic) 1.72
#   4  156  MET05, MET04         VSIG4, MARCO, SPP1    -> VSIG4+ MARCO+ SPP1+       1.00
#   5   44  mixed                MKI67                 -> Dividing                  2.01
#
# Results:
#   Primary and metastatic macrophages barely overlap: clusters 0-2 are >93% primary,
#   clusters 3-4 are 87-94% metastatic.
#   The MHC-II-rich antigen-presenting type (2) is nearly absent from metastases; the
#   lowest-MHC-II type (4: VSIG4+ MARCO+ SPP1+) is almost only metastatic. Cluster 4 lacks
#   CD5L and TIMD4, so it is NOT classic liver-resident Kupffer cells (more likely
#   monocyte-derived macrophages with some liver-niche features).
#   Like-for-like (monocyte-like 1 vs 3): 1.63 vs 1.72 -> no sign of suppression.
#   Contamination check: 27-54% of cells in EVERY subcluster carry >= 1 EPCAM/KRT19 read
#   (ambient RNA); removing them keeps the ranking (2 highest 3.06, 4 lowest 0.92);
#   monocyte-like 1.57 vs 1.35 - small, cell-level, untested.
#   Conclusion: the macrophage MHC-II drop in metastases (script 14) is mainly a change in
#   macrophage composition, not clear suppression within a shared type.
#
# Caveats: subclusters are dominated by one or two patients (patient and type are tangled);
# metastases are needle biopsies vs resected primaries (cluster 3's S100A8/9/FCN1 profile
# fits blood monocytes, which biopsies may capture more); cell-level medians, no patient-level test.
#
# Input : data/processed/gse154778_scored.rds (script 14)
# Output: data/processed/gse154778_macrophages.rds
#         results/tables/GSE154778_macrophage_subclusters.csv, GSE154778_macrophage_subcluster_by_sample.csv
#         results/figures/GSE154778_macrophage_umap.png, GSE154778_macrophage_dotplot.png,
#                         GSE154778_macrophage_MHCII.png
# ============================================================

setwd("C:/Sanjay/mPDAC Project")

library(Seurat)
library(ggplot2)
library(patchwork)

pdac <- readRDS("data/processed/gse154778_scored.rds")

# 1. Macrophages only
mac <- subset(pdac, subset = celltype == "Macrophage")
ncol(mac)                                   # 1564
table(mac$sample)                           # P07 602; P04 0

# 2. Re-find variable genes and PCs within macrophages
mac <- FindVariableFeatures(mac, nfeatures = 2000)
mac <- ScaleData(mac)
mac <- RunPCA(mac, npcs = 30, verbose = FALSE)
ElbowPlot(mac, ndims = 30)                  # flattens around PC 11-12 -> use 12

# 3. Cluster and UMAP
mac <- FindNeighbors(mac, dims = 1:12)
mac <- FindClusters(mac, resolution = 0.3)
mac <- RunUMAP(mac, dims = 1:12)
table(mac$seurat_clusters)                  # 600, 388, 213, 163, 156, 44
stopifnot(all(as.vector(table(mac$seurat_clusters)) == c(600, 388, 213, 163, 156, 44)))

# 4. Labels (from the marker dot plot below)
labs <- c("0" = "0 C1Q+ APOE+ TAM", "1" = "1 Monocyte-like (P)", "2" = "2 Antigen-presenting",
          "3" = "3 Monocyte-like (M)", "4" = "4 VSIG4+ MARCO+ SPP1+", "5" = "5 Dividing")
mac$subtype <- factor(unname(labs[as.character(mac$seurat_clusters)]), levels = labs)

# 5. Where does each subcluster come from?
by_sample <- table(mac$subtype, mac$sample)
by_sample
pct_met <- round(100 * prop.table(table(mac$subtype, mac$tissue), 1)[, "Metastasis"], 1)
pct_met                                     # 2.0, 1.0, 6.6, 87.1, 94.2, 15.9

# 6. Marker dot plot
markers <- c("CD5L","VSIG4","MARCO","TIMD4","CETP","FOLR2",          # liver-resident (Kupffer-like)
             "S100A8","S100A9","VCAN","FCN1","LYZ",                 # monocyte-like
             "SPP1","APOE","C1QA","C1QC","TREM2",                   # tumour-associated
             "HLA-DRA","HLA-DRB1","CD74",                           # MHC class II
             "MKI67",                                               # dividing
             "EPCAM","KRT19")                                       # cancer RNA (contamination)
stopifnot(all(markers %in% rownames(mac)))
dp <- DotPlot(mac, features = markers, group.by = "subtype") + RotatedAxis() +
  labs(x = NULL, y = NULL, title = "GSE154778 macrophage subclusters: marker genes")
dp

# 7. MHC-II per subcluster
mhc_med <- tapply(mac$MHCII, mac$subtype, median)
round(mhc_med, 2)                           # 2.27, 1.63, 3.05, 1.72, 1.00, 2.01

# 8. Contamination check: cells with any EPCAM/KRT19 read
cancer_rna <- FetchData(mac, vars = c("EPCAM", "KRT19"), layer = "counts")
mac$has_cancer_rna <- rowSums(cancer_rna > 0) > 0
pct_rna <- round(100 * tapply(mac$has_cancer_rna, mac$subtype, mean), 1)
pct_rna                                     # 43.8, 27.3, 42.7, 54.0, 31.4, 52.3
clean <- !mac$has_cancer_rna
mhc_clean <- tapply(mac$MHCII[clean], mac$subtype[clean], median)
round(mhc_clean, 2)                         # 2.22, 1.57, 3.06, 1.35, 0.92, 1.91

# 9. Save tables
summ <- data.frame(subcluster = levels(mac$subtype),
                   cells = as.vector(table(mac$subtype)),
                   pct_metastasis = as.vector(pct_met),
                   MHCII_median = round(as.vector(mhc_med), 3),
                   pct_cancer_RNA = as.vector(pct_rna),
                   cells_clean = as.vector(table(mac$subtype[clean])),
                   MHCII_median_clean = round(as.vector(mhc_clean), 3))
summ
write.csv(summ, "results/tables/GSE154778_macrophage_subclusters.csv", row.names = FALSE)
write.csv(as.data.frame.matrix(by_sample), "results/tables/GSE154778_macrophage_subcluster_by_sample.csv")

# 10. Save figures
u <- DimPlot(mac, group.by = "subtype", label = TRUE, repel = TRUE) + NoLegend() +
       labs(title = "Macrophage subclusters") |
     DimPlot(mac, group.by = "tissue", cols = c(Metastasis = "#E64B35", Primary = "#4DBBD5")) +
       labs(title = "Primary vs metastasis")
ggsave("results/figures/GSE154778_macrophage_umap.png", u, width = 12, height = 5, dpi = 300)
ggsave("results/figures/GSE154778_macrophage_dotplot.png", dp, width = 11, height = 4.5, dpi = 300)

md <- mac@meta.data
v <- ggplot(md, aes(subtype, MHCII, fill = tissue)) +
  geom_violin(scale = "width", position = position_dodge(0.8), linewidth = 0.3) +
  geom_boxplot(width = 0.12, position = position_dodge(0.8), outlier.shape = NA, fill = "white") +
  scale_fill_manual(values = c(Metastasis = "#E64B35", Primary = "#4DBBD5")) +
  labs(x = NULL, y = "MHC class II score (per cell)", fill = NULL,
       title = "MHC class II by macrophage subcluster") +
  theme_classic() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave("results/figures/GSE154778_macrophage_MHCII.png", v, width = 9, height = 4.5, dpi = 300)

saveRDS(mac, "data/processed/gse154778_macrophages.rds")
