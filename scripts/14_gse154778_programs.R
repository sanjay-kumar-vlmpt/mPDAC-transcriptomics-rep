# ============================================================
# 14 - GSE154778: gene-program scores per cell; metastasis vs primary within cell types
#
# Scores (Seurat AddModuleScore: program average minus matched random control genes):
#   Basal, Classical (Moffitt 2015 signature), Subtype = Basal - Classical,
#   MHC class II, Hypoxia (core hypoxia set incl. the bulk hits HK2, VEGFA, NDRG1).
#
# Comparisons use ONE value per patient (median across that patient's cells), so a large
# sample such as MET05 counts once. Minimums: >= 30 cancer cells, >= 10 macrophages.
# Every metastasis result is repeated without MET05 (acinar-like, ~40% of metastatic cells).
#
# Results (6 metastases vs 8 primaries):
#   Macrophage MHC-II lower in metastases (p = 0.008; without MET05 p = 0.019;
#     HLA-DRA, HLA-DRB1, CD74 individually lower) -> robust
#   Cancer-cell MHC-II lower (p = 0.020); p = 0.052 after removing cells with immune RNA -> suggestive
#   Hypoxia in cancer cells: same direction as bulk, p = 0.14 -> not significant
#   Subtype score in cancer cells: no basal shift (p = 0.49)
#
# Input : data/processed/gse154778_labelled.rds (script 13)
# Output: data/processed/gse154778_scored.rds
#         results/tables/GSE154778_patient_scores_cancer.csv, GSE154778_patient_MHCII_macrophage.csv,
#                        GSE154778_macrophage_MHCII_genes.csv
#         results/figures/GSE154778_patient_scores.png
# ============================================================

setwd("C:/Sanjay/mPDAC Project")

library(Seurat)
library(ggplot2)

pdac <- readRDS("data/processed/gse154778_labelled.rds")

# 1. Gene programs
basal_g <- c("TNS4","SPRR3","SCEL","KRT17","CST6","FGFBP1","VGLL1","LY6D","KRT6C","SERPINB4",
             "ANXA8L1","UCA1","SPRR1B","S100A2","KRT15","CTSV","KRT6A","FAM83A","LEMD1",
             "SLC2A1","KRT7","DHRS9","AREG","SERPINB3","GPR87")
class_g <- c("MYO1A","CYP3A7","TFF2","LYZ","AGR2","CEACAM6","PRR15L","PLA2G10","ST6GALNAC1",
             "VSIG2","TSPAN8","LGALS4","REG4","AGR3","TFF3","TFF1","CDH17","KRT20","SPINK4",
             "CTSE","ANXA10","CLRN3","BTNL8","FAM3D")
mhc2 <- c("HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1","HLA-DMA","HLA-DMB","CD74")
hyp  <- c("CA9","VEGFA","NDRG1","BNIP3","PGK1","LDHA","HK2","ADM","ANKRD37","P4HA1","EGLN3")
sets <- list(basal_g, class_g, mhc2, hyp)
sapply(sets, function(g) sum(g %in% rownames(pdac)))          # 23 24 9 11

# 2. Score every cell
pdac <- AddModuleScore(pdac, features = sets, name = "Score")
pdac$Basal     <- pdac$Score1
pdac$Classical <- pdac$Score2
pdac$MHCII     <- pdac$Score3
pdac$Hypoxia   <- pdac$Score4
pdac$Subtype   <- pdac$Basal - pdac$Classical
md <- pdac@meta.data

# 3. Cancer cells: one median per patient (>= 30 cancer cells; drops P02, P06)
cc <- md[md$celltype == "Cancer", ]
table(cc$sample)
keep_c <- names(which(table(cc$sample) >= 30))
pc <- aggregate(cbind(Subtype, Hypoxia, MHCII) ~ sample + tissue,
                data = cc[cc$sample %in% keep_c, ], FUN = median)
pc[order(pc$tissue), ]
for (v in c("Subtype", "Hypoxia", "MHCII")) {
  cat("\n=====", v, "(cancer cells) =====\n")
  print(tapply(pc[[v]], pc$tissue, median))
  cat("p =", wilcox.test(pc[[v]] ~ pc$tissue)$p.value,
      "| without MET05 p =",
      wilcox.test(pc[[v]][pc$sample != "MET05"] ~ pc$tissue[pc$sample != "MET05"])$p.value, "\n")
}
# Subtype p = 0.49; Hypoxia p = 0.14; MHCII p = 0.020 (without MET05 0.045)

# 4. Macrophages: MHC class II per patient (>= 10 macrophages; drops P01)
mm <- md[md$celltype == "Macrophage", ]
table(mm$sample)
keep_m <- names(which(table(mm$sample) >= 10))
pm <- aggregate(MHCII ~ sample + tissue, data = mm[mm$sample %in% keep_m, ], FUN = median)
pm[order(pm$tissue), ]
tapply(pm$MHCII, pm$tissue, median)                            # 1.33 vs 2.25
wilcox.test(MHCII ~ tissue, data = pm)$p.value                 # 0.008
wilcox.test(MHCII ~ tissue, data = pm[pm$sample != "MET05", ])$p.value   # 0.019

# 5. Checks on the MHC class II results
# A. Does cancer-cell MHC-II follow a sample's macrophage content? (contamination)
mac_pct    <- 100 * prop.table(table(md$sample, md$celltype), 1)[, "Macrophage"]
pc$mac_pct <- round(mac_pct[pc$sample], 1)
cor.test(pc$MHCII, pc$mac_pct, method = "spearman")            # rho 0.28, p = 0.33

# B. Remove cancer cells carrying immune RNA (ambient RNA / doublets) and retest.
#    LYZ is left out of the filter because it is also a classical cancer gene.
imm   <- FetchData(pdac, vars = c("PTPRC", "CD68", "C1QA", "TYROBP"), cells = rownames(cc))
clean <- rownames(cc)[rowSums(imm > 0) == 0]
length(clean); nrow(cc)                                        # 5,937 of 9,726
cc2 <- cc[clean, ]
cc2 <- cc2[cc2$sample %in% names(which(table(cc2$sample) >= 30)), ]
pc2 <- aggregate(MHCII ~ sample + tissue, data = cc2, FUN = median)
pc2[order(pc2$tissue), ]
wilcox.test(MHCII ~ tissue, data = pc2)$p.value                # 0.052

# C. Macrophages: individual MHC-II genes (mean per patient)
g  <- c("HLA-DRA", "HLA-DRB1", "HLA-DPB1", "CD74")
ex <- FetchData(pdac, vars = g, cells = rownames(mm[mm$sample %in% keep_m, ]))
ex$sample <- mm[rownames(ex), "sample"]
ex$tissue <- mm[rownames(ex), "tissue"]
pg <- aggregate(. ~ sample + tissue, data = ex, FUN = mean)
pg[order(pg$tissue), ]
sapply(g, function(x) wilcox.test(pg[[x]] ~ pg$tissue)$p.value)   # 0.008, 0.029, 0.081, 0.020

# 6. Save tables and figure
pc$MHCII_clean <- pc2$MHCII[match(pc$sample, pc2$sample)]
write.csv(pc[order(pc$tissue), ], "results/tables/GSE154778_patient_scores_cancer.csv", row.names = FALSE)
write.csv(pm[order(pm$tissue), ], "results/tables/GSE154778_patient_MHCII_macrophage.csv", row.names = FALSE)
write.csv(pg[order(pg$tissue), ], "results/tables/GSE154778_macrophage_MHCII_genes.csv", row.names = FALSE)

long <- rbind(
  data.frame(sample = pm$sample, tissue = pm$tissue, value = pm$MHCII,   panel = "MHC-II (macrophages)"),
  data.frame(sample = pc$sample, tissue = pc$tissue, value = pc$MHCII,   panel = "MHC-II (cancer cells)"),
  data.frame(sample = pc$sample, tissue = pc$tissue, value = pc$Hypoxia, panel = "Hypoxia (cancer cells)"),
  data.frame(sample = pc$sample, tissue = pc$tissue, value = pc$Subtype, panel = "Basal - classical (cancer cells)"))
long$panel <- factor(long$panel, levels = unique(long$panel))
p <- ggplot(long, aes(tissue, value, colour = tissue)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.12, size = 2) +
  facet_wrap(~ panel, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = c(Metastasis = "#E64B35", Primary = "#4DBBD5")) +
  labs(x = NULL, y = "Median score per patient",
       title = "GSE154778: metastases vs primaries (one point per patient)") +
  theme_classic() + theme(legend.position = "none")
ggsave("results/figures/GSE154778_patient_scores.png", p, width = 13, height = 4.5, dpi = 300)

saveRDS(pdac, "data/processed/gse154778_scored.rds")
