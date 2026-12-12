# Transcriptomic Deconstruction of Metastatic Pancreatic Ductal Adenocarcinoma (mPDAC)

An ongoing computational project using public bulk and single-cell RNA-seq data to identify candidate biomarkers for metastatic PDAC. Full methods, results and interpretation are in the [project wiki](../../wiki).

## Current status

**Phase 1 (TCGA-PAAD, bulk RNA-seq): primary PDAC vs normal pancreas.** This stage is *not* metastasis-specific. TCGA-PAAD has only one metastatic sample. It gives a baseline of tumour-associated genes for the later metastasis analyses.

- Cohort: **150 confirmed PDAC tumours** (the TCGA 2017 paper's curated set) **vs 4 normal tissues**. An earlier version used all 178 tumours labelled "Primary Tumor", which included non-PDAC tumours (see the wiki's correction log).
- **1,090 high-confidence DEGs** (padj < 0.05, |log2FC| > 1): 664 up, 426 down.
- Upregulated: gut-like (digestion, gastrointestinal epithelium) and epidermal programs, plus cell division. Downregulated: mainly immune-associated genes, which in bulk data cannot be separated from lower immune-cell content.
- SI and CT83 have extreme fold changes because they are undetected in the 4 normals (on/off, not effect size).
- Survival (150 tumours, 82 deaths): PSCA shows a consistent but modest trend (median split p = 0.06; age-adjusted Cox HR 1.10 per log2 unit, p = 0.024). SI (p = 0.8) and KLRF1 (p = 0.4) show no association.

**Basal vs classical (tumour-only):** 65 basal vs 85 classical tumours; 815 high-confidence genes (280 higher in basal, 535 higher in classical). Basal tumours show a squamous/keratinocyte program (epidermis development, keratinization) and higher TP63 and EMT-associated genes; classical tumours show a gut-like program (digestion, xenobiotic metabolism). Tumour purity does not differ between subtypes (p = 0.77). 36 of the 49 Moffitt signature genes are recovered, as expected, since the subtypes were defined from expression.

**Phase 2 (GSE71729, Moffitt 2015 microarray; limma):**
- Tumour vs normal (145 primaries vs 46 normal pancreas) validates the TCGA results: 65% of TCGA upregulated genes replicate, but only 22% of downregulated (mainly immune) genes; fold-change agreement rho = 0.40.
- PSCA is reproducibly higher in tumours (logFC 1.77, padj 1e-10) but does not predict survival (HR 1.08, p = 0.29; HR 1.03 after adjusting for subtype) and is basal-leaning.
- Basal subtype predicts worse survival (HR 1.86, p = 0.005).
- A 20-gene positive-control panel (up in tumours and subtype-neutral in both datasets) for checking future datasets.
- A portable basal-classical score (23 + 23 Moffitt genes): metastases lean more basal than primaries (median 0.10 vs -0.19, p = 0.015), most clearly liver metastases (0.28, p = 0.010), not explained by liver background (-0.12). Caveats: patient structure unknown; metastases likely later-stage disease; bulk tissue.
- Liver metastases vs primaries, adjusted for subtype and tumour content and filtered for liver and pancreas tissue background: 32 up / 78 down genes (from 445 / 608 naive). Lower MHC class II antigen presentation and interferon/T-cell recruitment genes (HLA-DR/DP/DQ, CD74, CXCL9; GO padj 9e-16) suggest immunologically colder liver metastases; a non-significant hypoxia/glycolysis hint (HK2, VEGFA, NDRG1) may reflect autopsy sampling.
- GSE21501 (Stratford 2010) was checked as a third survival cohort, but an expression-based overlap check showed 89 of its 102 survival patients are the same patients as GSE71729 primaries (profile correlation > 0.6 and identical survival months), so it is not independent and was not used for validation.

**Phase 3 (GSE154778, single-cell; 10 primaries, 6 metastases from needle biopsies of living patients):**
- 14,070 cells after QC; genes matched across three Cell Ranger references by Ensembl ID. Cell types: cancer, macrophages, T/NK, two fibroblast types, endothelial. Cancer cells cluster by patient; normal cells are shared.
- Comparing one value per patient: macrophages in metastases express less MHC class II (p = 0.008; holds without the atypical MET05 and for individual genes HLA-DRA, HLA-DRB1, CD74), explaining the bulk Phase 2 signal at the cell level. Cancer-cell MHC class II is also lower but borderline after removing cells with immune RNA (p = 0.052). Hypoxia leans higher in metastatic cancer cells (p = 0.14, not significant). The bulk basal shift is not seen in cancer cells (p = 0.49).
- Macrophage subclusters: primary and metastatic macrophages barely overlap. The MHC class II-rich antigen-presenting type is nearly absent from metastases, which are dominated by low-MHC class II VSIG4+ MARCO+ SPP1+ macrophages (CD5L-/TIMD4-, so not classic Kupffer cells) and monocyte-like cells. The macrophage MHC class II drop therefore looks mainly like a change in composition, not suppression within a shared type (caveats: subclusters are dominated by one or two patients; biopsies vs resections).

**Limitations:** only 4 normal samples; bulk tissue (purity and composition confound immune genes); no independent validation yet.

## Next steps

1. Pan-cancer and normal-tissue specificity (TCGA Pan-Cancer, GTEx)

## Repository structure

```
scripts/
  00_install_packages.R      one-time package installation
  01_download_tcga.R         TCGA-PAAD download (TCGAbiolinks, STAR - Counts)
  02_preprocess.R            sample + low-count filtering, Ensembl -> gene symbol
  03_deseq2_confirmed150.R   cohort definition, DESeq2, volcano, heatmap
  04_enrichment.R            GO BP and KEGG over-representation
  05_subtype_purity.R        Moffitt subtype and tumour-purity checks
  06_survival.R              Kaplan-Meier, log-rank and Cox models
  07_basal_vs_classical.R    tumour-only subtype comparison, GO, volcano
  08_gse71729_setup_validation.R  GEO download, limma tumour vs normal, TCGA replication
  09_psca_and_control_panel.R     PSCA survival/subtype, GEO basal vs classical, control panel
  10_subtype_score_metastasis.R   basal-classical score, organ background, metastases vs primaries
  11_liver_metastasis_genes.R     liver-met genes beyond subtype, tumour content and tissue background
  12_gse21501_overlap_check.R     GSE21501 processing and patient-overlap check with GSE71729
  13_gse154778_qc_clustering.R    single-cell: loading, QC, clustering, cell-type labels
  14_gse154778_programs.R         single-cell: program scores, metastasis vs primary per cell type
  15_gse154778_macrophage_subtypes.R  single-cell: macrophage subclusters and MHC class II
results/
  tables/                    DESeq2 results, DEG lists, enrichment tables
  figures/                   volcano plots, heatmap, enrichment and survival plots
legacy/
  mPDAC_original_178tumours.R   first-pass analysis, superseded (kept for transparency)
```

Raw and processed data (`data/`) are not tracked. Run scripts 01 and 02 to regenerate them. Set the `setwd()` path at the top of each script to your own project folder.

## Environment

R 4.5 on Windows, RStudio. Key packages: TCGAbiolinks, DESeq2, clusterProfiler, org.Hs.eg.db, enrichplot, survival, survminer, ggplot2, pheatmap.

## Data source

TCGA-PAAD via the NCI Genomic Data Commons. Curated sample annotations from The Cancer Genome Atlas Research Network, *Cancer Cell* 2017; 32(2):185–203.
