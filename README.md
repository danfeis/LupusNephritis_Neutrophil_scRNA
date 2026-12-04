# Lupus Nephritis (MRL/lpr) Mouse Whole Blood & Neutrophil scRNA-seq Analysis

Analysis code for single-cell RNA-seq profiling of whole blood immune cells and neutrophils across disease progression stages in the MRL/lpr lupus nephritis mouse model, including neutrophil heterogeneity, interferon-stimulated gene (ISG) dynamics, trajectory/RNA velocity inference, pySCENIC regulatory networks, kidney–blood neutrophil crosstalk, metabolic reprogramming, and LINCS L1000 drug repurposing.

---

## Repository Structure

```text
.
├── config/
│   └── paths.R                              # Path configuration template
├── env/
│   ├── R_packages.R                         # R / Bioconductor / GitHub package list
│   └── pyscenic_env.yml                     # Python / pySCENIC / velocyto environment
├── resources/
│   ├── genelists/                           # Curated reference gene lists
│   ├── kegg_metabolism/                     # KEGG human metabolism pathway gene table (KEGG_hsa_metabolism2.tsv)
│   ├── lincs/                               # LINCS L1000 (GSE92742/GSE70138) & FDA Drugs@FDA snapshot (Products.txt)
│   ├── magma/                               # MAGMA blood & urine metabolite association results (Fig 6B–6C)
│   └── pyscenic/                            # Processed TF–target tables (.tsv.gz) & mm10 cisTarget DB download URLs
└── scripts/
    ├── 01_wholeblood_processing/            # SoupX, DoubletFinder, integration, annotation, AUCell, scDEG, PCA
    ├── 02_neutrophil_processing/            # Neutrophil UMAP, clustering, markers, AUCell, scDEGs
    ├── 03_trajectory_velocity/              # RNA Velocity, Slingshot, tradeSeq, Monocle3
    ├── 04_scenic_regulon/                   # Cell-type pySCENIC pipeline & neutrophil TF/ISG analysis
    ├── 05_kidney_neutrophil/                # Kidney processing, neutrophil mapping, blood-kidney scDEG & CellChat
    ├── 06_metabolism/                       # KEGG metabolism AUCell scoring
    ├── 07_lincs/                            # LINCS L1000 connectivity scoring, FDA drug filtering & AUCell
    └── 08_figures_tables/                   # Manuscript Main Figures (1–7), Supplementary Figures & Tables
```

---

## Analysis Pipeline Overview

> **Note:** Please review `config/paths.R` and adjust local/HPC paths before execution.

1. **01. Whole Blood QC, Integration & Annotation (`scripts/01_wholeblood_processing/`)**
   - `AllFunctions.R` → `Seurat_wholeblood_1_Integration_SoupX_Doublet.R` (SoupX + DoubletFinder + Seurat integration) → `Seurat_wholeblood_2_UMAP_SoupX_Doublet.R`
   - Downstream: `Seurat_wholeblood_3_scDEG.R`, `Seurat_wholeblood_4_addAUCell.R`, `Seurat_wholeblood_5_PCA.R`
2. **02. Neutrophil Subclustering & scDEGs (`scripts/02_neutrophil_processing/`)**
   - `Seurat_Neutrophil_1_UMAP.R` → `Seurat_Neutrophil_2_Clustering.R` → `Seurat_Neutrophil_3_addAUC.R`
   - DEGs: `Seurat_Neutrophil_5_scDEGs.R`, `Seurat_Neutrophil_5_scDEGs_MaturationGroups.R`, `Seurat_Neutrophil_5_scDEGs_P1P2.R`
3. **03. Trajectory & RNA Velocity (`scripts/03_trajectory_velocity/`)**
   - RNA Velocity: `RNAVelocity_Func_CombineLoom.R`, `Seurat_Neutrophil_RNAVelocity.R` → `Seurat_Neutrophil_RNAVelocity_RunVelo.R`
   - Slingshot & tradeSeq: `Seurat_Neutrophil_Slingshot.R` → `Seurat_Neutrophil_Tradeseq.R`
   - Monocle3 validation: `Seurat_Neutrophil_Monocle3.R` → `Seurat_Neutrophil_Monocle3_PseudotimeDependGenes.R`
4. **04. Regulatory Network Analysis (`scripts/04_scenic_regulon/`)**
   - pySCENIC (`SCENIC_CellType_*`): `seurat2loom.R` → `1_GRN.sh` → `2_CisTarget.sh` → `3_AUCell.sh` → `4_RegulonExtract.py` → `5_MergeTFTarget.R`
   - Neutrophil TF & ISG regulation: `Seurat_Neutrophil_SCENIC.R`, `Seurat_Neutrophil_SCENIC_NeuEnrichTF.R`, `Seurat_Neutrophil_SCENIC_NeuEnrichTF_ISG.R`
5. **05. Kidney–Neutrophil Analysis (`scripts/05_kidney_neutrophil/`)**
   - Kidney scRNA-seq processing: `Seurat_kidney_1_Integration_SoupX_Doublet.R` → `Seurat_kidney_2_UMAP.R`
   - Kidney mapping & communication: `Seurat_Neutrophil_KidneyNeu.R` → `Seurat_Neutrophil_KidneyNeu_scDEG.R` → `Seurat_Neutrophil_KidneyNeu_Cellchat.R`
6. **06. Metabolism (`scripts/06_metabolism/`)**
   - `Seurat_Neutrophil_KEGGMetabolism.R`
7. **07. LINCS L1000 Drug Repurposing (`scripts/07_lincs/`)**
   - `Seurat_Neutrophil_LINCS.R` / `Seurat_Neutrophil_LINCS_noRibo.R` → `Seurat_Neutrophil_LINCS_FDADrug.R` → `Seurat_Neutrophil_LINCS_AUCScore.R`
8. **08. Manuscript Figures & Supplementary Tables (`scripts/08_figures_tables/`)**
   - `Figure1_wholeblood.R` → Figure 1
   - `Figure2_wholeblood_scRNA.R` → Figure 2
   - `Figure3_Neutrophil_scRNA.R` → Figure 3
   - `Figure4_Neutrophil_ISG.R` → Figure 4
   - `Figure5_Neutrophil_C10.R` → Figure 5
   - `Figure6_Neutrophil_Metabolism.R` → Figure 6
   - `Figure8_Neutrophil_LINCS.R` → Figure 7 *(original script filename retained)*
   - `Figures_SupplementaryFigures.R` → Supplementary Figures S2–S25
   - `Figures_SupplementaryTables.R` → Supplementary Tables S3–S36

---

## External Data & Databases Required

Large raw/processed files are excluded from version control (`.gitignore`):
- **Sequencing data (this study)**: Raw FASTQ / processed matrices *(GEO/GSA accession to be added upon publication)*.
- **Reference genome**: 10x Genomics `refdata-gex-mm10-2020-A`.
- **pySCENIC mm10 cisTarget databases**: See `resources/pyscenic/README.md` for verified download URLs and checksums.
- **LINCS L1000 & FDA Drugs@FDA**: See `resources/lincs/README.md` for GEO `pert_info` download commands and the included `Products.txt` snapshot (2025-03-25).
- **Companion datasets**: Mouse kidney scRNA-seq (`Kidney_Combined.RData`, `KBImmune_Combined.RData`); MAGMA summary results (`resources/magma/`); SLE bulk DEGs & CUT&Tag consensus peaks (provided in Manuscript Supplementary Tables).

### Resource-to-Script Path Mapping

Original script paths are preserved verbatim; place or symlink files from `resources/` as follows when reproducing locally:

| Repository Location | Expected Script Path |
| :--- | :--- |
| `resources/genelists/` | `Genelist/` |
| `resources/kegg_metabolism/KEGG_hsa_metabolism2.tsv` | `Genelist/KEGG_hsa_metabolism2.tsv` |
| `resources/lincs/Products.txt` | `LINCS/FDADrug/Products.txt` |
| `resources/magma/*.txt` | `MAGMA/` |
| `resources/pyscenic/SCENIC_TFTarget_*.tsv.gz` | `SCENIC_CellType/TFTarget/` (decompress or read directly with `readr::read_tsv()`) |
