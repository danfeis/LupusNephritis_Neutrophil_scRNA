# Dynamic Neutrophil State Remodeling in Lupus Nephritis (scRNA-seq)

Single-cell transcriptomic and immunometabolic analysis code investigating how neutrophils remodel across lupus nephritis (LN) progression in MRL/lpr mice. The workflow integrates whole-blood and kidney scRNA-seq with trajectory inference, gene regulatory networks, metabolite GWAS, and transcriptome-guided drug repurposing.

## Study Overview

Neutrophils are increasingly implicated in lupus nephritis (LN), yet whether they merely undergo uniform activation or dynamic state remodeling during disease progression has remained unclear. By establishing a single-cell transcriptomic atlas of whole blood from MRL/lpr mice across mild, moderate, and severe LN stages, integrated with LN kidney scRNA-seq, this repository profiles the cellular, transcriptional, metabolic, and tissue-remodeling programs underlying pathogenic neutrophil states and provides a framework for therapeutic targeting.

### Key Findings & Analytical Scope

- **Dominant Inflammatory & ISG Compartment**: Whole-blood immune profiling across progressive LN identifies neutrophils as a dominant inflammatory and interferon-stimulated gene (ISG)-responsive compartment, with disease-associated transcriptional programs conserved in active human systemic lupus erythematosus (SLE).
- **Maturation State Remodeling**: High-resolution maturation and functional diversity defined neutrophil subclustering, trajectory reconstruction (RNA velocity, Slingshot, tradeSeq, and Monocle3), and regulon inference (pySCENIC) reveal maturation-related state remodeling rather than uniform activation, orchestrated by distinct transcription factor (TF) and ISG regulatory programs.
- **Blood-to-Kidney Neutrophil Remodeling & Crosstalk**: Integration, cross-tissue label transfer, blood-vs.-kidney differential expression, and kidney cell-cell communication (CellChat) demonstrate that late-maturation circulating neutrophils undergo tissue-associated remodeling into divergent inflammatory states within the LN kidney, characterized by kidney microenvironment-induced attenuation of ISG levels and potential contributions of cytokine-enriched neutrophil subsets to the LN renal microenvironment.
- **Immunometabolism Linked to Systemic Traits**: Neutrophil KEGG metabolic pathway scoring integrated with genome-wide association summary statistics (MAGMA) for circulating and urinary metabolites connects intracellular neutrophil metabolic reprogramming to systemic metabolic traits.
- **Transcriptome-Guided Drug Repurposing**: Connectivity mapping against LINCS L1000 perturbation profiles (`GSE92742`, `GSE70138`) combined with FDA Drugs@FDA filtering and single-cell AUCell validation identifies pharmacologically tractable compounds targeting disease-associated neutrophil programs.

---

## Repository Structure

```text
.
├── LICENSE                                  # MIT License
├── README.md
├── config/
│   └── paths.R                              # Path configuration template
├── env/
│   ├── Seurat.yml                           # Primary Seurat v4 scRNA-seq & figure environment (R 4.3.3)
│   ├── r-velo.yml                           # RNA velocity (velocyto.py / velocyto.R) environment
│   ├── monocle3.yml                         # Monocle3 trajectory validation environment (R 4.4.3)
│   ├── SCENIC.yml                           # pySCENIC regulon inference environment (Python 3.9.13)
│   ├── cellchat.yml                         # Exported R 4.2.2 cellchat environment (CellChat 1.6.1 in Seurat.yml)
│   └── LINCS.yml                            # LINCS L1000 GSEA & FDA drug repurposing environment (R 4.1.3)
├── resources/
│   ├── genelists/                           # Curated immune, maturation, granule, cytokine & ISG gene sets
│   ├── kegg_metabolism/                     # KEGG human metabolic pathway table (KEGG_hsa_metabolism2.tsv)
│   ├── lincs/                               # LINCS L1000 download notes & FDA Drugs@FDA snapshot (Products.txt)
│   ├── magma/                               # MAGMA blood & urine metabolite results (Fig 6B-6C) & GWAS links
│   └── pyscenic/                            # Processed TF-target regulon tables (.tsv.gz) & mm10 cisTarget URLs
└── scripts/
    ├── 01_wholeblood_processing/            # Whole-blood SoupX, DoubletFinder, integration, QC/PCA & scDEGs
    ├── 02_neutrophil_processing/            # Neutrophil subclustering, AUCell scoring & cluster/stage scDEGs
    ├── 03_trajectory_velocity/              # RNA Velocity, Slingshot, tradeSeq & Monocle3 trajectories
    ├── 04_scenic_regulon/                   # Cell-type pySCENIC pipeline & neutrophil TF/ISG regulation
    ├── 05_kidney_neutrophil/                # Kidney scRNA-seq processing, blood-to-kidney mapping, scDEG & CellChat
    ├── 06_metabolism/                       # Neutrophil KEGG metabolic pathway AUCell scoring
    ├── 07_lincs/                            # LINCS L1000 connectivity scoring & FDA drug filtering
    └── 08_figures/                          # Manuscript Main Figures (1-7)
```

---

## Analysis Pipeline

> **Note:** Review `config/paths.R` and verify resource paths before executing downstream scripts.

1. **Whole Blood Atlas & Disease Programs (`scripts/01_wholeblood_processing/`)**
   - Preprocessing & integration: `AllFunctions.R` → `Seurat_wholeblood_1_Integration_SoupX_Doublet.R` (SoupX + DoubletFinder + Seurat integration) → `Seurat_wholeblood_2_UMAP_SoupX_Doublet.R`
   - Downstream programs: `Seurat_wholeblood_3_scDEG.R`, `Seurat_wholeblood_4_addAUCell.R`, `Seurat_wholeblood_5_PCA.R`
2. **Neutrophil Maturation & State Subclustering (`scripts/02_neutrophil_processing/`)**
   - Subclustering & scoring: `Seurat_Neutrophil_1_UMAP.R` → `Seurat_Neutrophil_2_Clustering.R` → `Seurat_Neutrophil_3_addAUC.R`
   - Differential expression: `Seurat_Neutrophil_5_scDEGs.R`, `Seurat_Neutrophil_5_scDEGs_MaturationGroups.R`, `Seurat_Neutrophil_5_scDEGs_P1P2.R`
3. **Trajectory & RNA Velocity Inference (`scripts/03_trajectory_velocity/`)**
   - RNA Velocity: `RNAVelocity_Func_CombineLoom.R`, `Seurat_Neutrophil_RNAVelocity.R` → `Seurat_Neutrophil_RNAVelocity_RunVelo.R`
   - Lineage & pseudotime DE: `Seurat_Neutrophil_Slingshot.R` → `Seurat_Neutrophil_Tradeseq.R`; validation via `Seurat_Neutrophil_Monocle3.R` → `Seurat_Neutrophil_Monocle3_PseudotimeDependGenes.R`
4. **Gene Regulatory Network & ISG Control (`scripts/04_scenic_regulon/`)**
   - pySCENIC workflow (`SCENIC_CellType_*`): `seurat2loom.R` → `1_GRN.sh` → `2_CisTarget.sh` → `3_AUCell.sh` → `4_RegulonExtract.py` → `5_MergeTFTarget.R`
   - Neutrophil TF & ISG regulation: `Seurat_Neutrophil_SCENIC.R`, `Seurat_Neutrophil_SCENIC_NeuEnrichTF.R`, `Seurat_Neutrophil_SCENIC_NeuEnrichTF_ISG.R`
5. **Kidney Neutrophil Remodeling & Microenvironment Crosstalk (`scripts/05_kidney_neutrophil/`)**
   - Companion kidney scRNA-seq processing: `Seurat_kidney_1_Integration_SoupX_Doublet.R` → `Seurat_kidney_2_UMAP.R`
   - Blood-to-kidney neutrophil mapping, blood-vs.-kidney tissue-remodeling DEGs & CellChat signaling: `Seurat_Neutrophil_KidneyNeu.R` → `Seurat_Neutrophil_KidneyNeu_scDEG.R` → `Seurat_Neutrophil_KidneyNeu_Cellchat.R`
6. **Immunometabolic Profiling (`scripts/06_metabolism/`)**
   - `Seurat_Neutrophil_KEGGMetabolism.R`
7. **LINCS L1000 Drug Repurposing (`scripts/07_lincs/`)**
   - `Seurat_Neutrophil_LINCS_noRibo.R` → `Seurat_Neutrophil_LINCS_FDADrug.R`
8. **Manuscript Figures (`scripts/08_figures/`)**
   - `Figure1_wholeblood.R` → Figure 1
   - `Figure2_wholeblood_scRNA.R` → Figure 2
   - `Figure3_Neutrophil_scRNA.R` → Figure 3
   - `Figure4_Neutrophil_ISG.R` → Figure 4
   - `Figure5_Neutrophil_C10.R` → Figure 5
   - `Figure6_Neutrophil_Metabolism.R` → Figure 6
   - `Figure7_Neutrophil_LINCS.R` → Figure 7

---

## Environment Setup

Reproducible Conda environment specifications (exported without local build hashes/prefixes) are provided in [`env/`](env/):

| YAML Specification | Runtime | Key Packages & Modules |
| :--- | :--- | :--- |
| `env/Seurat.yml` | R `4.3.3` | Primary Seurat (`4.4.0`), SoupX, DoubletFinder, harmony, AUCell, CellChat (`1.6.1`), KEGGREST (`01`, `02`, `05`, `06`, `08`) |
| `env/r-velo.yml` | R `4.1.3`, Python `3.11.0` | velocyto (`0.17.17`), velocyto.R (`0.6`), SeuratWrappers (`03` RNA velocity) |
| `env/monocle3.yml` | R `4.4.3`, Python `3.14.3` | Monocle3 (`1.4.26`), Seurat (`4.4.0`), SeuratWrappers (`03` Monocle3) |
| `env/SCENIC.yml` | Python `3.9.13`, R `4.1.3` | pySCENIC (`0.12.1`), arboreto, ctxcore, loompy, SeuratDisk (`04`) |
| `env/cellchat.yml` | R `4.2.2` | Exported `cellchat` base toolchain (`CellChat 1.6.1` itself is installed in `env/Seurat.yml`) |
| `env/LINCS.yml` | R `4.1.3` | fgsea (`1.24.0`), cmapR (`1.12.0`) (`07`) |

Create an environment with:
```bash
conda env create -f env/<env_name>.yml
conda activate <env_name>
```

> **Note:** Conda YAMLs record Conda and pip dependencies. CRAN, Bioconductor, and GitHub R packages installed inside R (e.g., `DoubletFinder`, `CellChat`, `velocyto.R`, `monocle3`, `fgsea`, `cmapR`) are documented with exact versions in each YAML header.

---

## External Data & Resource Mapping

Large raw and intermediate files (FASTQ, CellRanger outputs, `.RData`, `.loom`, `.gctx`, `.feather`, `.tbl`, PDFs/PNGs) are excluded via `.gitignore`:

- **Sequencing data (this study)**: Raw FASTQ and processed matrices *(accession to be added upon publication)*.
- **Reference genome**: 10x Genomics `refdata-gex-mm10-2020-A`.
- **pySCENIC mm10 cisTarget databases**: See `resources/pyscenic/README.md` for verified download URLs and SHA-256 checksums.
- **LINCS L1000 & FDA Drugs@FDA**: See `resources/lincs/README.md` for GEO `pert_info` download instructions (`GSE92742`, `GSE70138`) and the included `Products.txt` snapshot (2025-03-25).
- **Companion datasets**: Mouse kidney scRNA-seq (`Kidney_Combined.RData`); MAGMA summary statistics & blood/urine metabolite GWAS Catalog links (`resources/magma/README.md`: `GCST90301941`-`GCST90302173` and `GCST90451702`-`GCST90451754`); SLE bulk DEGs & CUT&Tag consensus peaks (provided in Manuscript Supplementary Tables).

### Resource-to-Script Path Mapping

When reproducing scripts locally, place or decompress files from `resources/` as expected by the scripts:

| Repository Location | Expected Script Path |
| :--- | :--- |
| `resources/genelists/` | `Genelist/` |
| `resources/kegg_metabolism/KEGG_hsa_metabolism2.tsv` | Working directory `KEGG_hsa_metabolism2.tsv` (`06_metabolism`) / `Genelist/KEGG_hsa_metabolism2.tsv` (`08_figures`) |
| `resources/lincs/Products.txt` | `LINCS/FDADrug/Products.txt` |
| `resources/magma/*.txt` | `MAGMA/` |
| `resources/pyscenic/SCENIC_TFTarget_Select_All.tsv.gz` | Decompress to `SCENIC_TFTarget_Select_All.tsv` (`04_scenic_regulon`) |
| `resources/pyscenic/SCENIC_TFTarget_Neutrophil_Select.tsv.gz` | Working directory `SCENIC_TFTarget_Neutrophil_Select.tsv.gz` (`04_scenic_regulon`) or `Genelist/SCENIC_TFTarget_Neutrophil_Select.tsv.gz` (`08_figures`) |

---

## License

This project is released under the [MIT License](LICENSE).
