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

| Step | Directory | Summary |
| :--- | :--- | :--- |
| 1 | `scripts/01_wholeblood_processing/` | Whole-blood quality control, integration, clustering, differential expression, and pathway scoring |
| 2 | `scripts/02_neutrophil_processing/` | Neutrophil subclustering, maturation/ISG/cytokine scoring, and differential expression |
| 3 | `scripts/03_trajectory_velocity/` | RNA velocity, lineage trajectory reconstruction, and pseudotime differential expression |
| 4 | `scripts/04_scenic_regulon/` | Cell-type gene regulatory network inference and neutrophil TF-ISG regulatory analysis |
| 5 | `scripts/05_kidney_neutrophil/` | Kidney scRNA-seq processing, blood-to-kidney mapping, tissue-remodeling differential expression, and cell-cell communication |
| 6 | `scripts/06_metabolism/` | Neutrophil KEGG metabolic pathway scoring |
| 7 | `scripts/07_lincs/` | LINCS L1000 drug connectivity mapping and FDA-approved drug filtering |
| 8 | `scripts/08_figures/` | Generation of manuscript main figures |

---

## External Data & Resources

Large raw/intermediate files (FASTQ, CellRanger outputs, `.RData`, `.loom`, `.gctx`, `.feather`, PDFs/PNGs) are excluded via `.gitignore`:

- **Sequencing & reference**: MRL/lpr whole-blood and kidney scRNA-seq *(accession to be added upon publication)*; 10x reference `refdata-gex-mm10-2020-A`; SLE bulk DEGs & CUT&Tag peaks in Manuscript Supplementary Tables.
- **Public databases**: Download notes and checksums are provided in [`resources/pyscenic/README.md`](resources/pyscenic/README.md) (mm10 cisTarget), [`resources/lincs/README.md`](resources/lincs/README.md) (LINCS L1000 & FDA `Products.txt`), and [`resources/magma/README.md`](resources/magma/README.md) (blood/urine metabolite GWAS & MAGMA).
- **Path mapping**: Map `resources/genelists/` → `Genelist/`, `resources/kegg_metabolism/KEGG_hsa_metabolism2.tsv` → working dir / `Genelist/`, `resources/lincs/Products.txt` → `LINCS/FDADrug/Products.txt`, `resources/magma/*.txt` → `MAGMA/`, and `resources/pyscenic/SCENIC_TFTarget_*.tsv.gz` → working dir / `Genelist/` (decompress `Select_All.tsv.gz` for `04_scenic_regulon`).

---

## License

This project is released under the [MIT License](LICENSE).
