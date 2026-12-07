# MAGMA Neutrophil Metabolite GWAS Association Results

This directory contains the processed MAGMA gene-set association results linking MRL/lpr neutrophil transcriptomic programs across LN progression (`mild`, `moderate`, `severe`) to human circulating (blood) and urinary metabolite GWAS summary statistics, along with references and links to the underlying GWAS datasets.

## Included Files

- `magmaResForBloodMeta.Neutrophil.lpr.txt` (58,414 bytes; 699 rows = 233 blood metabolites x 3 stages: `mild`, `moderate`, `severe`): MAGMA association summary (`GWASID`, `Stage`, `Beta`, `SE`, `Pval`, `Metabolites`).
- `magmaResForUrineMeta.Neutrophil.lpr.txt` (14,955 bytes; 159 rows = 53 urinary metabolites x 3 stages: `mild`, `moderate`, `severe`): MAGMA association summary (`GWASID`, `Stage`, `Beta`, `SE`, `Pval`, `Metabolites`).

*(Note: Large intermediate RData and MAGMA cell-type specificity files such as `CellTypeData_*.rda`, `ctd_*.rda`, and `MergeOurlprscRNAseq.RData` are excluded from the repository.)*

## Metabolite GWAS Data Sources (NHGRI-EBI GWAS Catalog)

All metabolite GWAS summary statistics used for MAGMA analysis are publicly hosted by the NHGRI-EBI GWAS Catalog:

### 1. Circulating (Blood) Metabolite GWAS (`GCST90301941`-`GCST90302173`, 233 traits)

- **Publication**: Karjalainen MK et al., *Genome-wide characterization of circulating metabolic biomarkers*, *Nature* 628, 130-138 (2024).
  - DOI: <https://doi.org/10.1038/s41586-024-07148-y>
  - PMID: `38448586`
- **GWAS Catalog Publication Page**: <https://www.ebi.ac.uk/gwas/publications/38448586>

### 2. Urinary Metabolite GWAS (`GCST90451702`-`GCST90451754`, 53 traits)

- **Publication**: Valo E et al., *Genome-wide characterization of 54 urinary metabolites reveals molecular impact of kidney function*, *Nature Communications* (2025). *(53 urinary metabolites in `GCST90451702`-`GCST90451754` are included in the MAGMA analysis.)*
  - DOI: <https://doi.org/10.1038/s41467-024-55182-1>
  - PMID: `39746953`
- **GWAS Catalog Publication Page**: <https://www.ebi.ac.uk/gwas/publications/39746953>

## Software & Method References

- **MAGMA.Celltyping**:
  - GitHub: <https://github.com/neurogenomics/MAGMA_Celltyping>
  - Citation: Skene NG et al., *Genetic identification of brain cell types underlying schizophrenia*, *Nature Genetics* 50, 825-833 (2018). DOI: <https://doi.org/10.1038/s41588-018-0129-5>, PMID: `29785013`.
- **MAGMA**:
  - Citation: de Leeuw CA, Mooij JM, Heskes T, Posthuma D, *MAGMA: Generalized Gene-Set Analysis of GWAS Data*, *PLoS Computational Biology* 11(4), e1004219 (2015). DOI: <https://doi.org/10.1371/journal.pcbi.1004219>, PMID: `25885710`.
