# LINCS L1000 & FDA Drugs@FDA Reference Data

Download the LINCS L1000 perturbation annotation files below.

## 1. LINCS L1000 Phase 1 (`GSE92742`)

- **GEO Accession**: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742>

```bash
wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/GSE92742_Broad_LINCS_pert_info.txt.gz
```

## 2. LINCS L1000 Phase 2 (`GSE70138`)

- **GEO Accession**: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70138>

```bash
wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70138/suppl/GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz
```

## 3. FDA Drugs@FDA Database

- **Included Snapshot**: `Products.txt` (4.19 MB, 49,127 lines; Drugs@FDA snapshot as of **2025-03-25**) is included directly in this directory to ensure exact reproducibility of FDA-approved drug filtering.
- **Official Page**: <https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files>
- **Direct Download (rolling weekly snapshot)**: <https://www.fda.gov/media/89850/download?attachment>
  > *Note*: Because FDA overwrites the download ZIP weekly without retaining historical snapshots, newly downloaded `Products.txt` files will contain additional approvals after 2025-03-25.
