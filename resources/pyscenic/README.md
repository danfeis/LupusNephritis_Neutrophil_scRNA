# pySCENIC Reference Databases & Processed Neutrophil Regulons (Mouse `mm10`, `mc_v10_clust`)

## Included Files
- `SCENIC_TFTarget_Neutrophil_Select.tsv.gz` (~0.78 MB): Deduplicated, `Coef > 0.1` filtered neutrophil TF–target regulatory pairs (98,569 rows; 250 TFs; 7,615 unique targets; 31,368 unique TF–target pairs).
- `SCENIC_TFTarget_Select_All.tsv.gz` (~8.85 MB): Deduplicated, `Coef > 0.1` filtered TF–target regulatory pairs merged across all 10 whole-blood immune cell types (810,335 rows).
- Both files are readable directly in R via `readr::read_tsv()`.

## Public Reference Databases (Not Committed)

All public pySCENIC / cisTarget reference files are excluded from this repository. Download the exact versions used in this study into this directory before running `scripts/04_scenic_regulon/`.

## Verified Download Commands

All URLs below have been verified (`HTTP 200 OK`) and match the exact files used in our analysis:

```bash
# 1. Mouse TF list (MGI symbols, 1,721 TFs, ~10.8 KB)
wget https://raw.githubusercontent.com/aertslab/pySCENIC/master/resources/mm_mgi_tfs.txt

# 2. cisTarget v10 ranking databases (mm10, refseq_r80, gene_based)
# 500bp up / 100bp down (238,348,346 bytes)
wget https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather

# 10kbp up / 10kbp down (237,172,098 bytes)
wget https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather

# 3. Motif-to-TF annotation table (v10nr_clust, MGI, 113,107,706 bytes)
wget https://resources.aertslab.org/cistarget/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl
```

## File Verification (SHA256)

| File | Exact Size (bytes) | SHA256 |
| :--- | ---: | :--- |
| `mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather` | 238,348,346 | `3d5ba3281faab0c4f959f0b9447093e164015d1caad3e43a98ccebb6625bcb59` |
| `mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather` | 237,172,098 | `8fc014f1879355a5e94b155f8b55511e3b47842cceed9d3e17235f60afb85ebc` |
| `motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl` | 113,107,706 | `5b64aad9df9804d50c50484c92d5192bdd5d2056cb105bdd343c0af2f94cce83` |
| `mm_mgi_tfs.txt` | 10,775 (LF) / 12,494 (CRLF) | 1,721 MGI mouse TFs |
