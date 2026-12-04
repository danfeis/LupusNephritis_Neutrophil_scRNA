#!/bin/sh
#PBS -e pyscenic_ctx.e
#PBS -o pyscenic_ctx.o
#PBS -N pyscenic_ctx
#PBS -l nodes=1:ppn=16,walltime=10000:00:00
#######################################################
## pyscenic STEP2: cistarget

source activate SCENIC

DIR=./SCENIC_CellType
cd $DIR

## INPUT1: read adj file with qsub -v ADJ_FILE=...
INPUT_ADJ="$ADJ_FILE"

if [ -z "$INPUT_ADJ" ]; then
    echo "Error: no adj.tsv file provided."
    echo "Usage: qsub -v ADJ_FILE=Result/xxx.tsv pyscenic_ctx.sh"
    exit 1
fi

## INPUT2: read loom file with qsub -v LOOM_FILE=...
INPUT_LOOM="$LOOM_FILE"

if [ -z "$INPUT_LOOM" ]; then
    echo "Error: no loom file provided."
    echo "Usage: qsub -v ADJ_FILE=Result/xxx.tsv,LOOM_FILE=Result/xxx.loom pyscenic_ctx.sh"
    exit 1
fi

## OUPUT
BASENAME=$(basename "$INPUT_ADJ" _adj.tsv)
OUTFILE="Result/${BASENAME}_reg.csv"

echo "Input adj file: $INPUT_ADJ"
echo "Output file: $OUTFILE"

pyscenic ctx \
"$INPUT_ADJ" \
mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
--annotations_fname motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl \
--expression_mtx_fname "$INPUT_LOOM" \
--mode "dask_multiprocessing" \
--output "$OUTFILE" \
--num_workers 16