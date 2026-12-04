#!/bin/sh
#PBS -e pyscenic_grn_celltype.e
#PBS -o pyscenic_grn_celltype.o
#PBS -N pyscenic_grn_celltype
#PBS -l nodes=1:ppn=16,walltime=10000:00:00
#######################################################
## pyscenic STEP1: GRN

source activate SCENIC

DIR=./SCENIC_CellType
cd $DIR

## INPUT1: read loom file with qsub -v LOOM_FILE=...
INPUT_LOOM="$LOOM_FILE"

if [ -z "$INPUT_LOOM" ]; then
    echo "Error: no loom file provided."
    echo "Usage: qsub -v LOOM_FILE=Result/xxx.loom pyscenic_grn.sh"
    exit 1
fi

BASENAME=$(basename "$INPUT_LOOM" .loom)
OUTFILE="Result/${BASENAME}_adj.tsv"

echo "Input loom file: $INPUT_LOOM"
echo "Output file: $OUTFILE"

pyscenic grn \
    --num_workers 16 \
    --output "$OUTFILE" \
    --method grnboost2 \
    "$INPUT_LOOM" \
    mm_mgi_tfs.txt