#!/bin/sh
#PBS -e pyscenic_AUCell.e
#PBS -o pyscenic_AUCell.o
#PBS -N pyscenic_AUCell
#PBS -l nodes=1:ppn=16,walltime=10000:00:00
#######################################################
## pyscenic STEP3: AUCell for cellular enrichment

source activate SCENIC

DIR=./SCENIC_CellType
cd $DIR

## INPUT1: read loom file with qsub -v LOOM_FILE=...
INPUT_LOOM="$LOOM_FILE"

if [ -z "$INPUT_LOOM" ]; then
    echo "Error: no loom file provided."
    echo "Usage: qsub -v LOOM_FILE=Result/xxx.loom,REG_FILE=Result/xxx_reg.csv SCENIC_CellType_3_AUCELL.sh"
    exit 1
fi

## INPUT2: read regulon file with qsub -v REG_FILE=...
INPUT_REG="$REG_FILE"

if [ -z "$INPUT_REG" ]; then
    echo "Error: no regulon csv file provided."
    echo "Usage: qsub -v LOOM_FILE=Result/xxx.loom,REG_FILE=Result/xxx_reg.csv SCENIC_CellType_3_AUCELL.sh"
    exit 1
fi

## OUTPUT
BASENAME=$(basename "$INPUT_LOOM" .loom)
OUTFILE="Result/${BASENAME}_SCENIC.loom"

echo "Input loom file: $INPUT_LOOM"
echo "Input regulon file: $INPUT_REG"
echo "Output file: $OUTFILE"

pyscenic aucell \
    "$INPUT_LOOM" \
    "$INPUT_REG" \
    --output "$OUTFILE" \
    --num_workers 16