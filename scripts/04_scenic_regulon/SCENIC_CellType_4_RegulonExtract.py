####### Extract Regulons from AUCell result, xxx_SCENIC.loom file

import os
import sys
import pandas as pd
import loompy as lp
from pyscenic.binarization import binarize

os.environ["OPENBLAS_NUM_THREADS"] = "1"

# INPUT: read loom file from command
if len(sys.argv) < 2:
    print("Error: no SCENIC loom file provided.")
    print("Usage: python extract_regulon_auc.py Result/xxx_SCENIC.loom")
    sys.exit(1)

input_loom = sys.argv[1]

if not os.path.exists(input_loom):
    print(f"Error: file not found: {input_loom}")
    sys.exit(1)

# filename
base = os.path.basename(input_loom)
if base.endswith(".loom"):
    base = base[:-5]

out_csv = os.path.join(os.path.dirname(input_loom), f"{base}_AUCRegulons.csv")
out_binary_csv = os.path.join(os.path.dirname(input_loom), f"{base}_AUCRegulons_binary.csv")


print(f"Input loom file: {input_loom}")
print(f"Output csv file: {out_csv}")
print(f"Output binarized csv file: {out_binary_csv}")

# extract regulon AUC
lf = lp.connect(input_loom, mode="r+", validate=False)
auc_mtx = pd.DataFrame(lf.ca.RegulonsAUC, index=lf.ca.CellID)
lf.close()

# binarize
auc_mtx_binarize = binarize(auc_mtx, num_workers=8)[0]

# write csv
auc_mtx.to_csv(out_csv, index=True)
auc_mtx_binarize.to_csv(out_binary_csv, index=True)

print("Done.")