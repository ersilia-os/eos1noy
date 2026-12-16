# imports
import os
import csv
import sys
from sampler import ChemblSampler, ChemblUnavailable

# A molecule whose ChEMBL search still fails after all retries gets an empty row, so one bad query
# does not lose the whole run. Several failures in a row, or too many overall, mean ChEMBL itself is
# down: then the run stops with an error instead of writing empty rows.
MAX_CONSECUTIVE_FAILURES = 3
MAX_FAILED_FRACTION = 0.01


# parse arguments
input_file = sys.argv[1]
output_file = sys.argv[2]

# current file directory
root = os.path.dirname(os.path.abspath(__file__))


# read SMILES from .csv file, assuming one column with header
with open(input_file, "r") as f:
    reader = csv.reader(f)
    next(reader)  # skip header
    smiles_list = [r[0] for r in reader]

# run model
sampler = ChemblSampler()
outputs = []
consecutive = 0
failed = 0
max_failed = max(MAX_CONSECUTIVE_FAILURES, int(MAX_FAILED_FRACTION * len(smiles_list)))
for smi in smiles_list:
    try:
        o = sampler.sample(smi)
        consecutive = 0
    except ChemblUnavailable as e:
        consecutive += 1
        failed += 1
        if consecutive >= MAX_CONSECUTIVE_FAILURES or failed > max_failed:
            raise ChemblUnavailable(f"{failed} molecules failed ({consecutive} in a row); ChEMBL looks down: {e}")
        print(f"no result for {smi}: {e}; writing an empty row", file=sys.stderr)
        o = [None] * 100
    outputs += [o]

# write output in a .csv file
with open(output_file, "w") as f:
    writer = csv.writer(f)
    writer.writerow(["smi_{0}".format(str(i).zfill(2)) for i in range(100)])  # header
    for o in outputs:
        writer.writerow(o)
