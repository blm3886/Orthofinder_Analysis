# Bin the OrthoFinder gene trees by how many leaves they have.
# Resolved_Gene_Trees.txt holds one tree per line as "OG0000000: (newick);"

import json
import pandas as pd
from pathlib import Path

TREES = Path("/data1/bfernando/qfo_data/orthofinder_out/Results_Jul13"
             "/Resolved_Gene_Trees/Resolved_Gene_Trees.txt")
OUT = Path("/data1/bfernando/qfo_data/orthofinder_out/Results_Jul13/Verification_Against_NCBI_TAXONOMY_DATASET/GeneTreeVerification/gene_tree_size_bins.json")

EDGES = [0, 3, 6, 10, 20, 50, 70, 100, float("inf")]
LABELS = ["1-3", "4-6", "7-10", "11-20", "21-50", "51-70", "71-100", ">100"]

rows = []
with TREES.open() as fh:
    for line in fh:
        line = line.strip()
        if not line:
            continue
        og, newick = line.split(":", 1)
        rows.append((og, newick.count(",") + 1))

df = pd.DataFrame(rows, columns=["orthogroup", "leaves"])
df["bin"] = pd.cut(df["leaves"], bins=EDGES, labels=LABELS)   # right-inclusive

df = df.sort_values("leaves")
result = {label: {"n_trees": int((df["bin"] == label).sum()),
                  "trees": df.loc[df["bin"] == label, ["orthogroup", "leaves"]]
                             .to_dict("records")}
          for label in LABELS}

OUT.write_text(json.dumps(result, indent=2))

print(f"{len(df)} gene trees binned -> {OUT}")
print(df["bin"].value_counts().reindex(LABELS).to_string())
