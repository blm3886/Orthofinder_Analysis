# Verifying your OrthoFinder species tree using the NCBI Taxonomy database, 
# by extracting a reference tree matching your species and 
# compute the topological distance between them.

from ete3 import NCBITaxa, Tree
import pandas as pd
from pathlib import Path
from collections import Counter

# keep the taxonomy DB inside the project instead of ~/.etetoolkit/
DB = Path("/data1/bfernando/qfo_data/orthofinder_out/Results_Jul13/Verification_Against_NCBI_TAXONOMY_DATASET/taxa.sqlite")
DB.parent.mkdir(parents=True, exist_ok=True)
ncbi = NCBITaxa(dbfile=str(DB))          # downloads here on first run only
ncbi = NCBITaxa()
OUT = DB.parent.parent / "out"
OUT.mkdir(parents=True, exist_ok=True)

# df = pd.read_csv("/data1/bfernando/qfo_data/orthofinder_out/Results_Jul13/Verification_Against_NCBI_TAXONOMY_DATASET/Qfo_Taxa_id.tsv", sep="\t")
# taxids = sorted({int(t) for t in df["Tax_ID"]})      # ints, deduplicated
# print(f"{len(taxids)} taxids from data.tsv")
orthofinder_tree = Tree("/data1/bfernando/qfo_data/orthofinder_out/"
                        "Results_Jul13/Species_Tree/SpeciesTree_rooted.txt")
for leaf in orthofinder_tree:
    leaf.name = leaf.name.split("_")[-1]
taxids = sorted({int(l.name) for l in orthofinder_tree}) 

# get_topology(taxids) treats every taxid you give as a leaf and 
# returns the minimal tree connecting them through their shared ancestors.
ncbi_tree = ncbi.get_topology(taxids)
for leaf in ncbi_tree:
    leaf.name = str(leaf.taxid)

ncbi_tree.write(outfile=str(OUT / "ncbi_reference_tree.nwk"), format=8)
print(f"saved reference tree with {len(ncbi_tree)} leaves")

of_ids   = {l.name for l in orthofinder_tree}
ncbi_ids = {l.name for l in ncbi_tree}
print(f"OrthoFinder {len(of_ids)}, NCBI {len(ncbi_ids)}, shared {len(of_ids & ncbi_ids)}")
if of_ids ^ ncbi_ids:
    print("  only in OrthoFinder:", sorted(of_ids - ncbi_ids))
    print("  only in NCBI       :", sorted(ncbi_ids - of_ids))

# Return form this function documented here : https://etetoolkit.org/docs/latest/reference/reference_tree.html
res = orthofinder_tree.robinson_foulds(ncbi_tree, unrooted_trees=True)
rf, rf_max, common_leaves, parts_of, parts_ncbi = res[:5]

# Calculate your tree congruence percentage
congruence = ((rf_max - rf) / rf_max) * 100
print(f"RF Distance: {rf} / {rf_max}")
print(f"Shared Leaf Names: {common_leaves}")
print(f"Tree Congruence: {congruence:.2f}%")


######### Species misplaced by Orthofinder
# NCBI said these groups exist; OrthoFinder did not reproduce them
missed = parts_ncbi - parts_of
names = ncbi.get_taxid_translator(taxids)

print(f"\n{len(missed)} NCBI groupings NOT recovered:")
for p in sorted(missed, key=lambda x: len(min(x, key=len))):
    side = min(p, key=len)                    # p is (side_a, side_b)
    members = ", ".join(names.get(int(t), t) for t in sorted(side, key=int))
    print(f"  ({len(side)} taxa) {members}")

# count how many missed groupings each species appears in
blame = {}
for p in missed:
    side = min(p, key=len)
    for t in side:
        blame[t] = blame.get(t, 0) + 1

ranked = sorted(blame.items(), key=lambda kv: -kv[1])

print("\nspecies involved in the most conflicts:")
for t, n in ranked[:15]:
    print(f"  {n:2d} conflicts  {t:>8}  {names.get(int(t), '?')}")


def sanitise(s):
    # species names contain spaces, '=', '(', '.' — all break Newick parsers
    for ch in " ()[],:;='":
        s = s.replace(ch, "_")
    return s

for tree, fname in [(ncbi_tree, "ncbi_reference"), (orthofinder_tree, "orthofinder")]:
    t = tree.copy()
    for leaf in t:
        leaf.name = sanitise(names.get(int(leaf.name), leaf.name))
    t.write(outfile=str(OUT / f"{fname}_named.nwk"), format=8)
    print(f"wrote {OUT / (fname + '_named.nwk')}")

