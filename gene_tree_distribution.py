# For every gene tree: count its leaves, list the species in it, and put the tree
# in a size bin. Writes one json file.
#
# A line of Resolved_Gene_Trees.txt looks like:
#   OG0000000: ((UP000002008_324602_tr|A9WBB1|A9WBB1_CHLAA:0.58, ... );
#                 ^proteome  ^taxid = the species we want

import json
import re
from pathlib import Path

TREES = Path("/data1/bfernando/qfo_data/orthofinder_out/Results_Jul13"
             "/Resolved_Gene_Trees/Resolved_Gene_Trees.txt")
OUT = Path("/data1/bfernando/qfo_data/orthofinder_out/Results_Jul13"
           "/Verification_Against_NCBI_TAXONOMY_DATASET/GeneTreeVerification"
           "/species_in_each_bin.json")

# name of the bin, smallest tree it takes, biggest tree it takes
BINS = [
    ("1-3", 1, 3),
    ("4-6", 4, 6),
    ("7-10", 7, 10),
    ("11-20", 11, 20),
    ("21-50", 21, 50),
    ("51-70", 51, 70),
    ("71-100", 71, 100),
    (">100", 101, 999999999),
]

# a leaf label comes right after a "(" or a "," and stops at the next ":" "," or ")"
LEAF = re.compile(r"[(,]\s*([^(),:;]+)")
# the taxid is the number between the proteome id and the rest of the label
TAXID = re.compile(r"^UP\d+_(\d+)_")


def find_bin(n_leaves):
    """Give back the name of the bin this tree belongs to."""
    for name, smallest, biggest in BINS:
        if n_leaves >= smallest and n_leaves <= biggest:
            return name
    return None


def read_species(newick):
    """Give back the species in one tree, plus any label that had no taxid."""
    species = []
    no_taxid = []

    labels = LEAF.findall(newick)
    for label in labels:
        label = label.strip()
        found = TAXID.match(label)
        if found:
            taxid = found.group(1)
            if taxid not in species:
                species.append(taxid)
        else:
            # no taxid in this label, so keep the label itself. That way the leaf
            # still shows up as a species instead of quietly disappearing.
            if label not in no_taxid:
                no_taxid.append(label)

    species.sort(key=int)
    no_taxid.sort()
    return species, no_taxid, len(labels)


# start every bin with a tree count of zero
result = {}
for name, smallest, biggest in BINS:
    result[name] = {"n_trees": 0}

n_trees = 0
odd_labels = []       # every label we saw that had no taxid
n_short_trees = 0     # trees where we found fewer labels than there are leaves

tree_file = open(TREES)
for line in tree_file:
    line = line.strip()
    if line == "":
        continue

    # split once, because the newick is full of colons too
    orthogroup, newick = line.split(":", 1)

    # in a newick, the number of leaves is the number of commas plus one
    n_leaves = newick.count(",") + 1

    species, no_taxid, n_labels = read_species(newick)

    tree = {}
    tree["leaves"] = n_leaves
    tree["n_species"] = len(species) + len(no_taxid)
    tree["species"] = species + no_taxid
    if len(no_taxid) > 0:
        tree["unmatched"] = no_taxid

    bin_name = find_bin(n_leaves)
    result[bin_name][orthogroup] = tree
    result[bin_name]["n_trees"] = result[bin_name]["n_trees"] + 1

    n_trees = n_trees + 1
    for label in no_taxid:
        if label not in odd_labels:
            odd_labels.append(label)
    if n_labels != n_leaves:
        n_short_trees = n_short_trees + 1
tree_file.close()

OUT.write_text(json.dumps(result, indent=2))

# tell the user about anything that did not look the way we expected
if len(odd_labels) > 0:
    odd_labels.sort()
    print("WARNING:", len(odd_labels), "labels had no taxid. Kept as they are:")
    for label in odd_labels[:20]:
        print("   ", label)
    if len(odd_labels) > 20:
        print("    ... and", len(odd_labels) - 20, "more")

if n_short_trees > 0:
    print("WARNING:", n_short_trees, "trees had fewer labels than leaves")

print(n_trees, "gene trees binned ->", OUT)
for name, smallest, biggest in BINS:
    print("   ", name, ":", result[name]["n_trees"], "trees")
