"""
Label every pair of genes in ONE family as ortholog (S) or paralog (D).

For each pair of genes in the family's tree:
  1. find the LCA node where the two genes meet (their last common ancestor)
  2. if that node is a duplication  -> paralog  (D)
     otherwise                      -> ortholog (S)
  3. tree distance = sum of the branch lengths between the two genes

Run:
    python labels_for_gene_trees.py OG0023983
"""
import sys
from itertools import combinations
from ete3 import Tree

R = "/data2/bfernando/orthofinder_genetree_plants/orthofinder_out/Results_Sep28/WorkingDirectory/OrthoFinder/Results_Oct07"
TREES_FILE = R + "/Resolved_Gene_Trees/Resolved_Gene_Trees.txt"
DUPS_FILE = R + "/Gene_Duplication_Events/Duplications.tsv"

family = sys.argv[1]


# --- Step 1: read this family's tree -------------------------------------
# Each line of the file looks like:  OG0023983: (geneA:0.3,(geneB:0.1,geneC:0.2)n1:0.4)n0;
newick = None
with open(TREES_FILE) as f:
    for line in f:
        name, tree_text = line.split(":", 1)   # split at the FIRST ":" only
        if name == family:
            newick = tree_text.strip()
            break

if newick is None:
    sys.exit(family + " has no tree")

tree = Tree(newick, format=1)   # format=1 keeps the inner node names (n0, n1, ...)


# --- Step 2: find which inner nodes are duplications ---------------------
# Columns: Orthogroup, Species Tree Node, Gene Tree Node, Support, Type, Genes 1, Genes 2
dup_nodes = set()
with open(DUPS_FILE) as f:
    for line in f:
        if line.startswith(family + "\t"):
            columns = line.split("\t")
            dup_nodes.add(columns[2])          # the "Gene Tree Node", e.g. n3

print("duplication nodes:", dup_nodes, file=sys.stderr)


# --- Step 3: label every pair of genes -----------------------------------
genes = tree.get_leaf_names()

print("gene1", "gene2", "meet_node", "label", "distance", sep="\t")
for gene1, gene2 in combinations(genes, 2):          # every pair, once
    meet = tree.get_common_ancestor(gene1, gene2)    # where the two paths join
    if meet.name in dup_nodes:
        label = "D"
    else:
        label = "S"
    distance = tree.get_distance(gene1, gene2)       # sum of branch lengths
    print(gene1, gene2, meet.name, label, round(distance, 4), sep="\t")
