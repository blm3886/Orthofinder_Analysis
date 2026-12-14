"""
Label every pair of genes in EVERY family (4-100 genes) as ortholog (S) or paralog (D).

Same rule as labels_for_gene_trees.py, but faster:
  - Duplications.tsv is read ONCE, not once per family.
  - Instead of asking "where do gene1 and gene2 meet?" for every pair,
    we go node by node: every gene on the LEFT of a node, paired with every
    gene on the RIGHT of it, meets at that node. So all those pairs get the
    node's label (D if it is a duplication node, else S).
  - distance(a, b) = depth(a) + depth(b) - 2 * depth(node)
    where depth = sum of branch lengths from the root down to that node.

Run (all families):
    python labels_all_families.py  OUTPUT.tsv.gz
Run (only some families, to test):
    python labels_all_families.py  OUTPUT.tsv.gz  OG0023983 OG0023985
"""
import sys
import gzip
from itertools import combinations
from ete3 import Tree

R = "/data2/bfernando/orthofinder_genetree_plants/orthofinder_out/Results_Sep28/WorkingDirectory/OrthoFinder/Results_Oct07"
TREES_FILE = R + "/Resolved_Gene_Trees/Resolved_Gene_Trees.txt"
DUPS_FILE = R + "/Gene_Duplication_Events/Duplications.tsv"
MIN_GENES, MAX_GENES = 4, 100

output_file = sys.argv[1]
only_these = set(sys.argv[2:])          # empty = all families


# --- Step 1: read ALL duplication nodes once -----------------------------
# dup_nodes["OG0023983"] = {"n3"}
dup_nodes = {}
with open(DUPS_FILE) as f:
    next(f)                                         # skip the header line
    for line in f:
        columns = line.split("\t", 3)               # only need the first 3 columns
        family, node_name = columns[0], columns[2]
        dup_nodes.setdefault(family, set()).add(node_name)

print("read duplications for", len(dup_nodes), "families", file=sys.stderr, flush=True)


# --- Step 2: go through every tree and write its pairs -------------------
n_families = n_pairs = 0
with open(TREES_FILE) as f, gzip.open(output_file, "wt") as out:
    out.write("family\tgene1\tgene2\tmeet_node\tlabel\tdistance\n")

    for line in f:
        family, tree_text = line.split(":", 1)
        if only_these and family not in only_these:
            continue

        tree = Tree(tree_text.strip(), format=1)
        if not MIN_GENES <= len(tree) <= MAX_GENES:   # len(tree) = number of genes
            continue

        # depth of every node = branch lengths summed from the root
        depth = {}
        for node in tree.traverse("preorder"):        # parents come before children
            if node.is_root():
                depth[node] = 0.0
            else:
                depth[node] = depth[node.up] + node.dist

        this_family_dups = dup_nodes.get(family, set())

        for node in tree.traverse():
            if node.is_leaf():
                continue
            label = "D" if node.name in this_family_dups else "S"

            # usually 2 children; combinations() also handles 3+
            for left, right in combinations(node.children, 2):
                for gene1 in left.get_leaves():
                    for gene2 in right.get_leaves():
                        distance = depth[gene1] + depth[gene2] - 2 * depth[node]
                        out.write(f"{family}\t{gene1.name}\t{gene2.name}\t{node.name}\t{label}\t{distance:.4f}\n")
                        n_pairs += 1

        n_families += 1
        if n_families % 1000 == 0:
            print(n_families, "families,", n_pairs, "pairs", file=sys.stderr, flush=True)

print("done:", n_families, "families,", n_pairs, "pairs", file=sys.stderr)
