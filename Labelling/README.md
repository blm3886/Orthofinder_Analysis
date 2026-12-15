# Labelling: ortholog / paralog labels for gene pairs

Labels every pair of genes in a family (orthogroup) from the OrthoFinder gene trees:

1. find the node where the two genes meet (their last common ancestor, LCA)
2. if that node is a duplication → **D (paralogs)**, otherwise → **S (orthologs)**
3. tree distance = sum of the branch lengths between the two genes

## Scripts

| Script | What it does |
|---|---|
| `labels_for_gene_trees.py` | One family, pair by pair. Simple version for learning and checking. `python labels_for_gene_trees.py OG0023983` |
| `labels_all_families.py` | All families with 4–100 genes, written to one gzipped table. Reads `Duplications.tsv` once and labels node by node (every gene on one side of a node × every gene on the other side meets at that node). `python labels_all_families.py OUT.tsv.gz [OG... to test]` |

Both give identical results on OG0023983.

## Input files

OrthoFinder v3.1.5 run `Results_Oct07` (86 species, `-M dendroblast`):

```
R=/data2/bfernando/orthofinder_genetree_plants/orthofinder_out/Results_Sep28/WorkingDirectory/OrthoFinder/Results_Oct07
```

| Input | Path | Used for |
|---|---|---|
| Gene trees | `$R/Resolved_Gene_Trees/Resolved_Gene_Trees.txt` | one line per family: `OGxxxxxxx: (newick);`, inner nodes named `n0, n1, ...` |
| Duplication nodes | `$R/Gene_Duplication_Events/Duplications.tsv` | column 3 (`Gene Tree Node`) lists which `n#` nodes are duplications |

## Output

Stored outside the repository (too large for git):
`/data2/bfernando/orthofinder_genetree_plants/orhogroupbasedlabels/`

| File | Contents |
|---|---|
| `all_pairs_4to100.tsv.gz` (88 MB; 1.1 GB unzipped) | 23,107 families, 11,358,241 pairs: 8,273,104 S (73%), 3,085,137 D (27%) |
| `all_pairs_4to100.log` | progress log of the run |
| `OG0023983_pairs.tsv` | the hand-checked test family (5 genes, 10 pairs, 1 D) |

Columns: `family, gene1, gene2, meet_node, label, distance`

- `meet_node`: the `n#` name written after a `)` in the family's Newick tree. Names are only unique within one family.
- `label`: `S` = orthologs, `D` = paralogs.
- `distance`: sum of branch lengths between the two genes.

Checks passed: every family has exactly n(n−1)/2 pairs; no pair repeated; no gene paired with itself.

Read it in Python without unzipping:
```python
import pandas as pd
pairs = pd.read_csv("all_pairs_4to100.tsv.gz", sep="\t")
```

Command used:
```bash
nice -n 15 python Labelling/labels_all_families.py \
    /data2/bfernando/orthofinder_genetree_plants/orhogroupbasedlabels/all_pairs_4to100.tsv.gz \
    2> /data2/bfernando/orthofinder_genetree_plants/orhogroupbasedlabels/all_pairs_4to100.log
```

## Training split (14 Dec 2026)

Held out (never in training): **Raphanus_sativus, Thlaspi_arvense, Lotus_japonicus, Trifolium_pratense** (same 4 as `dicot_full.py`). Test labels will come from Nolan's separate OrthoFinder run (`/data1/bfernando/vector_db/helixer_small.orthofinder`) on pairs that include these 4.

Made by `Labelling/make_training_pairs.py`: keep a pair only if **both** genes are from the 82 training species; drop a family entirely if fewer than 4 training genes remain.

| File | Contents |
|---|---|
| `train_pairs_82species.tsv.gz` (78 MB) | **21,979 families, 10,182,713 pairs: 7,405,425 S (73%), 2,777,288 D (27%)**. Same columns as `all_pairs_4to100.tsv.gz`. Checked: no gene from the 4 species in it. |
| `dropped_families.csv` | the 1,128 families removed entirely (fewer than 4 training genes left), with gene counts before/after |
| `train_pairs_82species.log` | summary counts of the run |

From `all_pairs_4to100.tsv.gz`: 1,175,528 pairs removed (pairs with at least one held-out gene, plus all pairs of dropped families).

## Known caveat

OrthoFinder rooted the species tree in the wrong place in this run: it used Chara + Klebsormidium + 3 chlorophytes as the outgroup, which is not a real group (Chara and Klebsormidium are streptophytes, closer to land plants). Rooting decides the two sides of each node, so S/D calls near the root may be wrong. This mainly affects pairs involving the algae or very old duplications. Pairs that meet among land plants are not affected. Accepted for now (14 Dec 2026). Fix later by rerunning with a correctly rooted species tree (`-s`).
