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

---

## 4. `make_triplets.py` — pairs to triplets

A labelled pair says *these two are orthologs* or *these two are paralogs*. A model
that places each gene at a point in a space cannot learn from that directly: it has
to be told, for one gene, which of two others should end up **nearer**.

So this script rewrites the pair table as a triplet table. No machine learning here;
it only rearranges rows.

**Input** `orhogroupbasedlabels/train_pairs_82species.tsv.gz` (from `make_training_pairs.py`)
**Output** `orhogroupbasedlabels/3pair_lables/triplets_82species.tsv.gz`

| Column | Meaning |
|---|---|
| `anchor` | the gene we are standing on |
| `near` | the gene that should end up close to it |
| `far` | the gene that should end up further away |
| `kind` | `SD` or `FAM`, see below |
| `family` | the anchor's orthogroup |
| `far_species_same` | `yes` if `far` is the same species as `anchor` |

**`SD` rows** — `near` is an ortholog (S) of the anchor, `far` is a paralog (D).
Both sit in the anchor's own family. This is the ordering being taught: the ortholog
in another plant should beat the duplicate in your own genome.

**`FAM` rows** — `near` is any member of the anchor's family, `far` is a gene from a
different family. This keeps families together, so the model cannot satisfy the `SD`
rows by simply scattering everything apart.

Two caps stop one large family dominating the file: `MAX_SD_PER_GENE = 4`,
`MAX_FAM_PER_GENE = 2`.

### Why not tree distance

The October run (Model A, `L5_L33_dist_boundary_linear`) used two losses:
`boundary_loss`, which keeps each family together and away from other families, and
`distance_loss`, which makes embedding distances inside a family match its gene-tree
distances. The triplet loss in the same script was switched off (`W_TREE = 0.0`).

Branch length is only a stand-in for the event. The best single distance cut-off
separates S from D just **67.3%** of the time, and the error is systematic rather
than random: a *recent* duplicate has a *short* tree distance, so `distance_loss`
asks for it to be placed **close** — yet the 1.78 M same-species pairs in this
dataset are **100% D**, and they are exactly where ESM's cosine already fails worst,
the two copies being near-identical in sequence.

Using the S/D label directly fixes that. 344,610 of the `SD` rows have `far` in the
same species as the anchor.

### Output of the run on 15 Dec 2026

```
species in the run: 86
families: 21979
SD  rows: 748298
FAM rows: 852265
total   : 1600563
```

| Check | Result |
|---|---|
| Unique anchor genes | 426,148 |
| Families represented | 21,979 — all of them |
| Families with `SD` rows | 14,525 (the rest contribute `FAM` rows only) |
| `SD` rows, `far` same species | 344,610 (46%) |
| `SD` rows, `far` different species | 403,688 (54%) |

Run:
```bash
cd /data2/bfernando/embedtree/Orthofinder_Analysis
nice -n 15 python Labelling/make_triplets.py 2>&1 \
  | tee /data2/bfernando/orthofinder_genetree_plants/orhogroupbasedlabels/3pair_lables/triplets_82species.log
```
