# Workflow 1 — Do PLM embeddings recover gene-tree phylogeny? (ESMC vs ESM3, benchmarked on OrthoFinder3)

## Why

Protein-language-model embeddings capture homology/function. We test whether trees built
from **embeddings** reproduce the standard **sequence-based (MSA + FastTree) gene trees**
that OrthoFinder3 produces — and whether a **structure/function-aware** model (ESM3) does
this better than a **pure-sequence** encoder (ESMC).

## The pivot (why gene trees, not the species tree)

Original plan was "single-copy orthogroups → one gene per species → RF vs species tree."
**OrthoFinder3 on the 81 QfO species found 0 single-copy orthogroups** (only 19 orthogroups
contain all 81 species, and those have paralogs). Reason: the 81 species span **all three
domains of life** (archaea + bacteria + eukaryotes) — essentially nothing is universally
single-copy. So the species-tree design has no input set.

**Pivot:** compare at the **gene-tree level**. For each orthogroup, build an embedding tree
over its member genes and RF/quartet it against OrthoFinder's gene tree for the *same genes*.
This uses the ~44,900 gene trees we already have, guarantees matching leaf sets, and yields
thousands of data points instead of 0–19.

## What this measures (be honest about it)

OrthoFinder's gene tree is **MSA + FastTree** — the field-standard sequence tree, but itself an
**estimate, not ground truth**. So the primary readout is **concordance** ("do embeddings
reproduce standard sequence-based gene trees, and does structure-awareness help?"), *not*
proven correctness. Correctness requires curated references (SwissTree / TreeFam) — a
secondary, small-N track.

## Inputs (all on disk)

- OF3 gene trees: `/data1/bfernando/qfo_data/orthofinder_out/Results_Jul13/Resolved_Gene_Trees/Resolved_Gene_Trees.txt`
  (59 MB, one Newick per line; leaf names = gene ids)
- OF3 orthogroups: `.../Results_Jul13/Orthogroups/Orthogroups.tsv`, `Orthogroups.GeneCount.tsv`
- OF3 species tree: `.../Results_Jul13/Species_Tree/SpeciesTree_rooted.txt` (for branch-depth labels)
- Embeddings: `/data1/bfernando/qfo_data/emb/{esmc_600m,esm3}/*.npz` (per proteome: `ids`, `embeddings`;
  ESM3 also `ss8_idx`, `sasa_idx`, `ss8_vocab`, `sasa_vocab`)

## Method (per orthogroup, ESMC and ESM3 separately)

1. Parse the **leaf set from OF's gene tree** (not from Orthogroups.tsv) → guarantees identical leaves.
2. Pull those genes' embeddings via a global `gene_id -> (proteome, row)` index.
3. Pairwise **cosine distance** on L2-normalized embeddings → **Neighbor-Joining** tree (Bio.Phylo).
4. Compare to OF's gene tree by **normalized RF** (ete3) **and quartet distance** (tqDist/dendropy).
5. Aggregate across many orthogroups → RF/quartet **distributions**: ESMC vs ESM3 vs null.

## Metrics

- **RF (normalized)** — standard, coarse, comparable to the paper.
- **Quartet distance** — smooth, sensitive; resolves ESMC-vs-ESM3 differences RF buckets away.
- Always reported **next to a null baseline** (random tree + shuffled-embedding tree) — the floor.

## Env

`/home/bfernando/.conda/envs/helixer/bin/python` (ete3 + Bio.Phylo + numpy + scipy). Quartet
distance via dendropy or tqDist — confirm availability; add to env if missing.

## Decisions

- **Tree method:** NJ (no clock assumption; matches OF's unrooted gene trees). UPGMA rejected.
- **Leaf set:** taken from OF's Newick, not the orthogroup table (avoids silent leaf mismatch).
- **Distance:** cosine default; Euclidean-on-normalized and correlation as toggles.
- **Scale:** pilot on ~500 orthogroups (range of sizes) first; scale to all ~44,900 after.
- **OF trees = agreement reference; curated refs = correctness reference (secondary).**

## Success criteria (meeting)

1. ESMC-vs-ESM3 **RF + quartet distributions vs OF**, each with the **null floor** → is there signal, and does ESM3 help?
2. A **stratification plot** (RF vs orthogroup divergence / depth) → *where* embeddings work.
3. Honest framing: concordance-with-OF, not proven correctness.

## Artifacts / scripts (this folder)

- `scripts/build_gene_index.py` — global `gene_id -> (proteome, row)` index from the .npz `ids`; sanity-check vs OF leaf names.
- `scripts/genetree_rf.py` — per-orthogroup NJ tree → RF + quartet vs OF, with null baseline; writes `out/genetree_rf.tsv`.
- `scripts/stratify.py` — join RF with orthogroup size / divergence / taxonomic breadth; plots.
- `out/` — results TSVs + plots.
