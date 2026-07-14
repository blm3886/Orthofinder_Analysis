# OrthoFinder Analysis — do PLM embeddings recover phylogeny? (ESMC vs ESM3)

Test whether trees built from **protein-language-model embeddings** reproduce the
sequence-based gene trees from **OrthoFinder3**, and whether a structure/function-aware
model (**ESM3**) does this better than a pure-sequence encoder (**ESMC**). Benchmarked on
the **QfO** reference proteomes.

## Pipeline

```
QfO proteomes (81) ──embed──► ESMC-600M + ESM3 embeddings
        │
        └──OrthoFinder3──► orthogroups + gene trees + species tree   (baseline)
                                     │
        embedding NJ tree per orthogroup ──RF + quartet──► ESMC vs ESM3 vs OF3
```

## Layout

- **`qfo_benchmark/`** — embedding generation.
  - `SPEC.md` — the phylogeny-recovery spec.
  - `scripts/embed_worker.py` — unified ESM3/ESMC sharded embedder (resumable).
  - `scripts/run_embeddings.sh`, `run_full.sh`, `run_batch1.sh` — launch N sharded workers.
  - `scripts/prep_fastas.sh` — extract canonical QfO FASTAs.
- **`genetree_rf/`** — Workflow 1: per-orthogroup gene-tree RF comparison.
  - `SPEC.md` — method, metrics (RF + quartet + null baseline), decisions.
  - `TODOs.md` — the full analysis checklist (must-have → high-value → optional).
  - `scripts/` — pipeline (to be built).
- **`run_orthofinder.sh`** — the exact OrthoFinder3 command used for the 81-proteome baseline.

## Key result so far

OrthoFinder3 on 81 QfO species (all three domains of life) → **46,186 orthogroups,
~44,900 gene trees, 0 single-copy orthogroups**. Because nothing is universally
single-copy across archaea+bacteria+eukaryotes, Workflow 1 compares at the **gene-tree
level** (embedding tree vs OF gene tree, same genes) rather than via a species tree.

## Data (not in this repo)

Embeddings (~66 GB) and QfO/OrthoFinder outputs (~28 GB) live outside git under
`/data1/bfernando/`. This repo is **code + specs only**.

## Env

- Embeddings: `/data1/bfernando/conda_envs/esm3/bin/python` (esm 3.2.1).
- OrthoFinder: conda env `orthofinder` (v3.1.5).
- Tree analysis: `/home/bfernando/.conda/envs/helixer/bin/python` (ete3 + Bio.Phylo).
