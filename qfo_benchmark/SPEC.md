# Embedding-based phylogeny recovery — ESMC vs ESM3, benchmarked on QfO

Why

Protein language models produce embeddings that capture homology/function. We want to
test whether these embeddings can **recover phylogeny** between species, and whether a
**structure/function-aware model (ESM3)** does this better than a **pure-sequence
encoder (ESMC)**. 



Ground truth + baseline come from the OrthoFinder3 benchmark
(Emms et al., *Nat. Methods* 2026), which uses the QfO reference proteomes and
curated reference gene trees, scored by Robinson–Foulds (RF) distance.

Secondary: compare the two models' extra capabilities (ESM3's structure/function
heads vs the ESMC sparse-autoencoder function features), and explore scalable
lineage-style organization (GRINCH) as a possible app feature.

## Core hypothesis

Embedding-based gene trees recover deep/between-species splits but degrade on shallow
ones; ESM3's structure-awareness may lower RF vs ESMC — OR ESMC's focused
representation matches it at a fraction of the compute. Between-species only
(within-species/accession-level resolution is too fine for PLM embeddings).

## Key facts (established)

- **Data:** QfO 2026_02 = 81 proteomes (51 euk, 23 bacteria, 7 archaea), ~0.9M canonical
  proteins. (Paper used 2022 edition, 78 proteomes — edition mismatch to note.)
  Source: https://ftp.ebi.ac.uk/pub/databases/reference_proteomes/QfO/
- **Models:** ESM3 esm3-sm-open-v1 (1.4B, bf16, ~32 GB/worker, ~14 prot/s);
  ESMC-600M (bf16, ~1.4 GB, ~24 prot/s). Both via `encode -> logits(return_embeddings)`.
- **Reference truth:** SwissTree + TreeFam-A curated gene trees; QfO species-tree
  discordance (RF). Metric = Robinson–Foulds distance (matches the paper).
- **Compute:** single A100 80 GB on seabiscuit.
- **Env:** `/data1/bfernando/conda_envs/esm3/bin/python` (esm 3.2.1).

## Phases & tasks

### Phase 0 — Data prep

- [~] Download QfO 2026_02 canonical tarball (2.25 GB) — IN PROGRESS

- [ ] Verify tarball (`gzip -t`) and extract canonical protein FASTAs (81 files) → `qfo_data/fasta/`  (`prep_fastas.sh`)
- [ ] Count proteins per proteome; pick a balanced **batch-1 of 20** spanning the phylogeny
- [ ] Create `qfo_data/batch1/` (symlinks to the 20)

### Phase 1 — Embeddings

- [ ] Embed **batch-1 (20)** with ESMC-600M (6 workers) → `qfo_data/emb/esmc_600m/`
- [ ] Embed **batch-1 (20)** with ESM3 (2 workers) → `qfo_data/emb/esm3/`
- [ ] Embed **remaining 61** with both models (resumable, skips batch-1)
- [ ] Sanity-check: one `.npz` per proteome, correct dims (esm3=1536, esmc=1152), no empties

### Phase 2 — Gene trees + RF comparison

- [ ] Download SwissTree + TreeFam-A reference gene trees
- [ ] Map reference families to QfO proteins
- [ ] Per family: pairwise cosine distance → NJ tree (ESMC and ESM3 separately)
- [ ] Score RF distance vs reference tree; also run/obtain OrthoFinder3 tree as baseline
- [ ] Compare ESMC vs ESM3 vs OF3 (RF distribution); test anisotropy-correction (centering/whitening) as a toggle

### Phase 3 — Function comparison (stretch, ESM3 local now)

- [ ] Run ESM3 function head (`LogitsConfig(function=True)`) on a labeled set; score EC/GO vs SwissProt
- [ ] Compare to published ESMC-SAE numbers (6B is API-only; park re-run)

### Phase 4 — Scalable lineage organization (stretch / app)

- [ ] GRINCH incremental hierarchical clustering over embeddings
- [ ] Demo incremental insertion; benchmark speed/RAM vs #proteomes (mirrors paper Fig. 4)

## Success criteria (for the meeting)

1. Both models' embeddings exist for ≥20 proteomes.
2. At least one gene tree built from embeddings and RF-scored against a reference tree.
3. A first ESMC-vs-ESM3 comparison number.

## Open decisions

- Which 20 for batch-1 (fast/small vs representative/model-organisms)?
- ESMC 300M vs 600M (default 600M — rivals ESM-2-3B).
- Gene-tree-first (SwissTree/TreeFam) vs species-tree-first (QfO discordance) — default gene-tree-first (local, no server round-trip).

## Artifacts / scripts

- `scripts/prep_fastas.sh` — extract canonical FASTAs
- `scripts/embed_worker.py` — unified ESM3/ESMC sharded embedder (loads model once, resumable)
- `scripts/run_embeddings.sh` — launch N sharded workers for a model
- Data: `/data1/bfernando/qfo_data/` (fasta, emb/, batch1/)
- Logs: `qfo_benchmark/logs/`
