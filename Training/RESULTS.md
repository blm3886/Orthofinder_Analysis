# Results (kept outside git in /data2/bfernando/orthofinder_genetree_plants/Results/): ortholog (S) vs paralog (D) from ESM C embeddings

Task: given two genes' ESM C embeddings, predict whether they are orthologs or paralogs, and how far apart they are on the gene tree.

Labels from `../orhogroupbasedlabels/train_pairs_82species.tsv.gz` (82 species; radish, pennycress, *Lotus japonicus* and red clover held out). Only **cross-species** pairs are used: same-species pairs are 1,781,802 D out of 1,782,515, so they are covered by the rule "same species → paralog".

Scripts: `../traning_scripts/` (linked to `Orthofinder_Analysis/Training/`, PR #3).

## Scores so far (15 Dec 2026)

Balanced accuracy = the average of "paralogs caught" and "orthologs kept". Plain accuracy is misleading because the classes are uneven, so it is only shown next to the always-S floor.

| Model | Inputs per pair | Balanced accuracy (validation) |
|---|---|---|
| always-S floor | — | 50.0% |
| **Logistic regression** (`Logistic/`) | 4 (cosine + euclidean, per layer) | **56.8%** |
| **Linear head** (`Linear/`) | 4,608 (`\|a−b\|` and `a×b`) | **57.2%** |
| *reference:* best single cut-off on the TRUE tree distance | 1 | *67.3%* |

**The 1,152× increase in inputs bought 0.4 points.** The reference row is not a model: it reads the distance off the gene tree we are predicting, and even that reaches only 67.3%, because paralogs (median distance 1.47) and orthologs (0.82) overlap heavily.

### The linear head overfits
- train 67.7% vs validation 57.2%, a 10.5 point gap
- validation peaked at **step 250** (58.1%) and then fell while the loss kept dropping

The 91,029 training pairs are not independent: they come from 2,700 families and 81,620 genes, and each gene appears in many pairs.

### The distance output works
Mean absolute error **0.389**, against a validation spread (std) of 0.729. The embeddings clearly carry gene-tree distance; it is the S/D decision specifically that resists.

## Files

| File | What |
|---|---|
| `Logistic/baseline_logreg.json` | scores, settings and the 4 fitted weights |
| `Logistic/baseline.log` | run log (13 min: 12 of those reading `.h5` files) |
| `Linear/pair_head.json` | scores, settings and the validation curve every 250 steps |
| `Linear/pair_head.pt` | trained weights (9,218 numbers) plus the input scaling |
| `Linear/pair_head.log` | run log (33 s, using the embedding cache) |

Settings for both: 3,000 families, up to 20 D and 20 S pairs per family, layers 5 + 33, split by family (10% validation), `SEED = 0`.

## Next

1. **More families — the biggest lever.** Only 3,000 of 21,979 were used. The October notes reached the same conclusion for Model A, and more data became the best result there.
2. **Early stopping**, since validation peaked at step 250, plus weight decay.
3. **Then the real test:** Nolan's separate `helixer_small` run as an independent answer key on the 4 held-out species.

## Caveat

This OrthoFinder run rooted the species tree in the wrong place (outgroup = Chara + Klebsormidium + 3 chlorophytes, not a real group). Rooting decides which nodes count as duplications, so S/D labels near the root may be wrong. Accepted for now; see `../orhogroupbasedlabels/README.md`.
