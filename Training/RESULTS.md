# Results: ortholog (S) vs paralog (D) from ESM C embeddings

Task: given two genes' ESM C embeddings, predict whether they are orthologs or paralogs, and how far apart they are on the gene tree.

Labels from `../orhogroupbasedlabels/train_pairs_82species.tsv.gz` (82 species; radish, pennycress, *Lotus japonicus* and red clover held out). Only **cross-species** pairs are used: same-species pairs are 1,781,802 D out of 1,782,515, so they are covered by the rule "same species → paralog".

Scripts: `../traning_scripts/` (linked to `Orthofinder_Analysis/Training/`, PR #3).

Balanced accuracy = the average of "paralogs caught" and "orthologs kept". Plain accuracy is misleading because the classes are uneven, so it is only read next to the always-S floor.

## Scores

| Model | Train pairs / families | Validation balanced accuracy |
|---|---|---|
| always-S floor | — | 50.0% |
| Logistic regression, run 1 | 91,029 / 2,700 | 56.8% |
| Linear head, run 1 | 91,029 / 2,700 | 57.2% |
| Logistic regression, run 2 | 300,000 / 14,044 | 56.9% |
| **Linear head, run 2** | **300,000 / 14,044** | **60.1%** |
| *reference:* best single cut-off on the TRUE tree distance | — | *67.3%* |

The reference row is not a model: it reads the distance off the gene tree being predicted, and even that reaches only 67.3%, because paralogs (median distance 1.47) and orthologs (0.82) overlap heavily.

## Run 2 (15 Dec, `Dec15_1144*` and `Dec15_1145*`)

**Change:** S and D pairs are now sampled **independently** rather than both from the same family. Requiring both per family kept only 5,676 of 15,972 families with cross-species pairs; dropping that requirement gave 300,000 pairs from 14,044 families instead of 91,029 from 2,700. Also added: early stopping (validation every 100 steps, best weights kept) and weight decay 1e-4.

**What moved:**

| | run 1 | run 2 |
|---|---|---|
| logistic regression | 56.8% | 56.9% |
| linear head | 57.2% | **60.1%** |
| head train − validation gap | 10.5 pts | **5.6 pts** |

- **The head gained 2.9 points; the baseline did not move.** More independent families helps the model that can use them, and does nothing for 4 summary numbers. That is the expected signature of an overfitting problem easing.
- **Overfitting is reduced but not gone:** train 65.7% against validation 60.1%.
- **Early stopping chose step 200** out of 2,000. Validation peaked almost immediately (60.1%) and drifted down to 59.1% by the end.

### Known problem: the two outputs peak at different times

Early stopping selects on S/D only, and that **wrecked the distance output**:

| | step 200 (kept) | step 2000 |
|---|---|---|
| S/D balanced | **60.1%** | 59.1% |
| distance mean absolute error | **1.185** | **0.370** |

At step 200 the distance head has barely trained, so its error (1.185) is worse than simply predicting the mean (spread = 0.725). Run 1, which trained the full 2,000 steps, reached 0.389.

So the saved `Dec15_1145_pair_head.pt` is good at S/D and useless at distance. Fix: select on a combined criterion, or keep two separate heads, or report both checkpoints.

## Files

Named `<Mon><DD>_<HHMM>_*`, so runs no longer overwrite each other. Each `.json` holds:

| Key | Contents |
|---|---|
| `run_tag` | the timestamp in the filename |
| `data` | label file, OrthoFinder run, embedding folder, held-out species |
| `info` | what D and S mean, every formula, how to read the numbers |
| `settings` | families, pairs per class, steps, learning rate, seeds |
| `n_*_pairs`, `n_*_families` | how much data, in pairs and in orthogroups |
| `results` | train and validation: the metrics plus the raw counts behind them |
| `weights` / `curve` | the 4 fitted weights, or validation every 100 steps |

`Linear/*_pair_head.pt` holds the 9,218 trained weights plus the input scaling.

## The data funnel

| Stage | Orthogroups | Gene pairs |
|---|---|---|
| All orthogroups in the run | 55,265 | — |
| Have a gene tree (≥4 genes) | 30,525 | — |
| In the 4–100 size band | 23,107 | 11,358,241 |
| After holding out the 4 species | 21,979 | 10,182,713 |
| Cross-species pairs only | 15,972 | 8,400,198 |
| …of which have a cross-species D | 5,676 | — |
| Sampled for run 2 | 15,597 | 330,000 |

D pairs only exist in 5,676 orthogroups, and that is biology rather than a choice: a family gives cross-species paralogs only if a duplication preceded a speciation in it.

## Next

1. **Fix the early-stopping criterion** so the distance output is not sacrificed.
2. **More pairs:** run 2 used 330,000 of 8.4M available, capped by `MAX_PER_CLASS` for memory.
3. **Try a hidden layer.** It lost in October on 3,795 families; with 14,044 the condition that made it lose may no longer hold.
4. **Then the real test:** Nolan's separate `helixer_small` run as an independent answer key on the 4 held-out species.

## Caveat

This OrthoFinder run rooted the species tree in the wrong place (outgroup = Chara + Klebsormidium + 3 chlorophytes, which the project's own `dataset_prep/species_list/species_list.csv` separates as charophyte vs chlorophyte algae). Rooting decides which nodes count as duplications, so S/D labels near the root may be wrong. Accepted for now; see `../orhogroupbasedlabels/README.md`.
