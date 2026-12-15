"""
BASELINE: logistic regression on a handful of plain numbers per pair.

Question: how much of "ortholog or paralog" can you get from just how
similar the two ESM C vectors are?

Features per pair (4 numbers): 
    1)cosine similarity
    2) euclidean distance.
    
for each of the 2 layers. No training of the embeddings at all.

This is the score the real model has to beat. Two yardsticks for reading it:

  - always-S, THE FLOOR (printed by this script): a model that answers
    "ortholog" every time scores 50.0% balanced accuracy. Anything above 50%
    means embedding similarity carries real signal.

  - perfect distance: 

  Read train_pairs_82species.tsv.gz, all 10.2M pairs from 21,979 families.
  Threw away same-species pairs, leaving only cross-species ones.
  Took a random 5% sample for speed: 50,159 D and 369,985 S.
  For each possible cut-off t, applied the rule "call it D if distance ≥ t" and scored it.

     t     caught D       kept S   balanced
  0.50        91.9%        23.9%      57.9%
  0.80        81.6%        48.6%      65.1%
  1.00        73.2%        60.8%      67.0%
  1.15        66.5%        68.0%      67.3%  <-- best
  1.30        58.9%        73.8%      66.3%
  2.00        22.5%        91.0%      56.8%
   
    if you could SEE each pair's true tree distance and used the best single
    cut-off (D if distance >= 1.15), you would get only 67.3% balanced. 
    
    The model never has that distance, since it is read off the gene tree we are
    predicting. The point of the number is that even knowing the distance you
    reach only 67.3%, so S/D is NOT determined by distance alone (paralogs
    median 1.47 vs orthologs 0.82, but the ranges overlap heavily).

Run (CPU only, a few minutes):
    python Training/train_baseline_logreg.py
"""
import json
import time

import numpy as np
from sklearn.linear_model import LogisticRegression

import pair_data as pd

RESULTS_DIR = "/data2/bfernando/orthofinder_genetree_plants/Results/Logistic"
RUN_TAG = pd.run_tag()          # e.g. Dec15_1245; keeps runs from overwriting each other
OUTPUT_FILE = f"{RESULTS_DIR}/{RUN_TAG}_baseline_logreg.json"

N_FAMILIES = None       # None = every family with cross-species pairs (~15,972)
PER_CLASS = 50          # at most this many D pairs and S pairs per family
MAX_PER_CLASS = 150_000  # cap on each class, to keep memory sane
SEED = 0


pair_data_log = f"{RESULTS_DIR}/{RUN_TAG}_baseline.log"
pd.start_log(pair_data_log)
start = time.time()

# --- 1. sample pairs -----------------------------------------------------
print("sampling pairs...", flush=True)
train_rows, validation_rows = pd.sample_pairs(n_families=N_FAMILIES, per_class=PER_CLASS, seed=SEED,
                                              max_per_class=MAX_PER_CLASS)
print(f"  train {len(train_rows):,} pairs, validation {len(validation_rows):,} pairs", flush=True)

# --- 2. embeddings for the genes involved --------------------------------
print("loading embeddings...", flush=True)
vectors, row_of_gene = pd.load_embeddings(train_rows + validation_rows)
train_rows = pd.keep_rows_with_embeddings(train_rows, row_of_gene)
validation_rows = pd.keep_rows_with_embeddings(validation_rows, row_of_gene)
print(f"  {vectors.shape[0]:,} genes x {vectors.shape[1]} values", flush=True)

# --- 3. features ---------------------------------------------------------
a, b = pd.pair_vectors(train_rows, vectors, row_of_gene)
x_train = pd.simple_features(a, b)
y_train = np.array([r[2] for r in train_rows])

a, b = pd.pair_vectors(validation_rows, vectors, row_of_gene)
x_validation = pd.simple_features(a, b)
y_validation = np.array([r[2] for r in validation_rows])

# put every feature on the same scale, so one big column cannot drown the rest
mean, deviation = x_train.mean(axis=0), x_train.std(axis=0) + 1e-8
x_train = (x_train - mean) / deviation
x_validation = (x_validation - mean) / deviation

print(f"  {x_train.shape[1]} features per pair; "
      f"D is {100*y_train.mean():.1f}% of training pairs", flush=True)

# --- 4. fit --------------------------------------------------------------
print("fitting logistic regression...", flush=True)
model = LogisticRegression(max_iter=1000, class_weight="balanced")   # balanced: do not ignore the rarer class
model.fit(x_train, y_train)

# --- 5. score ------------------------------------------------------------
print()
results = {
    "train": pd.report("logistic regression (train)", y_train, model.predict(x_train)),
    "validation": pd.report("logistic regression (val)", y_validation, model.predict(x_validation)),
}
pd.report("always-S (val)", y_validation, np.zeros_like(y_validation))

print("\nweights (standardised, so comparable):")
for name, weight in zip(["cos L5", "dist L5", "cos L33", "dist L33"], model.coef_[0]):
    print(f"  {name:10s} {weight:+.3f}")

# --- 6. save -------------------------------------------------------------
import os
os.makedirs(os.path.dirname(OUTPUT_FILE), exist_ok=True)
with open(OUTPUT_FILE, "w") as f:
    json.dump({
        "run_tag": RUN_TAG,
        "data": pd.DATA_SOURCES,
        "info": pd.METRIC_INFO,
        "settings": {"n_families": N_FAMILIES, "per_class": PER_CLASS,
                     "max_per_class": MAX_PER_CLASS, "seed": SEED,
                     "layers": pd.LAYERS, "features": ["cos L5", "dist L5", "cos L33", "dist L33"]},
        "n_train_pairs": len(train_rows), "n_validation_pairs": len(validation_rows),
        "n_train_families": pd.count_families(train_rows),
        "n_validation_families": pd.count_families(validation_rows),
        "results": results,
        "weights": dict(zip(["cos L5", "dist L5", "cos L33", "dist L33"],
                            [float(w) for w in model.coef_[0]])),
    }, f, indent=2)

print(f"\nsaved {OUTPUT_FILE}  ({time.time() - start:.0f}s)")
