"""
MODEL: a linear head on the full pair features, with TWO outputs.

Input per pair : |a - b| and a * b side by side, for layers 5 and 33
                 (4,608 numbers; symmetric, so swapping the genes changes nothing)
Output 1       : is this pair a paralog?   -> one number, squashed to 0..1 (logistic)
Output 2       : tree distance             -> one number (linear)

One shared head feeds both, so learning the distance also shapes what the
S/D output sees. 

Linear, no hidden layer: the October runs found a linear
head beat a 512-hidden MLP on the earlier task.

CPU only by default; seabiscuit's GPU is shared.

Run:
    python Training/train_pair_head.py
"""
import json
import os
import time

import numpy as np
import torch
import torch.nn as nn

import pair_data as pd

OUTPUT_DIR = "/data2/bfernando/orthofinder_genetree_plants/Results/Linear"
RUN_TAG = pd.run_tag()   # e.g. Dec15_1245; keeps runs from overwriting each other

N_FAMILIES = None        # None = every family with cross-species pairs (~15,972)
PER_CLASS = 50           # at most this many D pairs and S pairs per family
MAX_PER_CLASS = 150_000  # cap on each class, to keep memory sane
STEPS = 2000             # how many times the weights get updated (must be a whole number)
BATCH = 1024             # how many pairs are looked at per update
LEARNING_RATE = 1e-3
WEIGHT_DECAY = 1e-4      # mild pressure against memorising
DISTANCE_WEIGHT = 0.3    # how much the distance output counts in the loss
SEED = 0                 # pairs and split: keep at 0 so runs are comparable
TRAIN_SEED = 0           # starting weights: change for repeat runs

pd.start_log(f"{OUTPUT_DIR}/{RUN_TAG}_pair_head.log")
torch.manual_seed(TRAIN_SEED)
torch.set_num_threads(int(pd.MAX_THREADS))
start = time.time()


# --- 1. data -------------------------------------------------------------
print("sampling pairs...", flush=True)
train_rows, validation_rows = pd.sample_pairs(n_families=N_FAMILIES, per_class=PER_CLASS, seed=SEED,
                                              max_per_class=MAX_PER_CLASS)
print(f"  train {len(train_rows):,} pairs, validation {len(validation_rows):,} pairs", flush=True)

print("loading embeddings...", flush=True)
vectors, row_of_gene = pd.load_embeddings(train_rows + validation_rows)
train_rows = pd.keep_rows_with_embeddings(train_rows, row_of_gene)
validation_rows = pd.keep_rows_with_embeddings(validation_rows, row_of_gene)
print(f"  {vectors.shape[0]:,} genes x {vectors.shape[1]} values", flush=True)


def build(rows):
    a, b = pd.pair_vectors(rows, vectors, row_of_gene)
    x = pd.symmetric_features(a, b)
    y_label = np.array([r[2] for r in rows], dtype=np.float32)      # 1 = D
    y_distance = np.array([r[3] for r in rows], dtype=np.float32)
    return x, y_label, y_distance


x_train, y_train, d_train = build(train_rows)
x_validation, y_validation, d_validation = build(validation_rows)

# same scaling as the baseline: fitted on TRAINING pairs only
mean, deviation = x_train.mean(axis=0), x_train.std(axis=0) + 1e-8
x_train = (x_train - mean) / deviation
x_validation = (x_validation - mean) / deviation
print(f"  {x_train.shape[1]} features per pair; D is {100*y_train.mean():.1f}% of training pairs", flush=True)

x_train_t = torch.from_numpy(x_train.astype(np.float32))
y_train_t = torch.from_numpy(y_train)
d_train_t = torch.from_numpy(d_train)
x_validation_t = torch.from_numpy(x_validation.astype(np.float32))


# --- 2. the head ---------------------------------------------------------
# one linear layer -> 2 numbers: [0] = paralog score, [1] = predicted distance
head = nn.Linear(x_train.shape[1], 2)

# D is rarer than S, so weight the D examples up by however many times rarer
positive_weight = torch.tensor([(1 - y_train.mean()) / max(y_train.mean(), 1e-6)])
label_loss_fn = nn.BCEWithLogitsLoss(pos_weight=positive_weight)
distance_loss_fn = nn.MSELoss()
optimiser = torch.optim.Adam(head.parameters(), lr=LEARNING_RATE,
                             weight_decay=WEIGHT_DECAY)
print(f"  weighting D examples x{positive_weight.item():.2f} in the loss", flush=True)


def predictions(x_tensor):
    head.eval()
    with torch.no_grad():
        out = head(x_tensor)
    head.train()
    return (out[:, 0] > 0).numpy().astype(int), out[:, 1].numpy()


# --- 3. train ------------------------------------------------------------
print("training...", flush=True)
generator = np.random.default_rng(TRAIN_SEED)
curve = []

# EARLY STOPPING. Validation can peak early and then fall while the training
# loss keeps dropping: that is the model starting to memorise. So keep a copy
# of the best weights seen, and finish with those rather than the last ones.
import copy
best = {"step": 0, "val_balanced": -1.0, "weights": None}

for step in range(1, STEPS + 1):
    batch = generator.integers(0, len(x_train_t), size=BATCH)
    out = head(x_train_t[batch])
    loss_label = label_loss_fn(out[:, 0], y_train_t[batch])
    loss_distance = distance_loss_fn(out[:, 1], d_train_t[batch])
    loss = loss_label + DISTANCE_WEIGHT * loss_distance

    optimiser.zero_grad()
    loss.backward()
    optimiser.step()

    if step % 100 == 0 or step == STEPS:          # check often, so early stopping is useful
        predicted_label, predicted_distance = predictions(x_validation_t)
        is_d = y_validation == 1
        balanced = 0.5 * ((predicted_label[is_d] == 1).mean() + (predicted_label[~is_d] == 0).mean())
        error = float(np.abs(predicted_distance - d_validation).mean())
        curve.append({"step": step, "loss": loss.item(), "val_balanced": float(balanced),
                      "val_distance_error": error})
        marker = ""
        if balanced > best["val_balanced"]:
            best = {"step": step, "val_balanced": float(balanced),
                    "weights": copy.deepcopy(head.state_dict())}
            marker = "  <- best so far"
        print(f"  step {step:5d}  loss {loss.item():6.3f}  "
              f"val balanced {balanced*100:5.1f}%  val distance error {error:.3f}{marker}",
              flush=True)

# go back to the best weights before scoring and saving
if best["weights"] is not None:
    head.load_state_dict(best["weights"])
    print(f"\nkeeping the weights from step {best['step']} "
          f"(validation balanced {best['val_balanced']*100:.1f}%), not step {STEPS}", flush=True)


# --- 4. score ------------------------------------------------------------
print()
predicted_train, _ = predictions(x_train_t)
predicted_validation, predicted_distance = predictions(x_validation_t)
results = {
    "train": pd.report("linear head (train)", y_train, predicted_train),
    "validation": pd.report("linear head (val)", y_validation, predicted_validation),
}
pd.report("always-S (val)", y_validation, np.zeros_like(y_validation))
results["validation"]["distance_mean_absolute_error"] = float(
    np.abs(predicted_distance - d_validation).mean())
print(f"\ndistance: mean absolute error {results['validation']['distance_mean_absolute_error']:.3f} "
      f"(validation spread, std = {d_validation.std():.3f})")

# how it does by family size, since labels get noisier in big families
sizes = {}
for row, predicted in zip(validation_rows, predicted_validation):
    sizes.setdefault(row[4], []).append((row[2], predicted))
print("\nby family (validation):")
print(f"  families {len(sizes)}, pairs {len(validation_rows)}")


# --- 5. save -------------------------------------------------------------
os.makedirs(OUTPUT_DIR, exist_ok=True)
torch.save({"state_dict": head.state_dict(), "mean": mean, "deviation": deviation},
           f"{OUTPUT_DIR}/{RUN_TAG}_pair_head.pt")
with open(f"{OUTPUT_DIR}/{RUN_TAG}_pair_head.json", "w") as f:
    json.dump({
        "run_tag": RUN_TAG,
        "data": pd.DATA_SOURCES,
        "info": pd.METRIC_INFO,
        "settings": {"n_families": N_FAMILIES, "per_class": PER_CLASS,
                     "max_per_class": MAX_PER_CLASS, "steps": STEPS,
                     "weight_decay": WEIGHT_DECAY,
                     "batch": BATCH, "learning_rate": LEARNING_RATE,
                     "distance_weight": DISTANCE_WEIGHT, "layers": pd.LAYERS,
                     "seed": SEED, "train_seed": TRAIN_SEED,
                     "in_features": int(x_train.shape[1])},
        "n_train_pairs": len(train_rows), "n_validation_pairs": len(validation_rows),
        "n_train_families": pd.count_families(train_rows),
        "n_validation_families": pd.count_families(validation_rows),
        "best_step": best["step"], "best_val_balanced": best["val_balanced"],
        "results": results, "curve": curve,
    }, f, indent=2)

print(f"\nsaved {OUTPUT_DIR}/{RUN_TAG}_pair_head.pt and .json  ({time.time() - start:.0f}s)")
