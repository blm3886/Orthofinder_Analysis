"""
Shared data loading for the pair models.

Both training scripts need the same three things, so they live here:
  1. sample_pairs()      - pick a manageable, balanced set of gene pairs
  2. load_embeddings()   - read the ESM C vectors for just those genes
  3. make_features()     - turn a pair of vectors into features

Only BETWEEN-species pairs are used. 
Same-species pairs are ~100% D (1,781,802 of 1,782,515), so they are handled by the rule
"same species -> paralog" and are not a learning problem.

"""
import os

MAX_THREADS = "16"                        # seabiscuit is shared: never take all 64 cores, so cap on cores used
for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_var, MAX_THREADS)

import gzip
import random
from collections import defaultdict

import h5py
import numpy as np

R = "/data2/bfernando/orthofinder_genetree_plants/orthofinder_out/Results_Sep28/WorkingDirectory/OrthoFinder/Results_Oct07"
ORTHOGROUPS_FILE = R + "/Orthogroups/Orthogroups.tsv"
TRAIN_PAIRS = "/data2/bfernando/orthofinder_genetree_plants/orhogroupbasedlabels/train_pairs_82species.tsv.gz"
EMBEDDING_DIR = "/data1/bfernando/embedtree/emb/esmc_600m"

LAYERS = [5, 33]          # ESM C layers, as in Model A (5 best for trees, 33 best for search)


# ---------------------------------------------------------------------------
# species of a gene
# ---------------------------------------------------------------------------
# Gene IDs in the label file start with the species name:
#   "Chenopodium_quinoa_XP_021769497.1"  ->  species "Chenopodium_quinoa"
# The .h5 files store the id WITHOUT that prefix: "XP_021769497.1".

def read_species_list():
    with open(ORTHOGROUPS_FILE) as f:
        return f.readline().rstrip("\r\n").split("\t")[1:]      # header: Orthogroup, then the species


def make_species_lookup(all_species):
    cache = {}

    def species_of(gene):
        if gene not in cache:
            matches = [s for s in all_species if gene.startswith(s + "_")]
            cache[gene] = max(matches, key=len)                 # longest match wins
        return cache[gene]

    return species_of


# ---------------------------------------------------------------------------
# 1. sample pairs
# ---------------------------------------------------------------------------
def read_pairs_by_family():
    """STEP 1. Read the label file and sort the pairs into two baskets per family.

    Result looks like:
        {"OG0023983": {"S": [(gene1, gene2, distance), ...],
                       "D": [(gene1, gene2, distance), ...]}, ...}

    Same-species pairs are skipped: they are ~100% D, so there is nothing to learn.
    """
    all_species = read_species_list()
    species_of = make_species_lookup(all_species)

    by_family = {}
    with gzip.open(TRAIN_PAIRS, "rt") as f:
        f.readline()                                     # skip the header line
        for line in f:
            family, gene1, gene2, node, label, distance = line.rstrip("\n").split("\t")

            if species_of(gene1) == species_of(gene2):
                continue                                 # same species: skip

            if family not in by_family:
                by_family[family] = {"S": [], "D": []}
            by_family[family][label].append((gene1, gene2, float(distance)))

    return by_family


def choose_families(by_family, n_families, rng):
    """STEP 2. Pick which families to use.

    A family is only usable if it has BOTH S and D pairs, otherwise it cannot
    be balanced. Then shuffle and take the first n_families.
    """
    usable = []
    for family in sorted(by_family):
        baskets = by_family[family]
        if len(baskets["S"]) > 0 and len(baskets["D"]) > 0:
            usable.append(family)

    rng.shuffle(usable)
    return usable[:n_families]


def take_balanced_pairs(baskets, family, per_class, rng):
    """STEP 3. Take up to `per_class` pairs from each basket of ONE family.

    Equal numbers of D and S, so no family and no class can dominate.
    Each returned row is (gene1, gene2, label, distance, family),
    where label is 1 for D (paralog) and 0 for S (ortholog).
    """
    rows = []
    for basket_name in ["D", "S"]:
        pairs = baskets[basket_name]
        if len(pairs) > per_class:
            pairs = rng.sample(pairs, per_class)

        if basket_name == "D":
            label = 1
        else:
            label = 0

        for gene1, gene2, distance in pairs:
            rows.append((gene1, gene2, label, distance, family))
    return rows


def sample_pairs(n_families=3000, per_class=20, seed=0, validation_fraction=0.1):
    """Put steps 1-3 together and split the families into train / validation.

    The split is by FAMILY, not by pair, so a family's pairs never end up on
    both sides (that would let the model recognise a family it has practised on).
    """
    rng = random.Random(seed)

    by_family = read_pairs_by_family()
    chosen = choose_families(by_family, n_families, rng)

    n_validation = round(validation_fraction * len(chosen))
    validation_families = chosen[:n_validation]
    train_families = chosen[n_validation:]

    train_rows = []
    for family in train_families:
        train_rows += take_balanced_pairs(by_family[family], family, per_class, rng)

    validation_rows = []
    for family in validation_families:
        validation_rows += take_balanced_pairs(by_family[family], family, per_class, rng)

    rng.shuffle(train_rows)
    rng.shuffle(validation_rows)
    return train_rows, validation_rows


# ---------------------------------------------------------------------------
# 2. load embeddings for just the genes we sampled
# ---------------------------------------------------------------------------
def load_embeddings(rows, layers=LAYERS):
    """Read the ESM C vectors for every gene appearing in `rows`.

    Returns (vectors, row_of_gene): vectors is (n_genes, len(layers) * 1152)
    float32, and row_of_gene maps a gene name to its row in it.
    """
    all_species = read_species_list()
    species_of = make_species_lookup(all_species)

    wanted = set()
    for gene1, gene2, *_ in rows:
        wanted.update((gene1, gene2))

    genes_by_species = defaultdict(list)
    for gene in wanted:
        genes_by_species[species_of(gene)].append(gene)

    vectors = np.zeros((len(wanted), len(layers) * 1152), dtype=np.float32)
    row_of_gene = {}
    next_row = 0

    for species in sorted(genes_by_species):
        genes = genes_by_species[species]
        with h5py.File(f"{EMBEDDING_DIR}/{species}.h5", "r") as h5:
            stored_ids = [i.decode() if isinstance(i, bytes) else i for i in h5["protein_id"][:]]
            index_of_id = {name: i for i, name in enumerate(stored_ids)}

            # strip the species prefix to match how the .h5 stores the id
            prefix = len(species) + 1
            found = [(g, index_of_id[g[prefix:]]) for g in genes if g[prefix:] in index_of_id]
            missing = len(genes) - len(found)
            if missing:
                print(f"  warning: {missing} genes of {species} not in its .h5", flush=True)

            found.sort(key=lambda pair: pair[1])                # h5py needs increasing indices
            indices = [i for _g, i in found]
            block = h5["pooled"][indices, :, :][:, layers, :]    # (n_found, n_layers, 1152)

        block = block.reshape(len(indices), -1).astype(np.float32)
        vectors[next_row:next_row + len(indices)] = block
        for offset, (gene, _i) in enumerate(found):
            row_of_gene[gene] = next_row + offset
        next_row += len(indices)

    return vectors[:next_row], row_of_gene


def keep_rows_with_embeddings(rows, row_of_gene):
    """Drop any pair whose genes have no embedding (should be none, but check)."""
    return [r for r in rows if r[0] in row_of_gene and r[1] in row_of_gene]


# ---------------------------------------------------------------------------
# 3. features
# ---------------------------------------------------------------------------
def pair_vectors(rows, vectors, row_of_gene):
    """The two embedding matrices, lined up with `rows`."""
    i1 = np.fromiter((row_of_gene[r[0]] for r in rows), dtype=np.int64, count=len(rows))
    i2 = np.fromiter((row_of_gene[r[1]] for r in rows), dtype=np.int64, count=len(rows))
    return vectors[i1], vectors[i2]


def simple_features(a, b, n_layers=len(LAYERS)):
    """A handful of plain numbers per pair, for the logistic-regression baseline:
    cosine similarity and euclidean distance, per layer. 
    
    Symmetric by construction, so the order of the two genes does not matter.
    Two numbers per layer, so 4 in total for layers 5 and 33.
    For a = [1, 2, 3] and b = [1, 2, 5] the result is [0.976, 2.0].
    """
    width = a.shape[1] // n_layers              # 2304 // 2 = 1152, one layer's width
    columns = []

    for layer in range(n_layers):
        # the columns belonging to this layer: 0:1152, then 1152:2304
        first = layer * width
        last = first + width
        x = a[:, first:last]                    # gene1, this layer only
        y = b[:, first:last]                    # gene2, this layer only

        # cosine similarity = (x . y) / (length of x * length of y)
        dot_product = (x * y).sum(axis=1)       # multiply position by position, then add up
        length_x = np.linalg.norm(x, axis=1)
        length_y = np.linalg.norm(y, axis=1)
        cosine = dot_product / (length_x * length_y + 1e-8)   # 1e-8 avoids dividing by zero

        # euclidean distance = length of (x - y)
        euclidean = np.linalg.norm(x - y, axis=1)

        columns.append(cosine)
        columns.append(euclidean)

    # columns is now a list of 4 lists, one number per pair in each.
    # column_stack turns it into a table: one row per pair, 4 columns.
    return np.column_stack(columns)


def symmetric_features(a, b):
    """Full-width features for the linear head: |a - b| and a * b side by side.
    Both are unchanged if you swap a and b, which a pair needs.
        Two info kept : 
        1) |a − b| = [0, 0, 2]     where the two genes differ, and by how much
        2) a × b   = [1, 4, 15]    where they are both strong (or both weak)
        returned as Stuck together: [0, 0, 2, 1, 4, 15].
    """
    return np.concatenate([np.abs(a - b), a * b], axis=1)


# ---------------------------------------------------------------------------
# scoring
# ---------------------------------------------------------------------------
def report(name, y_true, y_predicted):
    """Balanced accuracy and the two recalls. Plain accuracy is misleading
    here, so it is shown only alongside the always-S baseline.
    """
    y_true = np.asarray(y_true)
    y_predicted = np.asarray(y_predicted)
    is_d = y_true == 1
    recall_d = float((y_predicted[is_d] == 1).mean()) if is_d.any() else float("nan")
    recall_s = float((y_predicted[~is_d] == 0).mean()) if (~is_d).any() else float("nan")
    balanced = 0.5 * (recall_d + recall_s)
    accuracy = float((y_predicted == y_true).mean())
    print(f"{name:28s} balanced={balanced*100:5.1f}%  recall D={recall_d*100:5.1f}%  "
          f"recall S={recall_s*100:5.1f}%  accuracy={accuracy*100:5.1f}%")
    return {"balanced_accuracy": balanced, "recall_D": recall_d,
            "recall_S": recall_s, "accuracy": accuracy}
