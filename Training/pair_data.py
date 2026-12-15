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
import hashlib
import random
import sys
import time
from collections import defaultdict

import h5py
import numpy as np

R = "/data2/bfernando/orthofinder_genetree_plants/orthofinder_out/Results_Sep28/WorkingDirectory/OrthoFinder/Results_Oct07"
ORTHOGROUPS_FILE = R + "/Orthogroups/Orthogroups.tsv"
TRAIN_PAIRS = "/data2/bfernando/orthofinder_genetree_plants/orhogroupbasedlabels/train_pairs_82species.tsv.gz"
EMBEDDING_DIR = "/data1/bfernando/embedtree/emb/esmc_600m"
CACHE_DIR = "/data2/bfernando/embedtree/pair_models/embedding_cache"   # keeps repeat runs fast

LAYERS = [5, 33]          # ESM C layers, as in Model A (5 best for trees, 33 best for search)
HELD_OUT_SPECIES = ["Raphanus_sativus", "Thlaspi_arvense",
                    "Lotus_japonicus", "Trifolium_pratense"]   # kept back for testing

# Written into every result file under "data", so a .json records its own inputs.
DATA_SOURCES = {
    "train_pairs": TRAIN_PAIRS,
    "orthofinder_run": R,
    "orthogroups": ORTHOGROUPS_FILE,
    "embeddings": EMBEDDING_DIR,
    "held_out_species": HELD_OUT_SPECIES,
    "pairs_used": "cross-species pairs only; same-species pairs are ~100% D "
                  "(1,781,802 of 1,782,515) and are covered by the rule "
                  "same species -> paralog",
}


def run_tag():
    """A short stamp for output filenames, e.g. Dec15_1245."""
    return time.strftime("%b%d_%H%M")


def count_families(rows):
    """How many distinct orthogroups these pairs came from.

    This matters more than the pair count: overfitting is driven by how many
    INDEPENDENT gene trees the model sees, and one orthogroup gives many pairs.
    """
    return len({row[4] for row in rows})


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

    EVERY family with cross-species pairs is usable. There is no requirement
    that a family hold both an S and a D pair: the two classes do not have to
    come from the same family, they only have to be equal in number overall
    (see balance_classes). Requiring both per family would discard the ~10,300
    families that have cross-species pairs but no cross-species duplication.
    """
    usable = sorted(by_family)
    rng.shuffle(usable)
    if n_families is None:
        return usable
    return usable[:n_families]


def take_pairs(baskets, family, per_class, rng):
    """STEP 3. Take up to `per_class` D pairs and up to `per_class` S pairs
    from ONE family, however many of each it happens to have.

    The cap stops a large family dominating: a 100-gene family has 4,950 pairs
    and a 4-gene family has 6. Each returned row is
    (gene1, gene2, label, distance, family), label 1 = D, 0 = S.
    """
    rows = []
    for basket_name, label in (("D", 1), ("S", 0)):
        pairs = baskets[basket_name]
        if len(pairs) > per_class:
            pairs = rng.sample(pairs, per_class)
        for gene1, gene2, distance in pairs:
            rows.append((gene1, gene2, label, distance, family))
    return rows


def balance_classes(rows, rng, max_per_class=None):
    """STEP 4. Make the two classes equal in number, ACROSS the whole sample.

    D pairs only exist in families that had a cross-species duplication
    (~5,700 of ~16,000), while S pairs come from all of them. So after step 3
    the S pile is much bigger. Here the larger pile is thinned at random, which
    keeps its S pairs spread over all the families.
    """
    d_rows = [r for r in rows if r[2] == 1]
    s_rows = [r for r in rows if r[2] == 0]

    keep = min(len(d_rows), len(s_rows))
    if max_per_class is not None:
        keep = min(keep, max_per_class)

    if len(d_rows) > keep:
        d_rows = rng.sample(d_rows, keep)
    if len(s_rows) > keep:
        s_rows = rng.sample(s_rows, keep)

    balanced = d_rows + s_rows
    rng.shuffle(balanced)
    return balanced


def sample_pairs(n_families=None, per_class=50, seed=0, validation_fraction=0.1,
                 max_per_class=150_000):
    """Put steps 1-4 together and split the families into train / validation.

    The split is by FAMILY, not by pair, so a family's pairs never end up on
    both sides (that would let the model recognise a family it has practised on).
    Balancing happens separately on each side, after the split.

    n_families=None means every family with cross-species pairs (~15,972).
    max_per_class caps each class, to keep the feature table's memory sane:
    one pair costs 4,608 floats, so 150,000 per class is about 5.5 GB.
    """
    rng = random.Random(seed)

    by_family = read_pairs_by_family()
    chosen = choose_families(by_family, n_families, rng)

    n_validation = round(validation_fraction * len(chosen))
    validation_families = chosen[:n_validation]
    train_families = chosen[n_validation:]

    train_rows = []
    for family in train_families:
        train_rows += take_pairs(by_family[family], family, per_class, rng)

    validation_rows = []
    for family in validation_families:
        validation_rows += take_pairs(by_family[family], family, per_class, rng)

    train_rows = balance_classes(train_rows, rng, max_per_class)
    validation_rows = balance_classes(
        validation_rows, rng,
        None if max_per_class is None else round(max_per_class * validation_fraction))
    return train_rows, validation_rows


# ---------------------------------------------------------------------------
# 2. load embeddings for just the genes we sampled
# ---------------------------------------------------------------------------
def load_embeddings(rows, layers=LAYERS, use_cache=True):
    """Read the ESM C vectors for every gene appearing in `rows`.

    Returns (vectors, row_of_gene): vectors is (n_genes, len(layers) * 1152)
    float32, and row_of_gene maps a gene name to its row in it.

    SLOW: the .h5 files are chunked as (1, 36, 1152) and lzf-compressed, so
    HDF5 has to read and unpack all 36 layers for a protein even though we
    want 2. That is ~81 KB per gene instead of 4.6 KB, and it cannot be
    avoided by asking for fewer layers. The first run over ~82,000 genes
    takes about 13 minutes.

    So the result is CACHED. The cache key is the exact set of genes plus the
    layers, so a repeat run with the same settings loads in seconds. Delete
    the files in CACHE_DIR to force a fresh read.
    """
    all_species = read_species_list()
    species_of = make_species_lookup(all_species)

    wanted = set()
    for gene1, gene2, *_ in rows:
        wanted.update((gene1, gene2))

    # --- cache lookup ----------------------------------------------------
    gene_list = sorted(wanted)
    key_text = f"layers={layers}|genes={len(gene_list)}|" + "|".join(gene_list)
    key = hashlib.sha1(key_text.encode()).hexdigest()[:16]
    cache_file = os.path.join(CACHE_DIR, f"embeddings_{key}.npz")

    if use_cache and os.path.exists(cache_file):
        print(f"  cache hit: {cache_file}", flush=True)
        stored = np.load(cache_file, allow_pickle=False)
        cached_vectors = stored["vectors"].astype(np.float32)
        cached_genes = list(stored["genes"])
        return cached_vectors, {gene: i for i, gene in enumerate(cached_genes)}

    genes_by_species = defaultdict(list)
    for gene in wanted:
        genes_by_species[species_of(gene)].append(gene)

    vectors = np.zeros((len(wanted), len(layers) * 1152), dtype=np.float32)
    row_of_gene = {}
    next_row = 0

    total_species = len(genes_by_species)
    started = time.time()

    for number, species in enumerate(sorted(genes_by_species), start=1):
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

        elapsed = time.time() - started
        per_species = elapsed / number
        print(f"  [{number:2d}/{total_species}] {species:32s} {len(indices):6,} genes"
              f"   {elapsed/60:5.1f} min used, ~{per_species*(total_species-number)/60:4.1f} min left",
              flush=True)

    vectors = vectors[:next_row]

    # --- save the cache --------------------------------------------------
    # float16 is what the .h5 holds anyway, so this loses no precision and
    # halves the file.
    if use_cache:
        os.makedirs(CACHE_DIR, exist_ok=True)
        genes_in_order = sorted(row_of_gene, key=lambda g: row_of_gene[g])
        np.savez(cache_file, vectors=vectors.astype(np.float16),
                 genes=np.array(genes_in_order))
        size_mb = os.path.getsize(cache_file) / 1048576
        print(f"  cached to {cache_file} ({size_mb:.0f} MB)", flush=True)

    return vectors, row_of_gene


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
class _Tee:
    """Send print() to the screen AND to a file at the same time."""

    def __init__(self, path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        self.file = open(path, "w")
        self.screen = sys.stdout

    def write(self, text):
        self.screen.write(text)
        self.file.write(text)

    def flush(self):
        self.screen.flush()
        self.file.flush()


def start_log(path):
    """Keep a copy of everything printed from here on, in `path`.

    Call it once, near the top of a script, so the log lands next to the
    results instead of wherever the shell happened to redirect it.
    """
    sys.stdout = _Tee(path)
    print(f"log: {path}", flush=True)


def report(name, y_true, y_predicted):
    """Balanced accuracy and the two recalls. Plain accuracy is misleading
    here, so it is shown only alongside the always-S baseline.
    """
    y_true = np.asarray(y_true)
    y_predicted = np.asarray(y_predicted)
    is_d = y_true == 1

    # the four boxes every score is computed from
    d_called_d = int(((y_true == 1) & (y_predicted == 1)).sum())   # paralogs found
    d_called_s = int(((y_true == 1) & (y_predicted == 0)).sum())   # paralogs missed
    s_called_d = int(((y_true == 0) & (y_predicted == 1)).sum())   # orthologs wrongly flagged
    s_called_s = int(((y_true == 0) & (y_predicted == 0)).sum())   # orthologs kept
    n_d = d_called_d + d_called_s
    n_s = s_called_d + s_called_s

    recall_d = float((y_predicted[is_d] == 1).mean()) if is_d.any() else float("nan")
    recall_s = float((y_predicted[~is_d] == 0).mean()) if (~is_d).any() else float("nan")
    balanced = 0.5 * (recall_d + recall_s)
    accuracy = float((y_predicted == y_true).mean())

    print(f"{name:28s} balanced={balanced*100:5.1f}%  recall D={recall_d*100:5.1f}%  "
          f"recall S={recall_s*100:5.1f}%  accuracy={accuracy*100:5.1f}%")

    return {
        "balanced_accuracy": balanced,
        "recall_D": recall_d,
        "recall_S": recall_s,
        "accuracy": accuracy,
        # raw counts, so the scores above can be re-derived from the file alone
        "counts": {
            "paralogs_D": n_d,
            "orthologs_S": n_s,
            "D_called_D": d_called_d,
            "D_called_S": d_called_s,
            "S_called_D": s_called_d,
            "S_called_S": s_called_s,
            "total": n_d + n_s,
        },
    }


# Written into every result file under "info", so a .json explains itself.
METRIC_INFO = {
    "task": "for a pair of genes: D = paralogs (their last common ancestor in the "
            "gene tree is a duplication), S = orthologs (it is a speciation)",
    "counts": {
        "paralogs_D": "how many pairs were really D",
        "orthologs_S": "how many pairs were really S",
        "D_called_D": "really D, predicted D  (paralogs found)",
        "D_called_S": "really D, predicted S  (paralogs missed)",
        "S_called_D": "really S, predicted D  (orthologs wrongly flagged)",
        "S_called_S": "really S, predicted S  (orthologs kept)",
    },
    "formulas": {
        "recall_D": "D_called_D / paralogs_D",
        "recall_S": "S_called_S / orthologs_S",
        "balanced_accuracy": "(recall_D + recall_S) / 2 -- each CLASS counts equally",
        "accuracy": "(D_called_D + S_called_S) / total -- each PAIR counts equally",
    },
    "how_to_read": {
        "headline": "balanced_accuracy on VALIDATION. Ignore the train block: the "
                    "model has already seen those pairs.",
        "floor": "0.50 = no better than chance. A model answering S every time scores "
                 "0.50 balanced however high its accuracy looks.",
        "why_not_accuracy": "the classes are uneven, so accuracy flatters a model that "
                            "just favours the bigger class. Among real cross-species "
                            "pairs only 11.9% are D, where always-S gets 88% accuracy "
                            "and 50% balanced.",
        "overfitting": "compare train with validation. A large gap means the model is "
                       "memorising rather than learning.",
        "reference": "the best single cut-off on the TRUE tree distance reaches only "
                     "0.673 balanced, and that reads the answer off the tree being "
                     "predicted (measured 14 Dec 2026).",
    },
}
