"""
Turn labelled gene PAIRS into gene TRIPLETS for contrastive training.

A pair on its own says "these two are orthologs" or "these two are paralogs".
A model that places genes in a space cannot learn from that directly: it needs
to be told, for one gene, which of two other genes should end up NEARER.

So each output row is three genes:

    anchor   the gene we are standing on
    near     the gene that should end up close to it
    far      the gene that should end up further away

Two kinds of row:

    SD   near is an ortholog (S) of the anchor, far is a paralog (D) of it.
         Both are in the same family. This is the ordering we want to teach:
         the ortholog in another plant beats the duplicate in your own genome.

    FAM  near is any gene from the anchor's family, far is a gene from a
         DIFFERENT family. This keeps families together, so the model cannot
         satisfy the SD rows by simply scattering everything apart.

Input :  orhogroupbasedlabels/train_pairs_82species.tsv.gz   (made by make_training_pairs.py)
Output:  orhogroupbasedlabels/3pair_lables/triplets_82species.tsv.gz

Nothing here is ML. It only rearranges a table.
"""

import gzip
import random
from collections import defaultdict

LABELS = "/data2/bfernando/orthofinder_genetree_plants/orhogroupbasedlabels/train_pairs_82species.tsv.gz"
ORTHOGROUPS = ("/data2/bfernando/orthofinder_genetree_plants/orthofinder_out/Results_Sep28"
               "/WorkingDirectory/OrthoFinder/Results_Oct07/Orthogroups/Orthogroups.tsv")
OUT_DIR = "/data2/bfernando/orthofinder_genetree_plants/orhogroupbasedlabels/3pair_lables"
OUT_FILE = OUT_DIR + "/triplets_82species.tsv.gz"

# How many rows one gene is allowed to produce. Without a cap a single
# 100-gene family would swamp the file.
MAX_SD_PER_GENE = 4
MAX_FAM_PER_GENE = 2

SEED = 0


def species_names():
    """The 86 species, taken from the header of Orthogroups.tsv."""
    with open(ORTHOGROUPS) as f:
        header = f.readline().rstrip("\n").split("\t")
    return header[1:]          # column 0 is "Orthogroup"


def species_of(gene, names):
    """Gene IDs start with the species name, e.g. Chara_braunii_GBG89837.1."""
    for name in names:
        if gene.startswith(name + "_"):
            return name
    return "?"


def families(path):
    """
    Read the pair file and hand back one family at a time.

    The file is grouped by family already, so we only ever hold one family
    in memory: at most 100 genes and 4950 pairs.
    """
    with gzip.open(path, "rt") as f:
        f.readline()                       # drop the header
        current = None
        rows = []
        for line in f:
            family, gene1, gene2, _node, label, _dist = line.rstrip("\n").split("\t")
            if family != current:
                if current is not None:
                    yield current, rows
                current = family
                rows = []
            rows.append((gene1, gene2, label))
        if current is not None:
            yield current, rows


def partners(rows):
    """
    For every gene in the family: who are its orthologs, who are its paralogs.

    A pair is symmetric, so each row is recorded from both sides.
    """
    orthologs = defaultdict(list)
    paralogs = defaultdict(list)
    for gene1, gene2, label in rows:
        side = paralogs if label == "D" else orthologs
        side[gene1].append(gene2)
        side[gene2].append(gene1)
    return orthologs, paralogs


def main():
    rng = random.Random(SEED)
    names = species_names()
    print("species in the run:", len(names))

    # First pass: one gene per family, to draw "different family" genes from.
    outsiders = []
    for family, rows in families(LABELS):
        outsiders.append((family, rows[0][0]))
    print("families:", len(outsiders))

    # Second pass: write the triplets.
    n_sd = 0
    n_fam = 0
    with gzip.open(OUT_FILE, "wt") as out:
        out.write("anchor\tnear\tfar\tkind\tfamily\tfar_species_same\n")

        for family, rows in families(LABELS):
            orthologs, paralogs = partners(rows)
            members = sorted(orthologs.keys() | paralogs.keys())

            for anchor in members:
                anchor_species = species_of(anchor, names)

                # SD rows: needs both an ortholog and a paralog.
                near_pool = orthologs.get(anchor, [])
                far_pool = paralogs.get(anchor, [])
                for _ in range(min(MAX_SD_PER_GENE, len(near_pool), len(far_pool))):
                    near = rng.choice(near_pool)
                    far = rng.choice(far_pool)
                    same = "yes" if species_of(far, names) == anchor_species else "no"
                    out.write(f"{anchor}\t{near}\t{far}\tSD\t{family}\t{same}\n")
                    n_sd += 1

                # FAM rows: any family member near, any outside gene far.
                family_pool = near_pool + far_pool
                if not family_pool:
                    continue
                for _ in range(MAX_FAM_PER_GENE):
                    other_family, far = rng.choice(outsiders)
                    if other_family == family:
                        continue
                    near = rng.choice(family_pool)
                    same = "yes" if species_of(far, names) == anchor_species else "no"
                    out.write(f"{anchor}\t{near}\t{far}\tFAM\t{family}\t{same}\n")
                    n_fam += 1

    print("SD  rows:", n_sd)
    print("FAM rows:", n_fam)
    print("total   :", n_sd + n_fam)
    print("written to", OUT_FILE)


if __name__ == "__main__":
    main()
