"""
Make the TRAINING pair labels: remove every pair that has a gene from one of
the 4 held-out species.

Rule:
  - keep a pair only if BOTH genes are from the 82 training species
  - a family whose training genes drop below 4 is removed entirely
    (it falls out of the 4-100 band)

Input : all_pairs_4to100.tsv.gz   (made by labels_all_families.py)
Output: train_pairs_82species.tsv.gz   same columns, fewer rows
        dropped_families.csv          families removed entirely

Run:
    python make_training_pairs.py
"""
import gzip

FOLDER = "/data2/bfernando/orthofinder_genetree_plants/orhogroupbasedlabels"
R = "/data2/bfernando/orthofinder_genetree_plants/orthofinder_out/Results_Sep28/WorkingDirectory/OrthoFinder/Results_Oct07"
ORTHOGROUPS_FILE = R + "/Orthogroups/Orthogroups.tsv"            # its header lists the 86 species of the run
INPUT_FILE = FOLDER + "/all_pairs_4to100.tsv.gz"
TRAIN_FILE = FOLDER + "/train_pairs_82species.tsv.gz"
DROPPED_FILE = FOLDER + "/dropped_families.csv"

HELD_OUT = {"Raphanus_sativus", "Thlaspi_arvense", "Lotus_japonicus", "Trifolium_pratense"}


# --- Step 1: list the 86 species and a way to get a gene's species --------
# Gene IDs start with the species name: "Lotus_japonicus_Ljap.Gifu.HPI3..."
with open(ORTHOGROUPS_FILE) as f:
    all_species = f.readline().rstrip("\r\n").split("\t")[1:]   # header: Orthogroup, then one column per species
assert len(all_species) == 86, len(all_species)
assert HELD_OUT <= set(all_species)

species_of_gene = {}                     # remembered so each gene is looked up once

def species_of(gene):
    if gene not in species_of_gene:
        matches = [s for s in all_species if gene.startswith(s + "_")]
        species_of_gene[gene] = max(matches, key=len)   # longest name wins, just in case
    return species_of_gene[gene]


# --- Step 2: handle one family at a time ----------------------------------
# All rows of a family sit next to each other in the input file.
counts = {"families_in": 0, "families_kept": 0, "pairs_in": 0, "pairs_kept": 0, "S": 0, "D": 0}
dropped = []

def finish_family(family, rows, out):
    genes_before = set()
    for row in rows:
        genes_before.update([row[1], row[2]])
    genes_after = {g for g in genes_before if species_of(g) not in HELD_OUT}

    counts["families_in"] += 1
    counts["pairs_in"] += len(rows)
    if len(genes_after) < 4:                      # too small after removal: drop it
        dropped.append((family, len(genes_before), len(genes_after)))
        return

    counts["families_kept"] += 1
    for row in rows:
        if row[1] in genes_after and row[2] in genes_after:   # BOTH genes are training species
            out.write("\t".join(row) + "\n")
            counts["pairs_kept"] += 1
            counts[row[4]] += 1


with gzip.open(INPUT_FILE, "rt") as f, gzip.open(TRAIN_FILE, "wt") as out:
    header = f.readline()
    out.write(header)

    current_family, rows = None, []
    for line in f:
        row = line.rstrip("\n").split("\t")       # family, gene1, gene2, meet_node, label, distance
        if row[0] != current_family:
            if current_family is not None:
                finish_family(current_family, rows, out)
            current_family, rows = row[0], []
        rows.append(row)
    finish_family(current_family, rows, out)      # the last family


# --- Step 3: write the dropped families and a summary ---------------------
with open(DROPPED_FILE, "w") as f:
    f.write("family,genes_before,genes_after_removing_4_species\n")
    for family, before, after in dropped:
        f.write(f"{family},{before},{after}\n")

for key, value in counts.items():
    print(f"{key}\t{value}")
print(f"families_dropped\t{len(dropped)}")
print(f"pairs_removed\t{counts['pairs_in'] - counts['pairs_kept']}")
