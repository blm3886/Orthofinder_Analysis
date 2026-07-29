import argparse
import json
import re
import subprocess
from collections import Counter
from pathlib import Path
import sqlite3
from ete3 import NCBITaxa


HERE = Path(__file__).resolve().parent
VERIFY = HERE.parent

BINS_JSON = HERE / "species_in_each_bin.json"
OUT_JSON = HERE / "species_in_each_bin_annotated.json"
OUT_SUMMARY = HERE / "bin_clade_summary.tsv"
SPECIES_TSV = HERE / "qfo_species_taxonomy.tsv"

#Tlocal copy of NCBI Taxonomy database for the 81 taxid from the QfO dataset
TAXA_DB = VERIFY / "taxa.sqlite" 

# the levels you can group by, coarse to fine
LEVELS = ["superregnum", "clade", "phylum", "class"]

def taxids_in_bins(labels, path=BINS_JSON, db=TAXA_DB):
    """Give back, per orthogroup, the taxonomy of every species in it.

    labels is one bin name ("21-50"). which is the bin names are the
    top level keys of species_in_each_bin.json.

    What comes back:
        {"OG0008436": {"bin": "21-50",
                       "leaves": 21,
                       "n_species": 6,
                       "species": {"9606": {annotation from lookup_taxid}, ...}},
         ...}
    """
    if isinstance(labels, str):
        labels = [labels]

    bins = json.loads(Path(path).read_text())

    # the same species turns up in thousands of orthogroups, so ask the DB once
    # per taxid and hand out the answer from here after that
    seen = {}

    trees = {}
    for label in labels:
        if label not in bins:
            raise KeyError(f"no bin named {label!r}. have: {list(bins)}")
        for key, tree in bins[label].items():
            if key == "n_trees":
                continue

            species = {}
            for taxid in tree["species"]:
                if taxid not in seen:
                    seen[taxid] = lookup_taxid(taxid, db)
                species[taxid] = seen[taxid]

            trees[key] = {
                "bin": label,
                "leaves": tree["leaves"],
                "n_species": tree["n_species"],
                "species": species,
            }

    return trees


def lookup_taxid(taxid, db=TAXA_DB):
    """Returns Everything the local NCBI taxonomy DB knows about one taxid.

    Give back a dict, or None if the DB has never heard of this taxid. 
    """
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    taxid = int(taxid)

    columns = "select * from species where taxid=?"
    row = con.execute(columns, (taxid,)).fetchone()

    replaced_by = None
    if row is None:
        merged = con.execute("select taxid_new from merged where taxid_old=?",
                             (taxid,)).fetchone()
        if merged:
            replaced_by = merged[0]
            row = con.execute(columns, (replaced_by,)).fetchone()

    if row is None:
        con.close()
        return None

    # 'track' is the whole lineage precomputed, tip first. Flip it so it reads
    # root -> species the way a lineage normally does.
    track = [int(t) for t in row[5].split(",")][::-1]
    holes = ",".join("?" * len(track))
    named = {t: (name, rank) for t, name, rank in
             con.execute(f"select taxid,spname,rank from species where taxid in ({holes})",
                         track)}
    synonyms = [s for (s,) in con.execute("select spname from synonym where taxid=?",
                                          (row[0],))]
    con.close()

    lineage = [{"taxid": t, "name": named[t][0], "rank": named[t][1]}
               for t in track if t in named]

    return {
        "taxid": row[0],
        "asked_for": taxid,
        "replaced_by": replaced_by,
        "parent": row[1],
        "name": row[2],
        "common": row[3],
        "rank": row[4],
        "lineage": lineage,
        "ranks": {l["rank"]: l["name"] for l in lineage if l["rank"] != "no rank"},
        "synonyms": synonyms,
    }


if __name__ == "__main__":
    # python3 annotate_bins_with_clade.py           -> does bin 4-6
    # python3 annotate_bins_with_clade.py 21-50     -> does that bin instead
    import sys

    label = sys.argv[1] if len(sys.argv) > 1 else "4-6"

    trees = taxids_in_bins(label)
    out = HERE / f"annotations_bin_{label.replace('>', 'gt')}.json"
    out.write_text(json.dumps(trees, indent=2))

    print(f"{len(trees)} orthogroups -> {out}")
    print(f"{out.stat().st_size / 1e6:.0f} MB")