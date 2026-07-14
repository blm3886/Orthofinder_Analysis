# Workflow 1 TODOs — gene-tree RF (ESMC vs ESM3 vs OF3)

Legend: `[ ]` todo · `[~]` in progress · `[x]` done. Each item has a one-line **why**.
See `SPEC.md` for the full rationale and the pivot (0 single-copy → gene-tree level).

---

## Phase 0 — Foundation (do first; nothing works without it)

- [ ] **Gene-ID index + match check** (`build_gene_index.py`)
      Build `gene_id -> (proteome, row)` from every `.npz` `ids`; verify the ids in OF's
      `Resolved_Gene_Trees.txt` all resolve. *Why: mismatched leaf names silently break RF; fix once here.*
- [ ] **Orthogroup selection for the pilot**
      Pick ~500 orthogroups spanning a range of sizes (e.g. 4–200 genes) that HAVE an OF gene tree.
      *Why: don't run 44,900 blind; get a fast, representative first number.*
- [ ] **Per-orthogroup NJ pipeline** (`genetree_rf.py`)
      Leaf set from OF Newick → pull embeddings → cosine distance → NJ tree (Bio.Phylo).
      *Why: this is the core per-OG step, run for ESMC and ESM3 separately.*
- [ ] **RF + quartet harness**
      Normalized RF (ete3) + quartet distance (dendropy/tqDist) between embedding tree and OF tree.
      *Why: the two comparison metrics; confirm quartet lib is installed.*

---

## MUST-HAVE — or the numbers aren't interpretable

- [ ] **Null baseline**
      Score (a) random trees vs OF and (b) shuffled-embedding trees vs OF.
      *Why: RF 0.4 is meaningless without the floor. random≈0.93 → 0.4 is signal; random≈0.44 → 0.4 is noise.*
- [ ] **Two metrics, not one: RF + quartet**
      Report both, side by side, per orthogroup.
      *Why: RF is coarse and saturates (buckets ESMC≈ESM3); quartet is smooth and resolves the difference.*

---

## HIGH-VALUE SCIENCE — the paper-worthy finding

- [ ] **Stratify by orthogroup properties**
      Regress/plot RF & quartet vs: orthogroup **size**, **sequence divergence** (mean % identity from the MSA),
      **taxonomic breadth** (within-eukaryote vs cross-domain).
      *Why: the story is "embeddings recover deep/divergent splits well, shallow/recent poorly" (or vice versa) —
      not a single mean RF.*
- [ ] **Deep vs shallow branch accuracy**
      Split disagreement into deep vs shallow branches (label branch depth using the species tree).
      *Why: directly tests WHERE embeddings work — the core hypothesis.*

---

## TESTS THE ESM3 HYPOTHESIS DIRECTLY

- [ ] **Use the stored structure tracks (SASA + SS8)**
      Build a structure-aware distance from the per-residue SASA/SS8 we saved for ESM3; test whether it
      IMPROVES tree recovery over the raw embedding.
      *Why: cleanest test of "does structure-awareness actually help phylogeny," beyond just comparing two models.*

---

## CHEAP TOGGLES — one extra row in the results table each

- [ ] **Anisotropy correction**
      Mean-center / whiten embeddings before computing distance; compare RF with/without.
      *Why: PLM embedding spaces are anisotropic; correction often improves distance-based trees. One flag.*
- [ ] **Distance metric sweep**
      cosine vs Euclidean-on-L2-normalized vs correlation.
      *Why: cheap robustness check; may shift results.*

---

## HIGHER EFFORT / OPTIONAL

- [ ] **Curated references for true correctness**
      Map QfO proteins to **SwissTree / TreeFam-A** families; score embedding trees against those.
      *Why: OF is "agreement," curated refs are the only "correctness" (closer to ground truth). Few families.*
- [ ] **Sequence-identity baseline tree**
      Build %identity → NJ trees alongside embeddings.
      *Why: shows embeddings beat naive sequence distance (context for the OF and null numbers).*
- [ ] **Layer sweep** (PARK unless the main result motivates it)
      Which transformer layer embeds phylogeny best (last vs middle).
      *Why: needs re-embedding other layers — expensive; only if the headline result asks for it.*

---

## First deliverable (target)

Pilot on ~500 orthogroups →
1. **ESMC vs ESM3 RF + quartet distributions vs OF**, each with the **null floor**.
2. **Scatter: RF vs orthogroup divergence** (the "where does it work" curve).
→ one results TSV (`out/genetree_rf.tsv`) + two plots. Then scale to all ~44,900.
