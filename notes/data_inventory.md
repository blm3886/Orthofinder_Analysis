# Data inventory — where every input and label lives

Checked 2026-12-08. OrthoFinder run: `Results_Oct07` (command: `orthofinder -b ... -M dendroblast`, FAMSA + FastTree).

```bash
R=/data2/bfernando/orthofinder_genetree_plants/orthofinder_out/Results_Sep28/WorkingDirectory/OrthoFinder/Results_Oct07
EMB=/data1/bfernando/embedtree/emb/esmc_600m
```

## 1. Inputs — what the model sees

| What | Path | Status |
|---|---|---|
| ESM C 600M embeddings, one .h5 per species | `$EMB/<Species>.h5` | ✓ 86 files, names match the 86 species exactly |
| Gene → species / family membership | `$R/Orthogroups/Orthogroups.tsv` (56 MB) | ✓ 55,265 orthogroups × 86 species columns |
| Species tree (rooted, with branch lengths) | `$R/Species_Tree/SpeciesTree_rooted.txt` | ✓ |

## 2. Answers — what the model must learn

| What | Path | Status |
|---|---|---|
| Gene trees (all families, one file) | `$R/Resolved_Gene_Trees/Resolved_Gene_Trees.txt` | ✓ 30,525 trees, one per line: `OGxxxxxxx: (newick);` — **not** one file per OG |

Notes:
- Only 30,525 of 55,265 orthogroups have a tree (OrthoFinder only builds trees for families with ≥4 genes). Fits the 4–100 size band.
- Gene IDs in trees/Orthogroups are prefixed with the species name: `Chenopodium_quinoa_XP_021769497.1`.

## 2b. Potential data that could be useful

| What | Path | Status |
|---|---|---|
| Tree distance per gene pair | computed from the gene trees above | ✗ still to compute |
| Ortholog / paralog (S/D) per pair | `$R/Gene_Duplication_Events/Duplications.tsv` (907 MB) gives each duplication node (`Gene Tree Node` = `n#` label in the tree, `Support`, `Type`); `$R/Orthologues/` gives ortholog pairs directly | ✗ still to compute per pair (D if pair's last common ancestor (LCA) node is a duplication node, else S) |
| Sequence difference from MSA | — | ✗ **does not exist**: run used `-M dendroblast`, so no `MultipleSequenceAlignments/`. Would need to align `$R/Orthogroup_Sequences/OGxxxxxxx.fa` with FAMSA/MAFFT ourselves |

- Internal tree nodes are labelled `n1, n2, ...`; those labels are the join key to `Duplications.tsv`.

## 3. Old splits (from earlier runs)

- `/data2/bfernando/embedtree/split_clade`
- `/data2/bfernando/embedtree/split_family`
- `/data2/bfernando/embedtree/split_both`
- `/data2/bfernando/embedtree/combined_run/split.json`
- `/data2/bfernando/embedtree/crop_run/crop_split.json`

## 4. Species (86)

| # | Species | Embedding file |
|---|---|---|
| 1 | Actinidia_chinensis | `$EMB/Actinidia_chinensis.h5` |
| 2 | Amaranthus_hypochondriacus | `$EMB/Amaranthus_hypochondriacus.h5` |
| 3 | Amborella_trichopoda | `$EMB/Amborella_trichopoda.h5` |
| 4 | Ananas_comosus | `$EMB/Ananas_comosus.h5` |
| 5 | Anthoceros_agrestis | `$EMB/Anthoceros_agrestis.h5` |
| 6 | Apostasia_shenzhenica | `$EMB/Apostasia_shenzhenica.h5` |
| 7 | Aquilegia_coerulea | `$EMB/Aquilegia_coerulea.h5` |
| 8 | Arabidopsis_lyrata | `$EMB/Arabidopsis_lyrata.h5` |
| 9 | Arabidopsis_thaliana | `$EMB/Arabidopsis_thaliana.h5` |
| 10 | Asparagus_officinalis | `$EMB/Asparagus_officinalis.h5` |
| 11 | Azolla_filiculoides | `$EMB/Azolla_filiculoides.h5` |
| 12 | Beta_vulgaris | `$EMB/Beta_vulgaris.h5` |
| 13 | Brachypodium_distachyon | `$EMB/Brachypodium_distachyon.h5` |
| 14 | Brassica_napus | `$EMB/Brassica_napus.h5` |
| 15 | Cannabis_sativa | `$EMB/Cannabis_sativa.h5` |
| 16 | Capsella_rubella | `$EMB/Capsella_rubella.h5` |
| 17 | Capsicum_annuum | `$EMB/Capsicum_annuum.h5` |
| 18 | Ceratodon_purpureus | `$EMB/Ceratodon_purpureus.h5` |
| 19 | Ceratopteris_richardii | `$EMB/Ceratopteris_richardii.h5` |
| 20 | Chara_braunii | `$EMB/Chara_braunii.h5` |
| 21 | Chenopodium_quinoa | `$EMB/Chenopodium_quinoa.h5` |
| 22 | Chlamydomonas_reinhardtii | `$EMB/Chlamydomonas_reinhardtii.h5` |
| 23 | Citrullus_lanatus | `$EMB/Citrullus_lanatus.h5` |
| 24 | Citrus_sinensis | `$EMB/Citrus_sinensis.h5` |
| 25 | Coffea_canephora | `$EMB/Coffea_canephora.h5` |
| 26 | Cucumis_sativus | `$EMB/Cucumis_sativus.h5` |
| 27 | Daucus_carota | `$EMB/Daucus_carota.h5` |
| 28 | Dioscorea_alata | `$EMB/Dioscorea_alata.h5` |
| 29 | Elaeis_guineensis | `$EMB/Elaeis_guineensis.h5` |
| 30 | Erythranthe_guttata | `$EMB/Erythranthe_guttata.h5` |
| 31 | Eucalyptus_grandis | `$EMB/Eucalyptus_grandis.h5` |
| 32 | Fragaria_vesca | `$EMB/Fragaria_vesca.h5` |
| 33 | Ginkgo_biloba | `$EMB/Ginkgo_biloba.h5` |
| 34 | Glycine_max | `$EMB/Glycine_max.h5` |
| 35 | Gnetum_montanum | `$EMB/Gnetum_montanum.h5` |
| 36 | Gossypium_hirsutum | `$EMB/Gossypium_hirsutum.h5` |
| 37 | Helianthus_annuus | `$EMB/Helianthus_annuus.h5` |
| 38 | Hordeum_vulgare | `$EMB/Hordeum_vulgare.h5` |
| 39 | Ipomoea_trifida | `$EMB/Ipomoea_trifida.h5` |
| 40 | Isoetes_taiwanensis | `$EMB/Isoetes_taiwanensis.h5` |
| 41 | Juglans_regia | `$EMB/Juglans_regia.h5` |
| 42 | Kalanchoe_fedtschenkoi | `$EMB/Kalanchoe_fedtschenkoi.h5` |
| 43 | Klebsormidium_nitens | `$EMB/Klebsormidium_nitens.h5` |
| 44 | Lactuca_sativa | `$EMB/Lactuca_sativa.h5` |
| 45 | Liriodendron_chinense | `$EMB/Liriodendron_chinense.h5` |
| 46 | Lotus_japonicus | `$EMB/Lotus_japonicus.h5` |
| 47 | Malus_domestica | `$EMB/Malus_domestica.h5` |
| 48 | Manihot_esculenta | `$EMB/Manihot_esculenta.h5` |
| 49 | Marchantia_polymorpha | `$EMB/Marchantia_polymorpha.h5` |
| 50 | Medicago_truncatula | `$EMB/Medicago_truncatula.h5` |
| 51 | Mesotaenium_endlicherianum | `$EMB/Mesotaenium_endlicherianum.h5` |
| 52 | Musa_acuminata | `$EMB/Musa_acuminata.h5` |
| 53 | Nelumbo_nucifera | `$EMB/Nelumbo_nucifera.h5` |
| 54 | Nymphaea_colorata | `$EMB/Nymphaea_colorata.h5` |
| 55 | Olea_europaea | `$EMB/Olea_europaea.h5` |
| 56 | Oryza_sativa | `$EMB/Oryza_sativa.h5` |
| 57 | Ostreococcus_lucimarinus | `$EMB/Ostreococcus_lucimarinus.h5` |
| 58 | Panicum_hallii | `$EMB/Panicum_hallii.h5` |
| 59 | Papaver_somniferum | `$EMB/Papaver_somniferum.h5` |
| 60 | Persea_americana | `$EMB/Persea_americana.h5` |
| 61 | Phaseolus_vulgaris | `$EMB/Phaseolus_vulgaris.h5` |
| 62 | Phoenix_dactylifera | `$EMB/Phoenix_dactylifera.h5` |
| 63 | Physcomitrium_patens | `$EMB/Physcomitrium_patens.h5` |
| 64 | Picea_abies | `$EMB/Picea_abies.h5` |
| 65 | Pinus_taeda | `$EMB/Pinus_taeda.h5` |
| 66 | Populus_trichocarpa | `$EMB/Populus_trichocarpa.h5` |
| 67 | Prunus_persica | `$EMB/Prunus_persica.h5` |
| 68 | Raphanus_sativus | `$EMB/Raphanus_sativus.h5` |
| 69 | Ricinus_communis | `$EMB/Ricinus_communis.h5` |
| 70 | Salix_purpurea | `$EMB/Salix_purpurea.h5` |
| 71 | Salvinia_cucullata | `$EMB/Salvinia_cucullata.h5` |
| 72 | Selaginella_moellendorffii | `$EMB/Selaginella_moellendorffii.h5` |
| 73 | Setaria_italica | `$EMB/Setaria_italica.h5` |
| 74 | Solanum_lycopersicum | `$EMB/Solanum_lycopersicum.h5` |
| 75 | Solanum_tuberosum | `$EMB/Solanum_tuberosum.h5` |
| 76 | Sorghum_bicolor | `$EMB/Sorghum_bicolor.h5` |
| 77 | Sphagnum_fallax | `$EMB/Sphagnum_fallax.h5` |
| 78 | Spinacia_oleracea | `$EMB/Spinacia_oleracea.h5` |
| 79 | Theobroma_cacao | `$EMB/Theobroma_cacao.h5` |
| 80 | Thlaspi_arvense | `$EMB/Thlaspi_arvense.h5` |
| 81 | Trifolium_pratense | `$EMB/Trifolium_pratense.h5` |
| 82 | Vitis_vinifera | `$EMB/Vitis_vinifera.h5` |
| 83 | Volvox_carteri | `$EMB/Volvox_carteri.h5` |
| 84 | Wolffia_australiana | `$EMB/Wolffia_australiana.h5` |
| 85 | Zea_mays | `$EMB/Zea_mays.h5` |
| 86 | Zostera_marina | `$EMB/Zostera_marina.h5` |
