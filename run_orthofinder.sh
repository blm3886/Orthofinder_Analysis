#!/usr/bin/env bash
# The exact OrthoFinder3 (v3.1.5) run used for the 81-proteome QfO baseline.
# CPU-only; ~18.8 h on 64 cores / 1 TB RAM (shared machine).
#
#   -t 64  parallel DIAMOND all-vs-all search threads (= all cores; the main cost)
#   -a 16  parallel analysis/tree threads (MSA + gene-tree inference; RAM-bounded, fine at 1 TB)
#   -o     output dir (must NOT pre-exist; OF3 refuses to overwrite)
#
# Output: Results_<date>/ with Orthogroups/, Resolved_Gene_Trees/ (all trees in one .txt,
# one Newick per line), Species_Tree/SpeciesTree_rooted.txt, MultipleSequenceAlignments/, ...
set -uo pipefail

conda activate orthofinder   # env with OrthoFinder v3.1.5 + DIAMOND/MCL/FAMSA/FastTree

FASTA=/data1/bfernando/qfo_data/fasta                 # 81 QfO canonical proteomes (*.fasta)
OUT=/data1/bfernando/qfo_data/orthofinder_out         # must not already exist
LOG=/data1/bfernando/arabidopsis_project/qfo_benchmark/logs/orthofinder_81.log

nohup orthofinder -f "$FASTA" -t 64 -a 16 -o "$OUT" > "$LOG" 2>&1 &
echo "OrthoFinder3 PID $!  | log: $LOG"
