#!/usr/bin/env bash
# Embed BATCH-1 (the 20 proteomes symlinked in qfo_data/batch1) with BOTH models.
#   ESMC-600M -> 6 workers  (~1.4 GB each)   -> emb/esmc_600m/
#   ESM3      -> 2 workers  (~32 GB each)    -> emb/esm3/
#
# MODE (arg 1):
#   seq         (default) ESMC first, then ESM3. Safe — never exceeds ~64 GB at once.
#   concurrent            both at once (~64 + ~9 = ~73 GB). Faster (~saves the ESMC time),
#                         but tighter on the 80 GB card; use only if the GPU is otherwise idle.
#
# Usage:
#   run_batch1.sh              # sequential (safe)
#   run_batch1.sh concurrent   # both together
set -uo pipefail

MODE=${1:-seq}
SCRIPTS=/data1/bfernando/arabidopsis_project/qfo_benchmark/scripts
BATCH=/data1/bfernando/qfo_data/batch1
LOGDIR=/data1/bfernando/arabidopsis_project/qfo_benchmark/logs
mkdir -p "$LOGDIR"

# ---- preflight ----
if [ ! -d "$BATCH" ]; then
    echo "ERROR: $BATCH does not exist. Populate batch-1 first (pick 20 proteomes + symlink them there)." >&2
    exit 1
fi
# Checks for input fasta files
n=$(ls "$BATCH"/*.fasta 2>/dev/null | wc -l)
if [ "$n" -eq 0 ]; then
    echo "ERROR: no *.fasta in $BATCH." >&2
    exit 1
fi
echo "batch-1: $n proteomes | mode=$MODE"

run_esmc() { bash "$SCRIPTS/run_embeddings.sh" esmc_600m 6 "$BATCH"; }
run_esm3() { bash "$SCRIPTS/run_embeddings.sh" esm3      2 "$BATCH"; }

if [ "$MODE" = "concurrent" ]; then
    run_esmc > "$LOGDIR/batch1_esmc.log" 2>&1 &  P1=$!
    run_esm3 > "$LOGDIR/batch1_esm3.log" 2>&1 &  P2=$!
    echo "ESMC-600M PID $P1 (log batch1_esmc.log) | ESM3 PID $P2 (log batch1_esm3.log)"
    fail=0
    wait $P1 || fail=1; echo "ESMC-600M batch-1 finished"
    wait $P2 || fail=1; echo "ESM3 batch-1 finished"
    [ "$fail" -eq 0 ] || { echo "one model failed — check logs"; exit 1; }
else
    echo ">>> ESMC-600M (6 workers) ..."
    run_esmc 2>&1 | tee "$LOGDIR/batch1_esmc.log"
    echo ">>> ESM3 (2 workers) ..."
    run_esm3 2>&1 | tee "$LOGDIR/batch1_esm3.log"
fi

echo "==================== BATCH-1 SUMMARY ===================="
for m in esmc_600m esm3; do
    d=/data1/bfernando/qfo_data/emb/$m
    echo "$m: $(ls "$d"/*.npz 2>/dev/null | wc -l) / $n proteomes embedded -> $d"
done
