#!/usr/bin/env bash
# Embed all QfO proteomes with one model, using N parallel sharded workers on the A100.
# Each worker loads the model once and streams its share of proteomes; resumable.
#
# Usage:
#   run_embeddings.sh esm3       2                  # full set, ESM3, 2 workers
#   run_embeddings.sh esmc_600m  6                  # full set, ESMC, 6 workers
#   run_embeddings.sh esmc_600m  6  <fasta_dir>     # a subset dir (e.g. batch1)
#
# The output dir is ALWAYS emb/<model>/, regardless of which fasta_dir you pass —
# so a batch-1 run and the later full run write to the same place and the full run
# skips whatever batch-1 already finished (resumable).
set -uo pipefail

MODEL=${1:?usage: run_embeddings.sh <esm3|esmc_300m|esmc_600m> <nworkers> [fasta_dir]}
NWORKERS=${2:?give number of workers}
FASTA_DIR=${3:-/data1/bfernando/qfo_data/fasta}   # default = full set; pass batch1 dir for a subset

PY=/data1/bfernando/conda_envs/esm3/bin/python
SCRIPTS=/data1/bfernando/arabidopsis_project/qfo_benchmark/scripts
OUT_DIR=/data1/bfernando/qfo_data/emb/$MODEL      # always per-model, shared across subset/full runs
LOGDIR=/data1/bfernando/arabidopsis_project/qfo_benchmark/logs

mkdir -p "$OUT_DIR" "$LOGDIR"

echo "launching $NWORKERS workers for $MODEL -> $OUT_DIR"
pids=()
for i in $(seq 0 $((NWORKERS-1))); do
    LOG=$LOGDIR/embed_${MODEL}_w${i}.log
    $PY "$SCRIPTS/embed_worker.py" --model "$MODEL" \
        --fasta-dir "$FASTA_DIR" --out-dir "$OUT_DIR" \
        --shard "$i" --nshards "$NWORKERS" > "$LOG" 2>&1 &
    pids+=($!)
    echo "  worker $i -> PID ${pids[-1]}  (log: $LOG)"
done

echo "waiting for ${#pids[@]} workers ..."
for p in "${pids[@]}"; do wait "$p"; done

done_n=$(ls "$OUT_DIR"/*.npz 2>/dev/null | wc -l)
total=$(ls "$FASTA_DIR"/*.fasta 2>/dev/null | wc -l)
echo "COMPLETE: $done_n / $total proteomes embedded -> $OUT_DIR"
