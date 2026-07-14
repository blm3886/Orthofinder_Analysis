#!/usr/bin/env bash
# Embed the FULL QfO set (81) with both models, sequentially (ESMC then ESM3).
# Resumable: the 20 batch-1 proteomes already in emb/<model>/ are skipped, so this
# only does the remaining 61 per model. Sequential (not concurrent) to stay well
# under 80 GB: ESM3 needs ~64 GB (2 workers), so we don't overlap it with ESMC.
set -uo pipefail

SCRIPTS=/data1/bfernando/arabidopsis_project/qfo_benchmark/scripts
FASTA=/data1/bfernando/qfo_data/fasta          # full set (81); resumable skip handles the 20

# ESMC-600M is tiny (~2.5 GB/worker); at 6 workers it used only ~15/80 GB — so we
# run 12 workers to ~2x throughput with zero code change (same path, more shards).
# Watch `nvidia-smi`: if GPU util is already ~100%, back off; if memory climbs past
# ~60 GB or util has headroom, this is the free speedup. ESM3 stays 2 (memory-capped).
echo "=== [1/2] ESMC-600M, 12 workers (full set, skips the 20 done) ==="
bash "$SCRIPTS/run_embeddings.sh" esmc_600m 12 "$FASTA"

echo "=== [2/2] ESM3, 2 workers (full set, skips the 20 done) ==="
bash "$SCRIPTS/run_embeddings.sh" esm3 2 "$FASTA"

echo "=== ALL DONE ==="
