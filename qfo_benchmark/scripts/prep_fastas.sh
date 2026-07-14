#!/usr/bin/env bash
# Extract the CANONICAL protein FASTAs from the QfO release tarball.
# Keeps <UPID>_<taxid>.fasta.gz (one protein per gene), skips the _DNA nucleotide
# files and the mapping files. Gunzips them into a flat fasta dir, one per proteome.
set -euo pipefail

QFO_DIR=/data1/bfernando/qfo_data
TARBALL=$QFO_DIR/QfO_release_2026_02.tar.gz
FASTA_DIR=$QFO_DIR/fasta          # output: one <UPID>_<taxid>.fasta per proteome
WORK=$QFO_DIR/_extract

mkdir -p "$FASTA_DIR" "$WORK"

echo "verifying tarball ..."
gzip -t "$TARBALL"                 # fail loudly if still truncated

echo "extracting canonical protein fastas (skipping _DNA and mapping files) ..."
# canonical protein fastas only: *.fasta.gz but NOT *_DNA (nucleotide) and NOT *_additional (isoforms)
mapfile -t members < <(tar tzf "$TARBALL" | grep -E '\.fasta\.gz$' | grep -vE '_DNA\.fasta\.gz$|_additional\.fasta\.gz$')
echo "  ${#members[@]} proteome fastas found"

tar xzf "$TARBALL" -C "$WORK" "${members[@]}"

echo "gunzipping into $FASTA_DIR ..."
n=0
for f in $(find "$WORK" -name '*.fasta.gz' | grep -v '_DNA'); do
    base=$(basename "$f" .fasta.gz)     # e.g. UP000005640_9606
    gunzip -c "$f" > "$FASTA_DIR/$base.fasta"
    n=$((n+1))
done
rm -rf "$WORK"

echo "done: $n proteomes -> $FASTA_DIR"
echo "total proteins across all proteomes:"
grep -ch '^>' "$FASTA_DIR"/*.fasta | awk '{s+=$1} END{print s}'
