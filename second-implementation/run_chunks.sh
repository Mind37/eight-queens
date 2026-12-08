#!/bin/bash
# Resumable Ehrhart accumulation: run_chunks.sh classes_file k threads outdir chunk_size
# Each chunk writes outdir/part_<start>.txt; existing parts are skipped. Merge with merge_parts.py.
set -e
f=$1; k=$2; th=$3; out=$4; cs=$5
n=$(wc -l < "$f")
mkdir -p "$out"
for ((s=0; s<n; s+=cs)); do
  e=$((s+cs)); part="$out/part_$(printf %08d $s).txt"
  [ -f "$part" ] && continue
  bin/ehrhart_all "$f" "$k" "$th" "$part.tmp" "$s" "$e" 2>/dev/null | sed "s/^/[$s,$e) /"
  mv "$part.tmp" "$part"
done
echo "ALL CHUNKS DONE"
