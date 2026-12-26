#!/usr/bin/env bash
# Reconstructed wrapper for the IQ-TREE command recorded in the original log.
# Original run: IQ-TREE 3.1.4, 12 aligned haplotypes, 469 columns.
set -euo pipefail
if [ "$#" -ne 2 ]; then
  echo "Usage: $0 ALIGNMENT_FASTA OUTPUT_PREFIX" >&2
  exit 2
fi
alignment=$1
prefix=$2
iqtree_bin=${IQTREE_BIN:-iqtree}
test -f "$alignment" || { echo "Input alignment not found: $alignment" >&2; exit 1; }
command -v "$iqtree_bin" >/dev/null || { echo "IQ-TREE not found: $iqtree_bin" >&2; exit 1; }
for suffix in log iqtree treefile ckpt.gz; do
  if [ -e "${prefix}.${suffix}" ]; then
    echo "Output already exists: ${prefix}.${suffix}; choose a fresh prefix." >&2
    exit 1
  fi
done
mkdir -p "$(dirname "$prefix")"
"$iqtree_bin" -s "$alignment" -st DNA -m MFP -B 1000 -alrt 1000 -T 4 -seed 20261208 -pre "$prefix"
