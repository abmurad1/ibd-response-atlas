#!/usr/bin/env bash
# Assemble a Hugging Face static Space in work/hf_space/ (nothing is uploaded).
# The author uploads it himself, for example:
#   huggingface-cli upload <user>/<space-name> work/hf_space . --repo-type=space
# (the CLI stores the files larger than 10 MB with Hugging Face's large-file storage itself).
set -euo pipefail
cd "$(dirname "$0")/.."
VER="$(tr -d '[:space:]' < config/VERSION)"
OUT=work/hf_space
rm -rf "$OUT" && mkdir -p "$OUT/downloads"
cp -R site/. "$OUT/"
rm -rf "$OUT/downloads" && mkdir -p "$OUT/downloads"
cp -R "data/$VER" "$OUT/downloads/$VER"
cp deploy/huggingface/README.md "$OUT/README.md"
echo "assembled $OUT ($(du -sh "$OUT" | cut -f1)); files over 10 MB:"
find "$OUT" -type f -size +10M -exec ls -lh {} \; | awk '{print "  " $5, $9}'
