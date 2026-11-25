#!/usr/bin/env bash
set -euo pipefail

PROJECT="${1:-/data/poultry_metagenome}"
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SRC="${PROJECT}/scripts"
DEST="${REPO_ROOT}/scripts/original"

if [[ ! -d "$SRC" ]]; then
  echo "ERROR: script directory not found: $SRC" >&2
  exit 1
fi

mkdir -p "$DEST"

echo "Copying original analysis scripts from:"
echo "  $SRC"
echo "to:"
echo "  $DEST"

# Preserve original files exactly; do not edit during collection.
find "$SRC" -maxdepth 2 -type f \
  \( -name "*.py" -o -name "*.R" -o -name "*.sh" -o -name "*.pl" -o -name "*.awk" \) \
  -print0 | while IFS= read -r -d '' f; do
    rel="${f#$SRC/}"
    mkdir -p "$DEST/$(dirname "$rel")"
    cp -p "$f" "$DEST/$rel"
done

(
  cd "$DEST"
  find . -type f ! -name "SHA256SUMS.txt" -print0 \
    | sort -z \
    | xargs -0 sha256sum > SHA256SUMS.txt
)

echo
echo "Collected scripts:"
find "$DEST" -type f | sort
echo
echo "Checksums written to: $DEST/SHA256SUMS.txt"
echo
echo "NEXT: inspect for credentials, confidential paths and farm-identifying information before pushing to GitHub."
