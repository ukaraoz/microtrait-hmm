#!/usr/bin/env bash
# Rebuild the consolidated HMM database from the per-model files in hmm/.
# Models are concatenated in manifest.tsv order (sorted by name).
# Usage: consolidated/build_db.sh [output.hmmdb.gz]
set -euo pipefail

here="$(dirname "$0")"
out="${1:-$here/microtrait-consolidated.hmmdb.gz}"

nmanifest=$(tail -n +2 "$here/manifest.tsv" | wc -l | tr -d ' ')
nfiles=$(find "$here/hmm" -name '*.hmm' | wc -l | tr -d ' ')
if [ "$nmanifest" != "$nfiles" ]; then
  echo "manifest.tsv lists $nmanifest models but hmm/ has $nfiles files" >&2
  exit 1
fi

tail -n +2 "$here/manifest.tsv" | cut -f1 | while read -r name; do
  cat "$here/hmm/$name.hmm"
done | gzip -n -9 > "$out"

nmodels=$(gunzip -c "$out" | grep -c '^NAME ')
if [ "$nmodels" != "$nmanifest" ]; then
  echo "built database has $nmodels models, expected $nmanifest" >&2
  exit 1
fi
echo "wrote $out ($nmodels models)"
