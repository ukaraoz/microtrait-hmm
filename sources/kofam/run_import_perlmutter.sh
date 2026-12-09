#!/bin/bash
# Run the KOfam import on Perlmutter (NERSC) as a data-transfer job, then check the result.
#   cd <repo>/sources/kofam && mkdir -p logs && sbatch run_import_perlmutter.sh [import_kofam.py options, e.g. --release 2026-10-01]
#SBATCH --job-name=kofam-import
#SBATCH --account=m4915
#SBATCH --qos=xfer
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail

here="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}"
cd "$here"
echo "host $(hostname)  start $(date -Is)  $(python3 --version)  $(hmmpress -h | sed -n 2p)"

python3 import_kofam.py "$@"

# Verify the newest release: model count and TC lines match the manifest, and hmmpress accepts it.
release=$(tail -n 1 versions.tsv | cut -f1)
db="data/$release/kofam.hmm.gz"
work="${PSCRATCH:-/tmp}/kofam-verify-$release"
mkdir -p "$work"
gunzip -c "$db" > "$work/kofam.hmm"
n_models=$(grep -c '^NAME ' "$work/kofam.hmm")
n_tc=$(grep -c '^TC ' "$work/kofam.hmm")
n_acc=$(grep -c '^ACC ' "$work/kofam.hmm")
n_desc=$(grep -c '^DESC ' "$work/kofam.hmm")
want_models=$(awk -F'\t' 'NR>1 && $12!=""' "releases/$release/manifest.tsv" | wc -l)
want_tc=$(awk -F'\t' 'NR>1 && $9=="yes"' "releases/$release/manifest.tsv" | wc -l)
want_desc=$(awk -F'\t' 'NR>1 && $12!="" && $4=="yes"' "releases/$release/manifest.tsv" | wc -l)
echo "release $release: models $n_models (manifest $want_models), TC $n_tc (manifest $want_tc), ACC $n_acc, DESC $n_desc"
[ "$n_models" -eq "$want_models" ] && [ "$n_tc" -eq "$want_tc" ] && [ "$n_acc" -eq "$n_models" ] && [ "$n_desc" -eq "$want_desc" ] \
  || { echo "verification FAILED" >&2; exit 1; }
hmmpress -f "$work/kofam.hmm" > /dev/null
echo "hmmpress OK"
rm -rf "$work"
echo "done $(date -Is)"
