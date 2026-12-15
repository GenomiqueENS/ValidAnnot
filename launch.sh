#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 3 ]]; then
  echo "Usage: bash launch.sh <work_dir> <samples.tsv> <outdir> [Nextflow options...]" >&2
  echo "All three paths must be absolute." >&2
  exit 2
fi

work_root=$1
samples_tsv=$2
outdir=$3
shift 3

for path in "$work_root" "$samples_tsv" "$outdir"; do
  if [[ "$path" != /* ]]; then
    echo "Error: path is not absolute : $path" >&2
    exit 2
  fi
done

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
pipeline="$script_dir/nextflow/main.nf"
config="$script_dir/launch.config"
nextflow_bin=${NEXTFLOW_BIN:-nextflow}

for required in "$pipeline" "$config" "$samples_tsv"; do
  if [[ ! -f "$required" || ! -r "$required" ]]; then
    echo "Error: file not found or unreadable : $required" >&2
    exit 1
  fi
done
if ! command -v "$nextflow_bin" >/dev/null 2>&1; then
  echo "Error: Nextflow not found : $nextflow_bin" >&2
  exit 1
fi

mkdir -p -- "$work_root"
cd -- "$work_root"

exec "$nextflow_bin" -c "$config" run "$pipeline" \
  -profile docker \
  -w "$work_root/work" \
  --samples_tsv "$samples_tsv" \
  --outdir "$outdir" \
  "$@"
