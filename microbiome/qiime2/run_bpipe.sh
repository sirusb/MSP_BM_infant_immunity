#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PARAMS="${1:-$SCRIPT_DIR/params.json}"
# Run from an empty analysis output directory after editing the example configuration.
module purge
module load java/1.9
export TMPDIR="${TMPDIR:-$PWD/tmp}"
mkdir -p "$TMPDIR"
bpipe run -r "$SCRIPT_DIR/Qiime2_SE_workflow_qiime2024.groovy" "$PARAMS"
