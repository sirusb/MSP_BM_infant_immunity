#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd -- "$SCRIPT_DIR/.." && pwd)"
export BM_SINGLE_CELL_INPUT="${BM_SINGLE_CELL_INPUT:-$REPO_ROOT/data-raw/PublicData/scRNAseq}"
export BM_SINGLE_CELL_OUTPUT="${BM_SINGLE_CELL_OUTPUT:-$SCRIPT_DIR}"
cd "$SCRIPT_DIR"
python -u "$SCRIPT_DIR/refine_harmony_labels.py"
python "$SCRIPT_DIR/plot_grouped_timepoint_proportions.py"
python "$SCRIPT_DIR/validate_harmony_outputs.py"
python "$SCRIPT_DIR/plot_labeled_harmony_umap.py"
