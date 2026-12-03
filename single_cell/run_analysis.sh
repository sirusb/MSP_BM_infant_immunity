#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd -- "$SCRIPT_DIR/.." && pwd)"
export BM_SINGLE_CELL_INPUT="${BM_SINGLE_CELL_INPUT:-$REPO_ROOT/data-raw/PublicData/scRNAseq}"
export BM_SINGLE_CELL_OUTPUT="${BM_SINGLE_CELL_OUTPUT:-$SCRIPT_DIR}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-8}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-8}"
export NUMBA_NUM_THREADS="${NUMBA_NUM_THREADS:-8}"
mkdir -p "$BM_SINGLE_CELL_OUTPUT"
cd "$SCRIPT_DIR"

python -u "$SCRIPT_DIR/scanpy_harmony_infants.py"
bash "$SCRIPT_DIR/run_finalize.sh"
