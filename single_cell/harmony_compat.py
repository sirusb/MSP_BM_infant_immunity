"""Adapt harmonypy 2.x output orientation to Scanpy's existing wrapper."""

from functools import wraps
from types import SimpleNamespace

import harmonypy

LAST_DIAGNOSTICS = {}


def enable_scanpy_harmony_compatibility():
    """Keep Harmony's mathematics intact; adapt its returned matrix layout."""
    if not harmonypy.__version__.startswith("2."):
        return
    run_original = harmonypy.run_harmony

    @wraps(run_original)
    def run_scanpy_compatible(data_mat, *args, **kwargs):
        global LAST_DIAGNOSTICS
        result = run_original(data_mat, *args, **kwargs)
        history = [float(x) for x in result.objective_harmony]
        LAST_DIAGNOSTICS = {
            "objective_harmony": history,
            "iterations": len(history) - 1,
            "last_relative_change": (
                (history[-2] - history[-1]) / max(abs(history[-2]), 1e-12)
                if len(history) > 1
                else None
            ),
        }
        if result.Z_corr.shape == data_mat.shape:
            return SimpleNamespace(Z_corr=result.Z_corr.T)
        return result

    harmonypy.run_harmony = run_scanpy_compatible
