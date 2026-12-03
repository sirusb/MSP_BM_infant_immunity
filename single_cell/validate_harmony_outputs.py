"""Validate Harmony integration, label provenance, and grouped proportions."""

import json
from pathlib import Path
import os

import numpy as np
import pandas as pd
import scanpy as sc

root = Path(os.environ.get("BM_SINGLE_CELL_OUTPUT", Path(__file__).resolve().parent))
summary = json.loads((root / "run_summary.json").read_text())
convergence = json.loads((root / "harmony_convergence.json").read_text())
assert convergence["status"] == "converged"
assert convergence["iterations"] < 200
assert np.isfinite(convergence["objective_harmony"]).all()
integrated = sc.read_h5ad(root / "merged_infants_scanpy_harmony.h5ad", backed="r")
original = sc.read_h5ad(Path(os.environ.get("BM_SINGLE_CELL_INPUT", "../data-raw/PublicData/scRNAseq")) / "GSE233321_all_PBMCs_infants.h5ad", backed="r")
obs = integrated.obs
is_ref = obs.dataset.eq("GSE233321")
is_query = obs.dataset.eq("GSE271413")
assert integrated.n_obs == 419086
assert is_ref.sum() == 274583 and is_query.sum() == 144503
assert obs.index.is_unique
assert set(obs.loc[is_query, "Stage"]) == {"1 week", "1 month", "2 months"}
assert obs.integration_batch.nunique() == 5
assert integrated.uns["neighbors"]["params"]["use_rep"] == "X_pca_harmony"
assert np.isfinite(integrated.obsm["X_pca_harmony"]).all()
assert np.isfinite(integrated.obsm["X_umap"]).all()
assert not np.allclose(integrated.obsm["X_pca"], integrated.obsm["X_pca_harmony"])
reference_labels = original.obs.LS_L1.astype(object).fillna("Unassigned")
actual_labels = obs.loc[is_ref].set_index("original_cell_id").LS_L1
assert (
    actual_labels.reindex(reference_labels.index)
    .astype(str)
    .equals(reference_labels.astype(str))
)
props = pd.read_csv(
    root / "LS_L1_proportions_per_sample.tsv", sep="\t", index_col=[0, 1, 2]
)
assert len(props) == 52 and np.allclose(props.sum(axis=1), 1)
grouped = json.loads(
    (root / "grouped_timepoint_proportions" / "validation.json").read_text()
)
assert grouped["status"] == "PASS"
assert grouped["within_2_months_samples"] == {"Preterm": 16, "Term": 4}
assert sorted(grouped["term_age_group_sample_counts"].values()) == [4, 5, 7]
no_ref = obs.loc[is_query, "n_labeled_reference_neighbors"].eq(0)
cluster_fallback = obs.loc[is_query, "label_source"].eq(
    "Harmony Leiden reference-majority fallback"
)
assert obs.loc[is_query, "LS_L1"].loc[no_ref & ~cluster_fallback].eq("Unassigned").all()
if cluster_fallback.any():
    assert (
        obs.loc[is_query, "reference_cluster_cells"].loc[cluster_fallback].ge(20).all()
    )
    assert (
        obs.loc[is_query, "reference_cluster_purity"]
        .loc[cluster_fallback]
        .ge(0.6)
        .all()
    )
assert obs.loc[is_query, "reference_neighbor_vote_fraction"].between(0, 1 + 1e-6).all()
result = {
    "status": "PASS",
    "method": summary["method"],
    "harmony_iterations": convergence["iterations"],
    "reference_cells": int(is_ref.sum()),
    "query_cells": int(is_query.sum()),
    "unassigned_query_cells": summary["unassigned_query_cells"],
    "low_reference_support_fraction": summary["low_reference_support_fraction"],
    "checks": [
        "Harmony converged with finite objective history",
        "Harmony changes PCA and neighbor graph uses corrected coordinates",
        "five study batches and exact query stages",
        "original reference annotations preserved for every reference cell",
        "valid integrated UMAP and Harmony coordinates",
        "52 sample proportions sum to one",
        "user-specified term pd.cut bins and comparison window",
        "query fallback labels meet reference cluster count and purity thresholds",
        "query cells without direct or cluster reference support remain Unassigned",
    ],
}
(root / "validation.json").write_text(json.dumps(result, indent=2))
print(json.dumps(result, indent=2))
print(
    pd.read_csv(root / "LS_L1_sample_mean_cohort_proportions.tsv", sep="\t")
    .pivot(index="LS_L1", columns="cohort", values="mean_percent")
    .round(2)
    .to_string()
)
integrated.file.close()
original.file.close()
