"""Use reference-supported Scanpy Leiden clusters for unanchored query cells."""

import json
import logging
from pathlib import Path
import os

import matplotlib
import numpy as np
import pandas as pd
import scanpy as sc

matplotlib.use("Agg")
import matplotlib.pyplot as plt

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
root = Path(os.environ.get("BM_SINGLE_CELL_OUTPUT", Path(__file__).resolve().parent))
sc.settings.n_jobs = 8
a = sc.read_h5ad(root / "merged_infants_scanpy_harmony.h5ad")
logging.info("Scanpy Leiden on the Harmony neighbor graph")
sc.tl.leiden(
    a,
    resolution=3,
    key_added="harmony_leiden",
    flavor="igraph",
    directed=False,
    n_iterations=2,
    random_state=42,
)
obs = a.obs
query = obs.dataset.eq("GSE271413")
ref = obs.dataset.eq("GSE233321") & obs.reference_LS_L1.ne("Unassigned")
cluster_counts = pd.crosstab(
    obs.loc[ref, "harmony_leiden"], obs.loc[ref, "reference_LS_L1"]
)
cluster_counts = cluster_counts.loc[:, cluster_counts.sum(axis=0) > 0]
cluster_info = pd.DataFrame(
    {
        "reference_cells": cluster_counts.sum(axis=1),
        "reference_majority_label": cluster_counts.idxmax(axis=1),
        "reference_majority_fraction": cluster_counts.max(axis=1)
        / cluster_counts.sum(axis=1),
    }
)
cluster_info.to_csv(root / "harmony_cluster_reference_support.tsv", sep="\t")
obs["reference_cluster_cells"] = (
    obs.harmony_leiden.astype(str)
    .map(cluster_info.reference_cells)
    .fillna(0)
    .astype(int)
)
obs["reference_cluster_purity"] = (
    obs.harmony_leiden.astype(str)
    .map(cluster_info.reference_majority_fraction)
    .fillna(0)
)
majority = obs.harmony_leiden.astype(str).map(cluster_info.reference_majority_label)
unanchored = query & obs.LS_L1.eq("Unassigned") & obs.total_counts.gt(0)
fallback = (
    unanchored
    & obs.reference_cluster_cells.ge(20)
    & obs.reference_cluster_purity.ge(0.6)
)
obs["LS_L1"] = obs.LS_L1.astype(object)
obs["label_source"] = obs.label_source.astype(object)
obs.loc[fallback, "LS_L1"] = majority.loc[fallback].astype(str)
obs.loc[fallback, "label_source"] = "Harmony Leiden reference-majority fallback"
obs["label_vote_fraction"] = obs.reference_neighbor_vote_fraction
all_cluster_fallback = obs.label_source.eq("Harmony Leiden reference-majority fallback")
obs.loc[all_cluster_fallback, "label_vote_fraction"] = obs.loc[
    all_cluster_fallback, "reference_cluster_purity"
]
obs.loc[fallback, "low_reference_support"] = False
logging.info(
    "Cluster fallback assigned %d of %d unanchored cells",
    fallback.sum(),
    unanchored.sum(),
)
assert (
    obs.loc[~query, "LS_L1"]
    .astype(str)
    .equals(obs.loc[~query, "reference_LS_L1"].astype(str))
)
obs.to_csv(root / "merged_cell_annotations.tsv.gz", sep="\t")
obs.loc[query].to_csv(root / "GSE271413_infant_cell_predictions.tsv.gz", sep="\t")

counts = pd.crosstab([obs.dataset, obs.cohort, obs.sample_id], obs.LS_L1)
props = counts.div(counts.sum(axis=1), axis=0)
assert np.allclose(props.sum(axis=1), 1)
counts.to_csv(root / "LS_L1_counts_per_sample.tsv", sep="\t")
props.to_csv(root / "LS_L1_proportions_per_sample.tsv", sep="\t")
meta = obs[
    [
        "dataset",
        "cohort",
        "sample_id",
        "Study",
        "Age_in_yrs",
        "Infant_age_group",
        "Stage",
    ]
].drop_duplicates()
assert not meta.duplicated(["dataset", "sample_id"]).any()
long = counts.rename_axis(columns="LS_L1").stack().rename("n_cells").reset_index()
long["total_cells"] = long.groupby(["dataset", "sample_id"]).n_cells.transform("sum")
long["proportion"] = long.n_cells / long.total_cells
long["percent"] = long.proportion * 100
long = long.merge(meta, on=["dataset", "cohort", "sample_id"], validate="many_to_one")
long.to_csv(root / "LS_L1_proportions_per_sample_long.tsv", sep="\t", index=False)
long.groupby(["dataset", "cohort", "LS_L1"], observed=True).agg(
    n_samples=("sample_id", "nunique"),
    mean_percent=("percent", "mean"),
    median_percent=("percent", "median"),
).to_csv(root / "LS_L1_sample_mean_cohort_proportions.tsv", sep="\t")

support = (
    obs.loc[query]
    .groupby("LS_L1", observed=True)
    .agg(
        n_cells=("sample_id", "size"),
        low_support_fraction=("low_reference_support", "mean"),
        mean_vote_fraction=("label_vote_fraction", "mean"),
    )
)
support.to_csv(root / "query_label_support.tsv", sep="\t")
sensitivity = obs.loc[query, ["sample_id", "LS_L1"]].copy()
sensitivity.loc[obs.loc[query, "low_reference_support"], "LS_L1"] = "Uncertain"
tab = pd.crosstab(sensitivity.sample_id, sensitivity.LS_L1)
tab.div(tab.sum(axis=1), axis=0).to_csv(
    root / "query_support_sensitivity_proportions.tsv", sep="\t"
)

# Audit final labels using expression of marker genes, normalized by full-library totals.
original = sc.read_h5ad(Path(os.environ.get("BM_SINGLE_CELL_INPUT", "../data-raw/PublicData/scRNAseq")) / "GSE271413_combined.h5ad", backed="r")
mask = original.obs.Stage.isin(["1 week", "1 month", "2 months"]).to_numpy()
assert original.obs_names[mask].equals(pd.Index(obs.loc[query, "original_cell_id"]))
markers = [
    "CD3D",
    "CD3E",
    "CD4",
    "IL7R",
    "CD8A",
    "CD8B",
    "MS4A1",
    "CD79A",
    "NKG7",
    "GNLY",
    "LYZ",
    "S100A8",
    "TRDC",
    "FCER1A",
    "CD1C",
    "MZB1",
    "JCHAIN",
    "CD34",
    "GATA2",
]
markers = [g for g in markers if g in original.var_names]
x = (
    original.X[mask][:, original.var_names.get_indexer(markers)]
    .toarray()
    .astype("float32")
)
original.file.close()
x = np.log1p(
    x / np.maximum(obs.loc[query, "total_counts"].to_numpy()[:, None], 1) * 1e4
)
marker_means = pd.DataFrame(
    {
        label: x[obs.loc[query, "LS_L1"].eq(label).to_numpy()].mean(axis=0)
        for label in sorted(obs.loc[query, "LS_L1"].unique())
    },
    index=markers,
).T
marker_means.to_csv(root / "query_LS_L1_marker_mean_logexpression.tsv", sep="\t")

logging.info("Updating Harmony UMAP annotation plots")
sc.settings.figdir = root
sc.pl.umap(
    a,
    color=["dataset", "integration_batch", "LS_L1"],
    show=False,
    save="_harmony_integration.pdf",
    wspace=0.4,
)
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
colors = dict(zip(sorted(obs.LS_L1.unique()), plt.get_cmap("tab20").colors))
for ax, cohort in zip(axes, ["Term", "Preterm"]):
    for label in sorted(obs.LS_L1.unique()):
        z = a.obsm["X_umap"][obs.cohort.eq(cohort) & obs.LS_L1.eq(label)]
        ax.scatter(
            z[:, 0], z[:, 1], s=0.3, color=colors[label], label=label, rasterized=True
        )
    ax.set_title(cohort + ": Harmony integrated LS_L1")
    ax.set_xlabel("Harmony UMAP1")
    ax.set_ylabel("Harmony UMAP2")
axes[1].legend(markerscale=8, bbox_to_anchor=(1, 1))
fig.tight_layout()
fig.savefig(root / "harmony_cohort_umap.pdf")
fig.savefig(root / "harmony_cohort_umap.png", dpi=180)
plt.close(fig)
a.uns["label_transfer"] = (
    "Harmony graph reference-neighbor votes, with reference-majority Leiden cluster fallback for unanchored query cells (resolution 3, >=20 reference cells, >=60% reference purity)."
)
a.write_h5ad(root / "merged_infants_scanpy_harmony.h5ad", compression="gzip")
a[query].copy().write_h5ad(
    root / "GSE271413_infants_scanpy_harmony.h5ad", compression="gzip"
)
stats = json.loads((root / "run_summary.json").read_text())
stats.update(
    {
        "cluster_fallback_cells": int(all_cluster_fallback.sum()),
        "unassigned_query_cells": int(obs.loc[query, "LS_L1"].eq("Unassigned").sum()),
        "low_reference_support_fraction": float(
            obs.loc[query, "low_reference_support"].mean()
        ),
    }
)
(root / "run_summary.json").write_text(json.dumps(stats, indent=2))
readme_path = root / "README.txt"
readme_path.write_text(
    readme_path.read_text().replace(
        "Query cells with no labeled reference neighbor or zero counts are Unassigned.",
        "Direct neighbor labels are refined by the reference-supported cluster fallback described below. Cells without direct or supported cluster reference evidence, or with zero counts, remain Unassigned.",
    )
)
with readme_path.open("a") as handle:
    handle.write(
        "\nFinal annotation refinement: Scanpy Leiden on the same Harmony graph, resolution 3, igraph flavor, seed 42, two iterations. Only query cells with no direct labeled reference neighbor receive a cluster-majority fallback, requiring >=20 annotated reference cells and >=60% reference agreement. All reference labels are preserved. Unsupported query cells remain Unassigned. label_source distinguishes direct neighbor votes from cluster fallback; label_vote_fraction stores the respective agreement score. These scores are not calibrated probabilities.\nHarmony uses harmonypy 2.1.0 defaults for clustering/convergence and a matrix-orientation adapter for Scanpy compatibility. It converged in seven iterations. Earlier incomplete attempts are retained only for provenance.\n"
    )
logging.info("FINAL LABEL REFINEMENT COMPLETE %s", json.dumps(stats))
