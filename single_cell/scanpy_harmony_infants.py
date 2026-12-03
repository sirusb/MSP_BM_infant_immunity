#!/usr/bin/env python3
"""Joint Scanpy/Harmony integration and reference-neighbor LS_L1 transfer."""

import importlib.metadata as metadata
import inspect
import json
import logging
from functools import wraps
from pathlib import Path
import os

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd
import scanpy as sc
import scanpy.external as sce
from scipy import sparse

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import umap.umap_ as umap_module
import harmony_compat

from harmony_compat import enable_scanpy_harmony_compatibility

enable_scanpy_harmony_compatibility()

# Compatibility boundary for the container's UMAP 0.6.0 distance-array layout.
original_fuzzy = umap_module.fuzzy_simplicial_set
fuzzy_signature = inspect.signature(original_fuzzy)


@wraps(original_fuzzy)
def fuzzy_contiguous(*args, **kwargs):
    bound = fuzzy_signature.bind(*args, **kwargs)
    for key in ["knn_indices", "knn_dists"]:
        if bound.arguments.get(key) is not None:
            bound.arguments[key] = np.ascontiguousarray(
                bound.arguments[key], dtype=np.float32 if key == "knn_dists" else None
            )
    return original_fuzzy(*bound.args, **bound.kwargs)


if metadata.version("umap-learn") == "0.6.0":
    umap_module.fuzzy_simplicial_set = fuzzy_contiguous

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
log = logging.info
sc.settings.n_jobs = 8
OUT = Path(os.environ.get("BM_SINGLE_CELL_OUTPUT", Path(__file__).resolve().parent))
OUT.mkdir(exist_ok=True)
STAGES = ["1 week", "1 month", "2 months"]
AGE_LABELS = ["1\u20132 months", "3\u20134 months", "5\u20136 months"]

log("Loading reference .raw counts and selected query .X counts")
r = sc.read_h5ad(Path(os.environ.get("BM_SINGLE_CELL_INPUT", "../data-raw/PublicData/scRNAseq")) / "GSE233321_all_PBMCs_infants.h5ad", backed="r")
ref = ad.AnnData(r.raw.X[:].astype("float32"), obs=r.obs.copy(), var=r.raw.var.copy())
r.file.close()
q = sc.read_h5ad(Path(os.environ.get("BM_SINGLE_CELL_INPUT", "../data-raw/PublicData/scRNAseq")) / "GSE271413_combined.h5ad", backed="r")
mask = q.obs.Stage.isin(STAGES).to_numpy()
query = ad.AnnData(
    q.X[mask].astype("float32"), obs=q.obs.loc[mask].copy(), var=q.var.copy()
)
q.file.close()

ref.obs["cohort"] = "Term"
query.obs["cohort"] = "Preterm"
ref.obs["integration_batch"] = "GSE233321::" + ref.obs.Study.astype(str)
query.obs["integration_batch"] = "GSE271413"
ref.obs["reference_LS_L1"] = ref.obs.LS_L1.astype(object).fillna("Unassigned")
query.obs["reference_LS_L1"] = "Unassigned"
for a in [ref, query]:
    a.obs["original_cell_id"] = a.obs_names
    a.X = sparse.csr_matrix(a.X)
    assert np.isfinite(a.X.data).all() and (a.X.data >= 0).all()
    sc.pp.calculate_qc_metrics(a, percent_top=None, log1p=False, inplace=True)
    mt = a.var_names.str.upper().str.startswith("MT-")
    a.obs["pct_counts_mt"] = (
        np.asarray(a.X[:, mt].sum(axis=1)).ravel()
        / np.maximum(a.obs.total_counts, 1)
        * 100
    )
    a.obs["qc_flag"] = (a.obs.n_genes_by_counts < 200) | (a.obs.pct_counts_mt > 20)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)

common = ref.var_names.intersection(query.var_names, sort=False)
full = ad.concat(
    [ref[:, common], query[:, common]],
    label="dataset",
    keys=["GSE233321", "GSE271413"],
    index_unique="::",
    join="outer",
    merge="first",
)
del ref, query
full.obs["Age_in_yrs"] = pd.to_numeric(full.obs.Age_in_yrs, errors="coerce")
full.obs["Infant_age_group"] = pd.cut(
    full.obs.Age_in_yrs,
    bins=[1 / 12, 2 / 12, 4 / 12, 6 / 12],
    labels=AGE_LABELS,
    include_lowest=True,
)
checkpoint = OUT / "joint_pca_checkpoint.h5ad"
if checkpoint.exists():
    log("Reusing the saved joint PCA checkpoint")
    joint = sc.read_h5ad(checkpoint)
    assert joint.obs_names.equals(full.obs_names)
    assert joint.var_names.isin(full.var_names).all()
else:
    log("Selecting 3000 batch-aware HVGs across %d cells", full.n_obs)
    sc.pp.highly_variable_genes(
        full, n_top_genes=3000, flavor="seurat", batch_key="integration_batch"
    )
    joint = full[:, full.var.highly_variable].copy()
    pd.DataFrame({"gene": joint.var_names}).to_csv(
        OUT / "integration_HVGs.tsv", sep="\t", index=False
    )
    log("Scaling and joint PCA")
    sc.pp.scale(joint, max_value=10)
    sc.pp.pca(joint, n_comps=50, svd_solver="arpack", random_state=42)
    # Save normalized expression rather than scaled values in the output H5AD.
    joint.X = full[:, joint.var_names].X.copy()
    joint.write_h5ad(checkpoint, compression="gzip")
log("Scanpy Harmony integration by study batch")
sce.pp.harmony_integrate(
    joint,
    key="integration_batch",
    basis="X_pca",
    adjusted_basis="X_pca_harmony",
    random_state=42,
    max_iter_harmony=200,
    nclust=100,
    ncores=8,
    verbose=True,
)
joint.obsm["X_pca_harmony"] = joint.obsm["X_pca_harmony"].astype("float32")
assert np.isfinite(joint.obsm["X_pca_harmony"]).all()
diagnostics = harmony_compat.LAST_DIAGNOSTICS
assert np.isfinite(diagnostics["objective_harmony"]).all()
assert diagnostics["iterations"] < 200, "Harmony did not converge within the limit"
assert diagnostics["last_relative_change"] < 0.01
diagnostics["status"] = "converged"
(OUT / "harmony_convergence.json").write_text(json.dumps(diagnostics, indent=2))
joint.uns["harmony_convergence"] = {
    "status": "converged",
    "iterations": diagnostics["iterations"],
    "last_relative_change": diagnostics["last_relative_change"],
}
joint.uns["integration_method"] = "scanpy.external.pp.harmony_integrate"
joint.uns["harmony_parameters"] = {
    "key": "integration_batch",
    "nclust": 100,
    "max_iter_harmony": 200,
    "max_iter_kmeans": 4,
    "epsilon_cluster": 0.001,
    "epsilon_harmony": 0.01,
    "theta": 2,
    "lamb": "dynamic (backend default)",
    "ncores": 8,
    "random_state": 42,
    "n_pcs": 50,
    "n_hvgs": joint.n_vars,
}
log("Saving Harmony PCA checkpoint")
joint.write_h5ad(OUT / "harmony_pca_checkpoint.h5ad", compression="gzip")
log("Joint neighbor graph in Harmony-corrected space")
sc.pp.neighbors(joint, n_neighbors=50, use_rep="X_pca_harmony", random_state=42)

log("Transferring labels from reference neighbors only")
is_query = joint.obs.dataset.eq("GSE271413").to_numpy()
is_ref = joint.obs.dataset.eq("GSE233321").to_numpy()
valid_ref = is_ref & joint.obs.reference_LS_L1.ne("Unassigned").to_numpy()
ref_indices = np.flatnonzero(valid_ref)
query_indices = np.flatnonzero(is_query)
classes = sorted(joint.obs.loc[valid_ref, "reference_LS_L1"].unique())
codes = pd.Categorical(
    joint.obs.loc[valid_ref, "reference_LS_L1"], categories=classes
).codes
one_hot = sparse.csr_matrix(
    (np.ones(len(codes)), (np.arange(len(codes)), codes)),
    shape=(len(codes), len(classes)),
)
links = joint.obsp["connectivities"][query_indices][:, ref_indices].tocsr()
votes = np.asarray((links @ one_hot).todense())
totals = votes.sum(axis=1)
fractions = votes / np.maximum(totals[:, None], 1e-12)
predicted = np.asarray(classes, dtype=object)[votes.argmax(axis=1)]
predicted[(totals == 0) | joint.obs.loc[is_query, "total_counts"].eq(0).to_numpy()] = (
    "Unassigned"
)
joint.obs["LS_L1"] = joint.obs.reference_LS_L1.astype(object)
joint.obs.loc[is_query, "LS_L1"] = predicted
joint.obs["label_source"] = np.where(
    is_query, "Harmony reference-neighbor vote", "Original reference annotation"
)
joint.obs["reference_neighbor_vote_fraction"] = np.nan
joint.obs.loc[is_query, "reference_neighbor_vote_fraction"] = fractions.max(axis=1)
joint.obs["n_labeled_reference_neighbors"] = 0
joint.obs.loc[is_query, "n_labeled_reference_neighbors"] = np.diff(links.indptr)
joint.obs["low_reference_support"] = False
joint.obs.loc[is_query, "low_reference_support"] = (fractions.max(axis=1) < 0.6) | (
    np.diff(links.indptr) < 3
)
joint.obs.to_csv(OUT / "merged_cell_annotations.tsv.gz", sep="\t")
joint.obs.loc[is_query].to_csv(
    OUT / "GSE271413_infant_cell_predictions.tsv.gz", sep="\t"
)

log("Sample and cohort LS_L1 proportions")
obs = joint.obs
counts = pd.crosstab([obs.dataset, obs.cohort, obs.sample_id], obs.LS_L1)
props = counts.div(counts.sum(axis=1), axis=0)
assert np.allclose(props.sum(axis=1), 1)
assert counts.to_numpy().sum() == joint.n_obs
counts.to_csv(OUT / "LS_L1_counts_per_sample.tsv", sep="\t")
props.to_csv(OUT / "LS_L1_proportions_per_sample.tsv", sep="\t")
meta_cols = [
    "dataset",
    "cohort",
    "sample_id",
    "Study",
    "Age_in_yrs",
    "Infant_age_group",
    "Stage",
]
sample_metadata = obs[meta_cols].drop_duplicates()
assert not sample_metadata.duplicated(["dataset", "sample_id"]).any()
sample_metadata.to_csv(OUT / "sample_metadata.tsv", sep="\t", index=False)
long = counts.rename_axis(columns="LS_L1").stack().rename("n_cells").reset_index()
long["total_cells"] = long.groupby(["dataset", "sample_id"]).n_cells.transform("sum")
long["proportion"] = long.n_cells / long.total_cells
long["percent"] = long.proportion * 100
long = long.merge(
    sample_metadata, on=["dataset", "cohort", "sample_id"], validate="many_to_one"
)
long.to_csv(OUT / "LS_L1_proportions_per_sample_long.tsv", sep="\t", index=False)
long.groupby(["dataset", "cohort", "LS_L1"], observed=True).agg(
    n_samples=("sample_id", "nunique"),
    mean_percent=("percent", "mean"),
    median_percent=("percent", "median"),
).to_csv(OUT / "LS_L1_sample_mean_cohort_proportions.tsv", sep="\t")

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
markers = [g for g in markers if g in full.var_names]
marker_means = pd.DataFrame(
    {
        c: np.asarray(
            full[is_query & obs.LS_L1.eq(c).to_numpy(), markers].X.mean(axis=0)
        ).ravel()
        for c in sorted(obs.loc[is_query, "LS_L1"].unique())
    },
    index=markers,
).T
marker_means.to_csv(OUT / "query_LS_L1_marker_mean_logexpression.tsv", sep="\t")
support = (
    obs.loc[is_query]
    .groupby("LS_L1", observed=True)
    .agg(
        n_cells=("sample_id", "size"),
        low_support_fraction=("low_reference_support", "mean"),
        mean_vote_fraction=("reference_neighbor_vote_fraction", "mean"),
    )
)
support.to_csv(OUT / "query_label_support.tsv", sep="\t")
# Preserve uncertain cells in the denominator of the sensitivity table.
sensitivity = obs.loc[is_query, ["sample_id", "LS_L1"]].copy()
sensitivity.loc[obs.loc[is_query, "low_reference_support"], "LS_L1"] = "Uncertain"
tab = pd.crosstab(sensitivity.sample_id, sensitivity.LS_L1)
tab.div(tab.sum(axis=1), axis=0).to_csv(
    OUT / "query_support_sensitivity_proportions.tsv", sep="\t"
)
del full

log("Harmony UMAP")
sc.tl.umap(joint, random_state=42, maxiter=100)
sc.settings.figdir = OUT
sc.pl.umap(
    joint,
    color=["dataset", "integration_batch", "LS_L1"],
    show=False,
    save="_harmony_integration.pdf",
    wspace=0.4,
)
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
colors = dict(zip(sorted(obs.LS_L1.unique()), plt.get_cmap("tab20").colors))
for ax, cohort in zip(axes, ["Term", "Preterm"]):
    for label in sorted(obs.LS_L1.unique()):
        m = obs.cohort.eq(cohort) & obs.LS_L1.eq(label)
        z = joint.obsm["X_umap"][m]
        ax.scatter(
            z[:, 0], z[:, 1], s=0.3, label=label, color=colors[label], rasterized=True
        )
    ax.set_title(cohort + ": Harmony integrated LS_L1")
    ax.set_xlabel("Harmony UMAP1")
    ax.set_ylabel("Harmony UMAP2")
axes[1].legend(markerscale=8, bbox_to_anchor=(1, 1))
fig.tight_layout()
fig.savefig(OUT / "harmony_cohort_umap.pdf")
fig.savefig(OUT / "harmony_cohort_umap.png", dpi=180)
plt.close(fig)
joint.uns["label_transfer"] = (
    "Connectivity-weighted vote from original labeled reference neighbors in joint Harmony graph; no query labels used as training annotations."
)
log("Saving integrated and query H5ADs")
joint.write_h5ad(OUT / "merged_infants_scanpy_harmony.h5ad", compression="gzip")
joint[is_query].copy().write_h5ad(
    OUT / "GSE271413_infants_scanpy_harmony.h5ad", compression="gzip"
)
stats = {
    "method": "scanpy.external.pp.harmony_integrate",
    "cells": joint.n_obs,
    "reference_cells": int(is_ref.sum()),
    "query_cells": int(is_query.sum()),
    "batches": joint.obs.integration_batch.value_counts().to_dict(),
    "query_stages": joint.obs.loc[is_query, "Stage"].value_counts().to_dict(),
    "unassigned_query_cells": int(np.sum(predicted == "Unassigned")),
    "low_reference_support_fraction": float(
        obs.loc[is_query, "low_reference_support"].mean()
    ),
    "versions": {
        p: metadata.version(p) for p in ["scanpy", "harmonypy", "anndata", "umap-learn"]
    },
}
(OUT / "run_summary.json").write_text(json.dumps(stats, indent=2))
(OUT / "README.txt").write_text(
    "Separate joint Scanpy + Harmony analysis. Inputs are unmodified. Reference counts from .raw and query counts from .X; query Stage exactly 1 week, 1 month, 2 months. Normalize each full matrix to 10000 counts/cell, log1p, intersect genes, select 3000 batch-aware HVGs, scale (clip 10), joint PCA 50, Harmony, neighbors 50 using X_pca_harmony, UMAP. Batch is reference Study (four levels) or query dataset (one level). No age, cell type or cohort column is supplied to Harmony. Dataset batch remains confounded with cohort, so real cohort effects may be attenuated.\n\n"
    "Label transfer: connectivity-weighted vote from annotated reference neighbors only, using the joint Harmony graph. Reference annotations remain unchanged. Query cells with no labeled reference neighbor or zero counts are Unassigned. Low support means <3 reference neighbors or leading vote fraction <0.6; sensitivity proportions retain these cells as Uncertain. Fractions measure graph agreement, not calibrated probabilities. No custom scikit-learn classifier and no ingest projection after Harmony. Inspect marker means and reference-neighbor support before interpreting rare populations.\n\n"
    "Proportion denominators retain all supplied cells, including Unassigned and QC-flagged cells. No extra filtering or doublet removal. QC flags are <200 genes or >20% mitochondrial counts. Timepoint plots use the user's exact pd.cut bins: [1/12,2/12,4/12,6/12], labels 1-2,3-4,5-6 months, include_lowest=True. Preterm uses original Stage values. Within two months means term first bin versus all three preterm stages. Samples are equally weighted in mean summaries; repeated samples from infants are not independent donors. Term/preterm designations follow the user. Ages and study protocols differ; results are descriptive.\n"
)
log("COMPLETE %s", json.dumps(stats))
