"""Restyle the existing Harmony embedding; hide Unassigned cells in the plot."""

import json
from datetime import datetime
from pathlib import Path
import os
import shutil

import h5py
import matplotlib
import numpy as np
from scipy.ndimage import gaussian_filter

matplotlib.use("Agg")
import matplotlib.patheffects as effects
import matplotlib.pyplot as plt

ROOT = Path(os.environ.get("BM_SINGLE_CELL_OUTPUT", Path(__file__).resolve().parent))
PALETTE = {
    "B_cells": "#3969AC",
    "CD4_Tcells": "#6BC4E8",
    "CD8_Tcells": "#11A579",
    "DCs": "#E73F74",
    "HSPC": "#80BA5A",
    "NK_cells": "#E68310",
    "PCs": "#CC503E",
    "gd_Tcells": "#F2B701",
    "monocytes": "#7F3C8D",
}
DISPLAY_NAMES = {
    "B_cells": "B cells",
    "CD4_Tcells": "CD4 T cells",
    "CD8_Tcells": "CD8 T cells",
    "DCs": "DCs",
    "HSPC": "HSPCs",
    "NK_cells": "NK cells",
    "PCs": "Plasma cells",
    "gd_Tcells": "\u03b3\u03b4 T cells",
    "monocytes": "Monocytes",
}


def read_string_column(group, key):
    element = group[key]
    if isinstance(element, h5py.Group):
        categories = element["categories"].asstr()[:]
        codes = element["codes"][:]
        return np.where(codes >= 0, categories[np.maximum(codes, 0)], "")
    return element.asstr()[:]


def dense_label_anchor(points, bounds):
    """Place a label on a dense population rather than between disconnected islands."""
    density, x_edges, y_edges = np.histogram2d(
        points[:, 0], points[:, 1], bins=100, range=bounds
    )
    density = gaussian_filter(density, sigma=1)
    i, j = np.unravel_index(np.argmax(density), density.shape)
    center = np.array(
        [(x_edges[i] + x_edges[i + 1]) / 2, (y_edges[j] + y_edges[j + 1]) / 2]
    )
    return points[np.argmin(np.sum((points - center) ** 2, axis=1))]


with h5py.File(ROOT / "merged_infants_scanpy_harmony.h5ad", "r") as handle:
    coordinates = handle["obsm/X_umap"][:]
    labels = read_string_column(handle["obs"], "LS_L1")
    cohorts = read_string_column(handle["obs"], "cohort")

assigned = np.isin(labels, list(PALETTE))
assert np.isfinite(coordinates).all()
assert set(labels) <= set(PALETTE) | {"Unassigned"}
visible = coordinates[assigned]
low, high = visible.min(axis=0), visible.max(axis=0)
padding = (high - low) * 0.055
bounds = [
    [low[0] - padding[0], high[0] + padding[0]],
    [low[1] - padding[1], high[1] + padding[1]],
]

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "figure.facecolor": "white",
    }
)
fig, axes = plt.subplots(1, 2, figsize=(15, 8), sharex=True, sharey=True)
manifest = {
    "palette": PALETTE,
    "input_embedding": "merged_infants_scanpy_harmony.h5ad:X_umap",
    "excluded_label": "Unassigned",
    "cohorts": {},
}
for ax, cohort in zip(axes, ["Term", "Preterm"]):
    selected = (cohorts == cohort) & assigned
    order = sorted(
        PALETTE, key=lambda name: np.sum(selected & (labels == name)), reverse=True
    )
    anchors = {}
    for name in order:
        points = coordinates[selected & (labels == name)]
        if not len(points):
            continue
        ax.scatter(
            points[:, 0],
            points[:, 1],
            s=0.7,
            color=PALETTE[name],
            alpha=0.88,
            linewidths=0,
            edgecolors="none",
            rasterized=True,
        )
        anchors[name] = dense_label_anchor(points, bounds)
        if cohort == "Preterm" and name == "DCs":
            # Label the distinct DC island shared with the reference panel.
            target = np.array([11.36, 3.05])
            anchors[name] = points[np.argmin(np.sum((points - target) ** 2, axis=1))]
    for name, position in anchors.items():
        text = ax.annotate(
            DISPLAY_NAMES[name],
            xy=position,
            xytext=(0, 6),
            textcoords="offset points",
            ha="center",
            va="center",
            fontsize=11,
            weight="normal",
            color="#222222",
            zorder=10,
        )
        text.set_path_effects(
            [effects.withStroke(linewidth=2.5, foreground="white", alpha=0.98)]
        )
    ax.set_xlim(bounds[0])
    ax.set_ylim(bounds[1])
    ax.set_aspect("equal")
    ax.set_title(
        f"{cohort} | {selected.sum():,} assigned cells",
        fontsize=14,
        weight="bold",
        pad=18,
    )
    ax.set_axis_off()
    # Small coordinate arrows keep the focus on population structure and direct labels.
    for end in [(0.19, 0.055), (0.055, 0.19)]:
        ax.annotate(
            "",
            xy=end,
            xytext=(0.055, 0.055),
            xycoords="axes fraction",
            arrowprops={"arrowstyle": "->", "color": "#666666", "lw": 1},
        )
    ax.text(
        0.12,
        0.015,
        "UMAP1",
        transform=ax.transAxes,
        ha="center",
        color="#555555",
        fontsize=9,
    )
    ax.text(
        0.015,
        0.12,
        "UMAP2",
        transform=ax.transAxes,
        va="center",
        rotation=90,
        color="#555555",
        fontsize=9,
    )
    manifest["cohorts"][cohort] = {
        "plotted_cells": int(selected.sum()),
        "hidden_unassigned_cells": int(
            np.sum((cohorts == cohort) & (labels == "Unassigned"))
        ),
        "cell_type_counts": {
            name: int(np.sum(selected & (labels == name))) for name in PALETTE
        },
        "label_positions": {name: pos.tolist() for name, pos in anchors.items()},
    }

fig.suptitle("Harmony-integrated immune cells", fontsize=17, weight="bold", y=0.98)
fig.subplots_adjust(left=0.02, right=0.98, bottom=0.03, top=0.84, wspace=0.06)
name = "harmony_cohort_umap_labeled_assigned_only"
for extension in ["pdf", "png", "svg"]:
    fig.savefig(
        ROOT / f"{name}.{extension}", dpi=250, bbox_inches="tight", facecolor="white"
    )
plt.close(fig)

backup = ROOT / "plot_backups" / datetime.now().strftime("%Y%m%d_%H%M%S")
backup.mkdir(parents=True, exist_ok=False)
for extension in ["pdf", "png"]:
    previous = ROOT / f"harmony_cohort_umap.{extension}"
    if previous.exists():
        shutil.copy2(previous, backup / previous.name)
    shutil.copy2(ROOT / f"{name}.{extension}", previous)
(ROOT / "harmony_umap_plot_manifest.json").write_text(json.dumps(manifest, indent=2))
print(json.dumps(manifest["cohorts"], indent=2))
