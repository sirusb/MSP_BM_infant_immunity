"""Plot the merged Scanpy Harmony sample proportions; no remapping or label changes."""

from pathlib import Path
import os
import json
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

BASE = Path(os.environ.get("BM_SINGLE_CELL_OUTPUT", Path(__file__).resolve().parent))
OUT = BASE / "grouped_timepoint_proportions"
OUT.mkdir(exist_ok=True)
data = pd.read_csv(BASE / "LS_L1_proportions_per_sample_long.tsv", sep="\t")
types = [
    "B_cells",
    "CD4_Tcells",
    "CD8_Tcells",
    "DCs",
    "HSPC",
    "NK_cells",
    "PCs",
    "gd_Tcells",
    "monocytes",
]
cohort_colors = {"Term": "#3689bd", "Preterm": "#ff934a"}
rng = np.random.default_rng(42)
data["age_months"] = np.where(
    data.cohort.eq("Term"),
    pd.to_numeric(data.Age_in_yrs, errors="coerce") * 12,
    data.Stage.map({"1 week": 7 / (365.25 / 12), "1 month": 1.0, "2 months": 2.0}),
)
term_labels = ["1\u20132 months", "3\u20134 months", "5\u20136 months"]
age_groups = pd.cut(
    pd.to_numeric(data.Age_in_yrs, errors="coerce"),
    bins=[1 / 12, 2 / 12, 4 / 12, 6 / 12],
    labels=term_labels,
    include_lowest=True,
)
data["Infant_age_group"] = age_groups
data["timepoint"] = np.where(
    data.cohort.eq("Term"), age_groups.astype(object), data.Stage
)
data["within_2_months"] = np.where(
    data.cohort.eq("Term"),
    age_groups.eq(term_labels[0]),
    data.Stage.isin(["1 week", "1 month", "2 months"]),
)
keys = ["dataset", "cohort", "sample_id"]
assert not data.duplicated(keys + ["LS_L1"]).any()
assert np.allclose(data.groupby(keys).percent.sum(), 100)
assert (
    data.groupby(keys).LS_L1.nunique().eq(10).all()
), "Absent cell types must remain zero rows"
sample_cols = keys + [
    "Study",
    "Age_in_yrs",
    "Stage",
    "Infant_age_group",
    "age_months",
    "timepoint",
    "total_cells",
    "within_2_months",
]
samples = data[sample_cols].drop_duplicates()
assert not samples.duplicated(keys).any()
assert samples.groupby("cohort").size().to_dict() == {"Preterm": 16, "Term": 36}
assert samples[samples.within_2_months].groupby("cohort").size().to_dict() == {
    "Preterm": 16,
    "Term": 4,
}
term_group_counts = (
    samples[samples.cohort.eq("Term")].timepoint.value_counts().to_dict()
)
assert term_group_counts == dict(zip(term_labels, [4, 7, 5]))
samples[samples.cohort.eq("Term") & samples.timepoint.isna()].to_csv(
    OUT / "term_samples_outside_age_bins.tsv", sep="\t", index=False
)
samples.to_csv(OUT / "sample_timepoints_and_selection.tsv", sep="\t", index=False)
data.to_csv(
    OUT / "merged_scanpy_sample_proportions_with_timepoints.tsv", sep="\t", index=False
)
within = data[data.within_2_months].copy()
within.to_csv(OUT / "within_2_months_sample_proportions.tsv", sep="\t", index=False)


def summarize(frame, groupby):
    s = (
        frame.groupby(groupby, dropna=False)
        .agg(
            n_samples=("sample_id", "nunique"),
            mean_percent=("percent", "mean"),
            median_percent=("percent", "median"),
            sd_percent=("percent", "std"),
            n_cells=("n_cells", "sum"),
            total_cells=("total_cells", "sum"),
        )
        .reset_index()
    )
    s["sem_percent"] = s.sd_percent / np.sqrt(s.n_samples)
    s["pooled_percent"] = s.n_cells / s.total_cells * 100
    return s


grouped = data[data.timepoint.notna()].copy()
time_summary = summarize(grouped, ["dataset", "cohort", "timepoint", "LS_L1"])
time_summary.to_csv(OUT / "timepoint_proportion_summary.tsv", sep="\t", index=False)
summary = summarize(within, ["dataset", "cohort", "LS_L1"])
summary.to_csv(OUT / "within_2_months_cohort_summary.tsv", sep="\t", index=False)
pages = PdfPages(OUT / "immune_cell_proportions_report.pdf")
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
    }
)


def save(fig, name):
    fig.savefig(OUT / (name + ".png"), dpi=180, bbox_inches="tight")
    fig.savefig(OUT / (name + ".pdf"), bbox_inches="tight")
    pages.savefig(fig, bbox_inches="tight")
    plt.close(fig)


def timepoint_grid(frame, cohort, name):
    f = frame[frame.cohort.eq(cohort) & frame.timepoint.notna()]
    order = term_labels if cohort == "Term" else ["1 week", "1 month", "2 months"]
    ns = f[["sample_id", "timepoint"]].drop_duplicates().groupby("timepoint").size()
    fig, axes = plt.subplots(3, 3, figsize=(13, 12))
    for ax, ct in zip(axes.flat, types):
        sub = f[f.LS_L1.eq(ct)]
        means = []
        for pos, tp in enumerate(order):
            values = sub.loc[sub.timepoint.eq(tp), "percent"].to_numpy()
            ax.scatter(
                pos + rng.uniform(-0.14, 0.14, len(values)),
                values,
                s=22,
                color=cohort_colors[cohort],
                alpha=0.8,
                zorder=3,
            )
            means.append(values.mean())
            if len(values) > 1:
                ax.errorbar(
                    pos,
                    values.mean(),
                    yerr=values.std(ddof=1) / np.sqrt(len(values)),
                    fmt="_",
                    color="black",
                    capsize=3,
                    zorder=4,
                )
            else:
                ax.plot(pos, values.mean(), "_", color="black", zorder=4)
        ax.plot(
            range(len(order)),
            means,
            color=cohort_colors[cohort],
            alpha=0.55,
            linewidth=1,
        )
        ax.set_title(ct)
        ax.set_ylabel("Cells per sample (%)")
        ax.set_xticks(
            range(len(order)), [f"{tp}\n(n={ns[tp]})" for tp in order], fontsize=9
        )
        ax.set_xlabel(
            "Infant_age_group (pd.cut)" if cohort == "Term" else "Recorded stage"
        )
        ax.set_ylim(bottom=0)
        ax.grid(axis="y", alpha=0.15)
    fig.suptitle(
        f"{cohort} infants: LS_L1 proportions by dataset time point\nDots = samples; line = sample mean; error bars = SEM where n > 1",
        fontsize=15,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save(fig, name)


timepoint_grid(data, "Term", "term_by_infant_age_group")
timepoint_grid(data, "Preterm", "preterm_by_recorded_timepoint")


def comparison_grid(frame, name, title, note):
    fig, axes = plt.subplots(3, 3, figsize=(13, 11))
    for ax, ct in zip(axes.flat, types):
        for pos, cohort in enumerate(["Term", "Preterm"]):
            vals = frame.loc[
                frame.LS_L1.eq(ct) & frame.cohort.eq(cohort), "percent"
            ].to_numpy()
            ax.boxplot(
                vals,
                positions=[pos],
                widths=0.5,
                showfliers=False,
                medianprops={"color": cohort_colors[cohort], "linewidth": 1.8},
                whiskerprops={"color": "black"},
                capprops={"color": "black"},
            )
            ax.scatter(
                pos + rng.uniform(-0.13, 0.13, len(vals)),
                vals,
                s=23,
                color=cohort_colors[cohort],
                alpha=0.75,
                zorder=3,
            )
        ns = frame[["cohort", "sample_id"]].drop_duplicates().groupby("cohort").size()
        ax.set_xticks(
            [0, 1], [f'Term\n(n={ns["Term"]})', f'Preterm\n(n={ns["Preterm"]})']
        )
        ax.set_title(ct)
        ax.set_ylabel("Cells per sample (%)")
        ax.set_ylim(bottom=0)
        ax.grid(axis="y", alpha=0.15)
    fig.suptitle(title, fontsize=15)
    fig.text(0.5, 0.015, note, ha="center", fontsize=9)
    fig.tight_layout(rect=[0, 0.035, 1, 0.96])
    save(fig, name)


comparison_grid(
    within,
    "term_vs_preterm_within_2_months",
    "Term versus Preterm: samples collected within 2 months",
    "Term: first pd.cut age group (1-2 months). Preterm: 1 week, 1 month, 2 months. Each dot is a sample.",
)

# Direct time-point view restricted to the primary comparison window.
fig, axes = plt.subplots(3, 3, figsize=(15, 12))
groups = (
    within[["cohort", "timepoint", "age_months"]]
    .sort_values(["cohort", "age_months"], ascending=[False, True])
    .drop_duplicates(["cohort", "timepoint"])
)
group_list = list(groups[["cohort", "timepoint"]].itertuples(index=False, name=None))
for ax, ct in zip(axes.flat, types):
    for pos, (cohort, tp) in enumerate(group_list):
        vals = within.loc[
            within.LS_L1.eq(ct) & within.cohort.eq(cohort) & within.timepoint.eq(tp),
            "percent",
        ].to_numpy()
        ax.scatter(
            pos + rng.uniform(-0.12, 0.12, len(vals)),
            vals,
            color=cohort_colors[cohort],
            s=24,
            alpha=0.8,
        )
        ax.plot([pos - 0.2, pos + 0.2], [vals.mean()] * 2, color="black", linewidth=2)
    ax.set_xticks(
        range(len(group_list)),
        [f"{cohort}\n{tp}" for cohort, tp in group_list],
        fontsize=8,
    )
    ax.set_title(ct)
    ax.set_ylabel("Cells per sample (%)")
    ax.set_ylim(bottom=0)
    ax.grid(axis="y", alpha=0.15)
fig.suptitle(
    "Within 2 months: native time points in each cohort\nDots = samples; black bars = sample means",
    fontsize=15,
)
fig.tight_layout(rect=[0, 0, 1, 0.94])
save(fig, "within_2_months_by_native_timepoint")

# General composition comparison: equal sample weights, alongside pooled cell weights.
labels = types + ["Unassigned"]
palette = dict(zip(types, plt.get_cmap("tab10").colors))
palette["Unassigned"] = "#bbbbbb"
fig, axes = plt.subplots(1, 2, figsize=(12, 6))
for ax, col, title in zip(
    axes,
    ["mean_percent", "pooled_percent"],
    ["Within 2 months: equal sample weights", "Within 2 months: pooled cells"],
):
    table = (
        summary.pivot(index="cohort", columns="LS_L1", values=col)
        .reindex(index=["Term", "Preterm"], columns=labels)
        .fillna(0)
    )
    assert np.allclose(table.sum(axis=1), 100)
    table.plot.bar(
        stacked=True, ax=ax, color=[palette[c] for c in labels], legend=False, width=0.6
    )
    ax.set_title(title)
    ax.set_xlabel("")
    ax.set_ylabel("Cells (%)")
    ax.set_ylim(0, 100)
    ax.tick_params(axis="x", rotation=0)
axes[-1].legend(labels, title="LS_L1", bbox_to_anchor=(1.02, 1))
fig.tight_layout()
save(fig, "within_2_months_general_composition")
pages.close()

notes = """Source: merged per-sample LS_L1 proportions from the completed Scanpy Harmony run, not the superseded custom model. No remapping or relabeling. Each dot is one sample; samples are equally weighted in mean summaries. Repeated samples from preterm infants are not independent donors, and no significance tests are claimed.

Term time points use the exact user-specified pd.cut: bins=[1/12,2/12,4/12,6/12], labels=[1-2 months,3-4 months,5-6 months], include_lowest=True, default right=True. No age rounding or bin-boundary changes. The groups contain 4, 7 and 5 term samples, respectively. Twenty term samples fall outside the bins and are listed in term_samples_outside_age_bins.tsv. Preterm retains Stage values 1 week (5 samples), 1 month (7), 2 months (4).

The within-two-months comparison uses the term first pd.cut group (1-2 months), and preterm Stage in [1 week, 1 month, 2 months]. It retains 4 term and 16 preterm samples. As required by the exact bins, 0.17 years is in the 3-4 months group, since it exceeds 2/12. Ages remain different within the comparison window: the youngest term sample is 1.8 months, whereas preterm includes 1 week and 1 month.

All ten labels including Unassigned are retained in proportion denominators. The nine immune populations are displayed in the faceted plots; Unassigned remains visible in composition plots and tables. Absent cell types are explicit zeroes. QC filtering is unchanged from the Scanpy run. Study, age, protocol and repeated sampling can confound cohort comparisons. Cohort designations follow the user's requested term/preterm assignment.

Box plots show median, interquartile range and 1.5-IQR whiskers; every included sample is overlaid. Time-course error bars are SEM. Lines connect sample means for display. Only term samples in the specified bins appear in grouped time-course plots; all cells and labels remain unmodified in source data. This directory supersedes the earlier timepoint_proportions directory for the requested grouped time points.
"""
(OUT / "README.txt").write_text(notes)
result = {
    "status": "PASS",
    "source": "Scanpy Harmony merged sample proportions",
    "total_samples": len(samples),
    "within_2_months_samples": samples[samples.within_2_months]
    .groupby("cohort")
    .size()
    .to_dict(),
    "term_age_group_sample_counts": term_group_counts,
    "term_samples_outside_bins": int(
        (samples.cohort.eq("Term") & samples.timepoint.isna()).sum()
    ),
    "preterm_timepoints": ["1 week", "1 month", "2 months"],
    "checks": [
        "exact user-specified pd.cut bins",
        "unique sample/celltype rows",
        "all sample proportions sum to 100%",
        "zero-count types retained",
        "composition means and pooled totals sum to 100%",
    ],
}
(OUT / "validation.json").write_text(json.dumps(result, indent=2))
print(json.dumps(result, indent=2))
print(
    summary.pivot(index="LS_L1", columns="cohort", values="mean_percent")
    .round(2)
    .to_string()
)
