#!/usr/bin/env python3

from __future__ import annotations

import math
import os
import sys
import tempfile
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = BASE_DIR / "study_imbalance_results"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
TARGET_STUDY = "GSE213001"
OTHER_SET = "Other studies"
GROUPS = ["Healthy_female", "Healthy_male", "IPF_female", "IPF_male"]

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "ipf_imbalance_mpl"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
matplotlib.rcParams["pdf.fonttype"] = 42


def ensure_dirs() -> None:
    for path in (RESULTS_DIR, TABLES_DIR, FIGURES_DIR):
        path.mkdir(parents=True, exist_ok=True)


def validate_retained_metadata(metadata, count_columns, primary_metadata) -> pd.DataFrame:
    required = ["Run", "Condition", "Sex", "Age", "GEO", "LibraryLayout", "Subject", "Donor_ID"]
    if not set(required + ["Included_In_Primary_Analysis"]).issubset(metadata.columns):
        raise ValueError("Donor-aware metadata and explicit primary-analysis inclusion flags are required.")
    if (metadata["Run"].duplicated().any() or metadata["Included_In_Primary_Analysis"].isna().any()
            or not metadata["Included_In_Primary_Analysis"].isin([0, 1]).all()):
        raise ValueError("Invalid profile identifiers or inclusion flags.")
    metadata = metadata.loc[metadata["Included_In_Primary_Analysis"] == 1, required].copy()
    if (metadata[required].isna().any().any() or not metadata["Run"].isin(count_columns).all()
            or not metadata["Condition"].isin(["Healthy", "IPF"]).all()
            or not metadata["Sex"].isin(["female", "male"]).all()
            or not metadata["LibraryLayout"].isin(["PAIRED", "SINGLE"]).all()
            or not metadata["Subject"].eq(metadata["Donor_ID"]).all()
            or metadata["Donor_ID"].astype(str).str.strip().eq("").any()):
        raise ValueError("Invalid retained profile/donor covariates.")
    metadata["Age"] = pd.to_numeric(metadata["Age"], errors="raise")
    if not np.isfinite(metadata["Age"]).all():
        raise ValueError("Retained ages must be finite.")
    metadata = metadata.sort_values("Run").reset_index(drop=True)
    if (not set(required).issubset(primary_metadata.columns) or primary_metadata["Run"].duplicated().any()
            or set(metadata["Run"]) != set(primary_metadata["Run"])):
        raise ValueError("The retained cohort differs from the refreshed main analysis.")
    primary_metadata = primary_metadata.set_index("Run").loc[metadata["Run"]].reset_index()
    for column in required:
        if column == "Age":
            equal = np.array_equal(metadata[column], pd.to_numeric(primary_metadata[column]))
        else:
            equal = np.array_equal(metadata[column].astype(str), primary_metadata[column].astype(str))
        if not equal:
            raise ValueError(f"Metadata differ from the main analysis in {column}.")
    if TARGET_STUDY not in set(metadata["GEO"]) or metadata["GEO"].nunique() < 2:
        raise ValueError("Both the target study and other studies are required.")
    metadata["Group"] = metadata["Condition"] + "_" + metadata["Sex"]
    metadata["Set"] = np.where(metadata["GEO"] == TARGET_STUDY, TARGET_STUDY, OTHER_SET)
    metadata["SamplesPerDonor"] = metadata["Donor_ID"].map(metadata["Donor_ID"].value_counts())
    metadata["RepeatedDonor"] = metadata["SamplesPerDonor"].gt(1)
    return metadata


def load_retained_metadata() -> pd.DataFrame:
    return validate_retained_metadata(
        pd.read_csv(BASE_DIR / "combined_metadata.csv"),
        pd.read_csv(BASE_DIR / "combined_study_matrix.csv", nrows=0).columns[1:],
        pd.read_csv(BASE_DIR / "ipf_analysis_results/qc/analysis_metadata_used.csv"),
    )


def build_donor_metadata(metadata: pd.DataFrame) -> pd.DataFrame:
    grouped = metadata.groupby("Donor_ID", sort=False)
    if (grouped[["GEO", "Condition", "Sex", "Age"]].nunique(dropna=False) != 1).any().any():
        raise ValueError("Donor-level demographic covariates are inconsistent.")
    donors = metadata.drop_duplicates("Donor_ID").drop(columns="Run").copy()
    layouts = grouped["LibraryLayout"].agg(lambda x: x.iloc[0] if x.nunique() == 1 else "MIXED")
    donors["LibraryLayout"] = donors["Donor_ID"].map(layouts)
    return donors.reset_index(drop=True)


def pooled_sd(x1: pd.Series, x0: pd.Series) -> float:
    n1 = x1.notna().sum()
    n0 = x0.notna().sum()
    if n1 < 2 or n0 < 2:
        return float("nan")
    var1 = x1.var(ddof=1)
    var0 = x0.var(ddof=1)
    pooled_var = ((n1 - 1) * var1 + (n0 - 1) * var0) / (n1 + n0 - 2)
    if pooled_var <= 0:
        return float("nan")
    return math.sqrt(pooled_var)


def smd_continuous(x1: pd.Series, x0: pd.Series) -> float:
    sd = pooled_sd(x1, x0)
    if np.isnan(sd) or sd == 0:
        return float("nan")
    return (x1.mean() - x0.mean()) / sd


def smd_binary(x1: pd.Series, x0: pd.Series) -> float:
    if len(x1) == 0 or len(x0) == 0:
        return float("nan")
    p1 = x1.mean()
    p0 = x0.mean()
    denom = math.sqrt((p1 * (1 - p1) + p0 * (1 - p0)) / 2)
    if denom == 0:
        return float("nan")
    return (p1 - p0) / denom


def build_composition_summary(metadata: pd.DataFrame, frames: dict, column: str) -> pd.DataFrame:
    rows = []
    levels = sorted(metadata[column].unique()) if column == "GEO" else [TARGET_STUDY, OTHER_SET]
    donors = frames["donor"]
    for unit_type, frame in frames.items():
        for level in levels:
            data = frame.loc[frame[column] == level]
            specimens = metadata.loc[metadata[column] == level]
            people = donors.loc[donors[column] == level]
            row = {
                "unit_type": unit_type, column: level, "n_units": len(data),
                "n_samples": len(specimens), "n_donors": len(people),
                "unit_fraction_of_cohort": len(data) / len(frame),
                "n_repeated_donors": int(people["RepeatedDonor"].sum()),
                "n_samples_from_repeated_donors": int(specimens["RepeatedDonor"].sum()),
                "samples_per_donor_mean": people["SamplesPerDonor"].mean(),
                "samples_per_donor_median": people["SamplesPerDonor"].median(),
                "samples_per_donor_min": people["SamplesPerDonor"].min(),
                "samples_per_donor_max": people["SamplesPerDonor"].max(),
                "n_healthy": int(data["Condition"].eq("Healthy").sum()),
                "n_ipf": int(data["Condition"].eq("IPF").sum()),
                "n_female": int(data["Sex"].eq("female").sum()),
                "n_male": int(data["Sex"].eq("male").sum()),
                "age_mean": data["Age"].mean(), "age_sd": data["Age"].std(ddof=1),
                "age_median": data["Age"].median(), "age_min": data["Age"].min(), "age_max": data["Age"].max(),
            }
            for group in GROUPS:
                row[f"n_{group.lower()}"] = int(data["Group"].eq(group).sum())
            rows.append(row)
    return pd.DataFrame(rows)


def build_binary_imbalance_rows(frames: dict) -> pd.DataFrame:
    rows = []
    for unit_type, frame in frames.items():
        specs = [("Condition", "IPF"), ("Sex", "female")] + [("Group", group) for group in GROUPS]
        specs += [("LibraryLayout", "PAIRED"), ("LibraryLayout", "SINGLE")]
        if frame["LibraryLayout"].eq("MIXED").any():
            specs.append(("LibraryLayout", "MIXED"))
        specs.append(("Repeated sampling", "Multiple specimens per donor"))
        for domain, level in specs:
            indicator = frame["RepeatedDonor"] if domain == "Repeated sampling" else frame[domain].eq(level)
            target = indicator.loc[frame["Set"] == TARGET_STUDY].astype(int)
            other = indicator.loc[frame["Set"] == OTHER_SET].astype(int)
            smd = smd_binary(target, other)
            status = "estimated" if np.isfinite(smd) else "zero_within_set_variance"
            if not len(target) or not len(other):
                status = "empty_comparison_set"
            rows.append({
                "unit_type": unit_type, "variable_type": "binary", "domain": domain, "level": level,
                f"{TARGET_STUDY}_n": int(target.sum()), f"{TARGET_STUDY}_denom": len(target),
                f"{TARGET_STUDY}_prop": target.mean(), "other_n": int(other.sum()),
                "other_denom": len(other), "other_prop": other.mean(),
                "difference_in_proportion": target.mean() - other.mean(),
                "smd": smd, "abs_smd": abs(smd), "smd_status": status,
            })
    return pd.DataFrame(rows).sort_values(["unit_type", "abs_smd", "domain", "level"], ascending=[True, False, True, True])


def build_age_imbalance_rows(frames: dict) -> pd.DataFrame:
    rows = []
    subsets = [("Overall", "All observations"), ("Condition", "Healthy"), ("Condition", "IPF"),
               ("Sex", "female"), ("Sex", "male")] + [("Group", group) for group in GROUPS]
    for unit_type, frame in frames.items():
        for subset, value in subsets:
            selected = frame if subset == "Overall" else frame.loc[frame[subset] == value]
            target = selected.loc[selected["Set"] == TARGET_STUDY, "Age"]
            other = selected.loc[selected["Set"] == OTHER_SET, "Age"]
            smd = smd_continuous(target, other)
            status = "estimated" if np.isfinite(smd) else "zero_pooled_SD"
            if len(target) < 2 or len(other) < 2:
                status = "fewer_than_two_observations_in_a_set"
            rows.append({
                "unit_type": unit_type, "subset": subset, "subset_value": value,
                f"{TARGET_STUDY}_n": len(target), f"{TARGET_STUDY}_mean_age": target.mean(),
                f"{TARGET_STUDY}_sd_age": target.std(ddof=1), f"{TARGET_STUDY}_min_age": target.min(),
                f"{TARGET_STUDY}_max_age": target.max(), "other_n": len(other),
                "other_mean_age": other.mean(), "other_sd_age": other.std(ddof=1),
                "other_min_age": other.min(), "other_max_age": other.max(),
                "mean_difference": target.mean() - other.mean(), "smd": smd,
                "abs_smd": abs(smd), "smd_status": status,
            })
    return pd.DataFrame(rows).sort_values(["unit_type", "abs_smd", "subset", "subset_value"], ascending=[True, False, True, True])


def save_group_tables(frames: dict) -> None:
    for column, stem in [
        ("Condition", "condition_counts"),
        ("Sex", "sex_counts"),
        ("Group", "group_counts"),
        ("LibraryLayout", "library_layout_counts"),
    ]:
        levels = {"Condition": ["Healthy", "IPF"], "Sex": ["female", "male"],
                  "Group": GROUPS, "LibraryLayout": ["PAIRED", "SINGLE", "MIXED"]}[column]
        rows = []
        for unit_type, frame in frames.items():
            for set_name in [TARGET_STUDY, OTHER_SET]:
                data = frame.loc[frame["Set"] == set_name, column]
                rows.append({"unit_type": unit_type, "Set": set_name, "n_units": len(data),
                             **{level: int(data.eq(level).sum()) for level in levels}})
        pd.DataFrame(rows).to_csv(TABLES_DIR / f"{stem}_gse213001_vs_others.csv", index=False)


def make_love_plot(binary_imbalance: pd.DataFrame, age_imbalance: pd.DataFrame) -> None:
    plot_rows = []
    for row in binary_imbalance.itertuples(index=False):
        if row.domain == "LibraryLayout" and row.level == "SINGLE":
            continue
        label = f"{row.domain}: {row.level.replace('_', ' ')}"
        if row.domain == "LibraryLayout":
            label = "Library layout: paired reads" if row.level == "PAIRED" else "Library layout: mixed within donor"
        if row.domain == "Repeated sampling":
            label = "Multiple specimens per donor"
        plot_rows.append(
            {
                "unit_type": row.unit_type,
                "label": label,
                "abs_smd": row.abs_smd,
                "family": "Categorical",
            }
        )
    for row in age_imbalance.itertuples(index=False):
        plot_rows.append(
            {
                "unit_type": row.unit_type,
                "label": "Age: all observations" if row.subset == "Overall" else f"Age: {row.subset_value.replace('_', ' ')}",
                "abs_smd": row.abs_smd,
                "family": "Age",
            }
        )

    plot_df = pd.DataFrame(plot_rows)
    order = plot_df.loc[plot_df["unit_type"].eq("donor")].sort_values(["abs_smd", "label"], na_position="first")["label"]
    limit = plot_df.loc[np.isfinite(plot_df["abs_smd"]), "abs_smd"].max()
    if not np.isfinite(limit) or limit == 0:
        limit = 1.0
    fig, axes = plt.subplots(1, 2, figsize=(15, 9.5), sharex=True, sharey=True, constrained_layout=True)
    for ax, unit_type in zip(axes, ["donor", "specimen"]):
        data = plot_df.loc[plot_df["unit_type"].eq(unit_type)].set_index("label").reindex(order)
        y = np.arange(len(data))
        finite = np.isfinite(data["abs_smd"])
        colors = data["family"].map({"Categorical": "#D55E00", "Age": "#0072B2"})
        ax.hlines(y[finite], 0, data.loc[finite, "abs_smd"], color="#BBBBBB", linewidth=0.8)
        ax.scatter(data.loc[finite, "abs_smd"], y[finite], c=colors[finite], s=44, zorder=3)
        for i, value in enumerate(data["abs_smd"]):
            ax.text(value + 0.025 if np.isfinite(value) else 0.025, i,
                    f"{value:.2f}" if np.isfinite(value) else "Not estimable", va="center", fontsize=9)
        ax.set_yticks(y, data.index, fontsize=10)
        ax.set_xlim(0, limit * 1.18 + 0.08)
        ax.grid(axis="x", color="#EEEEEE")
        ax.set_axisbelow(True)
        ax.set_xlabel("Absolute standardized mean difference")
        title = "Donor level" if unit_type == "donor" else "Specimen level"
        source = binary_imbalance.loc[binary_imbalance["unit_type"].eq(unit_type)].iloc[0]
        ax.set_title(f"{title}\n{TARGET_STUDY}: {source[f'{TARGET_STUDY}_denom']}; other studies: {source['other_denom']}", fontsize=12)
    fig.suptitle(f"{TARGET_STUDY} versus pooled other studies", fontsize=15)
    fig.legend(handles=[
        Line2D([], [], marker="o", linestyle="none", color="#0072B2", label="Age"),
        Line2D([], [], marker="o", linestyle="none", color="#D55E00", label="Categorical composition"),
    ], loc="outside lower center", ncol=2, frameon=False)
    fig.savefig(FIGURES_DIR / "gse213001_vs_others_love_plot.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    ensure_dirs()
    metadata = load_retained_metadata()
    frames = {"donor": build_donor_metadata(metadata), "specimen": metadata}
    metadata.to_csv(TABLES_DIR / "retained_metadata_with_sets.csv", index=False)

    study_summary = build_composition_summary(metadata, frames, "GEO")
    study_summary.to_csv(TABLES_DIR / "study_level_demographics.csv", index=False)

    set_summary = build_composition_summary(metadata, frames, "Set")
    set_summary.to_csv(TABLES_DIR / "gse213001_vs_others_summary.csv", index=False)

    save_group_tables(frames)

    binary_imbalance = build_binary_imbalance_rows(frames)
    binary_imbalance.to_csv(TABLES_DIR / "categorical_imbalance_metrics.csv", index=False)

    age_imbalance = build_age_imbalance_rows(frames)
    age_imbalance.to_csv(TABLES_DIR / "age_imbalance_metrics.csv", index=False)

    make_love_plot(binary_imbalance, age_imbalance)

    print(f"Wrote study imbalance results to {RESULTS_DIR}")
    print(f"Cohort: {len(metadata)} specimens from {len(frames['donor'])} donors")
    print(f"Runtime: Python {sys.version.split()[0]}; NumPy {np.__version__}; "
          f"pandas {pd.__version__}; Matplotlib {matplotlib.__version__}")


if __name__ == "__main__":
    main()
