#!/usr/bin/env python3

from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
import subprocess
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import beta
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.preprocessing import StandardScaler

PANEL_SIZES = [10, 25, 50]
C_GRID = [0.01, 0.1, 1.0, 10.0, 100.0]
ELASTIC_NET_L1_GRID = [0.25, 0.5, 0.75]
LOG_CPM_PSEUDOCOUNT = 0.5
POSITIVE_CLASS = "IPF"
MODEL_LABEL = "Elastic Net Logistic Regression"
SOLVER_TOLERANCE = 1e-4
SOLVER_ITERATION_BUDGETS = [50000, 200000]
SELECTED_PANEL = "inner_selected"
METRIC_NAMES = ["balanced_accuracy", "sensitivity", "specificity", "precision", "accuracy", "roc_auc", "average_precision"]
matplotlib.rcParams["pdf.fonttype"] = 42


def exact_binomial_interval(successes: int, trials: int, alpha: float = 0.05) -> tuple[float, float]:
    if trials == 0:
        return math.nan, math.nan
    lower = 0.0 if successes == 0 else float(beta.ppf(alpha / 2, successes, trials - successes + 1))
    upper = 1.0 if successes == trials else float(beta.ppf(1 - alpha / 2, successes + 1, trials - successes))
    return lower, upper


def get_param_grid() -> list[dict[str, float]]:
    return [
        {"C": c_value, "l1_ratio": l1_ratio}
        for l1_ratio in ELASTIC_NET_L1_GRID
        for c_value in C_GRID
    ]


def format_param_value(value: float) -> str:
    if isinstance(value, float):
        return f"{value:g}"
    return str(value)


def params_to_label(params: dict[str, float]) -> str:
    return ", ".join(f"{key}={format_param_value(value)}" for key, value in params.items())


def expand_param_record(prefix: str, params: dict[str, float]) -> dict[str, float | str]:
    return {
        f"{prefix}_c": params["C"],
        f"{prefix}_l1_ratio": params["l1_ratio"],
        f"{prefix}_param_label": params_to_label(params),
    }


def safe_divide(numerator: float, denominator: float) -> float:
    if denominator == 0:
        return math.nan
    return numerator / denominator


def compute_binary_metrics(y_true: np.ndarray, y_prob: np.ndarray, threshold: float = 0.5) -> dict[str, float]:
    y_true = np.asarray(y_true, dtype=int)
    y_prob = np.asarray(y_prob, dtype=float)
    if (y_true.ndim != 1 or y_prob.shape != y_true.shape or len(y_true) == 0
            or not np.isin(y_true, [0, 1]).all() or not np.isfinite(y_prob).all()
            or np.any((y_prob < 0) | (y_prob > 1))):
        raise ValueError("Invalid binary outcomes or predicted probabilities.")
    y_pred = (y_prob >= threshold).astype(int)

    tp = int(np.sum((y_true == 1) & (y_pred == 1)))
    tn = int(np.sum((y_true == 0) & (y_pred == 0)))
    fp = int(np.sum((y_true == 0) & (y_pred == 1)))
    fn = int(np.sum((y_true == 1) & (y_pred == 0)))

    sensitivity = safe_divide(tp, tp + fn)
    specificity = safe_divide(tn, tn + fp)
    precision = safe_divide(tp, tp + fp)
    fpr = safe_divide(fp, fp + tn)
    fnr = safe_divide(fn, fn + tp)
    accuracy = safe_divide(tp + tn, len(y_true))
    balanced_accuracy = (sensitivity + specificity) / 2

    metrics = {
        "tp": tp,
        "tn": tn,
        "fp": fp,
        "fn": fn,
        "n": int(len(y_true)),
        "n_positive": int(np.sum(y_true == 1)),
        "n_negative": int(np.sum(y_true == 0)),
        "accuracy": accuracy,
        "balanced_accuracy": balanced_accuracy,
        "sensitivity": sensitivity,
        "specificity": specificity,
        "precision": precision,
        "fpr": fpr,
        "fnr": fnr,
    }

    if len(np.unique(y_true)) == 2:
        metrics["roc_auc"] = roc_auc_score(y_true, y_prob)
        metrics["average_precision"] = average_precision_score(y_true, y_prob)
    else:
        metrics["roc_auc"] = math.nan
        metrics["average_precision"] = math.nan

    for name, successes, trials in [
        ("sensitivity", tp, tp + fn), ("specificity", tn, tn + fp),
        ("precision", tp, tp + fp), ("accuracy", tp + tn, len(y_true)),
    ]:
        metrics[f"{name}_ci_low"], metrics[f"{name}_ci_high"] = exact_binomial_interval(successes, trials)
    # Average the Bonferroni-adjusted sensitivity/specificity bounds for the BA interval.
    sensitivity_bounds = exact_binomial_interval(tp, tp + fn, alpha=0.025)
    specificity_bounds = exact_binomial_interval(tn, tn + fp, alpha=0.025)
    metrics["balanced_accuracy_ci_low"] = (sensitivity_bounds[0] + specificity_bounds[0]) / 2
    metrics["balanced_accuracy_ci_high"] = (sensitivity_bounds[1] + specificity_bounds[1]) / 2
    return metrics


def fit_elastic_net_model(
    x_train: pd.DataFrame,
    y_train: pd.Series,
    x_test: pd.DataFrame,
    params: dict[str, float],
) -> tuple[StandardScaler | None, LogisticRegression | None, np.ndarray]:
    if not x_train.index.equals(y_train.index) or set(y_train.unique()) != {0, 1}:
        raise ValueError("Training outcomes must align with donors and contain both classes.")
    if list(x_train.columns) != list(x_test.columns):
        raise ValueError("Training and test feature columns do not match.")
    if x_train.shape[1] == 0:
        return None, None, np.full(len(x_test), 0.5)
    scaler = StandardScaler()
    x_train_scaled = scaler.fit_transform(x_train)
    x_test_scaled = scaler.transform(x_test)

    for budget in SOLVER_ITERATION_BUDGETS:
        model = LogisticRegression(
            penalty="elasticnet", C=float(params["C"]), l1_ratio=float(params["l1_ratio"]),
            class_weight="balanced", solver="saga", max_iter=budget,
            tol=SOLVER_TOLERANCE, random_state=0,
        )
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error", ConvergenceWarning)
                model.fit(x_train_scaled, y_train)
            break
        except ConvergenceWarning:
            if budget == SOLVER_ITERATION_BUDGETS[-1]:
                raise RuntimeError(f"Elastic-net fit did not converge: {params}, {x_train.shape} training matrix")
    y_prob = model.predict_proba(x_test_scaled)[:, 1]
    return scaler, model, y_prob


def choose_tuning_row(tuning: pd.DataFrame, panel_size: int | None = None) -> pd.Series:
    means = tuning[tuning["held_out_inner_study"] == "mean"].copy()
    if panel_size is not None:
        means = means[means["requested_panel_size"] == panel_size]
    if means.empty or not np.isfinite(means["balanced_accuracy"]).all():
        raise ValueError("Every tuning candidate requires finite scores from all inner studies.")
    means["selection_score"] = means["balanced_accuracy"].round(12)
    return means.sort_values(
        ["selection_score", "requested_panel_size", "candidate_c", "candidate_l1_ratio"],
        ascending=[False, True, True, True],
    ).iloc[0]


def choose_elastic_net_params(expr, unit_meta, training_studies, feature_provider) -> pd.DataFrame:
    records = []
    for panel_size in PANEL_SIZES:
        folds = []
        for validation_study in training_studies:
            inner_studies = tuple(study for study in training_studies if study != validation_study)
            panel = feature_provider(inner_studies, panel_size)
            genes = panel["gene_id"].tolist()
            train = unit_meta["GEO"].isin(inner_studies)
            validation = unit_meta["GEO"] == validation_study
            folds.append((validation_study, inner_studies, genes,
                          expr.loc[train, genes], (unit_meta.loc[train, "Condition"] == POSITIVE_CLASS).astype(int),
                          expr.loc[validation, genes], (unit_meta.loc[validation, "Condition"] == POSITIVE_CLASS).astype(int)))
        for params in get_param_grid():
            scores = []
            for study, inner_studies, genes, x_train, y_train, x_validation, y_validation in folds:
                _, _, probabilities = fit_elastic_net_model(x_train, y_train, x_validation, params)
                metrics = compute_binary_metrics(y_validation.to_numpy(), probabilities)
                scores.append(metrics["balanced_accuracy"])
                record = {"held_out_inner_study": study, "training_studies": ";".join(inner_studies),
                          "requested_panel_size": panel_size, "actual_panel_size": len(genes),
                          "n_train_donors": len(y_train), "n_validation": len(y_validation)}
                record.update({name: metrics[name] for name in METRIC_NAMES})
                record.update(expand_param_record("candidate", params))
                records.append(record)
            records.append({"held_out_inner_study": "mean", "training_studies": ";".join(training_studies),
                            "requested_panel_size": panel_size, "actual_panel_size": math.nan,
                            "balanced_accuracy": float(np.mean(scores)), "n_validation": sum(len(fold[-1]) for fold in folds),
                            **expand_param_record("candidate", params)})
    return pd.DataFrame(records)


def aggregate_subject_counts(metadata: pd.DataFrame, counts: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    metadata = metadata.copy()
    if (metadata["Run"].duplicated().any() or not metadata["Subject"].eq(metadata["Donor_ID"]).all()
            or metadata["Donor_ID"].isna().any() or list(metadata["Run"]) != list(counts.columns)):
        raise ValueError("Count columns and canonical donor metadata do not align.")
    grouped = metadata.groupby("Donor_ID", sort=False)
    if (grouped[["GEO", "Condition", "Sex", "Age"]].nunique(dropna=False) != 1).any().any():
        raise ValueError("Inconsistent donor-level covariates.")
    unit_meta = grouped.agg(
        GEO=("GEO", "first"),
        Donor_ID=("Donor_ID", "first"),
        Subject=("Subject", "first"),
        Condition=("Condition", "first"),
        Sex=("Sex", "first"),
        Age=("Age", "first"),
        n_samples=("Run", "size"),
        sample_ids=("Run", lambda x: ";".join(x)),
    )
    unit_meta.index.name = "unit_id"
    counts_by_unit = counts.T.assign(unit_id=metadata["Donor_ID"].to_numpy())
    counts_by_unit = counts_by_unit.groupby("unit_id", sort=False).sum().T
    counts_by_unit = counts_by_unit[unit_meta.index]

    return unit_meta, counts_by_unit


def compute_log_cpm(counts: pd.DataFrame) -> pd.DataFrame:
    library_sizes = counts.sum(axis=0)
    if ((library_sizes <= 0).any() or not np.isfinite(counts.to_numpy()).all()
            or (counts.to_numpy() < 0).any()):
        raise ValueError("Counts must be nonnegative and finite with positive library sizes.")
    cpm = counts.div(library_sizes, axis=1) * 1e6
    return np.log2(cpm + LOG_CPM_PSEUDOCOUNT)


def build_fixed_panels(de_table: pd.DataFrame) -> tuple[dict[str, pd.DataFrame], pd.DataFrame]:
    ranked = de_table.loc[
        (de_table["adj.P.Val"] < 0.05) & (de_table["logFC"].abs() >= 1)
    ].copy()
    ranked["absolute_logFC"] = ranked["logFC"].abs()
    ranked = ranked.sort_values(["P.Value", "absolute_logFC", "gene_id"], ascending=[True, False, True])
    ranked["panel_rank"] = np.arange(1, len(ranked) + 1)

    panels: dict[str, pd.DataFrame] = {}
    records: list[pd.DataFrame] = []

    for panel_size in PANEL_SIZES:
        panel_name = f"top_{panel_size}"
        panel_df = ranked.head(panel_size).copy()
        panel_df["panel_name"] = panel_name
        panels[panel_name] = panel_df
        records.append(panel_df)

    return panels, pd.concat(records, ignore_index=True)


class FoldFeatures:
    def __init__(self, tables_dir: Path, unit_meta: pd.DataFrame, gene_ids: pd.Index):
        self.definitions = pd.read_csv(tables_dir / "fold_feature_definitions.csv")
        self.summary = pd.read_csv(tables_dir / "fold_feature_selection_summary.csv")
        if self.summary["training_studies"].duplicated().any():
            raise ValueError("Duplicate training-set feature summaries.")
        known_genes = set(gene_ids)
        self.panels = {}
        for _, row in self.summary.iterrows():
            studies = tuple(row["training_studies"].split(";"))
            donors = unit_meta[unit_meta["GEO"].isin(studies)]
            panel = self.definitions[self.definitions["training_studies"] == row["training_studies"]].copy()
            panel = panel.sort_values("feature_rank")
            if (set(row["training_donor_ids"].split(";")) != set(donors.index)
                    or int(row["donors"]) != len(donors) or int(row["samples"]) != int(donors["n_samples"].sum())
                    or len(panel) != min(int(row["eligible_DE_genes"]), int(row["max_genes_exported"]))
                    or int(row["max_genes_exported"]) < max(PANEL_SIZES)
                    or not panel["gene_id"].is_unique or not set(panel["gene_id"]).issubset(known_genes)
                    or not np.array_equal(panel["feature_rank"], np.arange(1, len(panel) + 1))
                    or not ((panel["adj.P.Val"] < 0.05) & (panel["logFC"].abs() >= 1)).all()
                    or row["age_model"] != "shared_linear_slope"
                    or row["disease_contrast"] != "equal_sex_disease_average"):
                raise ValueError(f"Inconsistent training-only gene selection: {studies}")
            self.panels[studies] = panel

    def panel(self, training_studies, panel_size):
        return self.panels[tuple(sorted(training_studies))].head(panel_size).copy()


def evaluate_loso(expr: pd.DataFrame, unit_meta: pd.DataFrame, feature_provider, nested: bool):
    studies = sorted(unit_meta["GEO"].unique())
    records, predictions, coefficients, tuning_rows, fit_rows = [], [], [], [], []
    for held_out in studies:
        training = tuple(study for study in studies if study != held_out)
        print(f"{'Nested' if nested else 'Exploratory fixed-signature'} evaluation: testing on {held_out}", flush=True)
        tuning = choose_elastic_net_params(expr, unit_meta, training, feature_provider)
        tuning["outer_held_out_study"] = held_out
        tuning_rows.append(tuning)
        selected = choose_tuning_row(tuning)
        selected_size = int(selected["requested_panel_size"])
        train = unit_meta["GEO"].isin(training)
        test = unit_meta["GEO"] == held_out
        y_train = (unit_meta.loc[train, "Condition"] == POSITIVE_CLASS).astype(int)
        y_test = (unit_meta.loc[test, "Condition"] == POSITIVE_CLASS).astype(int)
        if set(y_test.unique()) != {0, 1}:
            raise ValueError("Each held-out study must contain both donor classes.")
        for size in PANEL_SIZES:
            chosen = choose_tuning_row(tuning, size)
            params = {"C": float(chosen["candidate_c"]), "l1_ratio": float(chosen["candidate_l1_ratio"])}
            panel = feature_provider(training, size)
            genes = panel["gene_id"].tolist()
            scaler, model, probabilities = fit_elastic_net_model(expr.loc[train, genes], y_train, expr.loc[test, genes], params)
            metrics = compute_binary_metrics(y_test.to_numpy(), probabilities)
            metrics.update({"requested_panel_size": size, "panel_size": len(genes), "held_out_study": held_out,
                            "n_train_donors": int(train.sum()), "n_test_donors": int(test.sum()),
                            "inner_macro_balanced_accuracy": float(chosen["balanced_accuracy"]),
                            **expand_param_record("chosen", params)})
            pred = unit_meta.loc[test].copy()
            pred["unit_id"] = pred.index
            pred["y_true"] = y_test.to_numpy()
            pred["predicted_probability_ipf"] = probabilities
            pred["predicted_class"] = np.where(probabilities >= 0.5, "IPF", "Healthy")
            pred["held_out_study"] = held_out
            pred["requested_panel_size"] = size
            pred["panel_size"] = len(genes)
            intercept = 0.0 if model is None else float(model.intercept_[0])
            coef = pd.DataFrame({"gene_id": genes, "gene_label": panel["gene_label"].tolist(),
                "coefficient": [] if model is None else model.coef_.ravel(),
                "training_mean": [] if scaler is None else scaler.mean_,
                "training_scale": [] if scaler is None else scaler.scale_})
            coef["coefficient_log_cpm"] = coef["coefficient"] / coef["training_scale"]
            raw_intercept = intercept - float((coef["coefficient_log_cpm"] * coef["training_mean"]).sum())
            fit_info = {"held_out_study": held_out, "training_studies": ";".join(training),
                "requested_panel_size": size, "panel_size": len(genes),
                "n_train_donors": int(train.sum()), "n_test_donors": int(test.sum()),
                "intercept_scaled": intercept, "intercept_log_cpm": raw_intercept,
                "nonzero_coefficients": 0 if model is None else int(np.count_nonzero(model.coef_)),
                "iterations": 0 if model is None else int(model.n_iter_[0]),
                "iteration_budget": 0 if model is None else model.max_iter,
                "constant_probability_fallback": model is None, **expand_param_record("chosen", params)}
            labels = [f"top_{size}"]
            if nested and size == selected_size:
                labels.append(SELECTED_PANEL)
            for label in labels:
                records.append({**metrics, "panel_name": label})
                pred_copy = pred.copy()
                pred_copy["panel_name"] = label
                for name, value in expand_param_record("chosen", params).items():
                    pred_copy[name] = value
                predictions.append(pred_copy.reset_index(drop=True))
                coef_copy = coef.copy()
                coef_copy["held_out_study"] = held_out
                coef_copy["panel_name"] = label
                coefficients.append(coef_copy)
                fit_rows.append({**fit_info, "panel_name": label})
        print(f"  Selected panel: top {selected_size} genes; "
              f"mean balanced accuracy during tuning: {selected['balanced_accuracy']:.3f}", flush=True)
    return (pd.DataFrame(records), pd.concat(predictions, ignore_index=True),
            pd.concat(coefficients, ignore_index=True), pd.concat(tuning_rows, ignore_index=True), pd.DataFrame(fit_rows))


def panel_order(frame: pd.DataFrame) -> list[str]:
    available = set(frame["panel_name"])
    return [name for name in [SELECTED_PANEL] + [f"top_{n}" for n in PANEL_SIZES] if name in available]


def panel_label(name: str) -> str:
    return "Inner selected" if name == SELECTED_PANEL else name.replace("top_", "") + " genes"


def render_metric_heatmaps(metrics_df: pd.DataFrame, output_path: Path) -> None:
    plot_metrics = ["balanced_accuracy", "sensitivity", "specificity", "precision"]
    panels = panel_order(metrics_df)
    study_order = metrics_df["held_out_study"].drop_duplicates().tolist()

    fig, axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)
    cmap = plt.get_cmap("YlOrRd")

    for ax, metric in zip(axes.flat, plot_metrics):
        pivot = (
            metrics_df.pivot(index="held_out_study", columns="panel_name", values=metric)
            .reindex(index=study_order, columns=panels)
        )
        data = pivot.to_numpy(dtype=float)
        im = ax.imshow(data, vmin=0, vmax=1, cmap=cmap, aspect="auto")
        ax.set_title(metric.replace("_", " ").title())
        ax.set_xticks(np.arange(len(panels)))
        ax.set_xticklabels([panel_label(name) for name in panels], rotation=25, ha="right")
        ax.set_yticks(np.arange(len(study_order)))
        ax.set_yticklabels(study_order)

        for i in range(data.shape[0]):
            for j in range(data.shape[1]):
                value = data[i, j]
                label = "NA" if math.isnan(value) else f"{value:.2f}"
                ax.text(j, i, label, ha="center", va="center", fontsize=10, fontweight="bold",
                        color="white" if value >= 0.7 else "#222222")

        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    fig.suptitle(f"Nested Study-Holdout IPF Classifier Performance\n{MODEL_LABEL}", fontsize=14)
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def render_macro_metric_plot(summary_df: pd.DataFrame, output_path: Path) -> None:
    panels = panel_order(summary_df)
    metric_order = ["balanced_accuracy", "sensitivity", "specificity", "precision"]
    colors = {
        "balanced_accuracy": "#0072B2",
        "sensitivity": "#D55E00",
        "specificity": "#009E73",
        "precision": "#E69F00",
    }

    fig, ax = plt.subplots(figsize=(11, 6))
    x = np.arange(len(panels))
    width = 0.18

    for idx, metric in enumerate(metric_order):
        values = (
            summary_df.set_index("panel_name")
            .reindex(panels)[metric]
            .to_numpy(dtype=float)
        )
        ax.bar(x + (idx - 1.5) * width, values, width=width, label=metric.replace("_", " ").title(), color=colors[metric])

    ax.set_xticks(x)
    ax.set_xticklabels([panel_label(name) for name in panels], rotation=25, ha="right")
    ax.set_ylim(0, 1)
    ax.set_ylabel("Metric value")
    ax.set_title(f"Study-Macro LOSO Metrics\n{MODEL_LABEL}")
    ax.legend(frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.23))
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def summarize_confusion_cells(metrics_df: pd.DataFrame) -> pd.DataFrame:
    cell_order = ["tn", "fp", "fn", "tp"]
    records: list[dict[str, float | int | str]] = []
    denominator_map = {
        "tn": "n_negative",
        "fp": "n_negative",
        "fn": "n_positive",
        "tp": "n_positive",
    }

    for panel_name, panel_metrics in metrics_df.groupby("panel_name", sort=False):
        for cell_name in cell_order:
            denominators = panel_metrics[denominator_map[cell_name]]
            study_percentages = 100 * panel_metrics[cell_name] / denominators
            records.append(
                {
                    "panel_name": panel_name,
                    "cell": cell_name.upper(),
                    "mean_study_pct": float(study_percentages.mean()),
                    "sd_study_pct": float(study_percentages.std(ddof=1)),
                    "n_studies": int(panel_metrics.shape[0]),
                }
            )

    return pd.DataFrame(records)


def render_confusion_summary(confusion_df: pd.DataFrame, output_path: Path) -> None:
    panels = panel_order(confusion_df)
    row_labels = ["True Healthy", "True IPF"]
    col_labels = ["Predicted Healthy", "Predicted IPF"]
    cell_positions = {
        "TN": (0, 0),
        "FP": (0, 1),
        "FN": (1, 0),
        "TP": (1, 1),
    }

    rows = 2 if len(panels) == 4 else 1
    columns = math.ceil(len(panels) / rows)
    fig, axes = plt.subplots(rows, columns, figsize=(6.0 * columns, 4.8 * rows), constrained_layout=True, squeeze=False)
    fig.get_layout_engine().set(w_pad=0.1, h_pad=0.08, wspace=0.15, hspace=0.12)
    cmap = plt.get_cmap("Blues")
    vmax = 100.0

    for ax, panel_name in zip(axes.flat, panels):
        panel_df = confusion_df.loc[confusion_df["panel_name"] == panel_name].copy()
        matrix = np.full((2, 2), np.nan)
        annotation = np.full((2, 2), "", dtype=object)

        for _, row in panel_df.iterrows():
            i, j = cell_positions[row["cell"]]
            matrix[i, j] = row["mean_study_pct"]
            annotation[i, j] = (
                f"{row['cell']}\n"
                f"{row['mean_study_pct']:.1f}% +/- {row['sd_study_pct']:.1f}%"
            )

        im = ax.imshow(matrix, vmin=0, vmax=vmax, cmap=cmap)
        ax.set_xticks(np.arange(2))
        ax.set_xticklabels(col_labels)
        ax.set_yticks(np.arange(2))
        ax.set_yticklabels(row_labels)
        ax.set_title(panel_label(panel_name))

        for i in range(2):
            for j in range(2):
                value = matrix[i, j]
                text_color = "white" if value >= (vmax * 0.55) else "#0b2545"
                ax.text(
                    j,
                    i,
                    annotation[i, j],
                    ha="center",
                    va="center",
                    fontsize=10.5,
                    fontweight="bold",
                    color=text_color,
                )

    fig.colorbar(im, ax=list(axes.flat), fraction=0.035, pad=0.03, label="Mean within-class held-out study percentage")
    fig.suptitle(f"Nested Study-Holdout Confusion Summary\nMean row percentage +/- between-study SD\n{MODEL_LABEL}", fontsize=13)
    fig.savefig(output_path, bbox_inches="tight")
    plt.close(fig)


def write_evaluation(results_dir: Path, result) -> None:
    metrics, predictions, coefficients, tuning, fits = result
    tables = results_dir / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    macro_rows, pooled_rows = [], []
    for name in panel_order(metrics):
        data = metrics[metrics["panel_name"] == name]
        row = {"panel_name": name, "n_studies": len(data), "panel_size_min": data["panel_size"].min(),
               "panel_size_max": data["panel_size"].max(), "held_out_studies": ";".join(data["held_out_study"])}
        for metric in METRIC_NAMES:
            row[metric] = data[metric].mean()
            row[f"{metric}_sd"] = data[metric].std(ddof=1)
            row[f"{metric}_n_studies"] = data[metric].notna().sum()
        macro_rows.append(row)
        selected = predictions[predictions["panel_name"] == name]
        pooled_rows.append({"panel_name": name, **compute_binary_metrics(
            selected["y_true"].to_numpy(), selected["predicted_probability_ipf"].to_numpy())})
    macro = pd.DataFrame(macro_rows)
    pooled = pd.DataFrame(pooled_rows)
    confusion = summarize_confusion_cells(metrics)
    for filename, frame in [
        ("loso_metrics_by_study.csv", metrics), ("loso_predictions_by_subject.csv", predictions),
        ("loso_coefficients.csv", coefficients), ("loso_inner_tuning.csv", tuning),
        ("loso_macro_summary.csv", macro), ("loso_pooled_summary.csv", pooled),
        ("loso_confusion_summary.csv", confusion), ("loso_model_parameters.csv", fits),
    ]:
        frame.to_csv(tables / filename, index=False)


def render_figures(results_dir: Path) -> None:
    tables = results_dir / "tables"
    figures = results_dir / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    render_metric_heatmaps(pd.read_csv(tables / "loso_metrics_by_study.csv"), figures / "loso_metric_heatmaps.pdf")
    render_macro_metric_plot(pd.read_csv(tables / "loso_macro_summary.csv"), figures / "loso_macro_metrics.pdf")
    render_confusion_summary(pd.read_csv(tables / "loso_confusion_summary.csv"), figures / "loso_confusion_summary.pdf")


def feature_fingerprint(script_dir: Path) -> dict:
    paths = ["combined_metadata.csv", "combined_study_matrix.csv", "ensembl_to_gene.csv",
             "ipf_analysis_results/qc/analysis_metadata_used.csv", "ipf_sensitivity_analysis.R"]
    values = {}
    for name in paths:
        with (script_dir / name).open("rb") as stream:
            values[name] = hashlib.file_digest(stream, "sha256").hexdigest()
    return {"sha256": values, "max_genes": max(PANEL_SIZES)}


def main() -> None:
    parser = argparse.ArgumentParser(description="Nested study-holdout elastic-net IPF classification")
    parser.add_argument("--reuse-features", action="store_true", help="Reuse feature tables only if input/code fingerprints match")
    parser.add_argument("--figures-only", action="store_true", help="Render PDFs from the existing nested result tables")
    args = parser.parse_args()
    script_dir = Path(__file__).resolve().parent
    results_dir = script_dir / "ipf_classifier_results"
    tables_dir = results_dir / "tables"
    tables_dir.mkdir(parents=True, exist_ok=True)
    config_path = results_dir / "classifier_configuration.json"
    if args.figures_only:
        if not config_path.exists() or json.loads(config_path.read_text())["status"] != "complete":
            raise ValueError("Complete nested result tables are required before rendering figures.")
        render_figures(results_dir)
        return
    metadata = pd.read_csv(script_dir / "ipf_analysis_results/qc/analysis_metadata_used.csv")
    counts = pd.read_csv(script_dir / "combined_study_matrix.csv", index_col=0)
    if (not metadata["Included_In_Primary_Analysis"].eq(1).all()
            or metadata[["Run", "Donor_ID", "Condition", "Sex", "Age", "GEO"]].isna().any().any()
            or not metadata["Run"].isin(counts.columns).all() or not counts.index.is_unique
            or not metadata["Condition"].isin(["Healthy", "IPF"]).all()):
        raise ValueError("Complete, refreshed donor-aware primary metadata are required.")
    metadata = metadata.sort_values("Run").reset_index(drop=True)
    counts = counts.loc[:, metadata["Run"]]
    unit_meta, unit_counts = aggregate_subject_counts(metadata, counts)
    if unit_meta["GEO"].nunique() != 5:
        raise ValueError("Five studies are required for the specified nested evaluation.")
    # Library-relative expression is computed independently within each donor.
    expr = compute_log_cpm(unit_counts).T
    fingerprint = feature_fingerprint(script_dir)
    if args.reuse_features:
        if not config_path.exists() or json.loads(config_path.read_text())["feature_inputs"] != fingerprint:
            raise ValueError("Feature inputs/code changed; rerun without --reuse-features.")
    else:
        rscript = shutil.which("Rscript")
        if rscript is None:
            raise RuntimeError("Rscript is required for training-fold limma-voom feature selection.")
        expression = (f"source({json.dumps(str(script_dir / 'ipf_sensitivity_analysis.R'))}); "
                      f"run_classifier_feature_selection({json.dumps(str(script_dir))}, "
                      f"{json.dumps(str(tables_dir))}, {max(PANEL_SIZES)}L)")
        subprocess.run([rscript, "-e", expression], cwd=script_dir, check=True)
        if feature_fingerprint(script_dir) != fingerprint:
            raise RuntimeError("Feature inputs or R code changed during execution; rerun with stable inputs.")
    configuration = {
        "status": "features_ready", "feature_inputs": fingerprint,
        "principal_result": SELECTED_PANEL, "candidate_gene_counts": PANEL_SIZES,
        "C_grid": C_GRID, "l1_ratio_grid": ELASTIC_NET_L1_GRID,
        "selection_metric": "mean_inner_study_balanced_accuracy",
        "tie_breaking": "fewer_genes_then_lower_C_then_lower_l1_ratio; scores rounded to 12 decimals",
        "feature_model": "0 + Group + GEO + LibraryLayout + shared_linear_age; donor blocking",
        "feature_contrast": "equal_sex_disease_average", "FDR_cutoff": 0.05,
        "absolute_logFC_cutoff": 1, "fewer_DE_genes_rule": "use all eligible genes without padding",
        "zero_DE_genes_rule": "class-balanced intercept-only probability 0.5",
        "expression": "sum specimen counts per donor; log2(CPM + 0.5) over all count-matrix genes",
        "standardization": "fit on training donors only", "class_weight": "balanced",
        "solver": "saga", "max_iter_budgets": SOLVER_ITERATION_BUDGETS,
        "tolerance": SOLVER_TOLERANCE, "random_state": 0,
        "decision_threshold": 0.5, "donors": len(unit_meta), "samples": len(metadata),
        "intervals": "conditional exact binomial 95%; BA averages 97.5% sensitivity/specificity component bounds",
        "macro_uncertainty": "between-study sample SD",
    }
    config_path.write_text(json.dumps(configuration, indent=2) + "\n")
    features = FoldFeatures(tables_dir, unit_meta, expr.columns)
    unit_meta.to_csv(tables_dir / "subject_level_metadata.csv")
    nested = evaluate_loso(expr, unit_meta, features.panel, nested=True)
    write_evaluation(results_dir, nested)
    # Evaluate pooled-discovery panels in a separate output directory.
    de_table = pd.read_csv(script_dir / "ipf_analysis_results/tables/de_disease_average.csv")
    panels, definitions = build_fixed_panels(de_table)
    definitions.to_csv(tables_dir / "fixed_panel_definitions.csv", index=False)
    exploratory = evaluate_loso(expr, unit_meta, lambda training, size: panels[f"top_{size}"], nested=False)
    write_evaluation(results_dir / "exploratory_fixed_signature", exploratory)
    render_figures(results_dir)
    configuration["status"] = "complete"
    config_path.write_text(json.dumps(configuration, indent=2) + "\n")
    print(f"Wrote nested and exploratory classifier results to {results_dir}", flush=True)


if __name__ == "__main__":
    main()
