#!/usr/bin/env python3
"""
Sesame TF machine-learning pipeline (hybrid/consensus, NOT stacking).

Predictive task: 4-class sample classification using VST expression of expressed TF genes:
    WS_CK0, WS_S36, WT_CK0, WT_S36

Models:
    1) Elastic-net / L1 Logistic Regression
    2) Linear SVM
    3) Random Forest

Validation:
    Repeated stratified 3-fold outer CV + 2-fold inner tuning.
    Fixed-parameter permutation sanity tests are reported separately.

Feature ranking:
    Fold-wise model importance + top-K stability -> model scores -> consensus score.

Important:
    Biological DEG/interaction annotations are merged only AFTER predictive evaluation.
    They are not used to select ML features before CV, avoiding supervised leakage.
"""

from __future__ import annotations

import os
os.environ.setdefault("MPLBACKEND", "Agg")

import argparse
import json
import logging
import math
import platform
import sys
import warnings
from collections import Counter, defaultdict
from pathlib import Path

import joblib
import matplotlib
matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy
from scipy.stats import rankdata, spearmanr
import sklearn
from sklearn.base import clone
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
)
from sklearn.model_selection import (
    GridSearchCV,
    RepeatedStratifiedKFold,
    StratifiedKFold,
    cross_val_score,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC

warnings.filterwarnings("ignore", category=ConvergenceWarning)
warnings.filterwarnings("ignore", category=FutureWarning, module=r"sklearn\.linear_model")

ROOT = Path(__file__).resolve().parent


def load_config(path: Path) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def setup_logging() -> None:
    log_path = ROOT / "ml_pipeline.log"
    handlers = [logging.FileHandler(log_path, mode="w", encoding="utf-8"), logging.StreamHandler(sys.stdout)]
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=handlers,
        force=True,
    )
    logging.getLogger("fontTools").setLevel(logging.WARNING)
    logging.getLogger("matplotlib").setLevel(logging.WARNING)


def ensure_dirs() -> None:
    for d in [
        "01_data_QC", "02_nested_CV", "03_model_importance", "04_consensus_ranking",
        "05_biological_integration", "06_figures", "07_report_tables", "08_models"
    ]:
        (ROOT / d).mkdir(parents=True, exist_ok=True)


def read_inputs(cfg: dict):
    inp = ROOT / "00_input"
    expr = pd.read_csv(inp / cfg["files"]["expression_matrix"])
    meta = pd.read_csv(inp / cfg["files"]["metadata"])
    stats = pd.read_csv(inp / cfg["files"]["expression_statistics"])
    master = pd.read_csv(inp / cfg["files"]["tf_master_table"], sep="\t")

    if "Gene_ID" not in expr.columns:
        raise ValueError("Expression matrix must have a Gene_ID column.")
    if expr["Gene_ID"].duplicated().any():
        raise ValueError("Duplicate Gene_ID values found in expression matrix.")
    if "Run" not in meta.columns or "group" not in meta.columns:
        raise ValueError("metadata.csv must contain Run and group columns.")

    sample_cols = [c for c in expr.columns if c != "Gene_ID"]
    meta_runs = meta["Run"].astype(str).tolist()
    missing = [s for s in meta_runs if s not in sample_cols]
    extra = [s for s in sample_cols if s not in meta_runs]
    if missing:
        raise ValueError(f"Samples in metadata but missing from expression matrix: {missing}")
    if extra:
        logging.warning("Expression matrix has sample columns not in metadata; they will be ignored: %s", extra)

    meta = meta.set_index("Run").loc[meta_runs].reset_index()
    expr = expr[["Gene_ID"] + meta_runs].copy()

    # genes x samples -> samples x genes
    gene_ids = expr["Gene_ID"].astype(str).to_numpy()
    Xdf = expr.set_index("Gene_ID").T.astype(float)
    Xdf = Xdf.loc[meta_runs]
    y = meta["group"].astype(str).to_numpy()

    expected = cfg["analysis"]["class_order"]
    got = list(pd.Series(y).value_counts().sort_index().index)
    for c in expected:
        if c not in set(y):
            raise ValueError(f"Expected class {c} not found. Found: {sorted(set(y))}")

    # Constant feature removal is unsupervised; record transparently.
    var = Xdf.var(axis=0, ddof=0)
    constant = var[var <= 1e-12].index.tolist()
    if constant:
        logging.warning("Removing %d constant TF features.", len(constant))
        Xdf = Xdf.drop(columns=constant)
    gene_ids = Xdf.columns.astype(str).to_numpy()

    return Xdf, y, meta, stats, master, constant


def journal_rcparams(cfg: dict) -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 9,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "axes.linewidth": 0.8,
        "lines.linewidth": 1.0,
        "figure.dpi": 120,
        "savefig.dpi": int(cfg["figures"]["png_dpi"]),
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def savefig(fig, stem: str, cfg: dict) -> None:
    out = ROOT / "06_figures"
    fig.savefig(out / f"{stem}.png", dpi=int(cfg["figures"]["png_dpi"]), bbox_inches="tight")
    if cfg["figures"].get("save_pdf", True):
        fig.savefig(out / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def plot_pca(Xdf: pd.DataFrame, meta: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    pca = PCA(n_components=2)
    coords = pca.fit_transform(Xdf.to_numpy())
    pca_df = meta[["Run", "sample_id", "group", "genotype_label", "treatment"]].copy()
    pca_df["PC1"] = coords[:, 0]
    pca_df["PC2"] = coords[:, 1]
    pca_df.to_csv(ROOT / "01_data_QC" / "ML_input_PCA_coordinates.csv", index=False)

    fig, ax = plt.subplots(figsize=(3.45, 3.0))
    markers = {"WS_CK0": "o", "WS_S36": "s", "WT_CK0": "^", "WT_S36": "D"}
    for grp in cfg["analysis"]["class_order"]:
        sub = pca_df[pca_df["group"] == grp]
        ax.scatter(sub["PC1"], sub["PC2"], s=32, marker=markers.get(grp, "o"), label=grp)
        for _, r in sub.iterrows():
            ax.annotate(str(r["sample_id"]), (r["PC1"], r["PC2"]), xytext=(3, 2), textcoords="offset points", fontsize=5.5)
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)")
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)")
    ax.set_title("VST TF-expression PCA")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, ncol=2)
    savefig(fig, "Fig01_ML_input_PCA", cfg)
    return pca_df


def make_estimators(cfg: dict, seed: int):
    common_njobs = int(cfg["analysis"].get("n_jobs", -1))

    lr = Pipeline([
        ("scale", StandardScaler()),
        ("clf", LogisticRegression(
            solver="saga", penalty="elasticnet", max_iter=int(cfg["models"]["LR"]["max_iter"]),
            class_weight="balanced", random_state=seed
        )),
    ])
    lr_grid = {
        "clf__C": cfg["models"]["LR"]["C_grid"],
        "clf__l1_ratio": cfg["models"]["LR"]["l1_ratio_grid"],
    }

    svm = Pipeline([
        ("scale", StandardScaler()),
        ("clf", LinearSVC(
            class_weight="balanced", dual="auto", max_iter=int(cfg["models"]["SVM"]["max_iter"]),
            random_state=seed
        )),
    ])
    svm_grid = {"clf__C": cfg["models"]["SVM"]["C_grid"]}

    rf = RandomForestClassifier(
        n_estimators=int(cfg["models"]["RF"]["n_estimators"]),
        class_weight="balanced_subsample",
        random_state=seed,
        n_jobs=1,
    )
    rf_grid = {
        "max_features": cfg["models"]["RF"]["max_features_grid"],
        "min_samples_leaf": cfg["models"]["RF"]["min_samples_leaf_grid"],
        "max_depth": cfg["models"]["RF"]["max_depth_grid"],
    }
    return {"LR": (lr, lr_grid), "SVM": (svm, svm_grid), "RF": (rf, rf_grid)}


def model_importance(name: str, fitted, n_features: int) -> np.ndarray:
    if name == "LR":
        coef = fitted.named_steps["clf"].coef_
        imp = np.mean(np.abs(coef), axis=0)
    elif name == "SVM":
        coef = fitted.named_steps["clf"].coef_
        imp = np.mean(np.abs(coef), axis=0)
    elif name == "RF":
        imp = fitted.feature_importances_
    else:
        raise KeyError(name)
    imp = np.asarray(imp, dtype=float)
    if imp.shape[0] != n_features:
        raise RuntimeError(f"Importance length mismatch for {name}: {imp.shape[0]} != {n_features}")
    s = np.nansum(imp)
    if s > 0:
        imp = imp / s
    return imp


def nested_cv(Xdf: pd.DataFrame, y: np.ndarray, cfg: dict):
    X = Xdf.to_numpy(dtype=float)
    features = Xdf.columns.astype(str).tolist()
    nfeat = len(features)
    outer_splits = int(cfg["analysis"]["outer_splits"])
    repeats = int(cfg["analysis"]["outer_repeats"])
    seed0 = int(cfg["analysis"]["random_seed"])
    top_k = min(int(cfg["analysis"]["stability_top_k"]), nfeat)
    n_jobs = int(cfg["analysis"].get("n_jobs", -1))

    cv = RepeatedStratifiedKFold(n_splits=outer_splits, n_repeats=repeats, random_state=seed0)

    metrics_rows = []
    pred_rows = []
    param_rows = []
    importances = {m: [] for m in ["LR", "SVM", "RF"]}
    top_masks = {m: [] for m in ["LR", "SVM", "RF"]}
    lr_nonzero_masks = []

    n_total = outer_splits * repeats
    for split_idx, (tr, te) in enumerate(cv.split(X, y)):
        repeat = split_idx // outer_splits + 1
        fold = split_idx % outer_splits + 1
        seed = seed0 + split_idx
        logging.info("Outer CV %d/%d (repeat=%d fold=%d)", split_idx + 1, n_total, repeat, fold)
        inner = StratifiedKFold(n_splits=int(cfg["analysis"]["inner_splits"]), shuffle=True, random_state=seed)
        estimators = make_estimators(cfg, seed)

        for name, (est, grid) in estimators.items():
            gs = GridSearchCV(
                estimator=est,
                param_grid=grid,
                scoring="balanced_accuracy",
                cv=inner,
                n_jobs=n_jobs,
                refit=True,
                error_score="raise",
                return_train_score=False,
            )
            gs.fit(X[tr], y[tr])
            yp = gs.predict(X[te])
            metrics_rows.append({
                "model": name, "repeat": repeat, "fold": fold,
                "accuracy": accuracy_score(y[te], yp),
                "balanced_accuracy": balanced_accuracy_score(y[te], yp),
                "f1_macro": f1_score(y[te], yp, average="macro", zero_division=0),
                "inner_best_balanced_accuracy": gs.best_score_,
            })
            for idx_local, sample_index in enumerate(te):
                pred_rows.append({
                    "model": name, "repeat": repeat, "fold": fold,
                    "sample_index": int(sample_index),
                    "true_class": y[sample_index], "predicted_class": yp[idx_local],
                    "correct": bool(yp[idx_local] == y[sample_index]),
                })
            prow = {"model": name, "repeat": repeat, "fold": fold, "inner_best_score": gs.best_score_}
            for k, v in gs.best_params_.items():
                prow[k] = v
            param_rows.append(prow)

            imp = model_importance(name, gs.best_estimator_, nfeat)
            importances[name].append(imp)
            order = np.argsort(-imp)
            mask = np.zeros(nfeat, dtype=float)
            mask[order[:top_k]] = 1.0
            top_masks[name].append(mask)
            if name == "LR":
                coef = gs.best_estimator_.named_steps["clf"].coef_
                lr_nonzero_masks.append((np.mean(np.abs(coef), axis=0) > 1e-12).astype(float))

    metrics = pd.DataFrame(metrics_rows)
    preds = pd.DataFrame(pred_rows)
    params = pd.DataFrame(param_rows)
    metrics.to_csv(ROOT / "02_nested_CV" / "nested_CV_fold_metrics.csv", index=False)
    preds.to_csv(ROOT / "02_nested_CV" / "nested_CV_out_of_fold_predictions.csv", index=False)
    params.to_csv(ROOT / "02_nested_CV" / "nested_CV_best_parameters_by_fold.csv", index=False)

    summaries = []
    importance_tables = {}
    for name in ["LR", "SVM", "RF"]:
        arr = np.vstack(importances[name])
        tarr = np.vstack(top_masks[name])
        mean_imp = arr.mean(axis=0)
        med_imp = np.median(arr, axis=0)
        sd_imp = arr.std(axis=0, ddof=1) if arr.shape[0] > 1 else np.zeros(nfeat)
        freq = tarr.mean(axis=0)
        rank_score = 1.0 - (rankdata(-mean_imp, method="average") - 1.0) / max(nfeat - 1, 1)
        model_score = 0.65 * rank_score + 0.35 * freq
        tab = pd.DataFrame({
            "Gene_ID": features,
            f"{name}_mean_importance": mean_imp,
            f"{name}_median_importance": med_imp,
            f"{name}_sd_importance": sd_imp,
            f"{name}_top{top_k}_frequency": freq,
            f"{name}_rank_score": rank_score,
            f"{name}_stability_score": model_score,
        })
        if name == "LR":
            tab["LR_nonzero_frequency"] = np.vstack(lr_nonzero_masks).mean(axis=0)
        tab = tab.sort_values(f"{name}_stability_score", ascending=False).reset_index(drop=True)
        tab[f"{name}_rank"] = np.arange(1, len(tab) + 1)
        tab.to_csv(ROOT / "03_model_importance" / f"{name}_feature_importance_stability.csv", index=False)
        importance_tables[name] = tab

    perf = metrics.groupby("model").agg(
        n_outer_folds=("balanced_accuracy", "size"),
        accuracy_mean=("accuracy", "mean"), accuracy_sd=("accuracy", "std"),
        balanced_accuracy_mean=("balanced_accuracy", "mean"), balanced_accuracy_sd=("balanced_accuracy", "std"),
        f1_macro_mean=("f1_macro", "mean"), f1_macro_sd=("f1_macro", "std"),
    ).reset_index()
    perf.to_csv(ROOT / "07_report_tables" / "Table_ML_nested_CV_performance_summary.csv", index=False)
    return metrics, preds, params, importance_tables


def consensus_ranking(importance_tables: dict, master: pd.DataFrame, stats: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    merged = None
    for name, tab in importance_tables.items():
        keep = [c for c in tab.columns if c == "Gene_ID" or c.startswith(name + "_")]
        sub = tab[keep].copy()
        merged = sub if merged is None else merged.merge(sub, on="Gene_ID", how="outer")

    score_cols = ["LR_stability_score", "SVM_stability_score", "RF_stability_score"]
    merged["ML_consensus_score"] = merged[score_cols].mean(axis=1)
    merged["ML_consensus_rank"] = merged["ML_consensus_score"].rank(ascending=False, method="min").astype(int)
    merged["models_top30_count"] = 0
    for m in ["LR", "SVM", "RF"]:
        freq_col = [c for c in merged.columns if c.startswith(m + "_top") and c.endswith("_frequency")][0]
        # Strong stability = appears in top-K in >=50% outer folds.
        merged["models_top30_count"] += (merged[freq_col] >= 0.5).astype(int)

    annot = master[[c for c in ["Gene_ID", "New_name", "Family", "Protein_ID", "Transcript_ID", "Chr"] if c in master.columns]].copy()
    merged = merged.merge(annot, on="Gene_ID", how="left")
    merged = merged.sort_values(["ML_consensus_rank", "Gene_ID"]).reset_index(drop=True)
    merged.to_csv(ROOT / "04_consensus_ranking" / "ML_consensus_ranking_all_expressed_TFs.csv", index=False)
    merged.head(50).to_csv(ROOT / "04_consensus_ranking" / "ML_consensus_top50_TFs.csv", index=False)

    # Model rank agreement table.
    rank_cols = ["LR_rank", "SVM_rank", "RF_rank"]
    corr = merged[rank_cols].corr(method="spearman")
    corr.to_csv(ROOT / "04_consensus_ranking" / "model_rank_spearman_correlation.csv")
    return merged


def biological_integration(cons: pd.DataFrame, stats: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    # Keep post-hoc: no biological labels were used inside CV.
    s = stats.copy()
    keep = [
        "Gene_ID", "WS_log2FoldChange", "WS_padj", "WT_log2FoldChange", "WT_padj",
        "Interaction_log2FoldChange", "Interaction_padj", "WS_significant", "WT_significant",
        "Interaction_significant", "Category", "WT_minus_WS_log2FC",
        "Common_WT_stronger_same_direction", "WT_differential_response_supported",
    ]
    keep = [c for c in keep if c in s.columns]
    out = cons.merge(s[keep], on="Gene_ID", how="left")

    out["Interaction_FDR_support"] = pd.to_numeric(out.get("Interaction_padj"), errors="coerce") < float(cfg["biology"]["interaction_fdr"])
    out["Tolerance_candidate_eligible"] = (
        (out.get("Category", "") == "WT-specific") |
        (out.get("Common_WT_stronger_same_direction", False).fillna(False).astype(bool))
    )

    # Sort candidates WITHOUT inventing a pseudo-biological weighted score.
    # Primary = ML rank; biological fields are transparent tie-break/support columns.
    out = out.sort_values(["ML_consensus_rank", "Gene_ID"]).reset_index(drop=True)
    out.to_csv(ROOT / "05_biological_integration" / "ML_ranking_with_expression_and_interaction_support.csv", index=False)

    eligible = out[out["Tolerance_candidate_eligible"]].copy()
    eligible.to_csv(ROOT / "05_biological_integration" / "tolerance_eligible_TFs_ranked_by_ML.csv", index=False)

    topn = int(cfg["biology"]["shortlist_per_family"])
    shortlist_parts = []
    provisional_parts = []
    for fam in cfg["biology"]["family_order"]:
        fam_df = eligible[eligible["Family"] == fam].sort_values("ML_consensus_rank").copy()
        shortlist_parts.append(fam_df.head(topn))
        provisional_parts.append(fam_df.head(2))
    shortlist = pd.concat(shortlist_parts, ignore_index=True) if shortlist_parts else pd.DataFrame()
    provisional = pd.concat(provisional_parts, ignore_index=True) if provisional_parts else pd.DataFrame()
    shortlist.to_csv(ROOT / "05_biological_integration" / f"ML_shortlist_top{topn}_each_family_PRE_PATHWAY.csv", index=False)
    provisional.to_csv(ROOT / "05_biological_integration" / "ML_provisional_top2_each_family_PRE_PATHWAY_NOT_FINAL.csv", index=False)

    note = (
        "IMPORTANT: These are pre-pathway ML shortlists, not final hub genes.\n"
        "Final 2+2+2 genes must be decided only after GO/KEGG, marker-gene, and network evidence are added.\n"
        "Predictive CV used all expressed TF features and did NOT pre-filter by DEG significance.\n"
    )
    (ROOT / "05_biological_integration" / "READ_ME_BEFORE_USING_CANDIDATES.txt").write_text(note, encoding="utf-8")
    return out


def permutation_sanity(Xdf: pd.DataFrame, y: np.ndarray, cfg: dict) -> pd.DataFrame:
    """Permutation sanity tests on pre-specified fixed pipelines, separate from nested-CV performance."""
    X = Xdf.to_numpy(float)
    seed = int(cfg["analysis"]["random_seed"])
    n_perm = int(cfg["analysis"]["n_permutations"])
    n_jobs = int(cfg["analysis"].get("n_jobs", -1))
    cv = StratifiedKFold(n_splits=int(cfg["analysis"]["outer_splits"]), shuffle=True, random_state=seed)

    fixed = {
        "LR": Pipeline([
            ("scale", StandardScaler()),
            ("clf", LogisticRegression(solver="saga", penalty="elasticnet", l1_ratio=0.8, C=1.0,
                                       max_iter=int(cfg["models"]["LR"]["max_iter"]),
                                       class_weight="balanced", random_state=seed)),
        ]),
        "SVM": Pipeline([
            ("scale", StandardScaler()),
            ("clf", LinearSVC(C=1.0, class_weight="balanced", dual="auto",
                              max_iter=int(cfg["models"]["SVM"]["max_iter"]), random_state=seed)),
        ]),
        "RF": RandomForestClassifier(
            n_estimators=int(cfg["models"]["RF"]["n_estimators"]), max_features="sqrt",
            min_samples_leaf=1, max_depth=None, class_weight="balanced_subsample",
            random_state=seed, n_jobs=1,
        ),
    }
    rows = []
    rng = np.random.default_rng(seed)
    for name, est in fixed.items():
        logging.info("Permutation sanity test: %s (%d permutations)", name, n_perm)
        observed = float(np.mean(cross_val_score(est, X, y, cv=cv, scoring="balanced_accuracy", n_jobs=n_jobs)))
        null = np.empty(n_perm, dtype=float)
        for i in range(n_perm):
            yp = rng.permutation(y)
            null[i] = float(np.mean(cross_val_score(est, X, yp, cv=cv, scoring="balanced_accuracy", n_jobs=n_jobs)))
        p = (1.0 + float(np.sum(null >= observed))) / (n_perm + 1.0)
        for val in null:
            rows.append({"model": name, "type": "permuted", "balanced_accuracy": val, "observed_score": observed, "empirical_p": p})
        rows.append({"model": name, "type": "observed", "balanced_accuracy": observed, "observed_score": observed, "empirical_p": p})
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "02_nested_CV" / "fixed_model_permutation_sanity_test.csv", index=False)
    summ = df.groupby("model").agg(
        observed_score=("observed_score", "first"), empirical_p=("empirical_p", "first"),
        null_mean=("balanced_accuracy", lambda s: float(np.mean(s.iloc[:-1])) if len(s) > 1 else np.nan),
    ).reset_index()
    summ.to_csv(ROOT / "07_report_tables" / "Table_permutation_sanity_summary.csv", index=False)
    return df


def fit_full_models(Xdf: pd.DataFrame, y: np.ndarray, cfg: dict) -> pd.DataFrame:
    """Fit tuned models on all samples for reproducibility only; do NOT report these fits as performance estimates."""
    X = Xdf.to_numpy(float)
    seed = int(cfg["analysis"]["random_seed"])
    inner = StratifiedKFold(n_splits=3, shuffle=True, random_state=seed)
    rows = []
    for name, (est, grid) in make_estimators(cfg, seed).items():
        logging.info("Fitting full-data reproducibility model: %s", name)
        gs = GridSearchCV(est, grid, scoring="balanced_accuracy", cv=inner,
                          n_jobs=int(cfg["analysis"].get("n_jobs", -1)), refit=True, error_score="raise")
        gs.fit(X, y)
        joblib.dump({"model": gs.best_estimator_, "feature_order": Xdf.columns.tolist(), "class_order": sorted(set(y))},
                    ROOT / "08_models" / f"{name}_full_data_model.joblib")
        row = {"model": name, "CV_used_for_parameter_choice_only": gs.best_score_}
        row.update(gs.best_params_)
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "07_report_tables" / "Table_full_data_model_parameters_NOT_performance.csv", index=False)
    return df


def make_figures(metrics: pd.DataFrame, preds: pd.DataFrame, cons: pd.DataFrame, integ: pd.DataFrame,
                 perm: pd.DataFrame, meta: pd.DataFrame, cfg: dict):
    classes = cfg["analysis"]["class_order"]
    chance = 1.0 / len(classes)

    # Fig 02: nested CV performance distributions
    fig, ax = plt.subplots(figsize=(3.45, 3.0))
    models = ["LR", "SVM", "RF"]
    data = [metrics.loc[metrics.model == m, "balanced_accuracy"].to_numpy() for m in models]
    ax.boxplot(data, tick_labels=models, widths=0.55, showfliers=False)
    rng = np.random.default_rng(123)
    for i, vals in enumerate(data, start=1):
        x = i + rng.normal(0, 0.035, size=len(vals))
        ax.scatter(x, vals, s=8, alpha=0.45)
    ax.axhline(chance, linestyle="--", linewidth=0.8, label=f"Chance = {chance:.2f}")
    ax.set_ylabel("Outer-CV balanced accuracy")
    ax.set_title("Repeated nested cross-validation")
    ax.set_ylim(0, 1.04)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="lower right")
    savefig(fig, "Fig02_nestedCV_balanced_accuracy", cfg)

    # Fig 03a-c: pooled normalized confusion matrix for each model (separate figures).
    for suffix, m in zip(["a", "b", "c"], models):
        sub = preds[preds.model == m]
        cm = confusion_matrix(sub.true_class, sub.predicted_class, labels=classes, normalize="true")
        fig, ax = plt.subplots(figsize=(3.0, 2.8))
        im = ax.imshow(cm, vmin=0, vmax=1)
        for i in range(cm.shape[0]):
            for j in range(cm.shape[1]):
                ax.text(j, i, f"{cm[i,j]:.2f}", ha="center", va="center", fontsize=6)
        ax.set_title(f"{m}: repeated OOF confusion")
        ax.set_xticks(range(len(classes)), classes, rotation=45, ha="right")
        ax.set_yticks(range(len(classes)), classes)
        ax.set_xlabel("Predicted")
        ax.set_ylabel("True")
        fig.colorbar(im, ax=ax, shrink=0.75, label="Within-class proportion")
        savefig(fig, f"Fig03{suffix}_{m}_repeated_OOF_confusion", cfg)

    # Fig 04: top consensus features
    topn = int(cfg["figures"]["top_features_to_plot"])
    top = cons.nsmallest(topn, "ML_consensus_rank").copy().sort_values("ML_consensus_score")
    labels = top["New_name"].fillna(top["Gene_ID"]).astype(str)
    fig, ax = plt.subplots(figsize=(3.6, max(3.2, topn * 0.16)))
    ax.barh(np.arange(len(top)), top["ML_consensus_score"])
    ax.set_yticks(np.arange(len(top)), labels)
    ax.set_xlabel("Consensus ML stability score")
    ax.set_title(f"Top {topn} TFs by consensus ranking")
    ax.spines[["top", "right"]].set_visible(False)
    savefig(fig, "Fig04_top_consensus_TFs", cfg)

    # Fig 05: model agreement heatmap for top consensus features.
    heat = top.sort_values("ML_consensus_rank")[["New_name", "Gene_ID", "LR_stability_score", "SVM_stability_score", "RF_stability_score"]].copy()
    vals = heat[["LR_stability_score", "SVM_stability_score", "RF_stability_score"]].to_numpy()
    fig, ax = plt.subplots(figsize=(3.45, max(3.0, len(heat)*0.15)))
    im = ax.imshow(vals, aspect="auto", vmin=0, vmax=1)
    ax.set_xticks([0,1,2], ["LR", "Linear SVM", "RF"])
    ax.set_yticks(np.arange(len(heat)), heat["New_name"].fillna(heat["Gene_ID"]).astype(str))
    ax.set_title("Cross-model feature agreement")
    fig.colorbar(im, ax=ax, shrink=0.8, label="Model stability score")
    savefig(fig, "Fig05_model_feature_agreement", cfg)

    # Fig 06: permutation sanity test distributions
    fig, ax = plt.subplots(figsize=(3.45, 3.0))
    for i, m in enumerate(models, start=1):
        null = perm[(perm.model == m) & (perm.type == "permuted")]["balanced_accuracy"].to_numpy()
        obs = float(perm[(perm.model == m) & (perm.type == "observed")]["balanced_accuracy"].iloc[0])
        parts = ax.violinplot(null, positions=[i], widths=0.7, showextrema=False)
        for body in parts["bodies"]:
            body.set_alpha(0.4)
        ax.scatter([i], [obs], marker="D", s=28)
    ax.axhline(chance, linestyle="--", linewidth=0.8)
    ax.set_xticks([1,2,3], models)
    ax.set_ylabel("Balanced accuracy")
    ax.set_title("Label-permutation sanity test")
    ax.spines[["top", "right"]].set_visible(False)
    savefig(fig, "Fig06_permutation_sanity_test", cfg)

    # Fig 07: pre-pathway family shortlist (top 5 eligible each family)
    shortlist_path = ROOT / "05_biological_integration" / f"ML_shortlist_top{cfg['biology']['shortlist_per_family']}_each_family_PRE_PATHWAY.csv"
    if shortlist_path.exists():
        sh = pd.read_csv(shortlist_path)
        if not sh.empty:
            sh = sh.sort_values("ML_consensus_score")
            labels = sh["New_name"].fillna(sh["Gene_ID"]).astype(str)
            fig, ax = plt.subplots(figsize=(3.6, max(3.0, len(sh)*0.18)))
            ax.barh(np.arange(len(sh)), sh["ML_consensus_score"])
            ax.set_yticks(np.arange(len(sh)), labels)
            ax.set_xlabel("Consensus ML stability score")
            ax.set_title("Tolerance-eligible ML shortlist (pre-pathway)")
            ax.spines[["top", "right"]].set_visible(False)
            savefig(fig, "Fig07_pre_pathway_family_shortlist", cfg)


def write_qc(Xdf: pd.DataFrame, y: np.ndarray, meta: pd.DataFrame, constant: list, cfg: dict):
    q = {
        "n_samples": Xdf.shape[0], "n_TF_features_used": Xdf.shape[1],
        "n_constant_features_removed": len(constant),
        "classes": ";".join(cfg["analysis"]["class_order"]),
        "class_counts": ";".join(f"{k}:{v}" for k,v in pd.Series(y).value_counts().to_dict().items()),
        "missing_values": int(Xdf.isna().sum().sum()),
        "min_expression": float(Xdf.min().min()), "max_expression": float(Xdf.max().max()),
    }
    pd.DataFrame([q]).to_csv(ROOT / "01_data_QC" / "ML_input_QC_summary.csv", index=False)
    pd.DataFrame({"Gene_ID": constant}).to_csv(ROOT / "01_data_QC" / "constant_features_removed.csv", index=False)
    meta.to_csv(ROOT / "01_data_QC" / "metadata_used.csv", index=False)


def write_run_summary(cfg: dict, Xdf: pd.DataFrame, y: np.ndarray, perf: pd.DataFrame, perm: pd.DataFrame, cons: pd.DataFrame):
    lines = []
    lines.append("SESAME TF ML FINAL - HYBRID/CONSENSUS (NOT STACKING)")
    lines.append("="*68)
    lines.append(f"Samples: {Xdf.shape[0]}")
    lines.append(f"Expressed TF features used by ML: {Xdf.shape[1]}")
    lines.append(f"Classes: {', '.join(cfg['analysis']['class_order'])}")
    lines.append(f"Outer CV: {cfg['analysis']['outer_splits']}-fold x {cfg['analysis']['outer_repeats']} repeats")
    lines.append(f"Inner CV: {cfg['analysis']['inner_splits']}-fold")
    lines.append("")
    lines.append("Nested-CV performance (mean ± SD):")
    for _, r in perf.iterrows():
        lines.append(f"  {r['model']}: balanced accuracy {r['balanced_accuracy_mean']:.3f} ± {r['balanced_accuracy_sd']:.3f}; "
                     f"macro-F1 {r['f1_macro_mean']:.3f} ± {r['f1_macro_sd']:.3f}")
    lines.append("")
    lines.append("Permutation sanity test (fixed pre-specified pipelines; separate from nested-CV estimate):")
    ps = perm.groupby("model").agg(observed=("observed_score","first"), p=("empirical_p","first")).reset_index()
    for _, r in ps.iterrows():
        lines.append(f"  {r['model']}: observed balanced accuracy={r['observed']:.3f}, empirical p={r['p']:.4f}")
    lines.append("")
    lines.append("Top 10 consensus TFs:")
    for _, r in cons.nsmallest(10, "ML_consensus_rank").iterrows():
        nm = r.get("New_name") if pd.notna(r.get("New_name")) else r["Gene_ID"]
        lines.append(f"  {int(r['ML_consensus_rank']):2d}. {nm} ({r.get('Family','NA')}) | score={r['ML_consensus_score']:.4f}")
    lines.append("")
    lines.append("IMPORTANT: ML shortlist is pre-pathway only. Do not call the provisional 2+2+2 genes final hub genes.")
    lines.append("Final candidate selection still requires GO/KEGG + marker/network evidence and biological validation.")
    (ROOT / "ML_RUN_SUMMARY.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_software_versions():
    d = {
        "python": sys.version.replace("\n", " "),
        "platform": platform.platform(),
        "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__,
        "scikit_learn": sklearn.__version__, "matplotlib": matplotlib.__version__, "joblib": joblib.__version__,
    }
    pd.DataFrame([d]).to_csv(ROOT / "07_report_tables" / "software_versions.csv", index=False)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config.json")
    parser.add_argument("--quick", action="store_true", help="Quick test mode: 2 repeats, 20 permutations, 200 RF trees")
    args = parser.parse_args()

    setup_logging()
    ensure_dirs()
    cfg = load_config(ROOT / args.config)
    if args.quick:
        cfg["analysis"]["outer_repeats"] = 2
        cfg["analysis"]["n_permutations"] = 10
        cfg["models"]["RF"]["n_estimators"] = 100
        logging.info("QUICK TEST MODE enabled")

    journal_rcparams(cfg)
    logging.info("Starting Sesame TF ML FINAL hybrid/consensus pipeline")
    Xdf, y, meta, stats, master, constant = read_inputs(cfg)
    logging.info("Input loaded: %d samples x %d expressed TF features", Xdf.shape[0], Xdf.shape[1])
    logging.info("Class counts: %s", pd.Series(y).value_counts().to_dict())
    if Xdf.isna().any().any():
        raise ValueError("Missing values found in VST matrix. Stop and inspect input.")

    write_qc(Xdf, y, meta, constant, cfg)
    plot_pca(Xdf, meta, cfg)

    metrics, preds, params, importance_tables = nested_cv(Xdf, y, cfg)
    cons = consensus_ranking(importance_tables, master, stats, cfg)
    integ = biological_integration(cons, stats, cfg)
    perm = permutation_sanity(Xdf, y, cfg)
    fit_full_models(Xdf, y, cfg)
    make_figures(metrics, preds, cons, integ, perm, meta, cfg)

    perf = pd.read_csv(ROOT / "07_report_tables" / "Table_ML_nested_CV_performance_summary.csv")
    write_run_summary(cfg, Xdf, y, perf, perm, cons)
    write_software_versions()

    logging.info("DONE. Read ML_RUN_SUMMARY.txt first.")
    logging.info("Final ML ranking: 04_consensus_ranking/ML_consensus_ranking_all_expressed_TFs.csv")
    logging.info("Pre-pathway shortlist: 05_biological_integration/")


if __name__ == "__main__":
    main()
