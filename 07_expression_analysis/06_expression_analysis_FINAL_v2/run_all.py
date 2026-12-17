#!/usr/bin/env python3
"""
Sesame 12-sample expression analysis FINAL pipeline.

Starts from 12 featureCounts gene-count tables and automatically performs:
  1) input validation + merge
  2) low-count filtering
  3) count-level QC (library size, detected genes, logCPM PCA/correlation)
  4) WS_S36 vs WS_CK0 PyDESeq2
  5) WT_S36 vs WT_CK0 PyDESeq2
  6) 2x2 genotype-by-treatment difference-of-differences test
  7) overlap with the 283 gene-level TF master list
  8) final responsive-TF summary tables + figures + VST TF matrix

The interaction test is fit with a four-level group model (~ group) and tested as:
  (WT_S36 - WT_CK0) - (WS_S36 - WS_CK0)
This is the standard difference-of-differences contrast for the 2x2 design.
"""
from __future__ import annotations

from pathlib import Path
import argparse
import json
import logging
import math
import os
import platform
import sys
import traceback
import warnings

# Force a non-GUI Matplotlib backend BEFORE importing pyplot.
# This prevents Tkinter/TkAgg cleanup errors when PyDESeq2 uses worker threads/processes on Windows.
os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib
matplotlib.use("Agg", force=True)

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
plt.ioff()
from sklearn.decomposition import PCA

BASE = Path(__file__).resolve().parent
INP = BASE / "00_input"
FC_DIR = INP / "featurecounts"
QC_DIR = BASE / "01_count_QC"
WS_DIR = BASE / "02_DEG_WS"
WT_DIR = BASE / "03_DEG_WT"
INT_DIR = BASE / "04_genotype_treatment_interaction"
TF_DIR = BASE / "05_TF_DEG_summary"
FIG_DIR = BASE / "06_figures"
LOG_FILE = BASE / "pipeline.log"

for d in [QC_DIR, WS_DIR, WT_DIR, INT_DIR, TF_DIR, FIG_DIR]:
    d.mkdir(parents=True, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    handlers=[logging.FileHandler(LOG_FILE, mode="w", encoding="utf-8"), logging.StreamHandler(sys.stdout)],
)
log = logging.getLogger("sesame_expression_final")


def read_config() -> dict:
    with open(BASE / "config.json", encoding="utf-8") as f:
        return json.load(f)


def clean_str(s: pd.Series) -> pd.Series:
    return s.astype(str).str.strip()


def load_metadata() -> pd.DataFrame:
    path = INP / "metadata.csv"
    if not path.exists():
        raise FileNotFoundError(f"Missing metadata file: {path}")
    meta = pd.read_csv(path, dtype={"Run": str, "sample_id": str, "genotype_label": str, "treatment": str, "group": str})
    required = {"Run", "sample_id", "genotype_label", "treatment", "group"}
    missing = required - set(meta.columns)
    if missing:
        raise ValueError(f"metadata.csv missing columns: {sorted(missing)}")
    for c in ["Run", "sample_id", "genotype_label", "treatment", "group"]:
        meta[c] = clean_str(meta[c])
    meta["genotype_label"] = meta["genotype_label"].str.lower()
    meta["treatment"] = meta["treatment"].str.lower()
    if meta["Run"].duplicated().any():
        raise ValueError("Duplicate Run IDs in metadata.csv")
    if meta["sample_id"].duplicated().any():
        raise ValueError("Duplicate sample_id values in metadata.csv")
    return meta


def load_tf_master(config: dict) -> pd.DataFrame:
    path = INP / "TF_master_table_gene_level.tsv"
    if not path.exists():
        raise FileNotFoundError(f"Missing TF master file: {path}")
    tf = pd.read_csv(path, sep="\t", dtype=str)
    required = {"Gene_ID", "New_name", "Family"}
    missing = required - set(tf.columns)
    if missing:
        raise ValueError(f"TF_master_table_gene_level.tsv missing columns: {sorted(missing)}")
    tf["Gene_ID"] = clean_str(tf["Gene_ID"])
    tf = tf.drop_duplicates("Gene_ID").copy()
    expected = config.get("expected_tf_gene_count")
    if expected and len(tf) != expected:
        warnings.warn(f"TF master has {len(tf)} unique genes; expected {expected}. Pipeline will continue.")
    return tf


def discover_and_merge_featurecounts(meta: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    files = sorted([p for p in FC_DIR.iterdir() if p.is_file() and p.suffix.lower() in {".tabular", ".tsv", ".txt", ".csv"}])
    if not files:
        raise FileNotFoundError(f"No featureCounts files found in {FC_DIR}")

    expected_runs = set(meta["Run"])
    run_to_series: dict[str, pd.Series] = {}
    manifest_rows = []

    annotation_cols = {"Geneid", "Chr", "Start", "End", "Strand", "Length"}
    for path in files:
        sep = "," if path.suffix.lower() == ".csv" else "\t"
        df = pd.read_csv(path, sep=sep, comment="#", low_memory=False)
        if "Geneid" not in df.columns:
            # Galaxy exports occasionally use Gene_ID/GeneID.
            aliases = [c for c in df.columns if str(c).lower() in {"geneid", "gene_id", "gene"}]
            if aliases:
                df = df.rename(columns={aliases[0]: "Geneid"})
            else:
                log.warning("Skipping %s: no Geneid column", path.name)
                continue

        matching = [c for c in df.columns if str(c) in expected_runs]
        if len(matching) == 0:
            # If exactly one non-annotation column exists, infer the Run from its header.
            candidates = [c for c in df.columns if c not in annotation_cols]
            candidates = [c for c in candidates if c != "Geneid"]
            if len(candidates) == 1 and str(candidates[0]) in expected_runs:
                matching = candidates
        if len(matching) != 1:
            log.warning("Skipping %s: expected exactly one metadata Run column, found %s", path.name, matching)
            continue
        run = str(matching[0])
        if run in run_to_series:
            raise ValueError(f"Run {run} appears in more than one featureCounts file")

        sub = df[["Geneid", matching[0]]].copy()
        sub["Geneid"] = clean_str(sub["Geneid"])
        if sub["Geneid"].duplicated().any():
            raise ValueError(f"Duplicate Geneid values in {path.name}")
        vals = pd.to_numeric(sub[matching[0]], errors="coerce")
        if vals.isna().any():
            raise ValueError(f"Non-numeric counts found in {path.name}")
        if (vals < 0).any():
            raise ValueError(f"Negative counts found in {path.name}")
        if not np.allclose(vals.to_numpy(), np.rint(vals.to_numpy())):
            raise ValueError(f"Non-integer counts found in {path.name}; DESeq2 requires raw integer counts")
        s = pd.Series(np.rint(vals.to_numpy()).astype(np.int64), index=sub["Geneid"], name=run)
        run_to_series[run] = s
        manifest_rows.append({"Run": run, "file": path.name, "genes": len(s), "library_size": int(s.sum())})

    missing_runs = [r for r in meta["Run"] if r not in run_to_series]
    extra_runs = [r for r in run_to_series if r not in expected_runs]
    if missing_runs:
        raise ValueError(f"Missing featureCounts data for Runs: {missing_runs}")
    if extra_runs:
        raise ValueError(f"Unexpected featureCounts Runs: {extra_runs}")

    # Strict gene-index consistency check before concatenation.
    first_run = meta.iloc[0]["Run"]
    first_index = run_to_series[first_run].index
    for run in meta["Run"]:
        idx = run_to_series[run].index
        if len(idx) != len(first_index) or not idx.equals(first_index):
            if set(idx) != set(first_index):
                raise ValueError(f"Gene sets differ between featureCounts files (problem at {run})")
            run_to_series[run] = run_to_series[run].reindex(first_index)

    counts = pd.concat([run_to_series[r] for r in meta["Run"]], axis=1)
    counts.index.name = "Geneid"
    manifest = pd.DataFrame(manifest_rows).set_index("Run").loc[meta["Run"]].reset_index()
    return counts, manifest


def validate_design(meta: pd.DataFrame, config: dict) -> pd.DataFrame:
    expected_n = int(config.get("expected_sample_count", 0) or 0)
    if expected_n and len(meta) != expected_n:
        raise ValueError(f"Expected {expected_n} samples but metadata has {len(meta)}")
    expected_groups = ["WS_CK0", "WS_S36", "WT_CK0", "WT_S36"]
    got = set(meta["group"])
    if set(expected_groups) != got:
        raise ValueError(f"Expected groups {expected_groups}; found {sorted(got)}")
    rep_n = int(config.get("expected_replicates_per_group", 0) or 0)
    counts = meta["group"].value_counts().reindex(expected_groups)
    if rep_n and not (counts == rep_n).all():
        raise ValueError(f"Expected {rep_n} replicates/group; observed:\n{counts}")
    mapping_ok = (
        ((meta["group"].str.startswith("WS")) & (meta["genotype_label"] == "sensitive")) |
        ((meta["group"].str.startswith("WT")) & (meta["genotype_label"] == "tolerant"))
    ) & (
        ((meta["group"].str.endswith("CK0")) & (meta["treatment"] == "control")) |
        ((meta["group"].str.endswith("S36")) & (meta["treatment"] == "waterlogging"))
    )
    if not mapping_ok.all():
        bad = meta.loc[~mapping_ok, ["Run", "sample_id", "genotype_label", "treatment", "group"]]
        raise ValueError(f"Metadata group mapping inconsistent:\n{bad.to_string(index=False)}")
    return counts


def low_count_filter(counts: pd.DataFrame, config: dict) -> tuple[pd.DataFrame, pd.Series]:
    min_count = int(config["low_count_min_count"])
    min_samples = int(config["low_count_min_samples"])
    keep = (counts >= min_count).sum(axis=1) >= min_samples
    return counts.loc[keep].copy(), keep


def logcpm_matrix(counts: pd.DataFrame) -> pd.DataFrame:
    lib = counts.sum(axis=0).replace(0, np.nan)
    cpm = counts.div(lib, axis=1) * 1_000_000.0
    return np.log2(cpm + 1.0).fillna(0.0)


def plot_qc(counts_all: pd.DataFrame, counts_filtered: pd.DataFrame, meta: pd.DataFrame, manifest: pd.DataFrame) -> None:
    sample_labels = meta.set_index("Run")["sample_id"]
    # Library size
    libs = counts_all.sum(axis=0)
    qc = pd.DataFrame({
        "Run": counts_all.columns,
        "sample_id": [sample_labels[r] for r in counts_all.columns],
        "library_size": libs.values,
        "genes_count_gt0": (counts_all > 0).sum(axis=0).values,
        "genes_count_ge10": (counts_all >= 10).sum(axis=0).values,
    })
    qc.to_csv(QC_DIR / "sample_count_QC.csv", index=False)
    manifest.to_csv(QC_DIR / "featureCounts_input_manifest.csv", index=False)

    plt.figure(figsize=(11, 5))
    plt.bar(qc["sample_id"], qc["library_size"] / 1e6)
    plt.ylabel("Assigned reads (millions)")
    plt.xlabel("Sample")
    plt.xticks(rotation=45, ha="right")
    plt.title("Library size from featureCounts")
    plt.tight_layout()
    plt.savefig(FIG_DIR / "01_library_size_barplot.png", dpi=300)
    plt.close()

    plt.figure(figsize=(11, 5))
    plt.bar(qc["sample_id"], qc["genes_count_gt0"])
    plt.ylabel("Genes with count > 0")
    plt.xlabel("Sample")
    plt.xticks(rotation=45, ha="right")
    plt.title("Detected genes per sample")
    plt.tight_layout()
    plt.savefig(FIG_DIR / "02_detected_genes_barplot.png", dpi=300)
    plt.close()

    lcpm = logcpm_matrix(counts_filtered)
    corr = lcpm.corr(method="pearson")
    corr.index = [sample_labels[r] for r in corr.index]
    corr.columns = [sample_labels[r] for r in corr.columns]
    corr.to_csv(QC_DIR / "sample_correlation_logCPM.csv")

    plt.figure(figsize=(9, 8))
    im = plt.imshow(corr.values, vmin=-1, vmax=1, aspect="auto")
    plt.colorbar(im, label="Pearson r")
    plt.xticks(range(len(corr.columns)), corr.columns, rotation=90)
    plt.yticks(range(len(corr.index)), corr.index)
    plt.title("Sample correlation: log2(CPM+1)")
    plt.tight_layout()
    plt.savefig(FIG_DIR / "03_sample_correlation_heatmap.png", dpi=300)
    plt.close()

    pca = PCA(n_components=2)
    xy = pca.fit_transform(lcpm.T.values)
    pca_df = meta[["Run", "sample_id", "group"]].copy()
    pca_df["PC1"] = xy[:, 0]
    pca_df["PC2"] = xy[:, 1]
    pca_df["PC1_variance_percent"] = pca.explained_variance_ratio_[0] * 100
    pca_df["PC2_variance_percent"] = pca.explained_variance_ratio_[1] * 100
    pca_df.to_csv(QC_DIR / "PCA_logCPM_coordinates.csv", index=False)

    plt.figure(figsize=(8, 6))
    for group, sub in pca_df.groupby("group", sort=False):
        plt.scatter(sub["PC1"], sub["PC2"], s=60, label=group)
        for _, row in sub.iterrows():
            plt.annotate(row["sample_id"], (row["PC1"], row["PC2"]), fontsize=8, xytext=(4, 4), textcoords="offset points")
    plt.xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)")
    plt.ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)")
    plt.title("PCA of filtered log2(CPM+1) counts")
    plt.legend(title="Group")
    plt.tight_layout()
    plt.savefig(FIG_DIR / "04_PCA_all_12_samples_logCPM.png", dpi=300)
    plt.close()

    lcpm.to_csv(QC_DIR / "logCPM_filtered_matrix.csv")


def import_pydeseq2():
    try:
        import pydeseq2
        from pydeseq2.dds import DeseqDataSet
        from pydeseq2.ds import DeseqStats
    except Exception as e:
        raise RuntimeError(
            "PyDESeq2 is required for DE analysis. Use RUN_ME_WINDOWS.bat or RUN_ME_LINUX_MAC.sh, "
            "or install requirements.txt. Original import error: " + repr(e)
        ) from e
    return pydeseq2, DeseqDataSet, DeseqStats


def normalize_result(res: pd.DataFrame) -> pd.DataFrame:
    x = res.copy()
    x.index = x.index.astype(str)
    x.index.name = "Gene_ID"
    for c in ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]:
        if c in x.columns:
            x[c] = pd.to_numeric(x[c], errors="coerce")
    return x


def sig_degs(res: pd.DataFrame, alpha: float, lfc_cut: float) -> pd.DataFrame:
    return res.loc[
        res["padj"].notna() &
        (res["padj"] < alpha) &
        res["log2FoldChange"].notna() &
        (res["log2FoldChange"].abs() > lfc_cut)
    ].copy()


def save_res_table(df: pd.DataFrame, path: Path) -> None:
    df.reset_index().to_csv(path, index=False)


def extract_layer(dds, name: str, gene_names: list[str], sample_names: list[str]) -> pd.DataFrame | None:
    try:
        arr = np.asarray(dds.layers[name])
        if arr.shape != (len(sample_names), len(gene_names)):
            return None
        return pd.DataFrame(arr, index=sample_names, columns=gene_names)
    except Exception:
        return None


def run_pairwise(label: str, meta: pd.DataFrame, counts_filtered: pd.DataFrame, genotype: str, outdir: Path, tf: pd.DataFrame, config: dict):
    pydeseq2, DeseqDataSet, DeseqStats = import_pydeseq2()
    m = meta.loc[meta["genotype_label"] == genotype].copy().set_index("Run")
    c = counts_filtered[m.index].T.astype(int)
    m = m.loc[c.index]
    log.info("Running %s DE: %d samples x %d genes", label, c.shape[0], c.shape[1])
    dds = DeseqDataSet(counts=c, metadata=m, design="~ treatment", refit_cooks=True, n_cpus=int(config["n_cpus"]))
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["treatment", "waterlogging", "control"], alpha=float(config["alpha"]), n_cpus=int(config["n_cpus"]))
    stats.summary()
    res = normalize_result(stats.results_df)
    sig = sig_degs(res, float(config["alpha"]), float(config["lfc_cutoff"]))
    up = sig.loc[sig["log2FoldChange"] > float(config["lfc_cutoff"])].copy()
    down = sig.loc[sig["log2FoldChange"] < -float(config["lfc_cutoff"])].copy()
    save_res_table(res, outdir / f"{label}_DESeq2_all_results.csv")
    save_res_table(sig, outdir / f"{label}_significant_DEGs.csv")
    save_res_table(up, outdir / f"{label}_upregulated_DEGs.csv")
    save_res_table(down, outdir / f"{label}_downregulated_DEGs.csv")
    m.reset_index().to_csv(outdir / f"{label}_metadata_used.csv", index=False)
    c.T.reset_index(names="Geneid").to_csv(outdir / f"{label}_counts_used.csv", index=False)

    tfanno = tf[["Gene_ID", "New_name", "Family"]].drop_duplicates("Gene_ID")
    tf_sig = sig.reset_index().merge(tfanno, on="Gene_ID", how="inner")
    tf_sig = tf_sig[["Gene_ID", "New_name", "Family"] + [c for c in tf_sig.columns if c not in {"Gene_ID", "New_name", "Family"}]]
    tf_sig.to_csv(outdir / f"{label}_TF_DEGs_annotated.csv", index=False)

    normed = extract_layer(dds, "normed_counts", list(c.columns), list(c.index))
    if normed is not None:
        normed.T.reset_index(names="Geneid").to_csv(outdir / f"{label}_normalized_counts.csv", index=False)

    plot_volcano(res, f"{label}: waterlogging vs control", FIG_DIR / f"{label}_volcano.png", config)
    plot_ma(res, f"{label}: MA plot", FIG_DIR / f"{label}_MA_plot.png", config)
    return res, sig, tf_sig, dds


def run_interaction(meta: pd.DataFrame, counts_filtered: pd.DataFrame, tf: pd.DataFrame, config: dict):
    pydeseq2, DeseqDataSet, DeseqStats = import_pydeseq2()
    m = meta.copy().set_index("Run")
    # Use a four-level group factor. The requested difference-of-differences contrast is
    # algebraically equivalent to testing the genotype:treatment interaction in a 2x2 design.
    m["group"] = pd.Categorical(m["group"], categories=["WS_CK0", "WS_S36", "WT_CK0", "WT_S36"])
    c = counts_filtered[m.index].T.astype(int)
    m = m.loc[c.index]
    log.info("Running all-sample 2x2 interaction model: %d samples x %d genes", c.shape[0], c.shape[1])
    dds = DeseqDataSet(counts=c, metadata=m, design="~ group", refit_cooks=True, n_cpus=int(config["n_cpus"]))
    dds.deseq2()

    # Robustly build model-space condition vectors from design-matrix rows.
    dm = np.asarray(dds.obsm["design_matrix"], dtype=float)
    group_values = m["group"].astype(str).to_numpy()
    def v(level: str) -> np.ndarray:
        rows = dm[group_values == level]
        if len(rows) == 0:
            raise ValueError(f"No samples for interaction group {level}")
        # Design rows are identical within each categorical group.
        return rows[0]
    contrast = v("WT_S36") - v("WT_CK0") - v("WS_S36") + v("WS_CK0")
    stats = DeseqStats(dds, contrast=contrast, alpha=float(config["alpha"]), n_cpus=int(config["n_cpus"]))
    stats.summary()
    res = normalize_result(stats.results_df)
    sig = sig_degs(res, float(config["alpha"]), float(config["interaction_lfc_cutoff"]))
    save_res_table(res, INT_DIR / "genotype_treatment_interaction_all_results.csv")
    save_res_table(sig, INT_DIR / "genotype_treatment_interaction_significant.csv")

    (INT_DIR / "interaction_contrast_definition.txt").write_text(
        "Interaction / difference-of-differences tested:\n"
        "(WT_S36 - WT_CK0) - (WS_S36 - WS_CK0)\n\n"
        "Positive log2FoldChange: waterlogging response is more positive in WT than WS.\n"
        "Negative log2FoldChange: waterlogging response is more negative in WT than WS.\n"
        f"Significant file threshold: padj < {config['alpha']} and |interaction log2FC| > {config['interaction_lfc_cutoff']}.\n",
        encoding="utf-8"
    )

    tfanno = tf[["Gene_ID", "New_name", "Family"]].drop_duplicates("Gene_ID")
    tf_all = res.reset_index().merge(tfanno, on="Gene_ID", how="inner")
    tf_all.to_csv(INT_DIR / "interaction_all_283_TFs.csv", index=False)
    tf_sig = sig.reset_index().merge(tfanno, on="Gene_ID", how="inner")
    tf_sig.to_csv(INT_DIR / "interaction_significant_TFs.csv", index=False)

    # Save DESeq2 normalized and VST matrices for downstream ML/heatmaps.
    normed = extract_layer(dds, "normed_counts", list(c.columns), list(c.index))
    if normed is not None:
        normed.T.reset_index(names="Geneid").to_csv(INT_DIR / "all_samples_DESeq2_normalized_counts.csv", index=False)

    vst_df = None
    try:
        dds.vst(use_design=False)
        vst_df = extract_layer(dds, "vst_counts", list(c.columns), list(c.index))
        if vst_df is not None:
            vst_df.T.reset_index(names="Geneid").to_csv(INT_DIR / "all_samples_VST_counts.csv", index=False)
    except Exception as e:
        (INT_DIR / "VST_WARNING.txt").write_text(f"VST export failed, but DE results are still available. Error: {e!r}\n", encoding="utf-8")
        log.warning("VST export failed: %r", e)

    plot_volcano(res, "Genotype × treatment interaction", FIG_DIR / "interaction_volcano.png", config, interaction=True)
    plot_ma(res, "Genotype × treatment interaction: MA plot", FIG_DIR / "interaction_MA_plot.png", config, interaction=True)
    return res, sig, tf_sig, dds, vst_df


def plot_volcano(res: pd.DataFrame, title: str, path: Path, config: dict, interaction: bool=False):
    df = res.dropna(subset=["log2FoldChange", "padj"]).copy()
    if df.empty:
        return
    df["minuslog10padj"] = -np.log10(df["padj"].clip(lower=np.nextafter(0, 1)))
    lfc_cut = float(config["interaction_lfc_cutoff"] if interaction else config["lfc_cutoff"])
    alpha = float(config["alpha"])
    sig = (df["padj"] < alpha) & (df["log2FoldChange"].abs() > lfc_cut)
    plt.figure(figsize=(8, 6))
    plt.scatter(df.loc[~sig, "log2FoldChange"], df.loc[~sig, "minuslog10padj"], s=8, alpha=0.45, label="Not significant")
    plt.scatter(df.loc[sig, "log2FoldChange"], df.loc[sig, "minuslog10padj"], s=10, alpha=0.7, label="Significant")
    plt.axvline(lfc_cut, linestyle="--", linewidth=1)
    plt.axvline(-lfc_cut, linestyle="--", linewidth=1)
    plt.axhline(-math.log10(alpha), linestyle="--", linewidth=1)
    plt.xlabel("log2 fold change")
    plt.ylabel("-log10 adjusted p-value")
    plt.title(title)
    plt.legend()
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()


def plot_ma(res: pd.DataFrame, title: str, path: Path, config: dict, interaction: bool=False):
    df = res.dropna(subset=["baseMean", "log2FoldChange", "padj"]).copy()
    if df.empty:
        return
    lfc_cut = float(config["interaction_lfc_cutoff"] if interaction else config["lfc_cutoff"])
    alpha = float(config["alpha"])
    sig = (df["padj"] < alpha) & (df["log2FoldChange"].abs() > lfc_cut)
    plt.figure(figsize=(8, 6))
    plt.scatter(df.loc[~sig, "baseMean"].clip(lower=1e-6), df.loc[~sig, "log2FoldChange"], s=8, alpha=0.45, label="Not significant")
    plt.scatter(df.loc[sig, "baseMean"].clip(lower=1e-6), df.loc[sig, "log2FoldChange"], s=10, alpha=0.7, label="Significant")
    plt.xscale("log")
    plt.axhline(0, linewidth=1)
    plt.axhline(lfc_cut, linestyle="--", linewidth=1)
    plt.axhline(-lfc_cut, linestyle="--", linewidth=1)
    plt.xlabel("Mean normalized count (baseMean)")
    plt.ylabel("log2 fold change")
    plt.title(title)
    plt.legend()
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()


def make_tf_summary(ws_res: pd.DataFrame, wt_res: pd.DataFrame, int_res: pd.DataFrame, tf: pd.DataFrame, meta: pd.DataFrame, vst_df: pd.DataFrame | None, config: dict):
    alpha = float(config["alpha"])
    lfc = float(config["lfc_cutoff"])
    ilfc = float(config["interaction_lfc_cutoff"])
    ann = tf[["Gene_ID", "New_name", "Family"]].drop_duplicates("Gene_ID").copy().set_index("Gene_ID")

    def pick(res, prefix):
        cols = [c for c in ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"] if c in res.columns]
        z = res[cols].copy()
        z.columns = [f"{prefix}_{c}" for c in cols]
        return z

    s = ann.join(pick(ws_res, "WS"), how="left").join(pick(wt_res, "WT"), how="left").join(pick(int_res, "Interaction"), how="left")
    s["WS_significant"] = (s["WS_padj"] < alpha) & (s["WS_log2FoldChange"].abs() > lfc)
    s["WT_significant"] = (s["WT_padj"] < alpha) & (s["WT_log2FoldChange"].abs() > lfc)
    s["Interaction_significant"] = (s["Interaction_padj"] < alpha) & (s["Interaction_log2FoldChange"].abs() > ilfc)

    def cat(row):
        if row.WS_significant and row.WT_significant: return "Common"
        if row.WS_significant: return "WS-specific"
        if row.WT_significant: return "WT-specific"
        return "Not significant in pairwise TF-DEG tests"
    s["Category"] = s.apply(cat, axis=1)
    s["WT_minus_WS_log2FC"] = s["WT_log2FoldChange"] - s["WS_log2FoldChange"]
    same_dir = np.sign(s["WT_log2FoldChange"].fillna(0)) == np.sign(s["WS_log2FoldChange"].fillna(0))
    s["Common_WT_stronger_same_direction"] = (
        (s["Category"] == "Common") & same_dir & (s["WT_log2FoldChange"].abs() > s["WS_log2FoldChange"].abs())
    )
    # Stronger WT response supported directly by the interaction contrast.
    aligned_interaction = (
        ((s["WT_log2FoldChange"] > lfc) & (s["Interaction_log2FoldChange"] > ilfc)) |
        ((s["WT_log2FoldChange"] < -lfc) & (s["Interaction_log2FoldChange"] < -ilfc))
    )
    s["WT_differential_response_supported"] = s["WT_significant"] & s["Interaction_significant"] & aligned_interaction

    # Visual/ranking-only score, NOT a biological validation score.
    minpadj = s[["WS_padj", "WT_padj"]].min(axis=1, skipna=True).clip(lower=np.nextafter(0, 1))
    maxlfc = s[["WS_log2FoldChange", "WT_log2FoldChange"]].abs().max(axis=1, skipna=True).fillna(0)
    s["Visualization_score_only"] = maxlfc * (-np.log10(minpadj.fillna(1.0)))

    responsive = s.loc[s["WS_significant"] | s["WT_significant"]].copy()
    responsive = responsive.sort_values(["WT_differential_response_supported", "Interaction_significant", "Visualization_score_only"], ascending=[False, False, False])
    responsive.reset_index().to_csv(TF_DIR / "overall_waterlogging_responsive_TF_summary.csv", index=False)
    responsive.loc[responsive["Category"] == "Common"].reset_index().to_csv(TF_DIR / "common_responsive_TF_DEGs.csv", index=False)
    responsive.loc[responsive["Category"] == "WS-specific"].reset_index().to_csv(TF_DIR / "WS_specific_responsive_TF_DEGs.csv", index=False)
    responsive.loc[responsive["Category"] == "WT-specific"].reset_index().to_csv(TF_DIR / "WT_specific_responsive_TF_DEGs.csv", index=False)
    responsive.loc[responsive["Common_WT_stronger_same_direction"]].reset_index().to_csv(TF_DIR / "common_WT_stronger_same_direction_TFs.csv", index=False)
    s.loc[s["Interaction_significant"]].reset_index().to_csv(TF_DIR / "interaction_significant_all_TFs.csv", index=False)
    s.loc[s["WT_differential_response_supported"]].reset_index().to_csv(TF_DIR / "WT_differential_response_supported_TFs.csv", index=False)
    s.reset_index().to_csv(TF_DIR / "all_283_TFs_expression_statistics.csv", index=False)

    category_counts = responsive["Category"].value_counts().reindex(["Common", "WS-specific", "WT-specific"]).fillna(0).astype(int)
    category_counts.rename_axis("Category").rename("Count").to_csv(TF_DIR / "TF_category_counts.csv")
    family_cat = pd.crosstab(responsive["Family"], responsive["Category"]).reindex(index=["bZIP", "WRKY", "ERF/AP2"]).fillna(0).astype(int)
    family_cat.to_csv(TF_DIR / "TF_family_by_category_counts.csv")

    plt.figure(figsize=(7, 5))
    category_counts.plot(kind="bar")
    plt.ylabel("TF genes")
    plt.xlabel("Category")
    plt.title("Responsive TF categories")
    plt.tight_layout()
    plt.savefig(FIG_DIR / "TF_category_counts.png", dpi=300)
    plt.close()

    plt.figure(figsize=(8, 5))
    family_cat.plot(kind="bar", stacked=True, ax=plt.gca())
    plt.ylabel("TF genes")
    plt.xlabel("Family")
    plt.title("TF family by response category")
    plt.tight_layout()
    plt.savefig(FIG_DIR / "TF_family_by_category_stacked.png", dpi=300)
    plt.close()

    common = responsive.loc[responsive["Category"] == "Common"].dropna(subset=["WS_log2FoldChange", "WT_log2FoldChange"])
    if not common.empty:
        plt.figure(figsize=(7, 6))
        plt.scatter(common["WS_log2FoldChange"], common["WT_log2FoldChange"], s=30, alpha=0.7)
        lo = min(common["WS_log2FoldChange"].min(), common["WT_log2FoldChange"].min())
        hi = max(common["WS_log2FoldChange"].max(), common["WT_log2FoldChange"].max())
        plt.plot([lo, hi], [lo, hi], linestyle="--", linewidth=1)
        plt.axhline(0, linewidth=1); plt.axvline(0, linewidth=1)
        plt.xlabel("WS log2FC")
        plt.ylabel("WT log2FC")
        plt.title("Common responsive TFs: WT vs WS")
        plt.tight_layout()
        plt.savefig(FIG_DIR / "common_TF_WS_vs_WT_log2FC_scatter.png", dpi=300)
        plt.close()

    # Export VST TF expression matrix and top-N heatmap if VST is available.
    if vst_df is not None:
        tf_genes = [g for g in tf["Gene_ID"] if g in vst_df.columns]
        tf_vst = vst_df[tf_genes].T
        tf_vst.index.name = "Gene_ID"
        tf_vst.reset_index().to_csv(TF_DIR / "TF_expression_matrix_VST_283genes.csv", index=False)

        topn = responsive.head(int(config["top_n_heatmap"])).index.tolist()
        topn = [g for g in topn if g in tf_vst.index]
        if topn:
            sample_order = meta["Run"].tolist()
            heat = tf_vst.loc[topn, sample_order].copy()
            # Row z-score for visualization only.
            heat_z = heat.sub(heat.mean(axis=1), axis=0).div(heat.std(axis=1).replace(0, np.nan), axis=0).fillna(0)
            name_map = tf.set_index("Gene_ID")["New_name"].to_dict()
            heat_z.index = [name_map.get(g, g) for g in heat_z.index]
            heat_z.to_csv(TF_DIR / "top30_TF_VST_heatmap_zscores.csv")
            labels = meta.set_index("Run").loc[sample_order, "sample_id"].tolist()
            plt.figure(figsize=(11, max(7, len(topn) * 0.28)))
            im = plt.imshow(heat_z.values, aspect="auto")
            plt.colorbar(im, label="Row z-score")
            plt.xticks(range(len(labels)), labels, rotation=90)
            plt.yticks(range(len(heat_z.index)), heat_z.index)
            plt.title(f"Top {len(topn)} responsive TFs: VST expression")
            plt.tight_layout()
            plt.savefig(FIG_DIR / "top30_responsive_TF_VST_heatmap.png", dpi=300)
            plt.close()

    return s, responsive, category_counts, family_cat


def write_summary(config, meta, counts_all, counts_filtered, tf, ws_sig=None, wt_sig=None, int_sig=None, responsive=None, category_counts=None):
    lines = []
    lines.append("Sesame expression FINAL pipeline summary")
    lines.append("=" * 40)
    lines.append(f"Python: {platform.python_version()}")
    try:
        import pydeseq2
        lines.append(f"PyDESeq2: {pydeseq2.__version__}")
    except Exception:
        lines.append("PyDESeq2: not imported (QC-only run or missing installation)")
    lines.append(f"Samples: {len(meta)}")
    lines.append(f"Genes before low-count filter: {len(counts_all)}")
    lines.append(f"Genes after low-count filter: {len(counts_filtered)}")
    lines.append(f"Low-count rule: count >= {config['low_count_min_count']} in >= {config['low_count_min_samples']} samples")
    lines.append(f"Gene-level TFs in master table: {len(tf)}")
    lines.append("")
    if ws_sig is not None:
        lines.append(f"WS significant DEGs: {len(ws_sig)}")
        lines.append(f"WS up: {(ws_sig['log2FoldChange'] > config['lfc_cutoff']).sum()}")
        lines.append(f"WS down: {(ws_sig['log2FoldChange'] < -config['lfc_cutoff']).sum()}")
    if wt_sig is not None:
        lines.append(f"WT significant DEGs: {len(wt_sig)}")
        lines.append(f"WT up: {(wt_sig['log2FoldChange'] > config['lfc_cutoff']).sum()}")
        lines.append(f"WT down: {(wt_sig['log2FoldChange'] < -config['lfc_cutoff']).sum()}")
    if int_sig is not None:
        lines.append(f"Interaction significant genes: {len(int_sig)}")
    if responsive is not None:
        lines.append(f"Unique responsive TF genes: {len(responsive)}")
        if category_counts is not None:
            for k,v in category_counts.items(): lines.append(f"  {k}: {int(v)}")
        lines.append(f"Interaction-significant TFs (all 283): {int((responsive['Interaction_significant']).sum())}")
        lines.append(f"WT differential-response-supported responsive TFs: {int((responsive['WT_differential_response_supported']).sum())}")
    lines.append("")
    lines.append("Pairwise DEG threshold: padj < alpha AND |log2FC| > lfc_cutoff")
    lines.append("Interaction threshold: padj < alpha AND |difference-of-differences log2FC| > interaction_lfc_cutoff")
    lines.append("Interaction contrast: (WT_S36-WT_CK0) - (WS_S36-WS_CK0)")
    (BASE / "analysis_run_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description="Run Sesame 12-sample FINAL expression analysis")
    ap.add_argument("--qc-only", action="store_true", help="Only validate inputs, merge/filter counts and create QC; do not require PyDESeq2")
    args = ap.parse_args()
    config = read_config()
    log.info("Starting Sesame expression FINAL pipeline")
    meta = load_metadata()
    group_counts = validate_design(meta, config)
    tf = load_tf_master(config)
    counts_all, manifest = discover_and_merge_featurecounts(meta)
    counts_all = counts_all.loc[:, meta["Run"].tolist()]
    counts_filtered, keep = low_count_filter(counts_all, config)

    counts_all.reset_index().to_csv(QC_DIR / "combined_counts_raw_12samples.csv", index=False)
    counts_filtered.reset_index().to_csv(QC_DIR / "combined_counts_filtered_for_DESeq2.csv", index=False)
    filter_stats = pd.DataFrame({
        "metric": ["samples", "genes_before_filter", "genes_after_filter", "genes_removed", "min_count", "min_samples"],
        "value": [len(meta), len(counts_all), len(counts_filtered), int((~keep).sum()), config["low_count_min_count"], config["low_count_min_samples"]]
    })
    filter_stats.to_csv(QC_DIR / "filtering_summary.csv", index=False)
    plot_qc(counts_all, counts_filtered, meta, manifest)
    write_summary(config, meta, counts_all, counts_filtered, tf)
    log.info("Input/QC complete. Group counts: %s", group_counts.to_dict())

    if args.qc_only:
        log.info("QC-only run requested; stopping before PyDESeq2.")
        print("\nQC-only run completed successfully.")
        print("See 01_count_QC/, 06_figures/, analysis_run_summary.txt and pipeline.log")
        return

    ws_res, ws_sig, ws_tf, _ = run_pairwise("WS", meta, counts_filtered, "sensitive", WS_DIR, tf, config)
    wt_res, wt_sig, wt_tf, _ = run_pairwise("WT", meta, counts_filtered, "tolerant", WT_DIR, tf, config)
    int_res, int_sig, int_tf, _, vst_df = run_interaction(meta, counts_filtered, tf, config)
    _, responsive, category_counts, _ = make_tf_summary(ws_res, wt_res, int_res, tf, meta, vst_df, config)
    write_summary(config, meta, counts_all, counts_filtered, tf, ws_sig, wt_sig, int_sig, responsive, category_counts)

    log.info("Pipeline completed successfully")
    print("\nSUCCESS: full expression analysis finished.")
    print("Open analysis_run_summary.txt first, then inspect 06_figures/ and 05_TF_DEG_summary/.")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        log.error("Pipeline failed: %s", e)
        log.error(traceback.format_exc())
        print("\nERROR: pipeline stopped. Check pipeline.log for details.")
        raise
