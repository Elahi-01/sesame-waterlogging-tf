from __future__ import annotations

import os
os.environ.setdefault("MPLBACKEND", "Agg")

import json
import math
import re
import sys
import time
import logging
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import numpy as np
import pandas as pd
import requests
from scipy.stats import fisher_exact, rankdata, t as student_t
import matplotlib
matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

ROOT = Path(__file__).resolve().parent
INP = ROOT / "00_input"
GENESET = ROOT / "01_gene_sets"
CACHE = ROOT / "02_annotation_cache"
GO_OUT = ROOT / "03_GO_enrichment"
KEGG_OUT = ROOT / "04_KEGG_enrichment"
CAND_OUT = ROOT / "05_candidate_pathway_support"
FIG = ROOT / "06_figures"
REPORT = ROOT / "07_report_tables"
for d in [GENESET, CACHE, GO_OUT, KEGG_OUT, CAND_OUT, FIG, REPORT]:
    d.mkdir(parents=True, exist_ok=True)

with open(ROOT / "config.json", encoding="utf-8") as f:
    CFG = json.load(f)

LOG = logging.getLogger("sesame_go_kegg")
LOG.setLevel(logging.INFO)
_fmt = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")
_sh = logging.StreamHandler(sys.stdout); _sh.setFormatter(_fmt); LOG.addHandler(_sh)
_fh = logging.FileHandler(ROOT / "go_kegg_pipeline.log", mode="w", encoding="utf-8"); _fh.setFormatter(_fmt); LOG.addHandler(_fh)

SAMPLE_ORDER = [
    "SRR8490170", "SRR8490169", "SRR8490168",
    "SRR8506482", "SRR8506485", "SRR8506484",
    "SRR8480967", "SRR8480966", "SRR8480965",
    "SRR8506450", "SRR8506449", "SRR8506448",
]
WT_SAMPLES = ["SRR8480967", "SRR8480966", "SRR8480965", "SRR8506450", "SRR8506449", "SRR8506448"]

STRESS_THEME_PATTERNS = {
    "Hypoxia_fermentation": [r"hypoxi", r"anaerob", r"oxygen", r"ferment", r"alcohol dehydrogen", r"pyruvate decarbox"],
    "ROS_redox": [r"reactive oxygen", r"oxidative stress", r"oxidation-reduction", r"redox", r"peroxid", r"superoxide", r"ascorbate", r"glutathione"],
    "Hormone_signaling": [r"hormone", r"ethylene", r"abscisic", r"auxin", r"jasmon", r"salicylic", r"gibberell", r"cytokinin"],
    "MAPK_signaling": [r"mapk", r"mitogen-activated", r"protein kinase", r"signal transduction"],
    "Energy_carbon": [r"glycolysis", r"gluconeogenesis", r"pyruvate", r"carbohydrate", r"starch", r"sucrose"],
    "Peroxisome_detox": [r"peroxisom", r"glutathione", r"detox"],
    "Water_transport": [r"water transport", r"aquaporin", r"water channel", r"transmembrane water"],
    "Stress_response": [r"response to stress", r"response to stimulus", r"stress-activated", r"defense response"]
}


def bh_adjust(pvals: Iterable[float]) -> np.ndarray:
    p = np.asarray(list(pvals), dtype=float)
    out = np.full(len(p), np.nan, dtype=float)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return out
    x = p[ok]
    order = np.argsort(x)
    ranked = np.empty_like(x)
    running = 1.0
    m = len(x)
    for i in range(m - 1, -1, -1):
        idx = order[i]
        val = x[idx] * m / (i + 1)
        running = min(running, val)
        ranked[idx] = min(running, 1.0)
    out[ok] = ranked
    return out


def loc_to_numeric(gene: str) -> str | None:
    m = re.fullmatch(r"LOC(\d+)", str(gene).strip())
    return m.group(1) if m else None


def numeric_to_loc(gid: str) -> str:
    return f"LOC{str(gid).strip()}"


def sig_mask(df: pd.DataFrame, padj=0.05, lfc=1.0) -> pd.Series:
    return df["padj"].notna() & (df["padj"] < padj) & (df["log2FoldChange"].abs() > lfc)


def write_gene_list(name: str, genes: Iterable[str]):
    genes = sorted(set(map(str, genes)))
    (GENESET / f"{name}.txt").write_text("\n".join(genes) + ("\n" if genes else ""), encoding="utf-8")


def request_text(url: str, timeout: int | None = None, attempts: int = 4) -> str:
    timeout = timeout or int(CFG["internet_timeout_seconds"])
    headers = {"User-Agent": "SesameInternshipPathwayPipeline/1.0 (academic research)"}
    last = None
    for i in range(attempts):
        try:
            r = requests.get(url, timeout=timeout, headers=headers)
            r.raise_for_status()
            return r.text
        except Exception as e:
            last = e
            LOG.warning("Download attempt %d/%d failed for %s: %s", i + 1, attempts, url, e)
            time.sleep(min(2 ** i, 8))
    raise RuntimeError(f"Could not download {url}. Check internet/firewall. Last error: {last}")


def build_gene_sets():
    ws = pd.read_csv(INP / "WS_DESeq2_all_results.csv").set_index("Gene_ID")
    wt = pd.read_csv(INP / "WT_DESeq2_all_results.csv").set_index("Gene_ID")
    it = pd.read_csv(INP / "genotype_treatment_interaction_all_results.csv").set_index("Gene_ID")
    common_idx = sorted(set(ws.index) & set(wt.index) & set(it.index))
    ws, wt, it = ws.loc[common_idx], wt.loc[common_idx], it.loc[common_idx]

    ws_sig = sig_mask(ws, CFG["deg_padj"], CFG["deg_abs_log2fc"])
    wt_sig = sig_mask(wt, CFG["deg_padj"], CFG["deg_abs_log2fc"])
    int_fdr = it["padj"].notna() & (it["padj"] < CFG["interaction_fdr"])
    int_strict = int_fdr & (it["log2FoldChange"].abs() > CFG["interaction_strict_abs_log2fc"])
    common = ws_sig & wt_sig
    wt_specific = wt_sig & ~ws_sig
    ws_specific = ws_sig & ~wt_sig
    same_dir = np.sign(ws["log2FoldChange"]) == np.sign(wt["log2FoldChange"])
    common_wt_stronger = common & same_dir & (wt["log2FoldChange"].abs() > ws["log2FoldChange"].abs())
    tolerance_union = wt_specific | int_fdr

    sets = {
        "WS_significant_DEGs": set(ws.index[ws_sig]),
        "WT_significant_DEGs": set(wt.index[wt_sig]),
        "Common_DEGs": set(wt.index[common]),
        "WS_specific_DEGs": set(wt.index[ws_specific]),
        "WT_specific_DEGs": set(wt.index[wt_specific]),
        "Common_WT_stronger_same_direction_DEGs": set(wt.index[common_wt_stronger]),
        "Interaction_FDR_DEGs": set(it.index[int_fdr]),
        "Interaction_strict_DEGs": set(it.index[int_strict]),
        "Tolerance_union_exploratory": set(wt.index[tolerance_union]),
    }
    for name, genes in sets.items():
        write_gene_list(name, genes)

    summary = pd.DataFrame([{"Gene_set": k, "Gene_count": len(v)} for k, v in sets.items()])
    summary.to_csv(GENESET / "gene_set_sizes.csv", index=False)

    merged = pd.DataFrame(index=common_idx)
    merged.index.name = "Gene_ID"
    merged["WS_log2FC"] = ws["log2FoldChange"]
    merged["WS_padj"] = ws["padj"]
    merged["WS_significant"] = ws_sig
    merged["WT_log2FC"] = wt["log2FoldChange"]
    merged["WT_padj"] = wt["padj"]
    merged["WT_significant"] = wt_sig
    merged["Interaction_log2FC"] = it["log2FoldChange"]
    merged["Interaction_padj"] = it["padj"]
    merged["Interaction_FDR"] = int_fdr
    merged["Interaction_strict"] = int_strict
    merged["WT_specific"] = wt_specific
    merged["WS_specific"] = ws_specific
    merged["Common"] = common
    merged["Common_WT_stronger_same_direction"] = common_wt_stronger
    merged.to_csv(GENESET / "genomewide_expression_evidence_table.csv")
    return sets, merged


def vectorized_spearman(rank_mat: np.ndarray, tf_rank: np.ndarray) -> np.ndarray:
    x = rank_mat.astype(float)
    y = tf_rank.astype(float)
    x = x - x.mean(axis=1, keepdims=True)
    y = y - y.mean()
    xnorm = np.sqrt(np.sum(x * x, axis=1))
    ynorm = math.sqrt(float(np.sum(y * y)))
    denom = xnorm * ynorm
    num = x @ y
    with np.errstate(divide="ignore", invalid="ignore"):
        rho = num / denom
    rho[~np.isfinite(rho)] = 0.0
    return np.clip(rho, -1.0, 1.0)


def rho_pvalues(rho: np.ndarray, n: int) -> np.ndarray:
    rho = np.clip(rho, -0.999999999, 0.999999999)
    tstat = rho * np.sqrt((n - 2) / np.maximum(1e-15, 1 - rho ** 2))
    return 2 * student_t.sf(np.abs(tstat), df=n - 2)


def build_candidate_associated_sets(expr_evidence: pd.DataFrame):
    vst = pd.read_csv(INP / "all_samples_VST_counts.csv")
    gene_col = "Geneid" if "Geneid" in vst.columns else vst.columns[0]
    vst = vst.set_index(gene_col)
    samples = [s for s in SAMPLE_ORDER if s in vst.columns]
    if len(samples) != 12:
        raise ValueError(f"Expected 12 samples in VST matrix, found {len(samples)}")
    candidates = pd.read_csv(INP / "candidate_TFs_used_for_marker_support.csv")
    gene_candidate_col = "Gene_ID" if "Gene_ID" in candidates.columns else "Gene"
    candidates = candidates.drop_duplicates(gene_candidate_col)
    cand_genes = [g for g in candidates[gene_candidate_col].astype(str) if g in vst.index]
    LOG.info("Candidate-associated analysis: %d candidate TFs present in VST", len(cand_genes))

    X = vst[samples].astype(float).values
    ranks_all = rankdata(X, axis=1, method="average")
    wt_idx = [samples.index(s) for s in WT_SAMPLES if s in samples]
    X_wt = X[:, wt_idx]
    ranks_wt = rankdata(X_wt, axis=1, method="average")
    genes = vst.index.astype(str).to_numpy()
    gene_to_row = {g: i for i, g in enumerate(genes)}

    tolerance_pool = set(expr_evidence.index[expr_evidence["WT_specific"] | expr_evidence["Interaction_FDR"] | expr_evidence["Common_WT_stronger_same_direction"]])
    all_rows = []
    summary_rows = []
    assoc_sets = {}

    for tf in cand_genes:
        i = gene_to_row[tf]
        rho_all = vectorized_spearman(ranks_all, ranks_all[i])
        p_all = rho_pvalues(rho_all, len(samples))
        fdr_all = bh_adjust(p_all)
        rho_wt = vectorized_spearman(ranks_wt, ranks_wt[i])
        p_wt = rho_pvalues(rho_wt, len(wt_idx))
        same_direction = np.sign(rho_all) == np.sign(rho_wt)
        robust = (
            (np.abs(rho_all) >= CFG["candidate_corr_abs_rho_global"]) &
            (fdr_all < CFG["candidate_corr_global_fdr"]) &
            (np.abs(rho_wt) >= CFG["candidate_corr_abs_rho_wt"]) &
            same_direction
        )
        robust[i] = False
        primary = robust & np.array([g in tolerance_pool for g in genes]) if CFG["candidate_assoc_require_tolerance_pool"] else robust
        pos = primary & (rho_all > 0)
        neg = primary & (rho_all < 0)

        rows = pd.DataFrame({
            "Candidate_TF": tf,
            "Associated_gene": genes,
            "Spearman_rho_all12": rho_all,
            "p_all12": p_all,
            "FDR_all12": fdr_all,
            "Spearman_rho_WT6": rho_wt,
            "p_WT6_exploratory": p_wt,
            "direction_concordant": same_direction,
            "robust_all_gene_edge": robust,
            "Tolerance_pool_gene": [g in tolerance_pool for g in genes],
            "primary_candidate_associated_DEG": primary,
            "Association_direction": np.where(rho_all > 0, "positive", np.where(rho_all < 0, "negative", "zero"))
        })
        rows = rows[rows["robust_all_gene_edge"]].copy().sort_values("FDR_all12")
        rows.to_csv(CAND_OUT / f"{tf}_robust_coexpression_edges.csv", index=False)
        all_rows.append(rows)

        pos_genes = set(genes[pos]); neg_genes = set(genes[neg]); all_primary = pos_genes | neg_genes
        assoc_sets[f"CAND_{tf}_positive_DEGs"] = pos_genes
        assoc_sets[f"CAND_{tf}_negative_DEGs"] = neg_genes
        assoc_sets[f"CAND_{tf}_all_DEGs"] = all_primary
        write_gene_list(f"CAND_{tf}_positive_DEGs", pos_genes)
        write_gene_list(f"CAND_{tf}_negative_DEGs", neg_genes)
        write_gene_list(f"CAND_{tf}_all_DEGs", all_primary)
        summary_rows.append({
            "Gene_ID": tf,
            "Robust_all_gene_edges": int(robust.sum()),
            "Primary_tolerance_pool_edges": int(primary.sum()),
            "Positive_primary_genes": len(pos_genes),
            "Negative_primary_genes": len(neg_genes),
            "Eligible_positive_for_enrichment": len(pos_genes) >= CFG["min_candidate_associated_genes_for_enrichment"],
            "Eligible_negative_for_enrichment": len(neg_genes) >= CFG["min_candidate_associated_genes_for_enrichment"]
        })

    if all_rows:
        pd.concat(all_rows, ignore_index=True).to_csv(CAND_OUT / "all_candidate_robust_coexpression_edges.csv", index=False)
    pd.DataFrame(summary_rows).to_csv(CAND_OUT / "candidate_associated_gene_set_summary.csv", index=False)
    return assoc_sets, pd.DataFrame(summary_rows)


def download_uniprot_go(force=False):
    raw = CACHE / "uniprot_sesamum_indicum_GO_geneid.tsv"
    if raw.exists() and raw.stat().st_size > 1000 and not force:
        LOG.info("Using cached UniProt GO mapping: %s", raw.name)
    else:
        fields = "accession,xref_geneid,go_p,go_f,go_c"
        url = f"https://rest.uniprot.org/uniprotkb/stream?compressed=false&format=tsv&query=%28organism_id%3A{CFG['ncbi_taxid']}%29&fields={fields}"
        LOG.info("Downloading Sesamum indicum GO annotations from UniProtKB REST...")
        text = request_text(url)
        raw.write_text(text, encoding="utf-8")
    df = pd.read_csv(raw, sep="\t", dtype=str).fillna("")
    if df.shape[1] < 5:
        raise RuntimeError("Unexpected UniProt TSV format: fewer than 5 columns")
    # Requested field order is fixed. Rename by position to avoid display-header changes.
    df = df.iloc[:, :5].copy()
    df.columns = ["UniProt", "GeneID_field", "GO_BP_field", "GO_MF_field", "GO_CC_field"]

    rows = []
    ns_map = {"GO_BP_field": "BP", "GO_MF_field": "MF", "GO_CC_field": "CC"}
    term_re = re.compile(r"([^;]+?)\s*\[(GO:\d{7})\]")
    for _, r in df.iterrows():
        geneids = sorted(set(re.findall(r"\b\d{5,}\b", r["GeneID_field"])))
        if not geneids:
            continue
        for col, ns in ns_map.items():
            field = str(r[col])
            if not field:
                continue
            found = term_re.findall(field)
            if found:
                terms = [(name.strip(), goid) for name, goid in found]
            else:
                goids = re.findall(r"GO:\d{7}", field)
                terms = [(goid, goid) for goid in goids]
            for gid in geneids:
                for name, goid in terms:
                    rows.append((numeric_to_loc(gid), goid, name, ns, r["UniProt"]))
    go = pd.DataFrame(rows, columns=["Gene_ID", "GO_ID", "GO_term", "Namespace", "UniProt_accession"]).drop_duplicates()
    if go.empty:
        raise RuntimeError("UniProt download succeeded but no GeneID-to-GO mappings were parsed.")
    go.to_csv(CACHE / "GO_TERM2GENE_UniProt_Sesamum_indicum.csv", index=False)
    return go


def download_kegg(force=False):
    link_file = CACHE / "KEGG_sind_gene_pathway_links.tsv"
    name_file = CACHE / "KEGG_sind_pathway_names.tsv"
    if (not link_file.exists()) or force:
        LOG.info("Downloading KEGG gene-pathway links for organism '%s'...", CFG["kegg_organism"])
        text = request_text(f"https://rest.kegg.jp/link/pathway/{CFG['kegg_organism']}")
        link_file.write_text(text, encoding="utf-8")
    if (not name_file.exists()) or force:
        LOG.info("Downloading KEGG pathway names for organism '%s'...", CFG["kegg_organism"])
        text = request_text(f"https://rest.kegg.jp/list/pathway/{CFG['kegg_organism']}")
        name_file.write_text(text, encoding="utf-8")

    links = []
    for line in link_file.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        a, b = line.split("\t")[:2]
        if a.startswith(f"{CFG['kegg_organism']}:") and b.startswith("path:"):
            kgene, path = a, b.replace("path:", "")
        elif b.startswith(f"{CFG['kegg_organism']}:") and a.startswith("path:"):
            kgene, path = b, a.replace("path:", "")
        else:
            continue
        gid = kgene.split(":", 1)[1]
        links.append((numeric_to_loc(gid), path))
    link_df = pd.DataFrame(links, columns=["Gene_ID", "Pathway_ID"]).drop_duplicates()

    names = {}
    for line in name_file.read_text(encoding="utf-8").splitlines():
        if not line.strip(): continue
        pid, pname = line.split("\t", 1)
        names[pid.replace("path:", "")] = pname
    link_df["Pathway_name"] = link_df["Pathway_ID"].map(names).fillna(link_df["Pathway_ID"])
    link_df.to_csv(CACHE / "KEGG_TERM2GENE_Sesamum_indicum.csv", index=False)
    return link_df


def theme_tags(term_name: str) -> str:
    s = str(term_name).lower()
    tags = []
    for theme, pats in STRESS_THEME_PATTERNS.items():
        if any(re.search(p, s, flags=re.I) for p in pats):
            tags.append(theme)
    return ";".join(tags)


def enrich_one(query_genes: set[str], mapping: pd.DataFrame, term_col: str, name_col: str,
               universe: set[str], min_bg: int, max_bg: int, min_overlap: int) -> pd.DataFrame:
    annotated_universe = set(mapping["Gene_ID"]) & universe
    q = set(query_genes) & annotated_universe
    if len(q) == 0 or len(annotated_universe) == 0:
        return pd.DataFrame()
    m = mapping[mapping["Gene_ID"].isin(annotated_universe)].drop_duplicates(["Gene_ID", term_col])
    rows = []
    for term, grp in m.groupby(term_col, sort=False):
        bg_genes = set(grp["Gene_ID"])
        bg_n = len(bg_genes)
        if bg_n < min_bg or bg_n > max_bg:
            continue
        overlap = q & bg_genes
        a = len(overlap)
        if a < min_overlap:
            continue
        b = len(q) - a
        c = bg_n - a
        d = len(annotated_universe) - a - b - c
        if d < 0:
            continue
        odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
        name_vals = grp[name_col].dropna().astype(str)
        name = name_vals.iloc[0] if len(name_vals) else str(term)
        rows.append({
            "Term_ID": term,
            "Term_name": name,
            "Query_annotated_genes": len(q),
            "Background_annotated_genes": len(annotated_universe),
            "Term_background_genes": bg_n,
            "Overlap_count": a,
            "Gene_ratio": a / len(q),
            "Background_ratio": bg_n / len(annotated_universe),
            "Odds_ratio": odds,
            "p_value": p,
            "Overlap_genes": ";".join(sorted(overlap)),
        })
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["FDR_BH"] = bh_adjust(out["p_value"])
    out["Significant_FDR_0_05"] = out["FDR_BH"] < CFG["enrichment_fdr"]
    out["Exploratory_FDR_0_10"] = out["FDR_BH"] < CFG["exploratory_fdr"]
    out["Stress_theme_tags"] = out["Term_name"].map(theme_tags)
    out = out.sort_values(["FDR_BH", "p_value", "Overlap_count"], ascending=[True, True, False])
    return out


def run_enrichments(gene_sets: Dict[str, set[str]], assoc_sets: Dict[str, set[str]], go_map, kegg_map, universe):
    all_sets = dict(gene_sets)
    all_sets.update(assoc_sets)
    go_summary = []
    kegg_summary = []
    candidate_enrich_names = [k for k in assoc_sets if k.endswith("_positive_DEGs") or k.endswith("_negative_DEGs")]

    for name, genes in all_sets.items():
        is_candidate = name.startswith("CAND_")
        if is_candidate and len(genes) < CFG["min_candidate_associated_genes_for_enrichment"]:
            continue
        for ns in ["BP", "MF", "CC"]:
            sub = go_map[go_map["Namespace"] == ns].copy()
            out = enrich_one(set(genes), sub, "GO_ID", "GO_term", universe,
                             CFG["min_term_background_genes"], CFG["max_go_term_background_genes"], CFG["min_overlap_genes"])
            if not out.empty:
                out.insert(0, "Gene_set", name); out.insert(1, "Namespace", ns)
            out.to_csv(GO_OUT / f"{name}_GO_{ns}_enrichment.csv", index=False)
            go_summary.append({
                "Gene_set": name, "Namespace": ns, "Input_genes": len(genes), "Terms_tested_with_overlap": len(out),
                "FDR_0_05_terms": int((out["FDR_BH"] < 0.05).sum()) if not out.empty else 0,
                "FDR_0_10_terms": int((out["FDR_BH"] < 0.10).sum()) if not out.empty else 0,
                "Stress_theme_FDR_0_05_terms": int(((out["FDR_BH"] < 0.05) & out["Stress_theme_tags"].ne("")).sum()) if not out.empty else 0
            })

        kout = enrich_one(set(genes), kegg_map, "Pathway_ID", "Pathway_name", universe,
                          CFG["min_term_background_genes"], CFG["max_kegg_term_background_genes"], CFG["min_overlap_genes"])
        if not kout.empty:
            kout.insert(0, "Gene_set", name)
        kout.to_csv(KEGG_OUT / f"{name}_KEGG_enrichment.csv", index=False)
        kegg_summary.append({
            "Gene_set": name, "Input_genes": len(genes), "Pathways_tested_with_overlap": len(kout),
            "FDR_0_05_pathways": int((kout["FDR_BH"] < 0.05).sum()) if not kout.empty else 0,
            "FDR_0_10_pathways": int((kout["FDR_BH"] < 0.10).sum()) if not kout.empty else 0,
            "Stress_theme_FDR_0_05_pathways": int(((kout["FDR_BH"] < 0.05) & kout["Stress_theme_tags"].ne("")).sum()) if not kout.empty else 0
        })

    pd.DataFrame(go_summary).to_csv(REPORT / "GO_enrichment_summary.csv", index=False)
    pd.DataFrame(kegg_summary).to_csv(REPORT / "KEGG_enrichment_summary.csv", index=False)


def save_direct_candidate_annotations(go_map, kegg_map):
    candidates = pd.read_csv(INP / "candidate_TFs_used_for_marker_support.csv")
    gcol = "Gene_ID" if "Gene_ID" in candidates.columns else candidates.columns[0]
    cgenes = set(candidates[gcol].astype(str))
    go = go_map[go_map["Gene_ID"].isin(cgenes)].copy().sort_values(["Gene_ID", "Namespace", "GO_ID"])
    ke = kegg_map[kegg_map["Gene_ID"].isin(cgenes)].copy().sort_values(["Gene_ID", "Pathway_ID"])
    go.to_csv(CAND_OUT / "candidate_direct_GO_annotations.csv", index=False)
    ke.to_csv(CAND_OUT / "candidate_direct_KEGG_pathways.csv", index=False)


def build_candidate_pathway_support():
    candidates = pd.read_csv(INP / "candidate_TFs_used_for_marker_support.csv")
    gcol = "Gene_ID" if "Gene_ID" in candidates.columns else candidates.columns[0]
    marker = pd.read_csv(INP / "candidate_marker_support_summary.csv")
    rows = []
    for _, c in candidates.iterrows():
        gene = str(c[gcol])
        rec = {"Gene_ID": gene}
        for k in ["New_name", "Family", "ML_consensus_rank", "ML_consensus_score", "Category", "WT_log2FoldChange", "WT_padj", "Interaction_log2FoldChange", "Interaction_padj", "Tolerance_candidate_eligible", "Interaction_FDR_support"]:
            if k in c.index:
                rec[k] = c[k]
        # Candidate positive/negative enrichment counts
        for direction in ["positive", "negative"]:
            prefix = f"CAND_{gene}_{direction}_DEGs"
            go_sig = 0; go_theme = 0; k_sig = 0; k_theme = 0; best_fdr = np.nan
            for ns in ["BP", "MF", "CC"]:
                p = GO_OUT / f"{prefix}_GO_{ns}_enrichment.csv"
                if p.exists() and p.stat().st_size > 1:
                    try:
                        d = pd.read_csv(p)
                    except pd.errors.EmptyDataError:
                        d = pd.DataFrame()
                    if not d.empty and "FDR_BH" in d:
                        sig = d[d["FDR_BH"] < CFG["enrichment_fdr"]]
                        go_sig += len(sig)
                        go_theme += int(sig["Stress_theme_tags"].fillna("").ne("").sum())
                        if len(sig):
                            x = sig["FDR_BH"].min()
                            best_fdr = x if not np.isfinite(best_fdr) else min(best_fdr, x)
            p = KEGG_OUT / f"{prefix}_KEGG_enrichment.csv"
            if p.exists() and p.stat().st_size > 1:
                try:
                    d = pd.read_csv(p)
                except pd.errors.EmptyDataError:
                    d = pd.DataFrame()
                if not d.empty and "FDR_BH" in d:
                    sig = d[d["FDR_BH"] < CFG["enrichment_fdr"]]
                    k_sig = len(sig)
                    k_theme = int(sig["Stress_theme_tags"].fillna("").ne("").sum())
                    if len(sig):
                        x = sig["FDR_BH"].min()
                        best_fdr = x if not np.isfinite(best_fdr) else min(best_fdr, x)
            rec[f"{direction}_GO_sig_terms"] = go_sig
            rec[f"{direction}_GO_stress_theme_terms"] = go_theme
            rec[f"{direction}_KEGG_sig_pathways"] = k_sig
            rec[f"{direction}_KEGG_stress_theme_pathways"] = k_theme
            rec[f"{direction}_best_enrichment_FDR"] = best_fdr

        md = marker[marker["Gene_ID"].astype(str) == gene]
        if len(md):
            for k in ["Robust_edge_count", "Strict_WT_FDR_edge_count", "Supported_marker_group_count", "Mean_robust_edge_fraction_across_marker_groups"]:
                if k in md.columns:
                    rec[f"Marker_{k}"] = md.iloc[0][k]
        rec["Pathway_support_FDR05_total"] = rec.get("positive_GO_sig_terms", 0) + rec.get("negative_GO_sig_terms", 0) + rec.get("positive_KEGG_sig_pathways", 0) + rec.get("negative_KEGG_sig_pathways", 0)
        rec["Stress_theme_support_FDR05_total"] = rec.get("positive_GO_stress_theme_terms", 0) + rec.get("negative_GO_stress_theme_terms", 0) + rec.get("positive_KEGG_stress_theme_pathways", 0) + rec.get("negative_KEGG_stress_theme_pathways", 0)
        rows.append(rec)
    out = pd.DataFrame(rows)
    if "ML_consensus_rank" in out.columns:
        out = out.sort_values(["Stress_theme_support_FDR05_total", "Pathway_support_FDR05_total", "ML_consensus_rank"], ascending=[False, False, True])
    out.to_csv(CAND_OUT / "candidate_pathway_support_summary_PRE_FINAL.csv", index=False)
    return out


def setup_plot():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 10,
        "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.fontsize": 8, "pdf.fonttype": 42, "ps.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False
    })


def save_both(fig, stem):
    fig.savefig(FIG / f"{stem}.png", dpi=CFG["figure_dpi"], bbox_inches="tight")
    fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def dotplot(df: pd.DataFrame, title: str, stem: str, max_terms=None):
    if df is None or df.empty or "FDR_BH" not in df:
        return
    max_terms = max_terms or CFG["max_terms_per_dotplot"]
    sig = df[df["FDR_BH"] < CFG["enrichment_fdr"]].copy()
    exploratory = False
    if sig.empty:
        sig = df[df["FDR_BH"] < CFG["exploratory_fdr"]].copy()
        exploratory = True
    if sig.empty:
        sig = df.head(max_terms).copy()
        exploratory = True
    else:
        sig = sig.head(max_terms).copy()
    sig["plot_score"] = -np.log10(sig["FDR_BH"].clip(lower=1e-300))
    sig = sig.sort_values("plot_score", ascending=True)
    h = max(3.2, 0.32 * len(sig) + 1.4)
    fig, ax = plt.subplots(figsize=(6.6, h))
    sc = ax.scatter(sig["Gene_ratio"], sig["Term_name"], s=28 + 15 * sig["Overlap_count"], c=sig["plot_score"], cmap="viridis")
    ax.set_xlabel("Gene ratio")
    ax.set_ylabel("")
    ax.set_title(title + (" (exploratory: no FDR < 0.05 terms)" if exploratory else ""))
    cb = fig.colorbar(sc, ax=ax, pad=0.02); cb.set_label("−log10(FDR)")
    ax.grid(axis="x", alpha=0.2, linewidth=0.5)
    save_both(fig, stem)


def make_figures(gene_sets, go_map, kegg_map, universe, cand_support):
    setup_plot()
    # Fig 01: gene set sizes
    s = pd.read_csv(GENESET / "gene_set_sizes.csv")
    order = ["WS_significant_DEGs", "WT_significant_DEGs", "Common_DEGs", "WS_specific_DEGs", "WT_specific_DEGs", "Interaction_FDR_DEGs", "Interaction_strict_DEGs"]
    s = s[s["Gene_set"].isin(order)].copy()
    s["Gene_set"] = pd.Categorical(s["Gene_set"], order, ordered=True); s = s.sort_values("Gene_set")
    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    ax.barh(s["Gene_set"].str.replace("_", " "), s["Gene_count"])
    ax.invert_yaxis(); ax.set_xlabel("Genes"); ax.set_title("Expression-derived gene sets used for pathway analysis")
    for i, v in enumerate(s["Gene_count"]): ax.text(v, i, f" {int(v):,}", va="center", fontsize=8)
    save_both(fig, "Fig01_pathway_gene_set_sizes")

    # Key enrichment figures
    for setname, label, num in [
        ("WT_significant_DEGs", "WT significant DEGs", "02"),
        ("WT_specific_DEGs", "WT-specific DEGs", "04"),
        ("Interaction_FDR_DEGs", "Genotype × treatment interaction (FDR < 0.05)", "06")
    ]:
        gp = GO_OUT / f"{setname}_GO_BP_enrichment.csv"
        kp = KEGG_OUT / f"{setname}_KEGG_enrichment.csv"
        if gp.exists():
            try: d = pd.read_csv(gp)
            except pd.errors.EmptyDataError: d = pd.DataFrame()
            dotplot(d, f"GO Biological Process — {label}", f"Fig{num}_GO_BP_{setname}")
        if kp.exists():
            try: d = pd.read_csv(kp)
            except pd.errors.EmptyDataError: d = pd.DataFrame()
            dotplot(d, f"KEGG — {label}", f"Fig{int(num)+1:02d}_KEGG_{setname}")

    # Annotation coverage
    go_genes = set(go_map["Gene_ID"]) & universe
    kg_genes = set(kegg_map["Gene_ID"]) & universe
    cov = pd.DataFrame({"Annotation": ["GO (UniProtKB)", "KEGG pathway"], "Annotated_genes": [len(go_genes), len(kg_genes)]})
    cov["Percent_of_expression_universe"] = 100 * cov["Annotated_genes"] / len(universe)
    fig, ax = plt.subplots(figsize=(4.8, 3.3))
    ax.bar(cov["Annotation"], cov["Percent_of_expression_universe"])
    ax.set_ylabel("Expression-universe genes annotated (%)"); ax.set_title("Functional annotation coverage")
    ax.set_ylim(0, max(100, cov["Percent_of_expression_universe"].max() * 1.15))
    for i, r in cov.iterrows(): ax.text(i, r["Percent_of_expression_universe"], f"{r['Annotated_genes']:,}\n({r['Percent_of_expression_universe']:.1f}%)", ha="center", va="bottom", fontsize=8)
    save_both(fig, "Fig08_annotation_coverage")

    # Candidate support summary figure
    if cand_support is not None and not cand_support.empty and "New_name" in cand_support:
        plot = cand_support.copy()
        plot["Support"] = plot["Stress_theme_support_FDR05_total"].fillna(0)
        plot = plot.sort_values(["Family", "Support", "ML_consensus_rank"], ascending=[True, False, True])
        fig, ax = plt.subplots(figsize=(6.8, max(4.2, 0.28 * len(plot) + 1.5)))
        ax.barh(plot["New_name"], plot["Support"])
        ax.invert_yaxis(); ax.set_xlabel("FDR < 0.05 stress-theme GO/KEGG terms from candidate-associated DEGs")
        ax.set_title("Candidate pathway support before final 2+2+2 selection")
        save_both(fig, "Fig09_candidate_stress_theme_pathway_support")


def write_annotation_coverage(go_map, kegg_map, universe):
    rows = []
    for name, mp in [("GO_UniProtKB", go_map), ("KEGG_pathway", kegg_map)]:
        ann = set(mp["Gene_ID"]) & universe
        rows.append({"Annotation_source": name, "Expression_universe_genes": len(universe), "Annotated_universe_genes": len(ann), "Coverage_percent": 100 * len(ann) / len(universe)})
    df = pd.DataFrame(rows)
    df.to_csv(REPORT / "annotation_coverage.csv", index=False)
    return df


def write_report_notes(coverage, gene_sets, cand_assoc_summary, cand_support):
    notes = []
    notes.append("Sesame GO/KEGG Pathway Analysis — SAFE INTERPRETATION NOTES")
    notes.append("===========================================================")
    notes.append("")
    notes.append("Primary enrichment background: genes retained in the final expression/VST universe AND annotated by the corresponding database.")
    notes.append("GO source: UniProtKB Sesamum indicum (NCBI taxonomy 4182) GeneID-linked GO annotations downloaded at run time.")
    notes.append("KEGG source: KEGG REST organism code 'sind'.")
    notes.append("Fisher's exact test (greater) + Benjamini-Hochberg correction is used.")
    notes.append("Candidate-associated pathway support uses co-expressed genes that also show WT differential expression or genotype×treatment FDR support; it is supportive association, not direct TF regulation.")
    notes.append("")
    for _, r in coverage.iterrows():
        notes.append(f"{r['Annotation_source']} coverage: {int(r['Annotated_universe_genes'])}/{int(r['Expression_universe_genes'])} ({r['Coverage_percent']:.1f}%).")
    notes.append("")
    notes.append("Do NOT call the 17 pre-pathway candidates final genes. Final 2 bZIP + 2 WRKY + 2 ERF/AP2 should be locked only after reviewing Expression + ML + marker + GO/KEGG evidence together.")
    (REPORT / "REPORT_WORDING_SAFE.txt").write_text("\n".join(notes) + "\n", encoding="utf-8")


def main():
    LOG.info("Starting FINAL GO/KEGG pathway pipeline")
    gene_sets, expr_evidence = build_gene_sets()
    universe = set(expr_evidence.index.astype(str))
    LOG.info("Expression universe: %d genes", len(universe))
    assoc_sets, cand_assoc_summary = build_candidate_associated_sets(expr_evidence)

    go_map = download_uniprot_go(force=False)
    kegg_map = download_kegg(force=False)
    coverage = write_annotation_coverage(go_map, kegg_map, universe)
    LOG.info("Annotation coverage:\n%s", coverage.to_string(index=False))

    # Hard safety check: do not silently publish a badly mapped GO analysis.
    go_cov = coverage.loc[coverage["Annotation_source"] == "GO_UniProtKB", "Coverage_percent"].iloc[0]
    if go_cov < 5:
        raise RuntimeError(f"GO mapping coverage is only {go_cov:.2f}% of the expression universe. GO enrichment stopped to avoid a misleading result.")

    run_enrichments(gene_sets, assoc_sets, go_map, kegg_map, universe)
    save_direct_candidate_annotations(go_map, kegg_map)
    cand_support = build_candidate_pathway_support()
    make_figures(gene_sets, go_map, kegg_map, universe, cand_support)
    write_report_notes(coverage, gene_sets, cand_assoc_summary, cand_support)

    # Combined summary
    summary_lines = [
        "Sesame FINAL GO/KEGG Pathway Pipeline — RUN SUMMARY",
        "=================================================",
        f"Expression universe: {len(universe)} genes",
        f"Candidate TFs: {pd.read_csv(INP / 'candidate_TFs_used_for_marker_support.csv').shape[0]}",
        "",
        "Key gene sets:"
    ]
    for k in ["WS_significant_DEGs", "WT_significant_DEGs", "WT_specific_DEGs", "Interaction_FDR_DEGs", "Interaction_strict_DEGs"]:
        summary_lines.append(f"  {k}: {len(gene_sets[k])}")
    summary_lines += ["", "Annotation coverage:"]
    for _, r in coverage.iterrows():
        summary_lines.append(f"  {r['Annotation_source']}: {int(r['Annotated_universe_genes'])}/{int(r['Expression_universe_genes'])} ({r['Coverage_percent']:.1f}%)")
    summary_lines += [
        "",
        "Main outputs:",
        "  03_GO_enrichment/",
        "  04_KEGG_enrichment/",
        "  05_candidate_pathway_support/candidate_pathway_support_summary_PRE_FINAL.csv",
        "  06_figures/ (600-dpi PNG + vector PDF)",
        "  07_report_tables/GO_enrichment_summary.csv",
        "  07_report_tables/KEGG_enrichment_summary.csv",
        "",
        "NEXT: ZIP this completed folder and send it for review. Then lock the final 2+2+2 candidate TFs using Expression + ML + marker + GO/KEGG evidence.",
    ]
    (ROOT / "GO_KEGG_RUN_SUMMARY.txt").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
    LOG.info("DONE. See GO_KEGG_RUN_SUMMARY.txt")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        LOG.exception("Pipeline stopped: %s", e)
        (ROOT / "PIPELINE_FAILED.txt").write_text(str(e) + "\n\nSee go_kegg_pipeline.log for details.\n", encoding="utf-8")
        raise
