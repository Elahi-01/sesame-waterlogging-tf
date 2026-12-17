#!/usr/bin/env python3
from __future__ import annotations

import os
os.environ.setdefault('MPLBACKEND', 'Agg')

import json
import logging
import math
import platform
import re
import sys
import urllib.parse
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import matplotlib
matplotlib.use('Agg', force=True)
import matplotlib.pyplot as plt
import networkx as nx

ROOT = Path(__file__).resolve().parent
INP = ROOT / '00_input'
OUT_ANN = ROOT / '01_annotation_marker_mapping'
OUT_EXP = ROOT / '02_marker_expression'
OUT_COR = ROOT / '03_candidate_marker_correlation'
OUT_NET = ROOT / '04_network'
OUT_FIG = ROOT / '05_figures'
OUT_TAB = ROOT / '06_report_tables'
LOGFILE = ROOT / 'marker_pipeline.log'

for d in [OUT_ANN, OUT_EXP, OUT_COR, OUT_NET, OUT_FIG, OUT_TAB]:
    d.mkdir(parents=True, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s | %(levelname)s | %(message)s',
    handlers=[logging.FileHandler(LOGFILE, mode='w', encoding='utf-8'), logging.StreamHandler(sys.stdout)],
)
log = logging.getLogger('marker')
logging.getLogger('fontTools').setLevel(logging.WARNING)
logging.getLogger('matplotlib').setLevel(logging.WARNING)

plt.rcParams.update({
    'font.size': 9,
    'axes.titlesize': 10,
    'axes.labelsize': 9,
    'xtick.labelsize': 8,
    'ytick.labelsize': 8,
    'legend.fontsize': 8,
    'figure.titlesize': 11,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'axes.spines.top': False,
    'axes.spines.right': False,
})

BIOLOGICAL_MEANING = {
    'ADH': 'Anaerobic fermentation / hypoxia response',
    'PDC': 'Anaerobic fermentation / pyruvate decarboxylation',
    'SOD': 'ROS detoxification / superoxide removal',
    'APX': 'ROS detoxification / ascorbate-peroxidase pathway',
    'HSP': 'Protein protection / stress response',
    'PIP': 'Aquaporin-mediated water transport',
}


def load_config() -> dict:
    with open(ROOT / 'config.json', encoding='utf-8') as f:
        return json.load(f)


def parse_attrs(s: str) -> Dict[str, str]:
    out = {}
    for item in s.split(';'):
        if '=' in item:
            k, v = item.split('=', 1)
            out[k] = urllib.parse.unquote(v)
    return out


def parse_gff(gff_path: Path) -> Tuple[pd.DataFrame, Dict[str, set]]:
    gene_rows = {}
    products: Dict[str, set] = {}
    with open(gff_path, encoding='utf-8', errors='replace') as f:
        for line in f:
            if not line or line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 9:
                continue
            seqid, source, ftype, start, end, score, strand, phase, attr_s = p
            attrs = parse_attrs(attr_s)
            if ftype == 'gene':
                gene = attrs.get('gene') or attrs.get('Name')
                if gene:
                    gene_rows[gene] = {
                        'Gene_ID': gene,
                        'Chr': seqid,
                        'Start': int(start),
                        'End': int(end),
                        'Strand': strand,
                        'Gene_biotype': attrs.get('gene_biotype', ''),
                    }
            elif ftype in ('mRNA', 'transcript'):
                gene = attrs.get('gene')
                product = attrs.get('product', '')
                if gene and product:
                    products.setdefault(gene, set()).add(product)
    genes = pd.DataFrame(list(gene_rows.values()))
    return genes, products


def classify_marker_products(products: Iterable[str]) -> Tuple[str | None, str | None]:
    P = list(products)
    low = [x.lower() for x in P]

    # Strict ADH marker: canonical ADH1/ADH1B annotation only.
    if any(re.search(r'^alcohol dehydrogenase 1(?:b)?(?:,|$)', x) for x in low):
        return 'ADH', 'high'

    if any('pyruvate decarboxylase 1' in x for x in low):
        conf = 'medium' if any('-like' in x for x in low) else 'high'
        return 'PDC', conf

    # Excludes copper chaperones because those do not contain the bracketed SOD enzyme annotation.
    if any('superoxide dismutase [' in x for x in low):
        conf = 'medium' if any('-like' in x for x in low) else 'high'
        return 'SOD', conf

    if any('ascorbate peroxidase' in x for x in low):
        conf = 'medium' if any(('probable' in x or 'putative' in x or '-like' in x) for x in low) else 'high'
        return 'APX', conf

    if any(('heat shock protein' in x and 'activator of' not in x) for x in low):
        conf = 'medium' if any('-like' in x for x in low) else 'high'
        return 'HSP', conf

    # PIP-specific aquaporins only; NIP/TIP/SIP aquaporins are excluded from the primary PIP set.
    if any('aquaporin pip' in x for x in low):
        conf = 'medium' if any(('probable' in x or '-like' in x) for x in low) else 'high'
        return 'PIP', conf

    return None, None


def is_broad_pod(products: Iterable[str]) -> bool:
    for prod in products:
        x = prod.lower()
        if 'ascorbate peroxidase' in x or 'glutathione peroxidase' in x:
            continue
        if 'overexpressor of cationic peroxidase' in x:
            continue
        if re.search(r'(^|\s)(peroxidase\s+[a-z0-9]|cationic peroxidase|lignin-forming anionic peroxidase)', x):
            return True
    return False


def bh_fdr(pvalues: Iterable[float]) -> np.ndarray:
    p = np.asarray(list(pvalues), dtype=float)
    n = len(p)
    if n == 0:
        return np.array([], dtype=float)
    valid = np.isfinite(p)
    q = np.full(n, np.nan, dtype=float)
    if not valid.any():
        return q
    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * len(pv) / np.arange(1, len(pv) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0, 1)
    inv = np.empty_like(order)
    inv[order] = np.arange(len(order))
    q[valid] = adj[inv]
    return q


def save_figure(fig: plt.Figure, stem: str, dpi: int) -> None:
    fig.savefig(OUT_FIG / f'{stem}.png', dpi=dpi, bbox_inches='tight')
    fig.savefig(OUT_FIG / f'{stem}.pdf', bbox_inches='tight')
    plt.close(fig)


def zscore_rows(mat: pd.DataFrame) -> pd.DataFrame:
    arr = mat.to_numpy(dtype=float)
    mu = np.nanmean(arr, axis=1, keepdims=True)
    sd = np.nanstd(arr, axis=1, ddof=0, keepdims=True)
    sd[sd == 0] = 1.0
    z = (arr - mu) / sd
    return pd.DataFrame(z, index=mat.index, columns=mat.columns)


def validate_files() -> None:
    req = [
        'sesame_annotation.gff',
        'all_samples_VST_counts.csv',
        'metadata.csv',
        'WS_DESeq2_all_results.csv',
        'WT_DESeq2_all_results.csv',
        'genotype_treatment_interaction_all_results.csv',
        'ML_shortlist_top5_each_family_PRE_PATHWAY.csv',
        'ML_ranking_with_expression_and_interaction_support.csv',
    ]
    missing = [x for x in req if not (INP / x).exists()]
    if missing:
        raise FileNotFoundError('Missing required input(s): ' + ', '.join(missing))


def main() -> None:
    cfg = load_config()
    validate_files()
    dpi = int(cfg.get('figure_dpi', 600))
    marker_order = cfg.get('primary_marker_groups', ['ADH','PDC','SOD','APX','HSP','PIP'])
    log.info('Starting Sesame curated marker-gene support pipeline')

    # ---------- Annotation parsing ----------
    log.info('Parsing GFF annotation (this is the slowest input-reading step) ...')
    genes, products = parse_gff(INP / 'sesame_annotation.gff')
    if genes.empty:
        raise RuntimeError('No gene records were parsed from GFF.')

    gene_meta = genes.set_index('Gene_ID')
    marker_rows = []
    pod_rows = []
    for gene, prods in products.items():
        group, conf = classify_marker_products(prods)
        meta = gene_meta.loc[gene].to_dict() if gene in gene_meta.index else {'Chr':'','Start':np.nan,'End':np.nan,'Strand':'','Gene_biotype':''}
        product_joined = ' | '.join(sorted(prods))
        if group:
            marker_rows.append({
                'Gene_ID': gene,
                'Marker_group': group,
                'Biological_meaning': BIOLOGICAL_MEANING[group],
                'Annotation_confidence': conf,
                'Product_annotation': product_joined,
                **meta,
            })
        if is_broad_pod(prods):
            pod_rows.append({'Gene_ID': gene, 'Product_annotation': product_joined, **meta})

    markers = pd.DataFrame(marker_rows).drop_duplicates('Gene_ID').copy()
    if markers.empty:
        raise RuntimeError('No curated marker genes were found in the GFF.')
    markers['Marker_group'] = pd.Categorical(markers['Marker_group'], categories=marker_order, ordered=True)
    markers = markers.sort_values(['Marker_group','Annotation_confidence','Gene_ID'])
    markers.to_csv(OUT_ANN / 'curated_marker_genes_from_GFF.csv', index=False)
    pd.DataFrame(pod_rows).drop_duplicates('Gene_ID').sort_values('Gene_ID').to_csv(
        OUT_ANN / 'POD_broad_annotation_candidates_NOT_USED_IN_PRIMARY.csv', index=False
    )

    # ---------- Load expression / DE ----------
    vst = pd.read_csv(INP / 'all_samples_VST_counts.csv')
    gene_col = 'Geneid' if 'Geneid' in vst.columns else 'Gene_ID'
    vst = vst.set_index(gene_col)
    meta = pd.read_csv(INP / 'metadata.csv')
    if 'Run' not in meta.columns or 'group' not in meta.columns:
        raise ValueError('metadata.csv must contain Run and group columns.')
    samples = meta['Run'].tolist()
    absent_sample_cols = [s for s in samples if s not in vst.columns]
    if absent_sample_cols:
        raise ValueError('VST matrix is missing samples: ' + ', '.join(absent_sample_cols))

    ws = pd.read_csv(INP / 'WS_DESeq2_all_results.csv').set_index('Gene_ID')
    wt = pd.read_csv(INP / 'WT_DESeq2_all_results.csv').set_index('Gene_ID')
    inter = pd.read_csv(INP / 'genotype_treatment_interaction_all_results.csv').set_index('Gene_ID')

    markers['Expressed_in_VST'] = markers['Gene_ID'].isin(vst.index)
    for name, de in [('WS', ws), ('WT', wt), ('Interaction', inter)]:
        markers[f'{name}_log2FC'] = markers['Gene_ID'].map(de['log2FoldChange'])
        markers[f'{name}_padj'] = markers['Gene_ID'].map(de['padj'])

    padj_cut = float(cfg['deg_padj_cutoff'])
    lfc_cut = float(cfg['deg_abs_log2fc_cutoff'])
    markers['WS_significant'] = (markers['WS_padj'] < padj_cut) & (markers['WS_log2FC'].abs() > lfc_cut)
    markers['WT_significant'] = (markers['WT_padj'] < padj_cut) & (markers['WT_log2FC'].abs() > lfc_cut)
    markers['Interaction_FDR_support'] = markers['Interaction_padj'] < float(cfg.get('interaction_fdr_cutoff', 0.05))
    markers['WT_minus_WS_log2FC'] = markers['WT_log2FC'] - markers['WS_log2FC']
    markers['Responsive_for_correlation'] = markers['Expressed_in_VST'] & (markers['WS_significant'] | markers['WT_significant'])
    markers.to_csv(OUT_EXP / 'marker_gene_expression_DE_support.csv', index=False)

    primary_markers = markers[markers['Responsive_for_correlation']].copy()
    primary_markers.to_csv(OUT_EXP / 'primary_responsive_marker_set_for_correlation.csv', index=False)

    # Group means for marker genes.
    group_means = []
    for _, r in primary_markers.iterrows():
        gid = r['Gene_ID']
        row = {'Gene_ID': gid, 'Marker_group': r['Marker_group'], 'Product_annotation': r['Product_annotation']}
        for grp, sub in meta.groupby('group', sort=False):
            ss = sub['Run'].tolist()
            row[f'{grp}_mean_VST'] = float(vst.loc[gid, ss].mean())
        group_means.append(row)
    pd.DataFrame(group_means).to_csv(OUT_EXP / 'marker_gene_group_mean_VST.csv', index=False)

    # ---------- Candidate list ----------
    shortlist = pd.read_csv(INP / 'ML_shortlist_top5_each_family_PRE_PATHWAY.csv')
    shortlist = shortlist.copy()
    shortlist['Candidate_source'] = 'ML_top5_each_family'
    all_ml = pd.read_csv(INP / 'ML_ranking_with_expression_and_interaction_support.csv')
    candidates = shortlist
    if bool(cfg.get('add_interaction_fdr_rescue_candidates', True)):
        rescue = all_ml[all_ml['Interaction_padj'] < float(cfg.get('interaction_fdr_cutoff', 0.05))].copy()
        rescue['Candidate_source'] = 'Interaction_FDR_rescue'
        candidates = pd.concat([shortlist, rescue], ignore_index=True, sort=False)
    candidates = candidates.sort_values(['Candidate_source','Family','ML_consensus_rank']).drop_duplicates('Gene_ID', keep='first')
    candidates['Present_in_VST'] = candidates['Gene_ID'].isin(vst.index)
    candidates.to_csv(OUT_COR / 'candidate_TFs_used_for_marker_support.csv', index=False)
    candidates_present = candidates[candidates['Present_in_VST']].copy()

    # ---------- Correlations ----------
    scopes = {
        'all': samples,
        'WT': meta.loc[meta['group'].isin(['WT_CK0','WT_S36']), 'Run'].tolist(),
        'WS': meta.loc[meta['group'].isin(['WS_CK0','WS_S36']), 'Run'].tolist(),
    }
    corr_rows = []
    for _, c in candidates_present.iterrows():
        cvec_all = vst.loc[c['Gene_ID']]
        for _, m in primary_markers.iterrows():
            mvec_all = vst.loc[m['Gene_ID']]
            row = {
                'TF_Gene_ID': c['Gene_ID'],
                'TF': c['New_name'],
                'Family': c['Family'],
                'ML_consensus_rank': c['ML_consensus_rank'],
                'TF_Category': c.get('Category', ''),
                'Candidate_source': c['Candidate_source'],
                'Marker_Gene_ID': m['Gene_ID'],
                'Marker_group': str(m['Marker_group']),
                'Marker_annotation_confidence': m['Annotation_confidence'],
                'Marker_product': m['Product_annotation'],
                'Marker_WS_log2FC': m['WS_log2FC'],
                'Marker_WS_padj': m['WS_padj'],
                'Marker_WT_log2FC': m['WT_log2FC'],
                'Marker_WT_padj': m['WT_padj'],
            }
            for scope, ss in scopes.items():
                rho, p = spearmanr(cvec_all[ss].to_numpy(dtype=float), mvec_all[ss].to_numpy(dtype=float))
                row[f'rho_{scope}'] = rho
                row[f'p_{scope}'] = p
            corr_rows.append(row)

    corr = pd.DataFrame(corr_rows)
    if corr.empty:
        raise RuntimeError('No candidate-marker correlations could be computed.')
    for scope in scopes:
        corr[f'FDR_{scope}'] = bh_fdr(corr[f'p_{scope}'])

    global_rho = float(cfg['global_abs_rho_cutoff'])
    global_fdr = float(cfg['global_fdr_cutoff'])
    wt_rho = float(cfg['wt_abs_rho_cutoff'])
    wt_fdr_expl = float(cfg['wt_exploratory_fdr_cutoff'])

    corr['Global_significant_edge'] = (corr['rho_all'].abs() >= global_rho) & (corr['FDR_all'] < global_fdr)
    corr['WT_concordant'] = (corr['rho_WT'].abs() >= wt_rho) & (np.sign(corr['rho_all']) == np.sign(corr['rho_WT']))
    corr['Robust_support_edge'] = corr['Global_significant_edge'] & corr['WT_concordant']
    corr['Strict_WT_FDR_edge'] = corr['Robust_support_edge'] & (corr['FDR_WT'] < wt_fdr_expl)
    corr['Correlation_direction'] = np.where(corr['rho_all'] >= 0, 'positive', 'negative')
    corr.to_csv(OUT_COR / 'all_candidate_marker_spearman_correlations.csv', index=False)

    robust = corr[corr['Robust_support_edge']].copy().sort_values(['TF','Marker_group','rho_all'], key=lambda s: s.abs() if s.name == 'rho_all' else s, ascending=[True, True, False])
    strict = corr[corr['Strict_WT_FDR_edge']].copy().sort_values('rho_all', key=lambda x: x.abs(), ascending=False)
    robust.to_csv(OUT_COR / 'robust_candidate_marker_edges_GLOBAL_FDR_plus_WT_concordance.csv', index=False)
    strict.to_csv(OUT_COR / 'strict_candidate_marker_edges_with_WT_exploratory_FDR.csv', index=False)

    # ---------- Candidate x marker-group summary ----------
    group_summary_rows = []
    for _, c in candidates_present.iterrows():
        cdat = corr[corr['TF_Gene_ID'] == c['Gene_ID']]
        for group in marker_order:
            gd = cdat[cdat['Marker_group'] == group]
            rg = gd[gd['Robust_support_edge']]
            if len(gd):
                strongest_row = gd.loc[gd['rho_all'].abs().idxmax()]
                group_summary_rows.append({
                    'TF_Gene_ID': c['Gene_ID'], 'TF': c['New_name'], 'Family': c['Family'],
                    'ML_consensus_rank': c['ML_consensus_rank'], 'TF_Category': c.get('Category',''),
                    'Marker_group': group, 'Biological_meaning': BIOLOGICAL_MEANING[group],
                    'Responsive_marker_genes_tested': len(gd),
                    'Median_rho_all_all_markers': float(gd['rho_all'].median()),
                    'Median_abs_rho_all_all_markers': float(gd['rho_all'].abs().median()),
                    'Robust_edge_count': len(rg),
                    'Robust_edge_fraction': (len(rg) / len(gd)) if len(gd) else np.nan,
                    'Strict_WT_FDR_edge_count': int(rg['Strict_WT_FDR_edge'].sum()) if len(rg) else 0,
                    'Strongest_marker_gene': strongest_row['Marker_Gene_ID'],
                    'Strongest_marker_product': strongest_row['Marker_product'],
                    'Strongest_rho_all': strongest_row['rho_all'],
                    'Strongest_FDR_all': strongest_row['FDR_all'],
                    'Strongest_rho_WT': strongest_row['rho_WT'],
                })
    group_summary = pd.DataFrame(group_summary_rows)
    group_summary.to_csv(OUT_COR / 'candidate_by_marker_group_support_summary.csv', index=False)

    candidate_summary_rows = []
    for _, c in candidates_present.iterrows():
        d = corr[corr['TF_Gene_ID'] == c['Gene_ID']]
        r = d[d['Robust_support_edge']]
        s = d[d['Strict_WT_FDR_edge']]
        groups_supported = sorted(r['Marker_group'].unique().tolist(), key=lambda x: marker_order.index(x) if x in marker_order else 999)
        gd_sum = group_summary[group_summary['TF_Gene_ID'] == c['Gene_ID']]
        mean_fraction = float(gd_sum['Robust_edge_fraction'].mean()) if len(gd_sum) else np.nan
        median_fraction = float(gd_sum['Robust_edge_fraction'].median()) if len(gd_sum) else np.nan
        candidate_summary_rows.append({
            'Gene_ID': c['Gene_ID'],
            'New_name': c['New_name'],
            'Family': c['Family'],
            'Candidate_source': c['Candidate_source'],
            'ML_consensus_rank': c['ML_consensus_rank'],
            'Category': c.get('Category',''),
            'WT_log2FoldChange': c.get('WT_log2FoldChange', np.nan),
            'WT_padj': c.get('WT_padj', np.nan),
            'Interaction_log2FoldChange': c.get('Interaction_log2FoldChange', np.nan),
            'Interaction_padj': c.get('Interaction_padj', np.nan),
            'Responsive_marker_edges_tested': len(d),
            'Robust_edge_count': len(r),
            'Strict_WT_FDR_edge_count': len(s),
            'Positive_robust_edges': int((r['rho_all'] > 0).sum()),
            'Negative_robust_edges': int((r['rho_all'] < 0).sum()),
            'Supported_marker_group_count': len(groups_supported),
            'Supported_marker_groups': ';'.join(groups_supported),
            'Mean_robust_edge_fraction_across_marker_groups': mean_fraction,
            'Median_robust_edge_fraction_across_marker_groups': median_fraction,
            'Max_abs_rho_all_robust': float(r['rho_all'].abs().max()) if len(r) else np.nan,
            'Median_abs_rho_all_robust': float(r['rho_all'].abs().median()) if len(r) else np.nan,
        })
    cand_summary = pd.DataFrame(candidate_summary_rows)
    cand_summary = cand_summary.sort_values(
        ['Supported_marker_group_count','Mean_robust_edge_fraction_across_marker_groups','ML_consensus_rank'],
        ascending=[False,False,True]
    )
    cand_summary.to_csv(OUT_COR / 'candidate_marker_support_summary.csv', index=False)
    cand_summary.to_csv(OUT_COR / 'marker_supported_candidate_ranking_NOT_FINAL.csv', index=False)

    # ---------- Network outputs ----------
    # Gene-level edge list; useful for Cytoscape if desired.
    net_edges = strict.copy() if len(strict) else robust.copy()
    net_edges.to_csv(OUT_NET / 'candidate_marker_network_edges_for_Cytoscape.csv', index=False)

    G = nx.Graph()
    for _, c in candidates_present.iterrows():
        G.add_node(str(c['New_name']), node_type='TF', family=str(c['Family']), gene_id=str(c['Gene_ID']))
    for group in marker_order:
        G.add_node(group, node_type='Marker_group', biological_meaning=BIOLOGICAL_MEANING[group])
    for _, r in group_summary.iterrows():
        if int(r['Robust_edge_count']) > 0:
            G.add_edge(
                str(r['TF']), str(r['Marker_group']),
                robust_edge_count=int(r['Robust_edge_count']),
                strongest_rho=float(r['Strongest_rho_all']),
                strongest_marker=str(r['Strongest_marker_gene']),
            )
    nx.write_graphml(G, OUT_NET / 'TF_marker_group_support_network.graphml')

    # ---------- Report tables ----------
    ann_summary = (
        markers.groupby(['Marker_group','Annotation_confidence'], observed=True)
        .agg(Annotated_genes=('Gene_ID','count'), Expressed_genes=('Expressed_in_VST','sum'), Responsive_genes=('Responsive_for_correlation','sum'))
        .reset_index()
    )
    ann_summary['Biological_meaning'] = ann_summary['Marker_group'].astype(str).map(BIOLOGICAL_MEANING)
    ann_summary.to_csv(OUT_TAB / 'Table_marker_annotation_expression_summary.csv', index=False)
    cand_summary.to_csv(OUT_TAB / 'Table_candidate_marker_support_summary.csv', index=False)
    group_summary.to_csv(OUT_TAB / 'Table_candidate_by_marker_group_support.csv', index=False)

    versions = pd.DataFrame([
        ['Python', platform.python_version()],
        ['numpy', np.__version__],
        ['pandas', pd.__version__],
        ['scipy', __import__('scipy').__version__],
        ['matplotlib', matplotlib.__version__],
        ['networkx', nx.__version__],
    ], columns=['Software','Version'])
    versions.to_csv(OUT_TAB / 'software_versions.csv', index=False)

    # ---------- Journal-style figures ----------
    # Fig 01: marker counts
    count_df = markers.groupby('Marker_group', observed=True).agg(
        Annotated=('Gene_ID','count'),
        Expressed=('Expressed_in_VST','sum'),
        Responsive=('Responsive_for_correlation','sum')
    ).reindex(marker_order).fillna(0)
    x = np.arange(len(count_df))
    width = 0.25
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.bar(x - width, count_df['Annotated'], width=width, label='Annotated')
    ax.bar(x, count_df['Expressed'], width=width, label='Expressed')
    ax.bar(x + width, count_df['Responsive'], width=width, label='Responsive')
    ax.set_xticks(x, count_df.index)
    ax.set_ylabel('Number of genes')
    ax.set_xlabel('Curated marker group')
    ax.set_title('Curated functional marker genes recovered from sesame annotation')
    ax.legend(frameon=False, ncol=3)
    ax.grid(axis='y', alpha=0.2)
    fig.tight_layout()
    save_figure(fig, 'Fig01_curated_marker_gene_counts', dpi)

    # Fig 02: marker expression heatmap, top response genes per group.
    n_top = int(cfg.get('top_marker_genes_per_group_for_heatmap', 3))
    heat_genes = []
    for group in marker_order:
        d = primary_markers[primary_markers['Marker_group'].astype(str) == group].copy()
        if d.empty:
            continue
        d['response_magnitude'] = d[['WS_log2FC','WT_log2FC']].abs().max(axis=1)
        heat_genes.extend(d.nlargest(n_top, 'response_magnitude')['Gene_ID'].tolist())
    heat_genes = list(dict.fromkeys(heat_genes))
    if heat_genes:
        z = zscore_rows(vst.loc[heat_genes, samples])
        labels = []
        m_lookup = primary_markers.set_index('Gene_ID')
        for gid in heat_genes:
            labels.append(f"{str(m_lookup.loc[gid,'Marker_group'])} | {gid}")
        fig_h = max(4.5, 0.28 * len(heat_genes) + 1.4)
        fig, ax = plt.subplots(figsize=(8.3, fig_h))
        im = ax.imshow(z.to_numpy(), aspect='auto', interpolation='nearest', cmap='coolwarm', vmin=-2.5, vmax=2.5)
        ax.set_yticks(np.arange(len(labels)), labels)
        ax.set_xticks(np.arange(len(samples)), meta.set_index('Run').loc[samples,'sample_id'].tolist(), rotation=45, ha='right')
        ax.set_xlabel('RNA-seq sample')
        ax.set_ylabel('Curated responsive marker gene')
        ax.set_title('Expression patterns of representative responsive marker genes (VST z-scores)')
        cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
        cb.set_label('Row z-score')
        fig.tight_layout()
        save_figure(fig, 'Fig02_responsive_marker_expression_heatmap', dpi)

    # Fig 03: median global rho candidate x marker group.
    pivot = group_summary.pivot(index='TF', columns='Marker_group', values='Median_rho_all_all_markers').reindex(columns=marker_order)
    ordered_tfs = cand_summary['New_name'].tolist()
    pivot = pivot.reindex(ordered_tfs)
    fig_h = max(4.8, 0.33 * len(pivot) + 1.3)
    fig, ax = plt.subplots(figsize=(7.2, fig_h))
    im = ax.imshow(pivot.to_numpy(dtype=float), aspect='auto', interpolation='nearest', cmap='RdBu_r', vmin=-1, vmax=1)
    ax.set_yticks(np.arange(len(pivot.index)), pivot.index)
    ax.set_xticks(np.arange(len(pivot.columns)), pivot.columns)
    ax.set_xlabel('Marker group')
    ax.set_ylabel('Candidate TF')
    ax.set_title('Median candidate–marker Spearman correlation by functional marker group')
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cb.set_label('Median Spearman ρ (12 samples)')
    fig.tight_layout()
    save_figure(fig, 'Fig03_candidate_marker_group_median_correlation', dpi)

    # Fig 04: robust edge FRACTION candidate x marker group.
    # Fraction is used instead of raw count so marker groups with many genes (especially HSP) do not dominate visually.
    pfrac = group_summary.pivot(index='TF', columns='Marker_group', values='Robust_edge_fraction').reindex(columns=marker_order).reindex(ordered_tfs).fillna(0)
    fig_h = max(4.8, 0.33 * len(pfrac) + 1.3)
    fig, ax = plt.subplots(figsize=(7.2, fig_h))
    im = ax.imshow(pfrac.to_numpy(dtype=float), aspect='auto', interpolation='nearest', cmap='viridis', vmin=0, vmax=1)
    ax.set_yticks(np.arange(len(pfrac.index)), pfrac.index)
    ax.set_xticks(np.arange(len(pfrac.columns)), pfrac.columns)
    ax.set_xlabel('Marker group')
    ax.set_ylabel('Candidate TF')
    ax.set_title('Fraction of responsive marker genes with robust co-expression support')
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cb.set_label('Robust edge fraction')
    fig.tight_layout()
    save_figure(fig, 'Fig04_candidate_marker_robust_edge_fraction', dpi)

    # Fig 05: diverse top robust gene-level edges.
    # Retain only the strongest gene-level edge per TF x marker group before ranking, preventing HSP abundance from dominating the plot.
    top_n = int(cfg.get('top_edges_for_dotplot', 30))
    td = robust.copy()
    if len(td):
        td['abs_rho_all'] = td['rho_all'].abs()
        td = td.sort_values(['abs_rho_all','FDR_all'], ascending=[False,True]).drop_duplicates(['TF','Marker_group'], keep='first')
        td = td.sort_values(['Strict_WT_FDR_edge','abs_rho_all','FDR_all'], ascending=[False,False,True]).head(top_n)
        labels = (td['TF'] + ' ↔ ' + td['Marker_group'] + ':' + td['Marker_Gene_ID']).tolist()
        y = np.arange(len(td))[::-1]
        fig_h = max(6.0, 0.26 * len(td) + 1.6)
        fig, ax = plt.subplots(figsize=(9.0, fig_h))
        ax.scatter(td['rho_all'], y, s=35 + 90 * td['abs_rho_all'].to_numpy())
        ax.axvline(0, linewidth=0.8, color='0.5')
        ax.set_yticks(y, labels)
        ax.set_xlim(-1.05, 1.05)
        ax.set_xlabel('Spearman ρ across 12 samples')
        ax.set_ylabel('Candidate TF ↔ marker gene')
        ax.set_title('Top robust candidate–marker co-expression relationships')
        ax.grid(axis='x', alpha=0.2)
        fig.tight_layout()
        save_figure(fig, 'Fig05_top_robust_candidate_marker_edges', dpi)

    # Fig 06: compact high-breadth TF-to-marker-group network.
    # The GraphML file retains all robust group-level links; the publication figure is filtered
    # by within-group robust-edge fraction to avoid a visually saturated hairball.
    network_fraction_cut = float(cfg.get('network_group_fraction_cutoff', 0.75))
    Gfig = nx.Graph()
    for _, r in group_summary.iterrows():
        if int(r['Robust_edge_count']) > 0 and float(r['Robust_edge_fraction']) >= network_fraction_cut:
            Gfig.add_node(str(r['TF']), node_type='TF')
            Gfig.add_node(str(r['Marker_group']), node_type='Marker_group')
            Gfig.add_edge(str(r['TF']), str(r['Marker_group']), strongest_rho=float(r['Strongest_rho_all']))
    supported_edges = [(u,v,d) for u,v,d in Gfig.edges(data=True)]
    if supported_edges:
        tf_nodes = [n for n,d in Gfig.nodes(data=True) if d.get('node_type') == 'TF']
        mg_nodes = [n for n,d in Gfig.nodes(data=True) if d.get('node_type') == 'Marker_group']
        tf_nodes = [x for x in ordered_tfs if x in tf_nodes]
        pos = {}
        if tf_nodes:
            ys = np.linspace(1, 0, len(tf_nodes))
            pos.update({n: (0.0, y) for n,y in zip(tf_nodes, ys)})
        if mg_nodes:
            ys = np.linspace(0.9, 0.1, len(mg_nodes))
            pos.update({n: (1.0, y) for n,y in zip(mg_nodes, ys)})
        fig_h = max(6.0, 0.34 * len(tf_nodes) + 1.5)
        fig, ax = plt.subplots(figsize=(9.0, fig_h))
        nx.draw_networkx_nodes(Gfig, pos, nodelist=tf_nodes, node_size=700, alpha=0.85, ax=ax)
        nx.draw_networkx_nodes(Gfig, pos, nodelist=mg_nodes, node_shape='s', node_size=1100, alpha=0.85, ax=ax)
        pos_edges, neg_edges = [], []
        widths_pos, widths_neg = [], []
        for u,v,d in supported_edges:
            if u not in pos or v not in pos:
                continue
            w = 0.8 + 2.5 * min(abs(float(d.get('strongest_rho',0))), 1.0)
            if float(d.get('strongest_rho',0)) >= 0:
                pos_edges.append((u,v)); widths_pos.append(w)
            else:
                neg_edges.append((u,v)); widths_neg.append(w)
        nx.draw_networkx_edges(Gfig, pos, edgelist=pos_edges, width=widths_pos, alpha=0.55, ax=ax)
        nx.draw_networkx_edges(Gfig, pos, edgelist=neg_edges, width=widths_neg, alpha=0.55, style='dashed', ax=ax)
        nx.draw_networkx_labels(Gfig, pos, labels={n: n for n in pos}, font_size=8, ax=ax)
        ax.set_title(f'High-breadth candidate TF–marker-group support network (fraction ≥ {network_fraction_cut:.2f})')
        ax.text(0.5, -0.03, 'Solid = positive; dashed = negative; edge width ∝ strongest |ρ|', transform=ax.transAxes, ha='center', va='top', fontsize=8)
        ax.axis('off')
        fig.tight_layout()
        save_figure(fig, 'Fig06_TF_marker_group_support_network', dpi)

    # ---------- Summary ----------
    marker_counts = markers.groupby('Marker_group', observed=True)['Gene_ID'].count().reindex(marker_order).fillna(0).astype(int)
    expressed_counts = markers[markers['Expressed_in_VST']].groupby('Marker_group', observed=True)['Gene_ID'].count().reindex(marker_order).fillna(0).astype(int)
    responsive_counts = primary_markers.groupby('Marker_group', observed=True)['Gene_ID'].count().reindex(marker_order).fillna(0).astype(int)
    top_support = cand_summary.head(10)[['New_name','Family','Supported_marker_group_count','Mean_robust_edge_fraction_across_marker_groups','Robust_edge_count','Strict_WT_FDR_edge_count','ML_consensus_rank']]

    lines = [
        'Sesame Marker-Gene Support Analysis — RUN SUMMARY',
        '=================================================',
        f'GFF annotation: {INP / "sesame_annotation.gff"}',
        f'VST expression matrix: {vst.shape[0]} genes x {vst.shape[1]} samples',
        f'Candidate TFs tested: {len(candidates_present)}',
        f'Curated marker genes annotated: {len(markers)}',
        f'Curated marker genes present in VST: {int(markers["Expressed_in_VST"].sum())}',
        f'Responsive curated marker genes used for correlation: {len(primary_markers)}',
        f'All candidate-marker tests: {len(corr)}',
        f'Robust support edges: {len(robust)}',
        f'Strict WT-FDR exploratory edges: {len(strict)}',
        '',
        'Marker-group counts (annotated / expressed / responsive):',
    ]
    for g in marker_order:
        lines.append(f'  {g}: {marker_counts[g]} / {expressed_counts[g]} / {responsive_counts[g]}')
    lines += [
        '',
        'Primary robust edge definition:',
        f'  |global Spearman rho| >= {global_rho}, global BH-FDR < {global_fdr},',
        f'  |WT-only rho| >= {wt_rho}, and global/WT correlation directions agree.',
        '',
        'Important interpretation:',
        '  These are co-expression/correlation supports, NOT evidence of direct TF regulation.',
        '  WT-only correlations use only 6 samples and are therefore supportive/exploratory.',
        '  Broad POD/peroxidase annotations are exported separately but excluded from the primary marker score because the annotation class is heterogeneous.',
        '',
        'Top candidates by marker-group breadth (NOT final candidate ranking):',
        top_support.to_string(index=False),
        '',
        'NEXT STEP: run GO/KEGG pathway analysis, then integrate Expression + ML + GO/KEGG + this marker support before locking the final 2+2+2 TF candidates.',
    ]
    (ROOT / 'MARKER_RUN_SUMMARY.txt').write_text('\n'.join(lines), encoding='utf-8')

    (OUT_TAB / 'REPORT_WORDING_SAFE.txt').write_text(
        'Safe report wording:\n'
        'Curated waterlogging/stress-related marker genes were identified from the NCBI Sesamum indicum GFF functional product annotations. '
        'Candidate TF–marker associations were evaluated using Spearman co-expression across the 12 RNA-seq samples, with BH-FDR correction and concordance checks in the tolerant-genotype subset. '
        'These associations were treated as supportive co-expression evidence and were not interpreted as direct transcriptional regulation.\n',
        encoding='utf-8'
    )

    log.info('Marker-gene analysis complete.')
    log.info('Candidates tested: %d | primary marker genes: %d | robust edges: %d | strict WT-FDR edges: %d', len(candidates_present), len(primary_markers), len(robust), len(strict))
    log.info('Read MARKER_RUN_SUMMARY.txt first.')


if __name__ == '__main__':
    try:
        main()
    except Exception:
        log.exception('Pipeline failed')
        raise
