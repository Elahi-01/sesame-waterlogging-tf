from __future__ import annotations
import os
os.environ.setdefault("MPLBACKEND", "Agg")
import re, json, glob, math, logging, sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
IN = ROOT / "00_input"
D1 = ROOT / "01_component_scores"
D2 = ROOT / "02_curated_functional_evidence"
D3 = ROOT / "03_integrated_ranking"
D4 = ROOT / "04_report_tables"
D5 = ROOT / "05_figures"
for d in [D1,D2,D3,D4,D5]: d.mkdir(parents=True, exist_ok=True)

logging.basicConfig(level=logging.INFO, format="%(asctime)s | %(levelname)s | %(message)s",
                    handlers=[logging.FileHandler(ROOT/'final_integration.log', mode='w', encoding='utf-8'), logging.StreamHandler(sys.stdout)])
log = logging.getLogger("integration")

with open(ROOT/'config.json', encoding='utf-8') as f: CFG=json.load(f)

# ---------- helpers ----------
def read_csv_required(path: Path, required=None):
    if not path.exists(): raise FileNotFoundError(f"Missing input: {path}")
    df=pd.read_csv(path)
    if required:
        missing=[c for c in required if c not in df.columns]
        if missing: raise ValueError(f"{path.name} missing columns: {missing}")
    return df

def bool_series(s):
    if s.dtype == bool: return s.fillna(False)
    return s.fillna(False).astype(str).str.lower().isin(['true','1','yes'])

def fdr_strength(s, cap_log10=5.0):
    s=pd.to_numeric(s, errors='coerce')
    out=(-np.log10(s.clip(lower=1e-300))/cap_log10).clip(0,1)
    return out.fillna(0.0)

def minmax_log_count(s):
    x=np.log1p(pd.to_numeric(s, errors='coerce').fillna(0).clip(lower=0))
    mx=float(x.max()) if len(x) else 0.0
    return x/mx if mx>0 else x*0

def term_relevant(name):
    if pd.isna(name): return False
    return bool(RELEVANCE_RE.search(str(name)))

def family_label(x):
    return 'ERF/AP2' if str(x)=='ERF_AP2' else str(x)

# ---------- inputs ----------
expr=read_csv_required(IN/'all_283_TFs_expression_statistics.csv', ['Gene_ID','New_name','Family','WT_log2FoldChange','WT_padj','Interaction_log2FoldChange','Interaction_padj','WT_significant','Category','Common_WT_stronger_same_direction'])
ml=read_csv_required(IN/'ML_ranking_with_expression_and_interaction_support.csv', ['Gene_ID','ML_consensus_score','ML_consensus_rank'])
marker=read_csv_required(IN/'candidate_marker_support_summary.csv', ['Gene_ID','Responsive_marker_edges_tested','Robust_edge_count','Strict_WT_FDR_edge_count','Supported_marker_group_count'])
pathsum=read_csv_required(IN/'candidate_pathway_support_summary_PRE_FINAL.csv', ['Gene_ID','New_name','Family','ML_consensus_score','ML_consensus_rank'])
direct_go=read_csv_required(IN/'candidate_direct_GO_annotations.csv', ['Gene_ID','GO_ID','GO_term'])
direct_kegg=read_csv_required(IN/'candidate_direct_KEGG_pathways.csv', ['Gene_ID','Pathway_ID','Pathway_name'])

# Candidate pool is exactly the 17 candidates already advanced to pathway analysis.
cand=pathsum[['Gene_ID','New_name','Family']].drop_duplicates().copy()
cand=cand.merge(expr, on=['Gene_ID','New_name','Family'], how='left', validate='one_to_one')
cand=cand.merge(ml[['Gene_ID','ML_consensus_score','ML_consensus_rank']], on='Gene_ID', how='left', validate='one_to_one')
cand=cand.merge(marker, on='Gene_ID', how='left', suffixes=('','_marker'), validate='one_to_one')
if len(cand)!=17:
    log.warning("Expected 17 candidate TFs; found %d", len(cand))

# ---------- component 1: expression ----------
wt_sig=bool_series(cand['WT_significant']).astype(float)
wt_specific=cand['Category'].fillna('').eq('WT-specific')
common_wt_stronger=bool_series(cand['Common_WT_stronger_same_direction'])
category_score=np.select([wt_specific, common_wt_stronger, wt_sig.astype(bool)], [1.0,0.85,0.60], default=0.10)
wt_mag=(cand['WT_log2FoldChange'].abs()/CFG['score_parameters']['wt_lfc_full_score']).clip(0,1).fillna(0)
cand['Expression_score']=0.45*category_score + 0.35*wt_sig + 0.20*wt_mag

# ---------- component 2: genotype x treatment interaction ----------
ip=pd.to_numeric(cand['Interaction_padj'], errors='coerce')
ilfc=pd.to_numeric(cand['Interaction_log2FoldChange'], errors='coerce').abs().fillna(0)
ifdr=(ip<CFG['thresholds']['interaction_fdr']).fillna(False).astype(float)
istr=fdr_strength(ip, CFG['score_parameters']['interaction_fdr_log10_cap'])
imag=(ilfc/CFG['score_parameters']['interaction_lfc_full_score']).clip(0,1)
cand['Interaction_FDR_support_recomputed']=ifdr.astype(bool)
cand['Interaction_score']=0.65*ifdr + 0.20*istr + 0.15*imag

# ---------- component 3: ML ----------
cand['ML_score']=pd.to_numeric(cand['ML_consensus_score'], errors='coerce').fillna(0).clip(0,1)

# ---------- component 4: marker support ----------
tested=pd.to_numeric(cand['Responsive_marker_edges_tested'], errors='coerce').replace(0,np.nan)
robust_frac=(pd.to_numeric(cand['Robust_edge_count'], errors='coerce')/tested).fillna(0).clip(0,1)
strict_frac=(pd.to_numeric(cand['Strict_WT_FDR_edge_count'], errors='coerce')/tested).fillna(0).clip(0,1)
group_frac=(pd.to_numeric(cand['Supported_marker_group_count'], errors='coerce')/CFG['score_parameters']['marker_group_total']).fillna(0).clip(0,1)
cand['Marker_robust_fraction']=robust_frac
cand['Marker_strict_WT_fraction']=strict_frac
cand['Marker_group_coverage_fraction']=group_frac
cand['Marker_score']=0.40*robust_frac + 0.40*strict_frac + 0.20*group_frac

# ---------- component 5: curated GO/KEGG support ----------
# IMPORTANT: We do NOT use the prior automatic Stress_theme_tags in the score.
# A fixed, transparent keyword list is used against significant term names only.
keywords=CFG['curated_functional_keywords']
RELEVANCE_RE=re.compile('|'.join(f'(?:{k})' for k in keywords), re.I)

go_rows=[]; kegg_rows=[]
for gene in cand['Gene_ID']:
    for f in glob.glob(str(IN/'pathway_GO_enrichment'/f'CAND_{gene}_*_GO_*_enrichment.csv')):
        try: d=pd.read_csv(f)
        except pd.errors.EmptyDataError: continue
        if not {'Term_ID','Term_name','FDR_BH'}.issubset(d.columns): continue
        d=d[pd.to_numeric(d['FDR_BH'],errors='coerce') < CFG['thresholds']['pathway_fdr']].copy()
        d=d[d['Term_name'].apply(term_relevant)]
        if len(d):
            d['Gene_ID']=gene; d['Source_file']=Path(f).name
            keep=[c for c in ['Gene_ID','Gene_set','Namespace','Term_ID','Term_name','FDR_BH','Overlap_count','Overlap_genes','Source_file'] if c in d.columns]
            go_rows.append(d[keep])
    for f in glob.glob(str(IN/'pathway_KEGG_enrichment'/f'CAND_{gene}_*_KEGG_enrichment.csv')):
        try: d=pd.read_csv(f)
        except pd.errors.EmptyDataError: continue
        if not {'Term_ID','Term_name','FDR_BH'}.issubset(d.columns): continue
        d=d[pd.to_numeric(d['FDR_BH'],errors='coerce') < CFG['thresholds']['pathway_fdr']].copy()
        d=d[d['Term_name'].apply(term_relevant)]
        if len(d):
            d['Gene_ID']=gene; d['Source_file']=Path(f).name
            keep=[c for c in ['Gene_ID','Gene_set','Term_ID','Term_name','FDR_BH','Overlap_count','Overlap_genes','Source_file'] if c in d.columns]
            kegg_rows.append(d[keep])

go_all=pd.concat(go_rows,ignore_index=True) if go_rows else pd.DataFrame(columns=['Gene_ID','Term_ID','Term_name','FDR_BH'])
kegg_all=pd.concat(kegg_rows,ignore_index=True) if kegg_rows else pd.DataFrame(columns=['Gene_ID','Term_ID','Term_name','FDR_BH'])
# Deduplicate a term within each candidate so all/positive/negative gene sets do not multiply-count the same term.
if len(go_all): go_unique=go_all.sort_values('FDR_BH').drop_duplicates(['Gene_ID','Term_ID'])
else: go_unique=go_all.copy()
if len(kegg_all): kegg_unique=kegg_all.sort_values('FDR_BH').drop_duplicates(['Gene_ID','Term_ID'])
else: kegg_unique=kegg_all.copy()

go_unique.to_csv(D2/'curated_relevant_GO_terms_FDR05.csv',index=False)
kegg_unique.to_csv(D2/'curated_relevant_KEGG_pathways_FDR05.csv',index=False)

# Direct annotations/pathways: only count if they match same curated relevance list.
dgo=direct_go[direct_go['GO_term'].apply(term_relevant)].copy()
dk=direct_kegg[direct_kegg['Pathway_name'].apply(term_relevant)].copy()
dgo.to_csv(D2/'candidate_direct_relevant_GO_annotations.csv',index=False)
dk.to_csv(D2/'candidate_direct_relevant_KEGG_pathways.csv',index=False)

summary=[]
for gene in cand['Gene_ID']:
    g=go_unique[go_unique['Gene_ID']==gene]
    k=kegg_unique[kegg_unique['Gene_ID']==gene]
    summary.append({
        'Gene_ID':gene,
        'GO_relevant_count':len(g),
        'GO_best_FDR':pd.to_numeric(g['FDR_BH'],errors='coerce').min() if len(g) else np.nan,
        'KEGG_relevant_count':len(k),
        'KEGG_best_FDR':pd.to_numeric(k['FDR_BH'],errors='coerce').min() if len(k) else np.nan,
        'Direct_GO_relevant_count':int((dgo['Gene_ID']==gene).sum()),
        'Direct_KEGG_relevant_count':int((dk['Gene_ID']==gene).sum())
    })
ps=pd.DataFrame(summary)
ps['GO_count_score']=minmax_log_count(ps['GO_relevant_count'])
ps['KEGG_count_score']=minmax_log_count(ps['KEGG_relevant_count'])
ps['GO_FDR_strength']=fdr_strength(ps['GO_best_FDR'], CFG['score_parameters']['pathway_fdr_log10_cap'])
ps['KEGG_FDR_strength']=fdr_strength(ps['KEGG_best_FDR'], CFG['score_parameters']['pathway_fdr_log10_cap'])
ps['Direct_GO_support']=(ps['Direct_GO_relevant_count']>0).astype(float)
ps['Direct_KEGG_support']=(ps['Direct_KEGG_relevant_count']>0).astype(float)
ps['GO_score']=0.55*ps['GO_count_score'] + 0.35*ps['GO_FDR_strength'] + 0.10*ps['Direct_GO_support']
ps['KEGG_score']=0.45*ps['KEGG_count_score'] + 0.40*ps['KEGG_FDR_strength'] + 0.15*ps['Direct_KEGG_support']
ps['Pathway_score']=0.60*ps['GO_score'] + 0.40*ps['KEGG_score']
ps.to_csv(D2/'candidate_curated_pathway_summary.csv',index=False)
cand=cand.merge(ps,on='Gene_ID',how='left',validate='one_to_one')

# ---------- sensitivity-aware integration ----------
components=['Expression_score','Interaction_score','ML_score','Marker_score','Pathway_score']
for c in components: cand[c]=pd.to_numeric(cand[c],errors='coerce').fillna(0).clip(0,1)

schemes=CFG['weight_schemes']
for name,w in schemes.items():
    if abs(sum(w.values())-1.0)>1e-8: raise ValueError(f"Weights for {name} must sum to 1")
    cand[f'{name}_score']=sum(cand[k]*float(v) for k,v in w.items())
    cand[f'{name}_family_rank']=cand.groupby('Family')[f'{name}_score'].rank(method='min',ascending=False).astype(int)

scheme_cols=[f'{s}_score' for s in schemes]
cand['Consensus_integration_score']=cand[scheme_cols].mean(axis=1)
cand['Consensus_integration_SD']=cand[scheme_cols].std(axis=1,ddof=0)
cand['Family_rank']=cand.groupby('Family')['Consensus_integration_score'].rank(method='min',ascending=False).astype(int)
cand['Selection_stability_n_schemes']=sum((cand[f'{s}_family_rank']<=CFG['family_quota']).astype(int) for s in schemes)
cand['Selection_stability_fraction']=cand['Selection_stability_n_schemes']/len(schemes)
cand['Final_selected']=cand['Family_rank']<=CFG['family_quota']
cand['Selection_confidence']=np.select([
    cand['Selection_stability_n_schemes'].eq(len(schemes)),
    cand['Selection_stability_n_schemes'].ge(max(2,len(schemes)-1))
], ['High (top-2 in all weighting schemes)','Moderate (top-2 in most weighting schemes)'], default='Review (weight-sensitive)')

# Constant domain evidence: all candidates originated from validated TF master set; not used numerically because it does not differentiate candidates.
cand['Domain_validated_TF']=True

# sort and save detailed components
cand['Family_display']=cand['Family'].map(family_label)
cand=cand.sort_values(['Family_display','Family_rank','Consensus_integration_score'],ascending=[True,True,False]).reset_index(drop=True)

# Useful concise evidence note
def evidence_note(r):
    bits=[]
    if r['Category']=='WT-specific': bits.append('WT-specific DEG')
    elif bool(r.get('Common_WT_stronger_same_direction',False)): bits.append('common, WT-stronger')
    if bool(r['Interaction_FDR_support_recomputed']): bits.append('interaction FDR<0.05')
    bits.append(f"ML rank {int(r['ML_consensus_rank'])}" if pd.notna(r['ML_consensus_rank']) else 'ML rank NA')
    if r['Marker_score']>=0.5: bits.append('strong marker support')
    elif r['Marker_score']>=0.25: bits.append('moderate marker support')
    if r['GO_relevant_count']>0 or r['KEGG_relevant_count']>0: bits.append(f"curated GO/KEGG {int(r['GO_relevant_count'])}/{int(r['KEGG_relevant_count'])}")
    return '; '.join(bits)
cand['Evidence_note']=cand.apply(evidence_note,axis=1)

# Save full tables
cand.to_csv(D1/'candidate_component_scores_all17.csv',index=False)
rank_cols=['Gene_ID','New_name','Family_display','Category','WT_log2FoldChange','WT_padj','Interaction_log2FoldChange','Interaction_padj','ML_consensus_rank','ML_consensus_score','Robust_edge_count','Strict_WT_FDR_edge_count','Supported_marker_group_count','GO_relevant_count','KEGG_relevant_count']+components+[f'{s}_score' for s in schemes]+[f'{s}_family_rank' for s in schemes]+['Consensus_integration_score','Consensus_integration_SD','Family_rank','Selection_stability_n_schemes','Selection_stability_fraction','Selection_confidence','Final_selected','Domain_validated_TF','Evidence_note']
rank=cand[[c for c in rank_cols if c in cand.columns]].copy()
rank.to_csv(D3/'integrated_candidate_ranking_all17.csv',index=False)
rank.sort_values(['Family_display','Family_rank']).to_csv(D3/'family_wise_ranking.csv',index=False)
final6=rank[rank['Final_selected']].copy().sort_values(['Family_display','Family_rank'])
final6.to_csv(D3/'FINAL_6_candidate_TF_genes.csv',index=False)

sens_cols=['Gene_ID','New_name','Family_display']+[f'{s}_score' for s in schemes]+[f'{s}_family_rank' for s in schemes]+['Consensus_integration_score','Family_rank','Selection_stability_n_schemes','Final_selected']
rank[sens_cols].to_csv(D3/'weight_sensitivity_analysis.csv',index=False)

# Report tables
report_cols=['Gene_ID','New_name','Family_display','Category','WT_log2FoldChange','WT_padj','Interaction_log2FoldChange','Interaction_padj','ML_consensus_rank','ML_consensus_score','Robust_edge_count','Strict_WT_FDR_edge_count','Supported_marker_group_count','GO_relevant_count','KEGG_relevant_count','Expression_score','Interaction_score','ML_score','Marker_score','Pathway_score','Consensus_integration_score','Family_rank','Selection_stability_n_schemes','Selection_confidence','Evidence_note']
final6[report_cols].to_csv(D4/'Table_FINAL_6_candidate_evidence.csv',index=False)
rank[report_cols+['Final_selected']].to_csv(D4/'Table_all17_integrated_evidence.csv',index=False)

# ---------- Figures ----------
plt.rcParams.update({'font.size':9,'axes.titlesize':10,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'figure.dpi':150,'savefig.dpi':600,'pdf.fonttype':42,'ps.fonttype':42})

def savefig(name):
    plt.tight_layout()
    plt.savefig(D5/f'{name}.png',dpi=600,bbox_inches='tight')
    plt.savefig(D5/f'{name}.pdf',bbox_inches='tight')
    plt.close()

# Fig1: evidence heatmap
h=cand.sort_values(['Family_display','Family_rank'])
mat=h[components].to_numpy()
fig,ax=plt.subplots(figsize=(7.2,6.4))
im=ax.imshow(mat,aspect='auto',vmin=0,vmax=1,cmap='viridis')
ax.set_xticks(range(len(components))); ax.set_xticklabels(['Expression','Interaction','ML','Marker','GO/KEGG'],rotation=25,ha='right')
ax.set_yticks(range(len(h))); ax.set_yticklabels([f"{n}{' *' if s else ''}" for n,s in zip(h.New_name,h.Final_selected)])
ax.set_title('Integrated evidence components for candidate TFs')
cbar=fig.colorbar(im,ax=ax,pad=0.02); cbar.set_label('Component score (0–1)')
ax.text(0,-1.2,'* Final family-wise top-2 by sensitivity-averaged integration',fontsize=8)
savefig('Fig01_integrated_evidence_heatmap')

# Fig2 family rankings
families=['bZIP','WRKY','ERF/AP2']
fig,axes=plt.subplots(1,3,figsize=(10.5,4.8),sharex=False)
for ax,fam in zip(axes,families):
    dd=cand[cand.Family_display==fam].sort_values('Consensus_integration_score')
    y=np.arange(len(dd))
    ax.barh(y,dd.Consensus_integration_score)
    ax.set_yticks(y); ax.set_yticklabels(dd.New_name)
    ax.set_xlim(0,1); ax.set_xlabel('Consensus integration score'); ax.set_title(fam)
    for yy,(v,sel,st) in enumerate(zip(dd.Consensus_integration_score,dd.Final_selected,dd.Selection_stability_n_schemes)):
        ax.text(min(v+0.012,0.96),yy,f"{'FINAL' if sel else ''} {int(st)}/{len(schemes)}".strip(),va='center',fontsize=7)
fig.suptitle('Family-wise integrated candidate prioritization',y=1.02)
savefig('Fig02_family_wise_integrated_ranking')

# Fig3 final 6 component dot plot / heatmap
f6=cand[cand.Final_selected].sort_values(['Family_display','Family_rank'])
fig,ax=plt.subplots(figsize=(7.3,3.5))
mm=f6[components].to_numpy()
im=ax.imshow(mm,aspect='auto',vmin=0,vmax=1,cmap='viridis')
ax.set_xticks(range(5)); ax.set_xticklabels(['Expression','Interaction','ML','Marker','GO/KEGG'],rotation=20,ha='right')
ax.set_yticks(range(len(f6))); ax.set_yticklabels([f"{r.New_name} ({r.Family_display})" for _,r in f6.iterrows()])
ax.set_title('Evidence profile of final six candidate TF genes')
fig.colorbar(im,ax=ax,pad=0.02,label='Score (0–1)')
savefig('Fig03_FINAL6_evidence_profile')

# Fig4 expression response for final6
fig,ax=plt.subplots(figsize=(7.6,4.3))
y=np.arange(len(f6)); off=0.19
ax.barh(y-off,pd.to_numeric(f6.WS_log2FoldChange,errors='coerce'),height=0.18,label='WS S36 vs CK0')
ax.barh(y,pd.to_numeric(f6.WT_log2FoldChange,errors='coerce'),height=0.18,label='WT S36 vs CK0')
ax.barh(y+off,pd.to_numeric(f6.Interaction_log2FoldChange,errors='coerce'),height=0.18,label='WT response − WS response')
ax.axvline(0,linewidth=0.8)
ax.set_yticks(y); ax.set_yticklabels(f6.New_name); ax.set_xlabel('log2 fold change / interaction coefficient'); ax.set_title('Expression evidence for final six candidate TFs'); ax.legend(frameon=False,fontsize=8)
savefig('Fig04_FINAL6_expression_and_interaction')

# Fig5 sensitivity across weighting schemes
fig,ax=plt.subplots(figsize=(7.5,4.4))
plot=f6.copy(); x=np.arange(len(plot)); width=0.22
for i,s in enumerate(schemes):
    ax.bar(x+(i-1)*width,plot[f'{s}_score'],width=width,label=s.replace('_',' '))
ax.set_xticks(x); ax.set_xticklabels(plot.New_name,rotation=35,ha='right'); ax.set_ylim(0,1); ax.set_ylabel('Integrated score'); ax.set_title('Weight-sensitivity of final candidate selection'); ax.legend(frameon=False,fontsize=8)
savefig('Fig05_FINAL6_weight_sensitivity')

# Summary wording
f6names=', '.join(final6['New_name'].tolist())
with open(ROOT/'FINAL_INTEGRATION_SUMMARY.txt','w',encoding='utf-8') as f:
    f.write('FINAL CANDIDATE INTEGRATION SUMMARY\n')
    f.write('===================================\n')
    f.write(f'Candidate pool integrated: {len(cand)}\n')
    f.write(f'Final selected: {len(final6)} (2 per TF family)\n')
    f.write(f'Final candidates: {f6names}\n\n')
    f.write('Evidence modules: expression, genotype×treatment interaction, hybrid ML consensus, curated marker-gene co-expression support, and curated GO/KEGG support.\n')
    f.write('Final score is the mean of three prespecified weighting schemes rather than a single arbitrary weighting.\n')
    f.write('GO/KEGG relevance is recalculated from FDR<0.05 term names using the fixed keyword list in config.json; prior automatic Stress_theme_tags are not used.\n')
    f.write('All candidates were already domain-validated TFs; domain validation is recorded but not scored because it is constant across candidates.\n')
    f.write('The integrated score is a prioritization heuristic, not a statistical probability or biological validation. qRT-PCR / experimental validation remains required.\n')

with open(D4/'REPORT_WORDING_SAFE.txt','w',encoding='utf-8') as f:
    f.write('Suggested safe wording:\n\n')
    f.write('Candidate transcription factors were prioritized by integrating tolerant-genotype expression evidence, genotype-by-treatment interaction support, repeated nested-CV machine-learning consensus, curated marker-gene co-expression support, and candidate-associated GO/KEGG enrichment. To reduce dependence on a single arbitrary weighting scheme, rankings were evaluated under three prespecified weight profiles and averaged to obtain a consensus integration score. Two candidates from each TF family were retained for downstream validation. These rankings represent computational prioritization rather than proof of direct regulatory function, and experimental validation is required.\n')

log.info('Integration complete. Final candidates: %s', f6names)
log.info('See: %s', D3/'FINAL_6_candidate_TF_genes.csv')
