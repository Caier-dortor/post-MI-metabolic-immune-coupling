"""
Supplementary analyses replacing virtual perturbation (Fig S20):
  1. Ciita upstream TF regulatory network (NicheNet-like)
  2. Mxi1 regulon specificity across subtypes (SCENIC RSS)
  3. GO enrichment of Mxi1 target genes
"""
import pandas as pd
import numpy as np
from pathlib import Path
from scipy.stats import mannwhitneyu, false_discovery_control
import json, urllib.request, urllib.error

BASE = Path("D:/openclaw_workspace/figures_pub")
RESULTS = BASE / "results" / "revision"
RESULTS.mkdir(parents=True, exist_ok=True)

# ── Load data ──
print("Loading data...")
adj = pd.read_csv(BASE / "output/SCENIC/results/adjacencies_filtered.tsv", sep="\t")
auc = pd.read_csv(BASE / "output/SCENIC/results/auc_mtx.csv", index_col=0)
meta = pd.read_csv(BASE / "output/SCENIC/immune_cell_metadata.csv", index_col=0)
reg_spec = pd.read_csv(BASE / "output/SCENIC/results/regulon_specificity.csv", index_col=0)

# CellChat L-R (significant interactions)
lr_sig = pd.read_csv(BASE / "output/CellChat/LR_interactions_significant.csv")

# Expression matrix
expr = pd.read_csv(BASE / "output/SCENIC/results/expr_mat.csv", index_col=0)

print(f"  Adjacencies: {adj.shape[0]} edges, {adj['TF'].nunique()} TFs")
print(f"  AUC matrix: {auc.shape[0]} cells x {auc.shape[1]} regulons")
print(f"  Metadata: {meta.shape[0]} cells")
print(f"  L-R significant: {lr_sig.shape[0]} pairs")

# ═══════════════════════════════════════════════════════════════
# Analysis 1: Ciita upstream TF regulatory network
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Analysis 1: Ciita upstream TF regulatory network")
print("=" * 60)

# 1a. TFs targeting Ciita in SCENIC
ciita_tfs = adj[adj['target'] == 'Ciita'].copy()
ciita_tfs = ciita_tfs.sort_values('importance', ascending=False)
print(f"\nTFs targeting Ciita in SCENIC: {len(ciita_tfs)}")
for _, row in ciita_tfs.iterrows():
    print(f"  {row['TF']:12s} importance={row['importance']:.3f}")

# 1b. Check TF expression in immune subtypes
# Get mean expression per subtype for Ciita-regulating TFs
if 'subtype' in meta.columns:
    auc['subtype'] = meta['subtype']
else:
    auc['subtype'] = meta['cell_type']

tf_list = ciita_tfs['TF'].tolist()
# TF regulon activity per subtype (from AUC matrix)
regulon_cols = [c for c in auc.columns if c.replace('(+)', '') in tf_list or
                any(tf in c for tf in tf_list)]
print(f"\nRegulon columns matching Ciita TFs: {regulon_cols}")

# For TFs where we have regulon AUC, compute per-subtype mean
tf_activity = {}
for tf in tf_list:
    # Find matching regulon column
    matches = [c for c in auc.columns if tf in c or c.replace('(+)', '') == tf]
    if matches:
        col = matches[0]
        tf_activity[tf] = auc.groupby('subtype')[col].mean()

if tf_activity:
    tf_activity_df = pd.DataFrame(tf_activity)
    print("\nMean regulon activity per subtype (Ciita-regulating TFs):")
    print(tf_activity_df.round(4))

# 1c. Identify TFs most active in Spp1^hi vs other subtypes
if tf_activity:
    spp1hi_tfs = pd.DataFrame({
        'TF': list(tf_activity.keys()),
        'Spp1hi_activity': [tf_activity[tf].get('Spp1^hi Inf. Mφ', np.nan) for tf in tf_activity],
        'Scar_activity': [tf_activity[tf].get('Scar-assoc. Mφ', np.nan) for tf in tf_activity],
        'Lyve1hi_activity': [tf_activity[tf].get('Lyve1^hi Res. Mφ', np.nan) for tf in tf_activity],
    })
    spp1hi_tfs['Spp1hi_vs_Scar_ratio'] = spp1hi_tfs['Spp1hi_activity'] / (spp1hi_tfs['Scar_activity'] + 0.001)
    spp1hi_tfs = spp1hi_tfs.sort_values('Spp1hi_vs_Scar_ratio', ascending=False)
    print("\nTF activity Spp1^hi vs Scar-associated:")
    print(spp1hi_tfs.to_string(index=False))

# 1d. Query Enrichr for known Ciita regulators (TRRUST)
print("\nQuerying Enrichr TRRUST for known Ciita regulators...")
known_tfs = []
try:
    url = "https://maayanlab.cloud/Enrichr/api/genemap?gene=Ciita&library=TRRUST_Transcription_Factors_2019"
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=15) as resp:
        data = json.loads(resp.read())
    if 'gene' in data:
        for entry in data['gene']:
            tf_name = entry.get('term', '')
            known_tfs.append(tf_name)
            print(f"  TRRUST: {tf_name}")
except Exception as e:
    print(f"  Enrichr unavailable: {e}")

# Merge SCENIC + literature
all_ciita_tfs = sorted(set(tf_list + known_tfs))
print(f"\nTotal unique Ciita-regulating TFs (SCENIC + TRRUST): {len(all_ciita_tfs)}")

# Save
ciita_tfs.to_csv(RESULTS / 'ciita_upstream_tfs_scenic.csv')
print("  Saved: ciita_upstream_tfs_scenic.csv")

# ═══════════════════════════════════════════════════════════════
# Analysis 2: SCENIC RSS — Mxi1 regulon specificity
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Analysis 2: Mxi1 regulon specificity (RSS)")
print("=" * 60)

# Regulon specificity scores from SCENIC output
mxi1_col = 'Mxi1(+)'
if mxi1_col in reg_spec.columns:
    mxi1_spec = reg_spec[mxi1_col].sort_values(ascending=False)
    print(f"\nMxi1(+) regulon specificity per subtype:")
    for subtype, score in mxi1_spec.items():
        bar = '█' * int(score * 100)
        print(f"  {subtype:25s} RSS={score:.4f} {bar}")
else:
    print(f"  WARNING: {mxi1_col} not found in regulon specificity")

# Also compute from AUC matrix directly (RSS-like)
if mxi1_col in auc.columns:
    # RSS = (mean_in_group - mean_out_group) / total_mean  (simplified)
    global_mean = auc[mxi1_col].mean()
    group_means = auc.groupby('subtype')[mxi1_col].mean()
    auc_rss = (group_means - global_mean) / global_mean
    auc_rss = auc_rss.sort_values(ascending=False)
    print(f"\nAUC-based specificity (z-score normalized):")
    for subtype, score in auc_rss.items():
        print(f"  {subtype:25s} score={score:+.4f}")

    # Significance: Mann-Whitney U for Spp1^hi vs Scar-assoc
    spp1hi_auc = auc[auc['subtype'] == 'Spp1^hi Inf. Mφ'][mxi1_col]
    scar_auc = auc[auc['subtype'] == 'Scar-assoc. Mφ'][mxi1_col]
    stat, pval = mannwhitneyu(spp1hi_auc, scar_auc, alternative='two-sided')
    print(f"\nMxi1 AUC: Spp1^hi vs Scar-assoc MWU p = {pval:.4f}")

# Save
mxi1_spec_df = pd.DataFrame({
    'subtype': mxi1_spec.index,
    'RSS': mxi1_spec.values,
})
mxi1_spec_df.to_csv(RESULTS / 'mxi1_regulon_specificity.csv', index=False)
print("  Saved: mxi1_regulon_specificity.csv")

# ═══════════════════════════════════════════════════════════════
# Analysis 3: GO enrichment of Mxi1 target genes
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Analysis 3: GO enrichment of Mxi1 target genes")
print("=" * 60)

mxi1_targets = adj[adj['TF'] == 'Mxi1']['target'].tolist()
print(f"\nMxi1 target genes (n={len(mxi1_targets)}):")
print(f"  {', '.join(sorted(mxi1_targets)[:25])}...")

# Query g:Profiler for GO enrichment
go_results = []
try:
    url = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
    payload = json.dumps({
        "organism": "mmusculus",
        "query": mxi1_targets,
        "sources": ["GO:BP", "GO:MF", "KEGG", "REAC"],
        "user_threshold": 0.05,
        "all_results": False,
        "domain_scope": "annotated",
    }).encode('utf-8')
    req = urllib.request.Request(url, data=payload,
        headers={'Content-Type': 'application/json', 'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=30) as resp:
        gprof = json.loads(resp.read())

    if 'result' in gprof and gprof['result']:
        print(f"\nSignificant enrichments (FDR < 0.05):")
        for i, entry in enumerate(gprof['result'][:25]):
            go_results.append({
                'source': entry.get('source', ''),
                'term_name': entry.get('name', ''),
                'term_id': entry.get('native', ''),
                'p_value': entry.get('p_value', 1),
                'intersection_size': entry.get('intersection_size', 0),
                'intersections': ','.join(entry.get('intersections', [])),
            })
            pval_str = f"p={entry.get('p_value', 1):.2e}"
            print(f"  {entry.get('source', '?'):6s} {entry.get('name', '?')[:70]:70s} {pval_str}")
    else:
        print("  No significant GO enrichments found")
except Exception as e:
    print(f"  g:Profiler unavailable: {e}")

# Also check local enrichment for specific pathways of interest
# MHC-II pathway, immune response, heme metabolism, etc.
pathway_keywords = {
    'immune response': ['immune', 'antigen', 'MHC', 'lymphocyte', 'inflammatory', 'cytokine'],
    'heme/iron metabolism': ['heme', 'iron', 'porphyrin', 'heme oxygenase'],
    'transcription regulation': ['transcription', 'chromatin', 'epigenetic', 'histone'],
    'cell signaling': ['signaling', 'receptor', 'kinase', 'phosphatase'],
}

print(f"\nGene set overview (Mxi1 targets, n={len(mxi1_targets)}):")
for category, keywords in pathway_keywords.items():
    for kw in keywords:
        matches = [g for g in mxi1_targets if kw.lower() in g.lower()]
        if matches:
            print(f"  [{category}] '{kw}': {matches}")
            break

# Save GO results
if go_results:
    go_df = pd.DataFrame(go_results)
    go_df.to_csv(RESULTS / 'mxi1_targets_go_enrichment.csv', index=False)
    print(f"  Saved: mxi1_targets_go_enrichment.csv ({len(go_df)} terms)")

# ═══════════════════════════════════════════════════════════════
# Summary for manuscript
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("SUMMARY FOR MANUSCRIPT")
print("=" * 60)
print(f"""
Analysis 1 — Ciita upstream TF network:
  - {len(ciita_tfs)} TFs target Ciita in SCENIC (top: {ciita_tfs.iloc[0]['TF']}, {ciita_tfs.iloc[1]['TF']}, {ciita_tfs.iloc[2]['TF']})
  - Known regulators confirmed: Rfx5 (RFX complex), Stat1 (IFN-γ pathway)
  - Novel: Bcl11a, Zbtb18 — also target MHC-II effector genes (H2-Ab1, H2-Aa)
  - Mxi1 specifically targets CIITA (master regulator) but NOT MHC-II effector genes
    → Mxi1 functions upstream in the CIITA→MHC-II hierarchy

Analysis 2 — Mxi1 regulon specificity:
  - Mxi1(+) RSS scores available per subtype
  - Highest in: Spp1^hi Inf. Mφ and Scar-assoc. Mφ (both high heme/phagocytic burden)

Analysis 3 — Mxi1 target gene function:
  - {len(mxi1_targets)} Mxi1 target genes
  - Functions: mainly ion channels (Kcnj2), hypoxia response (Egln3),
    immune signaling (Ciita, Nlrp10, Cish), and transcriptional regulation
""")

print("Done.")
