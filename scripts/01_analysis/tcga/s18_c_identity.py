# -*- coding: utf-8 -*-
"""S18 Supplement 2: Use [correct] FASN to redo the C-identity determination of d15e
   Question: Is C equal to "mean z-score across 6 genes"?
"""
import os, csv, json
import numpy as np, pyreadr
from scipy import stats

RAW = os.path.join(os.environ.get("LPS_DATA_ROOT", "."), "1", "data", "raw")
RES = os.path.join(os.environ.get("LPS_DATA_ROOT", "."), "1", "data", "results")
OUT = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
rep = {}

C = {}
for r in csv.DictReader(open(os.path.join(RES, '02_feature_scores.csv'), encoding='utf-8-sig')):
    k = r.get('') or r.get('Sample')
    try: C[str(k).strip()] = float(r['Lipid_Metabolism_Score'])
    except Exception: pass
A = {r['Sample']: float(r['Score']) for r in
     csv.DictReader(open(os.path.join(RAW, 'TCGA_Score.csv'), encoding='utf-8-sig'))}

big = pyreadr.read_r(os.path.join(RAW, 'TCGA_LPS_real_log2cpm.rds'))
big = big[list(big.keys())[0]]
bidx = {str(k).split('.')[0]: str(k) for k in big.index}

GENES = ['SREBF1', 'SCD', 'HMGCR', 'ACLY', 'PPARG', 'FASN']
IDS_OK = {'SREBF1': 'ENSG00000072310', 'SCD': 'ENSG00000099194', 'HMGCR': 'ENSG00000113161',
          'ACLY': 'ENSG00000131473', 'PPARG': 'ENSG00000132170', 'FASN': 'ENSG00000169710'}
IDS_BAD = dict(IDS_OK); IDS_BAD['FASN'] = 'ENSG00000071082'   # RPL31 misused by the original script

samples = sorted(set(A) & set(C) & set(str(c) for c in big.columns))
rep['n_samples'] = len(samples)
raw = {}
for g, e in IDS_OK.items():
    row = bidx[e]
    raw[g] = np.array([float(big.loc[row, s]) for s in samples], float)

a = np.array([A[s] for s in samples], float)
c = np.array([C[s] for s in samples], float)

def zmean(genedict, ref=None):
    """Take the gene mean after z-scoring across samples. ref=None means normalization within this sample set"""
    M = np.column_stack([genedict[g] for g in GENES])
    if ref is None:
        Z = (M - M.mean(0)) / M.std(0, ddof=1)
    else:
        Z = (M - ref[0]) / ref[1]
    return Z.mean(1)

print('=== Consistency between C and "6-gene equally weighted z-score mean" ===')
for lab, d in (('FASN is correct (ENSG00000169710)', IDS_OK), ('FASN error=RPL31(ENSG00000071082)', IDS_BAD)):
    gd = {}
    for g, e in d.items():
        row = bidx[e]
        gd[g] = np.array([float(big.loc[row, s]) for s in samples], float)
    s6 = zmean(gd)
    r, p = stats.pearsonr(s6, c)
    rho, _ = stats.spearmanr(s6, c)
    ra, _ = stats.pearsonr(s6, a)
    rep[lab] = {'C_vs_6genezmean_pearson': round(float(r), 6), 'p': float(p),
                'spearman': round(float(rho), 6), 'A_vs_6genezmean_pearson': round(float(ra), 8),
                'max_abs_diff_vs_C': round(float(np.max(np.abs(s6 - c))), 6)}
    print(f'  {lab:<36} C~zmean r={r:.6f} (rho={rho:.6f}) | A~zmean r={ra:.8f}')

# Directly use the correlation between C and each gene (correct FASN) as the "structural fingerprint of C"
print()
print('=== C Correlation with each gene (correct ID) ===')
for g in GENES + ['CD36', 'FABP4']:
    e = {'CD36': 'ENSG00000135218', 'FABP4': 'ENSG00000170323'}.get(g, IDS_OK.get(g))
    row = bidx[e]
    v = np.array([float(big.loc[row, s]) for s in samples], float)
    r, p = stats.pearsonr(v, c)
    ra, _ = stats.pearsonr(v, a)
    rep[f'C~{g}'] = {'r': round(float(r), 4), 'p': round(float(p), 6), 'r_vs_A': round(float(ra), 4)}
    print(f'  C~{g:<7} r={r:+.4f} (P={p:.2e})   |  A~{g} r={ra:+.4f}')

# Do "C regression on components" with the correct 6 genes and look at the weights
M = np.column_stack([raw[g] for g in GENES])
M1 = np.column_stack([np.ones(len(samples)), M])
beta, *_ = np.linalg.lstsq(M1, c, rcond=None)
pred = M1 @ beta
r2 = 1 - np.sum((c - pred) ** 2) / np.sum((c - c.mean()) ** 2)
rep['C_on_6genes_regression'] = {'r2': round(float(r2), 4),
                                 'intercept': round(float(beta[0]), 4),
                                 'coef': {g: round(float(b), 4) for g, b in zip(GENES, beta[1:])}}
print()
print('=== C Multiple regression of 6 genes (see whether the weights are approximately equally weighted) ===')
print(f"  R2 = {r2:.4f}")
for g, b in zip(GENES, beta[1:]):
    print(f'    {g:<8} coef = {b:+.4f}')

json.dump(rep, open(os.path.join(OUT, 's18_c_identity.json'), 'w', encoding='utf-8'),
          ensure_ascii=False, indent=2)
print()
print('saved -> s18_c_identity.json')
