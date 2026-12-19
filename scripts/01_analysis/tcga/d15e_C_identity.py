# -*- coding: utf-8 -*-
"""Decision C (Lipid_Metabolism_Score of 02_feature_scores.csv, used by all figure scripts in the manuscript)
What exactly is: (i) the re-normalized version of the same 6-gene composite score in the "253 sample universe";
        (ii) Still a completely different construct.
Method: Use TCGA_LPS_real_log2cpm.rds to perform z-scores on 6 genes in the entire domain (253 samples of feature_scores).
     Take the mean value and compare it with C sample by sample; at the same time, use the 6gene matrix (50 samples) as a positive control.
"""
import os, csv, json
import numpy as np, pyreadr
from scipy import stats

RAW = os.path.join(os.environ.get("LPS_DATA_ROOT", "."), "1", "data", "raw")
RES = os.path.join(os.environ.get("LPS_DATA_ROOT", "."), "1", "data", "results")
OUT = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
rep = {}
ENS = {'SREBF1': 'ENSG00000072310', 'SCD': 'ENSG00000099194', 'HMGCR': 'ENSG00000113161',
       'ACLY': 'ENSG00000131473', 'PPARG': 'ENSG00000132170', 'FASN': 'ENSG00000169710'}


def load(path, keycol, valcol):
    d = {}
    for r in csv.DictReader(open(path, encoding='utf-8-sig')):
        k = r.get(keycol) or r.get('')
        try:
            d[str(k).strip()] = float(r[valcol])
        except Exception:
            pass
    return d


A = load(os.path.join(RAW, 'TCGA_Score.csv'), 'Sample', 'Score')
C = load(os.path.join(RES, '02_feature_scores.csv'), '', 'Lipid_Metabolism_Score')

big = pyreadr.read_r(os.path.join(RAW, 'TCGA_LPS_real_log2cpm.rds'))
big = big[list(big.keys())[0]]
cols = [str(c) for c in big.columns]
bidx = {str(k).split('.')[0]: str(k) for k in big.index}
rep['log2cpm_ncol'] = len(cols)
rep['n_C'] = len(C)
rep['n_A'] = len(A)
rep['n_cols_overlap_C'] = len(set(cols) & set(C))

E = {}
for g, e in ENS.items():
    row = bidx.get(e)
    if not row: continue
    v = {}
    for c in cols:
        try: v[c] = float(big.loc[row, c])
        except Exception: pass
    E[g] = v
rep['genes_found_in_log2cpm'] = sorted(E.keys())


def zmean(genes, ss):
    zs = []
    for g in genes:
        v = np.array([E[g].get(s, np.nan) for s in ss], float)
        zs.append((v - np.nanmean(v)) / np.nanstd(v, ddof=1))
    return np.nanmean(np.vstack(zs), axis=0)


def cmpv(x, y, label):
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = ~(np.isnan(x) | np.isnan(y))
    x, y = x[m], y[m]
    if len(x) < 8: return None
    pr, pp = stats.pearsonr(x, y); sr, sp = stats.spearmanr(x, y)
    d = {'n': len(x), 'pearson': round(float(pr), 6), 'pearson_p': float(pp),
         'spearman': round(float(sr), 6), 'spearman_p': float(sp),
         'max_abs_diff': round(float(np.max(np.abs(x - y))), 6)}
    rep[label] = d
    return d


G6 = list(ENS.keys())

# ① Global 253 within-sample standardization
ss253 = [s for s in cols if s in C]
rep['n_used_253'] = len(ss253)
v253 = zmean(G6, ss253)
cmpv(v253, [C[s] for s in ss253], 'C_vs_6gene_zmean_over_all_samples_used')

# ② Standardized only within the DDLPS subset of C (50)
rows = list(csv.DictReader(open(os.path.join(RES, '02_feature_scores.csv'), encoding='utf-8-sig')))
key = list(rows[0].keys())[0]
sub = {}
if 'Subtype' in rows[0]:
    for r in rows:
        sub[str(r[key]).strip()] = r.get('Subtype')
    from collections import Counter
    rep['C_subtype_counts'] = dict(Counter(sub.values()))
dd50 = [s for s in ss253 if sub.get(s) == 'DDLPS']
rep['n_ddlps_in_C'] = len(dd50)
if len(dd50) >= 20:
    v50 = zmean(G6, dd50)
    cmpv(v50, [C[s] for s in dd50], 'C_vs_6gene_zmean_within_DDLPS_subset')
    # Contrast with A
    a50 = [A[s] for s in dd50 if s in A]
    if len(a50) == len(dd50):
        cmpv(a50, [C[s] for s in dd50], 'A_vs_C_within_DDLPS')
        cmpv(a50, v50, 'A_vs_6gene_zmean_from_log2cpm_within_DDLPS')

# ③ 6gene matrix (positive control): should be exactly consistent with A
res6 = pyreadr.read_r(os.path.join(RAW, 'TCGA_6genes_expr.rds'))
g6 = res6[list(res6.keys())[0]]
g6n = [str(g) for g in g6.index]
c6 = [str(c) for c in g6.columns]
M = g6.values.astype(float)
v6 = np.nanmean(np.vstack([(M[i] - np.nanmean(M[i])) / np.nanstd(M[i], ddof=1) for i in range(M.shape[0])]), axis=0)
cmpv(v6, [A[c] for c in c6], 'A_vs_6gene_matrix_zmean_positive_control')

# ④ Directional consistency between C and A and B on 50 cases of DDLPS (sign flip test)
if len(dd50) >= 20 and len([s for s in dd50 if s in A]) == len(dd50):
    a = np.array([A[s] for s in dd50]); c = np.array([C[s] for s in dd50])
    rep['A_vs_C_sign_agreement'] = round(float(np.mean(np.sign(a - a.mean()) == np.sign(c - c.mean()))), 4)

json.dump(rep, open(os.path.join(OUT, 'd15e_C_identity.json'), 'w', encoding='utf-8'),
          ensure_ascii=False, indent=2)
print(json.dumps(rep, ensure_ascii=False, indent=2))
