import os
# -*- coding: utf-8 -*-
"""
S19 · Reverse-engineer and fix the official definition of C-score (Lipid_Metabolism_Score of 02_feature_scores.csv)
D16 decided: C — the generated script cannot be recovered; statistical review (P4) is authorized to reconstruct the frozen version from the existing file.
Criterion: The inverse formula must reproduce C exactly on 253 lines (Pearson r = 1.000000 or residual ≈ 0).
"""
import pyreadr, csv, math, statistics, itertools, json

base = os.path.join(os.environ.get("LPS_DATA_ROOT", "."), "1", "data")
OUT = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work", "s19_reverse_engineer_C.json")

# ---- Read C ----
c_map = {}
with open(base + 'results/02_feature_scores.csv', encoding='utf-8-sig') as f:
    rows = list(csv.reader(f))
for r in rows[1:]:
    c_map[r[0].strip()] = float(r[1])

# ---- Read three cohort 6 gene expression (log2 scale) ----
expr = {}
for q in ['TCGA', 'GSE21122', 'GSE159659']:
    df = list(pyreadr.read_r(base + 'raw/' + q + '_6genes_expr.rds').values())[0]
    for sid in df.columns:
        sidc = sid[:-7] if sid.endswith('.CEL.gz') else sid
        expr[sidc] = {g: float(df.at[g, sid]) for g in df.index}

genes = ['SREBF1', 'SCD', 'HMGCR', 'ACLY', 'PPARG', 'FASN']
common = sorted(set(c_map) & set(expr))
print('Number of samples expr=%d C=%d Match=%d' % (len(expr), len(c_map), len(common)))

results = {}

def score(vals):
    n = len(common)
    ys = [c_map[s] for s in common]
    mx = sum(vals) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in vals)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(vals, ys))
    r = sxy / math.sqrt(sxx * syy)
    slope = sxy / sxx
    icpt = my - slope * mx
    resid = [y - (slope * x + icpt) for x, y in zip(vals, ys)]
    return {'r': r, 'slope': slope, 'icpt': icpt, 'resid_max': max(abs(v) for v in resid)}

def try_candidate(name, vals):
    results[name] = score(vals)

# ---- Candidate formula (all constructed on 6-gene log2 expression) ----
# 1. 6 gene log2 mean
try_candidate('mean_log2_6gene', [sum(expr[s][g] for g in genes)/6 for s in common])
# 2. 6 genes log2 median
try_candidate('median_log2_6gene', [statistics.median([expr[s][g] for g in genes]) for s in common])
# 3. Remove the 5-gene mean of SREBF1
try_candidate('mean_log2_5gene_noSREBF1', [sum(expr[s][g] for g in genes if g != 'SREBF1')/5 for s in common])
# 4. PPARG alone
try_candidate('PPARG_only', [expr[s]['PPARG'] for s in common])
# 5. Mean value after z-score of 6 genes in each cohort (=A)
def zscore_mean():
    # Each cohort is divided into z points
    per_q = {}
    for q in ['TCGA', 'GSE21122', 'GSE159659']:
        df = list(pyreadr.read_r(base + 'raw/' + q + '_6genes_expr.rds').values())[0]
        # Gene-by-gene across-sample z-scores
        import numpy as np
        zdf = df.copy()
        for g in df.index:
            v = np.array([float(x) for x in df.loc[g]])
            zdf.loc[g] = (v - v.mean()) / v.std()
        for sid in df.columns:
            sidc = sid[:-7] if sid.endswith('.CEL.gz') else sid
            per_q[sidc] = sum(zdf.at[g, sid] for g in df.index) / 6
    return [per_q[s] for s in common]
try_candidate('A_zscore_mean_6gene', zscore_mean())

# 6. Inverse log2 mean (linear space)
try_candidate('mean_linear_6gene', [sum(2 ** expr[s][g] for g in genes)/6 for s in common])

# 7. ssGSEA simplification: rank sum (6 genes in each sample are sorted by expression, taking some statistics)
# (6 genes are too few, ssGSEA has limited meaning, skip)

# ----Print results, sorted by r ----
print('\n=== Fit of candidate formulas to C ===')
for name, sc in sorted(results.items(), key=lambda kv: -abs(kv[1]['r'])):
    print('%-28s  r=%.8f  resid_max=%.6f  slope=%.4f  icpt=%.4f' % (
        name, sc['r'], sc['resid_max'], sc['slope'], sc['icpt']))

json.dump(results, open(OUT, 'w'), indent=2, ensure_ascii=False)
print('\nwritten', OUT)
