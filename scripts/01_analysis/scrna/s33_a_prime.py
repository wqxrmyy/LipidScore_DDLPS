# -*- coding: utf-8 -*-
"""
S33 · S32-a' "Score A ↔ mTORC2 axis" hybrid verification (non-reducing version)

Purpose: To make r(RICTOR)=+0.5493 / r(MTOR)=+0.5585 measured in the main manual §10 into a **robust** result,
      and actively exclude three categories of confounding: tumor purity, CN clusters, and fat content (adipogenic control).
      All are reinforcement steps (not downgrading). If any robustness test fails, it will be registered truthfully and not hidden.

Convention (all implementations of the project will be used, no new implementations will be made):
  · Score = TCGA_Score.csv Unique (D18 Lock A)
  · Purity = paper_purity of TCGA_clinical_real.csv (actual measured value in the paper, not ESTIMATE estimate)
  · CN  = paper_CN.cluster / paper_ploidy
  · Partial correlation = residual OLS (follow the partial_corr writing method of d7_purity.py)
  · Genes are located by ENSG (s32_strata_probe.R verified ID), not hard-coded based on impressions
Output: _work/s33_a_prime.json / _work/s33_a_prime.txt
"""
import os, csv, json, math
import numpy as np
from scipy import stats

RAW = os.path.join(os.environ.get("LPS_DATA_ROOT", "."), "1", "data", "raw")
OUT = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
rep = {}
lines = []
def L(s=''):
    print(s); lines.append(s)

# --------------------------------------------------------------------- Enter
score = {r['Sample']: float(r['Score']) for r in
         csv.DictReader(open(os.path.join(RAW, 'TCGA_Score.csv'), encoding='utf-8-sig'))}
cl = list(csv.DictReader(open(os.path.join(RAW, 'TCGA_clinical_real.csv'), encoding='utf-8-sig')))
cli = {r['barcode']: r for r in cl}

def num(x):
    try:
        v = float(x); return None if math.isnan(v) else v
    except Exception:
        return None

# Genes: ENSG verified by s32_strata_probe.R; ADIPOQ/PLIN1/CPT1A from d7_purity.py
ENS = {
    'RICTOR': 'ENSG00000133030', 'MTOR': 'ENSG00000198793', 'CD36': 'ENSG00000135218',
    'PPARG': 'ENSG00000132170', 'FABP4': 'ENSG00000170323',
    'ADIPOQ': 'ENSG00000181092', 'PLIN1': 'ENSG00000166819', 'CPT1A': 'ENSG00000110090',
    'MDM2': 'ENSG00000135679', 'MKI67': 'ENSG00000148773',
}
import pyreadr
df = pyreadr.read_r(os.path.join(RAW, 'TCGA_LPS_real_log2cpm.rds'))
df = df[list(df.keys())[0]]
idx = {str(i).split('.')[0]: str(i) for i in df.index}
cols = [str(c) for c in df.columns]

missing = [g for g, e in ENS.items() if e not in idx]
L('S33 S32-a\' "score A vs mTORC2 axis" confounding check')
L('=' * 78)
L('Gene availability: %s' % ('All hits ✓' if not missing else '★Missing %s' % missing))
L('')

E = {}
for g, e in ENS.items():
    row = idx.get(e)
    if not row:
        continue
    vals = {}
    for c in cols:
        if c in score:
            try:
                vals[c] = float(df.loc[row, c])
            except Exception:
                pass
    E[g] = vals

# ------------------------------------------------------- Partially related tools
def partial_corr(x, y, zs):
    """Partial correlation after controlling for one or more covariates (residualization)"""
    X = np.asarray(x, float); Y = np.asarray(y, float)
    Z = np.column_stack([np.ones(len(X))] + [np.asarray(z, float) for z in zs])
    k = Z.shape[1] - 1
    if len(X) < k + 4:
        return None
    def resid(a):
        beta, *_ = np.linalg.lstsq(Z, a, rcond=None)
        return a - Z @ beta
    rx, ry = resid(X), resid(Y)
    n = len(X)
    if rx.std() == 0 or ry.std() == 0:
        return {'n': n, 'partial_r': None, 'p': None, 'note': 'Zero variation, cannot be estimated'}
    r, _ = stats.pearsonr(rx, ry)
    d = n - 2 - k
    if d < 1 or abs(r) >= 1:
        return None
    t = r * math.sqrt(d / (1 - r * r))
    p = float(2 * stats.t.sf(abs(t), d))
    return {'n': n, 'k_cov': k, 'partial_r': round(float(r), 4), 'p': round(p, 5)}

# -------------------------------------------------- Primary analysis: raw + three corrections
L('[Main table] Association of score A with axis genes: raw / purity-adjusted / purity+CN adjusted / purity+fat content adjusted')
L('%-9s %5s %16s %20s %20s %22s' % ('gene', 'n', 'raw r (P)', 'adj purity', 'adj purity+CN', 'adj purity+ADIPOQ'))
L('-' * 100)

def build(g):
    x, y, pu, cn, ad = [], [], [], [], []
    for c, s in score.items():
        if c not in E.get(g, {}):
            continue
        r0 = cli.get(c)
        if not r0:
            continue
        p = num(r0.get('paper_purity')); k = num(r0.get('paper_CN.cluster'))
        a = E.get('ADIPOQ', {}).get(c)
        x.append(E[g][c]); y.append(s); pu.append(p); cn.append(k); ad.append(a)
    return x, y, pu, cn, ad

main = {}
for g in ['RICTOR', 'MTOR', 'CD36', 'PPARG', 'FABP4', 'CPT1A', 'PLIN1']:
    if g not in E:
        continue
    x, y, pu, cn, ad = build(g)
    m = [i for i, v in enumerate(pu) if v is not None]
    if len(m) < 10:
        L('%-9s Insufficient samples (%d)' % (g, len(m))); continue
    xa = [x[i] for i in m]; ya = [y[i] for i in m]; za = [pu[i] for i in m]
    cna = [cn[i] for i in m]; ada = [ad[i] for i in m]
    raw_r, raw_p = stats.pearsonr(xa, ya)
    rec = {'n': len(m), 'raw_r': round(float(raw_r), 4), 'raw_p': round(float(raw_p), 5)}

    # (1) Control purity
    rec['adj_purity'] = partial_corr(xa, ya, [za])
    # (2) Control purity + CN cluster (if CN is missing, only do it on the valuable subset)
    m2 = [i for i in range(len(xa)) if cna[i] is not None]
    rec['adj_purity_CN'] = partial_corr([xa[i] for i in m2], [ya[i] for i in m2],
                                        [[za[i] for i in m2], [cna[i] for i in m2]]) if len(m2) >= 12 else None
    rec['n_purity_CN'] = len(m2)
    # (3) Control purity + ADIPOQ (fat content control: if still significant → not pure fat content)
    m3 = [i for i in range(len(xa)) if ada[i] is not None]
    rec['adj_purity_ADIPOQ'] = partial_corr([xa[i] for i in m3], [ya[i] for i in m3],
                                            [[za[i] for i in m3], [ada[i] for i in m3]]) if len(m3) >= 12 else None
    main[g] = rec

    def fmt(d):
        if not d or d.get('partial_r') is None:
            return '(cannot be estimated)'
        return 'r=%+.4f P=%.3g' % (d['partial_r'], d['p'])
    L('%-9s %5d %16s %20s %20s %22s' % (
        g, len(m), 'r=%+.4f P=%.3g' % (raw_r, raw_p),
        fmt(rec['adj_purity']), fmt(rec['adj_purity_CN']), fmt(rec['adj_purity_ADIPOQ'])))
rep['main'] = main
L('')

# ---------------------------------------------------------- Leave one out (LOO)
L('[Leave one out method] Stability of raw r after eliminating samples one by one (n-1)')
L('%-9s %10s %10s %12s %10s %10s  %s' % ('gene', 'r_full', 'r_min', 'r_max', 'sign_flip', 'P_max', 'in conclusion'))
L('-' * 96)
loo = {}
for g in ['RICTOR', 'MTOR', 'CD36']:
    if g not in main:
        continue
    x, y, pu, cn, ad = build(g)
    m = [i for i, v in enumerate(pu) if v is not None]
    xs = [x[i] for i in m]; ys = [y[i] for i in m]
    rs, ps = [], []
    for j in range(len(xs)):
        xx = [v for k, v in enumerate(xs) if k != j]
        yy = [v for k, v in enumerate(ys) if k != j]
        r, p = stats.pearsonr(xx, yy)
        rs.append(r); ps.append(p)
    rs = np.array(rs); ps = np.array(ps)
    flip = bool((rs.min() < 0) or (rs.max() > 0) and (rs.min() * rs.max() < 0))
    concl = '★Robust (all with the same number and P_max<0.05)' if (not flip and ps.max() < 0.05) else \
            ('The direction is consistent but not significant individually.' if not flip else '★There is flipping → Unstable')
    loo[g] = {'r_full': round(float(rs.mean()), 4), 'r_min': round(float(rs.min()), 4),
              'r_max': round(float(rs.max()), 4), 'sign_flip': flip,
              'p_max': round(float(ps.max()), 5), 'conclusion': concl}
    L('%-9s %10.4f %10.4f %10.4f %12s %10.3g  %s' % (
        g, main[g]['raw_r'], rs.min(), rs.max(), str(flip), ps.max(), concl))
rep['leave_one_out'] = loo
L('')

# --------------------------------------------- CN cluster stratification (score vs whether axis genes are still relevant within the cluster)
L('[CN intra-cluster correlation] Stratify according to paper_CN.cluster, and then measure r within the cluster (the purity within the cluster is homogeneous, and CN mixing can be removed)')
L('%-9s %6s %6s %16s' % ('gene', 'CN', 'n', 'within-cluster r (P)'))
L('-' * 46)
cn_tab = {}
for g in ['RICTOR', 'MTOR', 'CD36']:
    if g not in E:
        continue
    x, y, pu, cn, ad = build(g)
    grp = {}
    for i in range(len(x)):
        if cn[i] is None:
            continue
        grp.setdefault(int(cn[i]), []).append(i)
    cn_tab[g] = {}
    for k in sorted(grp):
        ii = grp[k]
        if len(ii) < 8:
            L('%-9s %6d %6d (too small, skip)' % (g, k, len(ii)))
            continue
        r, p = stats.pearsonr([x[i] for i in ii], [y[i] for i in ii])
        cn_tab[g][k] = {'n': len(ii), 'r': round(float(r), 4), 'p': round(float(p), 5)}
        L('%-9s %6d %6d  r=%+.4f  P=%.3g' % (g, k, len(ii), r, p))
rep['within_CN_cluster'] = cn_tab
L('')

# --------------------------------------- Score itself vs Purity/CN (Promiscuous Source Portrait)
L('[Hybrid Source Portrait] The relationship between score A itself and purity, CN clusters, and fat content')
def pair(a_map, b_get, tag):
    xs, ys = [], []
    for c, s in score.items():
        b = b_get(c)
        if b is None:
            continue
        xs.append(s); ys.append(b)
    if len(xs) < 10:
        L('%-24s Insufficient samples (%d)' % (tag, len(xs))); return None
    r, p = stats.pearsonr(xs, ys)
    rs, ps = stats.spearmanr(xs, ys)
    L('  %-24s n=%d  Pearson r=%+.4f P=%.3g | Spearman rho=%+.4f P=%.3g' % (tag, len(xs), r, p, rs, ps))
    return {'n': len(xs), 'pearson': [round(float(r), 4), round(float(p), 5)],
            'spearman': [round(float(rs), 4), round(float(ps), 5)]}
prof = {}
prof['score_vs_purity'] = pair(score, lambda c: num(cli.get(c, {}).get('paper_purity')), 'score vs paper_purity')
prof['score_vs_CNcluster'] = pair(score, lambda c: num(cli.get(c, {}).get('paper_CN.cluster')), 'score vs paper_CN.cluster')
prof['score_vs_ADIPOQ'] = pair(score, lambda c: E.get('ADIPOQ', {}).get(c), 'score vs ADIPOQ')
prof['score_vs_PLIN1'] = pair(score, lambda c: E.get('PLIN1', {}).get(c), 'score vs PLIN1')
prof['score_vs_MKI67'] = pair(score, lambda c: E.get('MKI67', {}).get(c), 'score vs MKI67 (proliferation control)')
prof['score_vs_MDM2'] = pair(score, lambda c: E.get('MDM2', {}).get(c), 'score vs MDM2 (amplification control)')
rep['confounder_profile'] = prof
L('')

# --------------------------------------------------------------- Survival related (base for 6F)
L('[6F prerequisite] Univariable Cox of score / RICTOR / CD36 with OS (n=50)')
try:
    from lifelines import CoxPHFitter
    import pandas as pd
    rows = []
    for c, s in score.items():
        r0 = cli.get(c)
        if not r0:
            continue
        t = num(r0.get('OS_time')); e = num(r0.get('OS_status'))
        if t is None or e is None or t <= 0:
            continue
        rows.append({'S': s, 'RICTOR': E.get('RICTOR', {}).get(c), 'CD36': E.get('CD36', {}).get(c),
                     'MTOR': E.get('MTOR', {}).get(c), 'T': t, 'E': int(e)})
    d = pd.DataFrame(rows).dropna()
    L('  n=%d, events=%d' % (len(d), int(d['E'].sum())))
    cph_ = {}
    for v in ['S', 'RICTOR', 'CD36', 'MTOR']:
        cc = CoxPHFitter().fit(d[[v, 'T', 'E']], 'T', 'E')
        s_ = cc.summary.loc[v]
        cph_[v] = {'HR': round(float(s_['exp(coef)']), 4), 'P': round(float(s_['p']), 5),
                   'CI95': [round(float(s_['exp(coef) lower 95%']), 4), round(float(s_['exp(coef) upper 95%']), 4)]}
        L('  %-8s HR=%.4f  95%%CI [%.3f, %.3f]  P=%.4g' % (
            v, cph_[v]['HR'], cph_[v]['CI95'][0], cph_[v]['CI95'][1], cph_[v]['P']))
    rep['cox_univariate'] = cph_
except ImportError:
    L('lifelines is not installed (skip; 6F is done with R survival)')
L('')

json.dump(rep, open(os.path.join(OUT, 's33_a_prime.json'), 'w', encoding='utf-8'),
          ensure_ascii=False, indent=2)
open(os.path.join(OUT, 's33_a_prime.txt'), 'w', encoding='utf-8').write('\n'.join(lines))
print('\n[written] s33_a_prime.json / s33_a_prime.txt')
