#!/usr/bin/env python
# -*- coding: utf-8 -*-
# ==========================================================================
# Purpose : Three-layer assertion over the per-sample tables in results/ for the
#           manuscript that release v1.2.0 accompanies.


#   L1  reported values  - every headline number that is a function of a
#                          per-sample table is recomputed and compared with the
#                          value the manuscript prints (at the printed precision)
#   L2  design / counts  - sample counts, cluster sizes, the 72-mixture design,
#                          zero-fraction counts, identity of shared columns
#   L3  manuscript text  - optional (--manuscript PATH): the manuscript really
#                          prints those numbers
# Usage   : python scripts/09_qc/assert_manuscript_numbers.py
#           python scripts/09_qc/assert_manuscript_numbers.py --manuscript <md>
#           python scripts/09_qc/assert_manuscript_numbers.py --root <dir>
# Exit    : 0 = all checks passed; 1 = at least one failure (printed item by item)
# Requires: results/ (not shipped; written by scripts/01_analysis/deconv/ and
#           scripts/01_analysis/fig_inputs/). Standard library only.
# ==========================================================================
"""Assertions for the numbers printed in the manuscript (v1.2.0).

Uses the per-sample tables in results/ as the only source. The v1.1.0 assertions
targeted the paired Delta of the 2026-11 manuscript (-0.587 / P=0.078125 / AUC
0.249); those numbers are no longer reported and were retired with
  scripts/07_bulk_validation/. This version was rewritten for the current paper:
  L1  every number that can be recomputed from the per-sample tables (correlation,
      group means, SD, slope, RMSE, Spearman rho, zero-value proportions) is
      recomputed here and compared with the printed value;
  L2  design counts and cross-table consistency: n, partition counts, the
      72-mixture design (4 patients x 6 proportions x 3 replicates), 31/53 and
      22/53, and identical values of the same column across tables;
  L3  optional (--manuscript PATH): the text really prints those numbers.
Model-based quantities (partial correlation, Cox HR, C-index increment) are not
refitted here: fig4/fig4.R asserts partial correlation, s513 prints Cox."""
import argparse
import csv
import math
import os
import sys

# --------------------------------------------------------------------------- #
# small statistics library (standard library only)
# --------------------------------------------------------------------------- #
def mean(x):
    return sum(x) / float(len(x))


def sd(x):
    m = mean(x)
    return math.sqrt(sum((a - m) ** 2 for a in x) / (len(x) - 1))


def pearson(x, y):
    n = len(x)
    mx, my = mean(x), mean(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    if sxx == 0 or syy == 0:
        return float("nan")
    return sxy / math.sqrt(sxx * syy)


def _avg_rank(v):
    """R's rank(ties.method = 'average')."""
    n = len(v)
    order = sorted(range(n), key=lambda i: v[i])
    r = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and v[order[j + 1]] == v[order[i]]:
            j += 1
        avg = (i + 1 + j + 1) / 2.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r


def spearman(x, y):
    return pearson(_avg_rank(x), _avg_rank(y))


def ols_slope(x, y):
    mx, my = mean(x), mean(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    return sxy / sxx


def rmse(est, true):
    return math.sqrt(mean([(a - b) ** 2 for a, b in zip(est, true)]))


def _betacf(a, b, x):
    maxit, eps, fpmin = 200, 3.0e-14, 1.0e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, maxit + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < eps:
            break
    return h


def _betai(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                  + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def p_pearson(r, n):
    """Two-sided P of a Pearson correlation (t distribution, n-2 df) = R's cor.test."""
    if r != r or abs(r) >= 1.0:
        return 0.0
    df = n - 2
    t = abs(r) * math.sqrt(df / (1.0 - r * r))
    return _betai(0.5 * df, 0.5, df / (df + t * t))


# --------------------------------------------------------------------------- #
# readers
# --------------------------------------------------------------------------- #
def read_csv(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def col(rows, key):
    out = []
    for r in rows:
        v = (r.get(key) or "").strip()
        if v == "" or v.upper() in ("NA", "NAN"):
            out.append(None)
        else:
            out.append(float(v))
    return out


def nn(x):
    return [v for v in x if v is not None]


def pair(rows, a, b):
    x, y = [], []
    for r in rows:
        va, vb = (r.get(a) or "").strip(), (r.get(b) or "").strip()
        if va in ("", "NA", "NaN") or vb in ("", "NA", "NaN"):
            continue
        x.append(float(va))
        y.append(float(vb))
    return x, y


# --------------------------------------------------------------------------- #
# reporting
# --------------------------------------------------------------------------- #
class Sheet(object):
    def __init__(self):
        self.stat = {"L1": [0, 0], "L2": [0, 0], "L3": [0, 0]}
        self.fails = []

    def record(self, layer, ok, label, detail):
        self.stat[layer][0] += 1
        if not ok:
            self.stat[layer][1] += 1
            self.fails.append((layer, label, detail))
        print("  %s  %-56s %s" % ("ok  " if ok else "FAIL", label, detail))

    def near(self, layer, label, got, want, tol, printed=""):
        ok = got is not None and got == got and abs(got - want) <= tol
        s = "got %+.4f  want %+.4f (tol %g)" % (got if got == got else float("nan"), want, tol)
        if printed:
            s += "  [text: %s]" % printed
        self.record(layer, ok, label, s)

    def true(self, layer, label, cond, detail=""):
        self.record(layer, bool(cond), label, detail)

    def between(self, layer, label, got, lo, hi, printed=""):
        ok = got is not None and lo <= got <= hi
        s = "got %+.4f  want in [%+.3f, %+.3f]" % (got if got is not None else float("nan"), lo, hi)
        if printed:
            s += "  [text: %s]" % printed
        self.record(layer, ok, label, s)


def banner(txt):
    print("\n" + txt)


def main():
    ap = argparse.ArgumentParser(description="manuscript number assertions (v1.2.0)")
    ap.add_argument("--root", default=None, help="project root holding results/")
    ap.add_argument("--manuscript", default=None, help="manuscript markdown for L3 (optional)")
    a = ap.parse_args()

    root = a.root or os.path.abspath(
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    res = os.path.join(root, "results")
    sh = Sheet()

    print("=" * 78)
    print("assert_manuscript_numbers.py -- v1.2.0")
    print("root: %s" % root)
    print("=" * 78)

    need = ["music5_gse221492.csv", "gate_tcga.csv", "fig3_panel_scores.csv",
            "fig4_12q_dosage.csv", "music5_qc_adj.csv", "lopo_compare.csv",
            "methods_comparison.csv", "loo_bias.csv",
            "benchmark_music.csv", "benchmark_nnls.csv", "benchmark_bayes.csv",
            "benchmark_cibersort_detail.csv"]
    miss = [f for f in need if not os.path.exists(os.path.join(res, f))]
    if miss:
        print("\nresults/ is not complete under %s; missing:" % res)
        for f in miss:
            print("    results/%s" % f)
        print("\nresults/ is not tracked in this repository (code-only release).")
        print("Rebuild it with the chain in scripts/01_analysis/deconv/README.md,")
        print("then run this script again.")
        return 1

    m5 = read_csv(os.path.join(res, "music5_gse221492.csv"))
    tg = read_csv(os.path.join(res, "gate_tcga.csv"))
    f3 = read_csv(os.path.join(res, "fig3_panel_scores.csv"))
    dq = read_csv(os.path.join(res, "fig4_12q_dosage.csv"))
    qa = read_csv(os.path.join(res, "music5_qc_adj.csv"))
    lc = read_csv(os.path.join(res, "lopo_compare.csv"))
    mc = read_csv(os.path.join(res, "methods_comparison.csv"))
    lo = read_csv(os.path.join(res, "loo_bias.csv"))
    bm = read_csv(os.path.join(res, "benchmark_music.csv"))
    bn = read_csv(os.path.join(res, "benchmark_nnls.csv"))
    bb = read_csv(os.path.join(res, "benchmark_bayes.csv"))
    bc = read_csv(os.path.join(res, "benchmark_cibersort_detail.csv"))

    # ===================================================================== #
    banner("L1  reported values (recomputed from the per-sample tables)")
    # ===================================================================== #
    # ---- mixed series, n = 53 (Fig 1B, 1C; Results 3.2) --------------------
    s53 = col(m5, "score")
    a53 = col(m5, "Adipocyte")
    comp53 = [r["comp"] for r in m5]
    n53 = len(m5)
    r_all = pearson(s53, a53)
    sh.near("L1", "r(score, adipocyte), n = 53", r_all, 0.532, 0.002, "r = 0.532; abstract r = 0.53")
    sh.near("L1", "R2 of the same fit", r_all ** 2, 0.283, 0.002, "R2 = 0.283")
    p_all = p_pearson(r_all, n53)
    sh.true("L1", "P of the same fit (4.2 x 10^-5)", abs(p_all - 4.2e-5) < 1.5e-5,
            "got %.2e  [text: 4.2 x 10^-5]" % p_all)

    nz = [r for r in m5 if float(r["Adipocyte"]) > 0]
    sh.near("L1", "r(score, adipocyte) in the non-zero subset (n = 22)",
            pearson(col(nz, "score"), col(nz, "Adipocyte")), 0.009, 0.002, "r = 0.009")
    nz3 = [r for r in f3 if float(r["Adipocyte"]) > 0]
    sh.near("L1", "r(score, 9-gene panel) in the non-zero subset (n = 22)",
            pearson(col(nz3, "score"), col(nz3, "panel_full")), 0.283, 0.002, "r = 0.283")

    dd = [float(r["score"]) for r in m5 if r["comp"] == "DD"]
    wd = [float(r["score"]) for r in m5 if r["comp"] == "WD"]
    sh.near("L1", "mean score, DD (n = 17)", mean(dd), -0.305, 0.001, "means -0.305 and +0.164")
    sh.near("L1", "mean score, WD (n = 17)", mean(wd), 0.164, 0.001, "means -0.305 and +0.164")
    sh.near("L1", "mean score, DD - WD", mean(dd) - mean(wd), -0.469, 0.002,
            "0.469 lower; abstract 0.47")
    sh.near("L1", "SD score, DD", sd(dd), 0.502, 0.001, "SD 0.502 versus 0.648")
    sh.near("L1", "SD score, WD", sd(wd), 0.648, 0.001, "SD 0.502 versus 0.648")
    sh.near("L1", "SD score, mixed series (n = 53)", sd(s53), 0.565, 0.001, "SD 0.549 versus 0.565")

    # ---- within-compartment panels (Fig 3A, 3B; Results 3.3) --------------
    def sub(rows, comp):
        return [r for r in rows if r["comp"] == comp]

    for comp, vals, ps in (("WD", (0.591, 0.576, 0.589), (0.013, 0.016, 0.013)),
                           ("DD", (0.138, 0.172, 0.079), None),
                           ("fat", (0.984, 0.972, 0.985), None)):
        rows = sub(f3, comp)
        for key, want, pw in zip(("panel_full", "panel_core", "panel_string"), vals,
                                 ps or (None, None, None)):
            x, y = col(rows, "score"), col(rows, key)
            r = pearson(x, y)
            if comp == "WD":
                sh.near("L1", "r(score, %s), WD (n = 17)" % key, r, want, 0.002)
                sh.near("L1", "P of the same, WD", p_pearson(r, len(rows)), pw, 0.002)
            elif comp == "DD":
                sh.near("L1", "r(score, %s), DD (n = 17)" % key, r, want, 0.002)
            else:
                sh.between("L1", "r(score, %s), peritumoral fat (n = 5)" % key, r, 0.97, 0.99)

    adi = [float(r["ADIPOQ"]) for r in f3]
    sh.true("L1", "ADIPOQ > 1 CPM in 42 of 53 samples",
            sum(1 for v in adi if v > 1.0) == 42,
            "got %d of %d" % (sum(1 for v in adi if v > 1.0), len(adi)))

    # ---- depth adjustment and leave-one-patient-out (Fig 3E; Results 3.3) --
    sh.near("L1", "R2 after regressing out depth (score_adj ~ adipocyte)",
            pearson(col(qa, "score_adj"), col(qa, "Adipocyte")) ** 2, 0.207, 0.002,
            "R2 from 0.283 to 0.207")
    sh.near("L1", "r(adipocyte, full) vs r(adipocyte, LOPO)",
            pearson(col(lc, "Adip_full"), col(lc, "Adip_LOPO")), 0.998, 0.001, "r = 0.998")
    sh.near("L1", "r(score, adipocyte) with LOPO fractions",
            pearson(col(lc, "score"), col(lc, "Adip_LOPO")), 0.548, 0.002, "0.548 rather than 0.532")
    sh.near("L1", "whole-cohort r(score, 9-gene panel)",
            pearson(col(f3, "score"), col(f3, "panel_full")), 0.618, 0.002, "panel value of 0.618")

    # ---- TCGA-SARC, n = 50 (Fig 1D, Fig 4; Results 3.2, 3.4) --------------
    sc50 = col(tg, "score")
    sh.near("L1", "SD score, TCGA-SARC", sd(sc50), 0.549, 0.001, "SD 0.549 versus 0.565")
    r_cn = pearson(sc50, col(tg, "cn"))
    sh.near("L1", "r(score, copy-number cluster), n = 50", r_cn, 0.535, 0.002,
            "r = 0.535; abstract r = 0.54")
    sh.true("L1", "P of the same (6.2 x 10^-5)", abs(p_pearson(r_cn, 50) - 6.2e-5) < 2.0e-5,
            "got %.2e  [text: 6.2 x 10^-5]" % p_pearson(r_cn, 50))
    r_ad = pearson(sc50, col(tg, "ADIPOQ"))
    sh.near("L1", "r(score, ADIPOQ), n = 50", r_ad, -0.010, 0.001,
            "r = -0.010; abstract r = -0.01")
    sh.true("L1", "P of the same (0.95)", abs(p_pearson(r_ad, 50) - 0.95) < 0.02,
            "got %.3f  [text: P = 0.95]" % p_pearson(r_ad, 50))

    dx = [r for r in tg if r["sample"][5:7] == "DX"]
    r_dx = pearson(col(dx, "score"), col(dx, "cn"))
    sh.true("L1", "single-centre subset n = 40", len(dx) == 40, "got %d" % len(dx))
    sh.near("L1", "r(score, cluster) in the single-centre subset", r_dx, 0.553, 0.002,
            "0.553 (P = 2.1 x 10^-4)")
    sh.true("L1", "P of the single-centre subset (2.1 x 10^-4)",
            abs(p_pearson(r_dx, len(dx)) - 2.1e-4) < 0.8e-4,
            "got %.2e  [text: 2.1 x 10^-4]" % p_pearson(r_dx, len(dx)))

    # ---- 12q13-15 dosage (Fig 4B, 4D; Results 3.4) -------------------------
    r_dq = pearson(col(dq, "score"), col(dq, "cn_12q"))
    sh.near("L1", "r(score, 12q13-15 dosage), n = 50", r_dq, -0.090, 0.002,
            "r = -0.090; abstract r = -0.09")
    sh.true("L1", "P of the same (0.534)", abs(p_pearson(r_dq, 50) - 0.534) < 0.01,
            "got %.3f  [text: P = 0.534]" % p_pearson(r_dq, 50))
    loC = [r for r in dq if r["cn_12q"] not in ("", "NA") and 8.0 <= float(r["cn_12q"]) <= 23.0]
    sh.true("L1", "tumours below the ceiling (8-23) n = 22", len(loC) == 22, "got %d" % len(loC))
    sh.near("L1", "r(score, dosage) below the ceiling", pearson(col(loC, "score"), col(loC, "cn_12q")),
            -0.061, 0.002, "r = -0.061")
    ceil_ind = [1.0 if float(r["cn_12q"]) == 25.0 else 0.0 for r in dq]
    sh.near("L1", "r(score, at-ceiling indicator)", pearson(ceil_ind, col(dq, "score")),
            -0.084, 0.002, "r = -0.084")
    for k, want in (("2", 0.036), ("3", -0.178), ("6", 0.880)):
        rows = [r for r in dq if r["cn"] == k]
        sh.near("L1", "r(score, dosage) inside cluster %s (n = %d)" % (k, len(rows)),
                pearson(col(rows, "score"), col(rows, "cn_12q")), want, 0.004,
                "inside-cluster correlations")

    # ---- 72-mixture benchmark (Fig 6A, 6C; Results 3.5) --------------------
    def bench(rows, key):
        t = col(rows, "true")
        e = col(rows, key)
        return t, e

    bspec = [("MuSiC", bm, "music", 0.72, 0.187, -0.003),
             ("NNLS", bn, "nnls", 0.76, 0.261, None),
             ("CIBERSORT", bc, "A", 0.44, 0.217, -0.093),
             ("BayesPrism", bb, "bayes", 0.54, 0.261, -0.151)]
    for name, rows, key, sl, rm, bi in bspec:
        t, e = bench(rows, key)
        sh.near("L1", "%-11s slope (n = 72)" % name, ols_slope(t, e), sl, 0.006, "slopes 0.72, 0.76, 0.44 and 0.54")
        sh.near("L1", "%-11s RMSE" % name, rmse(e, t), rm, 0.002, "RMSE 0.187-0.261")
        if bi is not None:
            sh.near("L1", "%-11s bias" % name, mean([a - b for a, b in zip(e, t)]), bi, 0.002)

    tm, em = bench(bm, "music")
    f05 = [a - b for a, b, tt in zip(em, tm, tm) if abs(tt - 0.05) < 1e-9]
    f80 = [a - b for a, b, tt in zip(em, tm, tm) if abs(tt - 0.80) < 1e-9]
    sh.near("L1", "MuSiC error at true 0.05", mean(f05), 0.056, 0.002, "+0.056")
    sh.near("L1", "MuSiC error at true 0.80", mean(f80), -0.152, 0.002, "-0.152")
    sh.near("L1", "mean true fraction of the 6-point design", mean(tm), 0.358, 0.002,
            "a true 0.358")
    p12 = [r for r in bb if r["patient"] == "P12"]
    sh.near("L1", "P12 mean BayesPrism estimate (all mixtures)", mean(col(p12, "bayes")), 0.03, 0.006,
            "P12 estimated at 0.03")
    p12b = [float(r["bayes"]) - float(r["true"]) for r in p12]
    sh.between("L1", "BayesPrism bias on P12", mean(p12b), -0.33, -0.31, "P12 underestimated under every estimator")
    sh.near("L1", "CIBERSORT mean within-mixture fit r", mean(col(bc, "r")), 0.905, 0.002,
            "fitted each mixture best (r = 0.905)")

    # P12 offset under each estimator (0.07-0.33)
    p12_off = []
    for name, rows, key in (("MuSiC", bm, "music"), ("NNLS", bn, "nnls"),
                            ("CIBERSORT", bc, "A"), ("BayesPrism", bb, "bayes")):
        rr = [r for r in rows if r["patient"] == "P12"]
        v = mean([float(r[key]) - float(r["true"]) for r in rr])
        p12_off.append((name, v))
    mn = min(abs(v) for _, v in p12_off)
    mx = max(abs(v) for _, v in p12_off)
    sh.between("L1", "P12 offset across the four estimators (|bias|)", mn, 0.069, 0.071,
               "0.07-0.33; NNLS 0.070")
    sh.between("L1", "P12 offset across the four estimators (largest |bias|)", mx, 0.324, 0.326,
               "0.07-0.33; BayesPrism 0.325")

    # ---- leave-one-patient-out, 17 patients (Fig 6C; Results 3.5) ----------
    lt, le = col(lo, "true"), col(lo, "est")
    sh.near("L1", "LOO slope, no patient held out", ols_slope(lt, le), 0.92, 0.005, "slope improved to 0.92")
    sh.near("L1", "LOO RMSE", rmse(le, lt), 0.153, 0.002, "RMSE 0.153")
    per = {}
    for r in lo:
        per.setdefault(r["patient"], []).append(r)
    pats = sorted(per)
    off = [mean([float(r["est"]) - float(r["true"]) for r in per[p]]) for p in pats]
    mkr = [float(per[p][0]["marker"]) for p in pats]
    dst = [float(per[p][0]["dist"]) for p in pats]
    sh.near("L1", "Spearman rho(patient offset, marker intensity), n = 17",
            spearman(off, mkr), 0.632, 0.003, "Spearman rho = 0.632")
    sh.near("L1", "Spearman rho(patient offset, profile distance), n = 17",
            spearman(off, dst), -0.145, 0.003, "rho = -0.145")

    # ---- estimator agreement (Fig 6D, 6B; Results 3.5, 3.6) ---------------
    M = {}
    ks = ["music", "cibersortx", "bayes"]
    for i in range(3):
        for j in range(i + 1, 3):
            M[(ks[i], ks[j])] = spearman(col(mc, ks[i]), col(mc, ks[j]))
    off_block = list(M.values())
    sh.between("L1", "min pairwise rho among the three fractions", min(off_block), 0.825, 0.912,
               "rho = 0.83-0.91")
    sh.between("L1", "max pairwise rho among the three fractions", max(off_block), 0.825, 0.912,
               "rho = 0.83-0.91")
    ws = [spearman(col(mc, k), col(mc, "score")) for k in ks]
    sh.between("L1", "min rho(score, fraction)", min(ws), 0.595, 0.675, "rho = 0.60-0.67")
    sh.between("L1", "max rho(score, fraction)", max(ws), 0.595, 0.675, "rho = 0.60-0.67")
    adi_m = col(mc, "ADIPOQ")
    for k, name, want in (("music", "MuSiC", 0.782), ("cibersortx", "CIBERSORT", 0.877),
                          ("bayes", "BayesPrism", 0.894)):
        sh.near("L1", "rho(%s fraction, ADIPOQ), n = 53" % name,
                spearman(col(mc, k), adi_m), want, 0.003)
    zeros = {k: sum(1 for r in mc if float(r[k]) == 0.0) for k in ks}
    sh.true("L1", "zero fractions of 53: MuSiC 31, CIBERSORT 13, BayesPrism 0",
            (zeros["music"], zeros["cibersortx"], zeros["bayes"]) == (31, 13, 0),
            "got %d, %d, %d" % (zeros["music"], zeros["cibersortx"], zeros["bayes"]))

    # ===================================================================== #
    banner("L2  design counts and table agreement")
    # ===================================================================== #
    sh.true("L2", "mixed series n = 53", n53 == 53, "got %d" % n53)
    cnt = {}
    for c in comp53:
        cnt[c] = cnt.get(c, 0) + 1
    want_cnt = {"DD": 17, "WD": 17, "WDLPS": 6, "lipoma": 5, "fat": 5, "sWD": 2, "Hibernoma": 1}
    sh.true("L2", "compartments: DD 17, WD 17, WDLPS 6, lipoma 5, fat 5, sWD 2, Hibernoma 1",
            cnt == want_cnt, str(cnt))
    sh.true("L2", "adipocyte fraction exactly zero in 31 of 53", sum(1 for v in a53 if v == 0.0) == 31,
            "got %d" % sum(1 for v in a53 if v == 0.0))
    sh.true("L2", "non-zero adipocyte fraction in 22 of 53", len(nz) == 22, "got %d" % len(nz))
    sh.true("L2", "fig3_panel_scores n = 53 and 31 zero flags",
            len(f3) == 53 and sum(1 for r in f3 if r["zero_adip"] == "1") == 31,
            "n=%d zero=%d" % (len(f3), sum(1 for r in f3 if r["zero_adip"] == "1")))

    sh.true("L2", "TCGA-SARC n = 50", len(tg) == 50, "got %d" % len(tg))
    sh.true("L2", "deaths = 23", int(sum(col(tg, "OS"))) == 23, "got %d" % int(sum(col(tg, "OS"))))
    sh.true("L2", "cluster sizes 2/3/6 = 22/24/4",
            {k: sum(1 for r in tg if r["cn"] == k) for k in ("2", "3", "6")} == {"2": 22, "3": 24, "6": 4},
            str({k: sum(1 for r in tg if r["cn"] == k) for k in ("2", "3", "6")}))
    sh.true("L2", "purity present for 44 of 50",
            sum(1 for r in tg if r["purity"] not in ("", "NA")) == 44,
            "got %d" % sum(1 for r in tg if r["purity"] not in ("", "NA")))
    sh.true("L2", "MuSiC adipocyte fraction zero in all 50 TCGA samples",
            max(col(tg, "Adipocyte")) == 0.0, "max = %s" % max(col(tg, "Adipocyte")))
    sh.true("L2", "ADIPOQ undetected in 31 of 50",
            sum(1 for v in col(tg, "ADIPOQ") if v == 0.0) == 31,
            "got %d" % sum(1 for v in col(tg, "ADIPOQ") if v == 0.0))

    dv = nn(col(dq, "cn_12q"))
    sh.true("L2", "12q13-15 dosage: 50 values, 8 distinct, range 8-25, 28 at the ceiling",
            len(dq) == 50 and len(set(dv)) == 8 and min(dv) == 8.0 and max(dv) == 25.0
            and sum(1 for v in dv if v == 25.0) == 28,
            "n=%d distinct=%d range %g-%g ceiling=%d" % (len(dv), len(set(dv)), min(dv), max(dv),
                                                        sum(1 for v in dv if v == 25.0)))
    sh.true("L2", "gate_tcga and fig4_12q_dosage cover the same 50 barcodes",
            set(r["sample"] for r in tg) == set(r["barcode"] for r in dq),
            "%d vs %d" % (len(set(r["sample"] for r in tg)), len(set(r["barcode"] for r in dq))))

    # benchmark design x4
    for name, rows, key in (("MuSiC", bm, "music"), ("NNLS", bn, "nnls"),
                            ("BayesPrism", bb, "bayes"), ("CIBERSORT", bc, "A")):
        pts = sorted(set(r["patient"] for r in rows))
        frs = sorted(set(float(r["true"]) for r in rows))
        sh.true("L2", "%s benchmark: 72 mixtures = 4 patients x 6 fractions x 3 replicates" % name,
                len(rows) == 72 and len(pts) == 4 and len(frs) == 6
                and all(sum(1 for r in rows if r["patient"] == p and abs(float(r["true"]) - f) < 1e-9) == 3
                        for p in pts for f in frs),
                "n=%d patients=%d fractions=%d" % (len(rows), len(pts), len(frs)))
    sam = lambda rows: set(r["sample"] for r in rows)
    sh.true("L2", "the four benchmark tables share one sample set",
            sam(bm) == sam(bn) == sam(bb) == sam(bc), "%d ids" % len(sam(bm)))
    sh.true("L2", "benchmark true fractions are 0.05, 0.10, 0.20, 0.40, 0.60, 0.80",
            sorted(set(float(r["true"]) for r in bm)) == [0.05, 0.10, 0.20, 0.40, 0.60, 0.80],
            str(sorted(set(float(r["true"]) for r in bm))))

    sh.true("L2", "LOO table: 102 rows = 17 patients x 6 fractions",
            len(lo) == 102 and len(pats) == 17
            and all(len(per[p]) == 6 for p in pats), "n=%d patients=%d" % (len(lo), len(pats)))
    sh.true("L2", "methods_comparison n = 53, same samples as music5",
            len(mc) == 53 and set(r["sample"] for r in mc) == set(r["sample"] for r in m5),
            "n=%d" % len(mc))

    def same_col(ra, ka, rb, kb, label):
        da = dict((r.get("sample") or r.get("barcode"), r[ka]) for r in ra)
        db = dict((r.get("sample") or r.get("barcode"), r[kb]) for r in rb)
        common = set(da) & set(db)
        ok = len(common) == len(da) == len(db) and all(abs(float(da[k]) - float(db[k])) < 1e-9 for k in common)
        sh.true("L2", label, ok, "%d samples compared" % len(common))

    same_col(m5, "score", qa, "score", "score identical: music5_gse221492 == music5_qc_adj")
    same_col(m5, "score", f3, "score", "score identical: music5_gse221492 == fig3_panel_scores")
    same_col(m5, "score", mc, "score", "score identical: music5_gse221492 == methods_comparison")
    same_col(m5, "score", lc, "score", "score identical: music5_gse221492 == lopo_compare")
    same_col(m5, "Adipocyte", qa, "Adipocyte", "adipocyte fraction identical: music5 == qc_adj")
    same_col(m5, "Adipocyte", lc, "Adip_full", "adipocyte fraction identical: music5 == lopo_compare(Adip_full)")
    same_col(m5, "Adipocyte", f3, "Adipocyte", "adipocyte fraction identical: music5 == fig3_panel_scores")

    # ===================================================================== #
    if a.manuscript:
        banner("L3  manuscript text (%s)" % a.manuscript)
        try:
            with open(a.manuscript, encoding="utf-8") as f:
                txt = f.read()
        except OSError as e:
            print("  FAIL  cannot read manuscript: %s" % e)
            sh.fails.append(("L3", "manuscript unreadable", str(e)))
        else:
            norm = (txt.replace("\u2212", "-").replace("\u2013", "-").replace("\u2014", "-")
                    .replace("\u00d7", "x").replace("\u207b", "-")
                    .replace("\u03c1", "rho").replace("\u0394", "d")
                    .replace("\u00b2", "2"))
            norm = " ".join(norm.split())
            phrases = [
                "r = 0.532", "R2 = 0.283", "r = 0.535", "r = -0.010", "r = -0.090",
                "0.469 lower", "0.47 lower", "means -0.305 and +0.164",
                "slopes 0.72, 0.76, 0.44 and 0.54", "0.07-0.33",
                "rho = 0.632", "rho = -0.145", "0.83-0.91", "0.60-0.67",
                "r = 0.905", "rho = 0.894", "dC = +0.073", "+0.013",
                "31 of 53", "31, 13 and 0 of 53", "r = 0.009", "r = 0.283",
                "was 0.553", "0.998", "at 0.548", "0.618",
                "r = 0.591, 0.576 and 0.589", "-0.151",
            ]
            for ph in phrases:
                sh.true("L3", "manuscript prints: %r" % ph, ph in norm, "")
    else:
        print("\nL3  manuscript text: skipped (no --manuscript PATH given)")

    print("\n" + "-" * 78)
    tot_ok = tot = 0
    for k in ("L1", "L2", "L3"):
        n, bad = sh.stat[k]
        if n == 0 and k == "L3":
            print("  %s: skipped" % k)
            continue
        print("  %s: %3d passed, %3d failed" % (k, n - bad, bad))
        tot += n
        tot_ok += n - bad
    print("-" * 78)
    if sh.fails:
        print("FAILED CHECKS")
        for layer, label, detail in sh.fails:
            print("  [%s] %s  %s" % (layer, label, detail))
        print("RESULT: FAIL - %d of %d checks failed" % (len(sh.fails), tot))
        return 1
    print("RESULT: PASS - %d checks, 0 failed" % tot)
    return 0


if __name__ == "__main__":
    sys.exit(main())
