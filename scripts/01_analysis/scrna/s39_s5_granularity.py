## Step 5 Granularity diagnosis: four levels of granularity (L1 10 / L2 23 / L3 36 / subtype_code 43)
## Core question: Which level of granularity can strike a balance between "not masking key classes" and "decomposition allows for stable estimation"
import os, json
import numpy as np
import pandas as pd

W = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
OUT = []


def A(s=""):
    print(s, flush=True)
    OUT.append(str(s))


df = pd.read_csv(os.path.join(W, "s39_s5_meta.csv"), encoding="utf-8-sig", low_memory=False)
A("=== Load s39_s5_meta.csv ===")
A("shape = %s   cols = %s" % (df.shape, list(df.columns)))
A("")

PAIR = ["P1", "P4", "P7", "P10", "P14", "P15", "P16"]
WC = ["WDLPS", "DDLPS-WD"]     # WD ingredients
DC = ["DDLPS-DD"]              # DD ingredients

# ---------- [A] Paired sample structure ----------
A("=" * 78)
A("[A] Tissue composition of paired 7 cases (after QC)")
A("=" * 78)
A(pd.crosstab(df.patient, df.tissue).to_string())
A("")

A("-- Cell counts of WD/DD components per patient --")
rows = []
for p in PAIR:
    s = df[df.patient == p]
    nw = int(s.tissue.isin(WC).sum())
    nd = int(s.tissue.isin(DC).sum())
    rows.append({"patient": p, "WD_tissue": "/".join(sorted(set(s.tissue) & set(WC))),
                 "n_WD": nw, "n_DD": nd, "ratio": round(nw / max(nd, 1), 2)})
A(pd.DataFrame(rows).to_string(index=False))
A("")

# ---------- [B] Four-level granularity category list ----------
GRANS = ["L1", "L2", "L3", "subtype_code"]
A("=" * 78)
A("[B] Category number and count distribution at four levels of granularity (full volume of 101,890 cells)")
A("=" * 78)
A("%-14s %8s %10s %10s %10s %10s" % ("granularity", "Number of categories", "minimal class", "p25", "median", "largest class"))
for g in GRANS:
    vc = df[g].value_counts()
    A("%-14s %8d %10d %10.1f %10.1f %10d" % (g, len(vc), vc.min(), vc.quantile(.25), vc.median(), vc.max()))
A("")

A("-- L2 full category count (23 categories) --")
A(df.L2.value_counts().to_string())
A("")

A("-- L1 full category count (10 categories) --")
A(df.L1.value_counts().to_string())
A("")

# ---------- [C] Key class positioning ----------
A("=" * 78)
A("[C] Level-by-level positioning of key categories (fat spectrum)")
A("=" * 78)
for kw in ["Adipo", "adipo", "Normal"]:
    for g in GRANS:
        hit = [c for c in df[g].unique() if kw in str(c)]
        if hit:
            A("[%s] Keyword '%s' hit: %s" % (g, kw, hit))
A("")
A("-- Count of categories containing 'Adipo' in L3 --")
A(df[df.L3.astype(str).str.contains("Adipo", case=False, na=False)].L3.value_counts().to_string())
A("")
A("--The value form of subtype_code (first 12)--")
A(sorted(df.subtype_code.astype(str).unique())[:12])
A("")
A("-- The distribution of cells with L2='Adipo diff' on subtype_code (the value of this column is the code, excluding the gene name) --")
A(df[df.L2 == "Adipo diff"].subtype_code.value_counts().to_string())
A("")

A("-- Hierarchical consistency check: whether the lower level granularity is uniquely included by the upper level --")
for lo, hi in [("L2", "L1"), ("L3", "L2"), ("subtype_code", "L3")]:
    c = pd.crosstab(df[lo], df[hi])
    n_multi = int(((c > 0).sum(axis=1) > 1).sum())
    pur = float((c.values.max(axis=1) / c.values.sum(axis=1)).mean())
    A("%-13s -> %-12s n_%s=%d, number of classes across multiple %s=%d, average merged purity=%.6f"
      % (lo, hi, lo, len(c), hi, n_multi, pur))
A("")

# ---------- [D] Sparse Diagnostics (Core) ----------
A("=" * 78)
A("[D] ★ Sparse diagnosis: cell count matrix of paired samples × categories")
A("=" * 78)
A("Sample set = 7 patients × {WD, DD} = 14 samples")
A("")
A("%-14s %7s %7s %9s %9s %9s %9s %9s %9s" %
  ("granularity", "category", "Number of cells", "Number of spaces", "space rate", "N<5 rate", "N<10 rate", "N<20 rate", "estimable rate"))
summary = {}
for g in GRANS:
    recs = []
    # Class count for each sample
    for p in PAIR:
        s = df[df.patient == p]
        for tag, tl in [("WD", WC), ("DD", DC)]:
            sub = s[s.tissue.isin(tl)]
            vc = sub[g].value_counts()
            vc.name = "%s_%s" % (p, tag)
            recs.append(vc)
    mat = pd.concat(recs, axis=1).fillna(0).astype(int)   # Category × 14
    N = mat.values
    cells = N.size
    zero = int((N == 0).sum())
    lt5 = float((N < 5).mean())
    lt10 = float((N < 10).mean())
    lt20 = float((N < 20).mean())
    ok = float((N >= 10).mean())
    A("%-14s %7d %7d %9d %8.1f%% %8.1f%% %8.1f%% %8.1f%% %8.1f%%" %
      (g, len(mat), cells, zero, 100 * zero / cells, 100 * lt5, 100 * lt10, 100 * lt20, 100 * ok))
    summary[g] = {"n_class": int(len(mat)), "n_cell_slots": int(cells), "n_zero": zero,
                  "rate_zero": round(zero / cells, 4), "rate_lt5": round(lt5, 4),
                  "rate_lt10": round(lt10, 4), "rate_lt20": round(lt20, 4),
                  "rate_est_ok": round(ok, 4)}
A("")
A("Note: 'Estimation rate' = the proportion of grids with N>=10 (the proportion of m_{s,c} that can be stably estimated)")
A("")

# Save the count matrix for use in Step 7
os.makedirs(os.path.join(W, "s5"), exist_ok=True)
for g in GRANS:
    recs = []
    for p in PAIR:
        s = df[df.patient == p]
        for tag, tl in [("WD", WC), ("DD", DC)]:
            sub = s[s.tissue.isin(tl)]
            vc = sub[g].value_counts()
            vc.name = "%s_%s" % (p, tag)
            recs.append(vc)
    mat = pd.concat(recs, axis=1).fillna(0).astype(int)
    mat.index.name = "celltype"
    mat.to_csv(os.path.join(W, "s5", "count_%s.csv" % g), encoding="utf-8-sig")
A("-> count matrices written to _work/s5/count_<granularity>.csv (%d files)" % len(GRANS))
A("")

# ---------- [E] The most fine-grained "tail" problem ----------
A("=" * 78)
A("[E] Finest-grained subtype_code(43) balance between two components")
A("=" * 78)
cnt = []
for p in PAIR:
    s = df[df.patient == p]
    for tag, tl in [("WD", WC), ("DD", DC)]:
        v = s[s.tissue.isin(tl)].subtype_code.value_counts()
        cnt.append(v)
M = pd.concat(cnt, axis=1).fillna(0).astype(int)
present = (M >= 10).sum(axis=1)
A("total subtype_code = %d" % len(M))
A("Distribution of 'number of samples with N>=10' among 14 samples:")
A(present.value_counts().sort_index(ascending=False).to_string())
A("")
A("Number of subtype_codes that only appear in <7 samples (i.e. <half) = %d (%.1f%%)" %
  (int((present < 7).sum()), 100 * (present < 7).mean()))
A("")

A("DONE_S5_GRANULARITY")

rep = os.path.join(W, "s39_s5_report.txt")
with open(rep, "w", encoding="utf-8") as f:
    f.write("\n".join(OUT))
with open(os.path.join(W, "s39_s5_summary.json"), "w", encoding="utf-8") as f:
    json.dump({"pair_patients": PAIR, "granularity": summary}, f, ensure_ascii=False, indent=1)
print("\n[written]", rep)
