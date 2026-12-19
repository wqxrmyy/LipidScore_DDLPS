## Step 5 Supplement: Key class-by-sample cell number + lineage bucket mapping (required for rows E/F in Fig5)
import os, json
import numpy as np
import pandas as pd

W = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
OUT = []
def A(s=""):
    print(s, flush=True); OUT.append(str(s))

df = pd.read_csv(os.path.join(W, "s39_s5_meta.csv"), encoding="utf-8-sig", low_memory=False)
PAIR = ["P1", "P4", "P7", "P10", "P14", "P15", "P16"]
WC, DC = ["WDLPS", "DDLPS-WD"], ["DDLPS-DD"]

samples = []
for p in PAIR:
    for tag, tl in [("WD", WC), ("DD", DC)]:
        s = df[(df.patient == p) & (df.tissue.isin(tl))]
        samples.append((p, tag, s))
labels = ["%s_%s" % (p, t) for p, t, _ in samples]
FMT9 = "%-22s" + "".join(["%9s"] * len(labels))
FMT8 = "%-18s" + "".join(["%9s"] * len(labels))
FMTI = "%-22s" + "".join(["%9d"] * len(labels))

# ---------- [F] Sample-by-sample cell number of key fat types ----------
A("=" * 78)
A("[F] ★ Score bearing class (adipose lineage) cell number in 14 paired samples")
A("=" * 78)
A(FMT9 % ("cell type", *labels))
for ct in ["Adipo diff", "Normal adipocytes"]:
    row = [int((s.L2 == ct).sum()) for _, _, s in samples]
    A(FMTI % (ct, *row))
A("")
A("-- Total cell number of each sample --")
A(FMTI % ("n_cells", *[len(s) for _, _, s in samples]))
A("")

# ---------- [G] L3's Adipo diff three subclasses sample by sample ----------
A("=" * 78)
A("[G] L3 splits Adipo diff into 3 subcategories. Sample-by-sample cell number (why L3 cannot decide the granularity)")
A("=" * 78)
A(FMT8 % ("L3 subclass", *labels))
for ct in ["Adipo diff_1", "Adipo diff_2", "Adipo diff_3"]:
    row = [int((s.L3 == ct).sum()) for _, _, s in samples]
    A(FMT8 % (ct, *row))
A("")
A("→ If L3 is used, the state term Δm needs to be estimated separately for the three subcategories; Adipo diff_3 (only 154 cells in the entire library) has N<10 in most samples.")
A("Its m_{s,c} variance is extremely large → the decomposition results are dominated by small sample classes.")
A("")

# ---------- [H] Lineage bucket mapping (L2 -> 4 buckets) ----------
A("=" * 78)
A("[H] ★ L2 (23 classes) -> lineage-bucket map (to be frozen; used for the Fig5 E/F rows and the decomposition)")
A("=" * 78)
BUCKETS = {
    "Adipose":  ["Adipo diff", "Normal adipocytes"],
    "Tumor":    ["Invasion", "ECM remodeling", "Stemness", "Hypoxia", "Angiogenesis", "Cycling cells"],
    "Immune":   ["Monocytes", "T cells", "NK cells", "B cells", "Plasmocytes", "NKT cells",
                 "DC", "Macrophages", "MDSC", "TAN", "Mast cells"],
    "Stroma":   ["Endothelial cells", "Pericytes", "Mesothelial cells", "RBC"],
}
allL2 = set(df.L2.unique())
mapped = [c for v in BUCKETS.values() for c in v]
A("L2 total number of classes = %d; mapped = %d; unmapped = %s" % (len(allL2), len(mapped), sorted(allL2 - set(mapped))))
A("Duplicate mapping = %s" % sorted([c for c in mapped if mapped.count(c) > 1]))
A("")
df["_bucket"] = df.L2.map({c: b for b, v in BUCKETS.items() for c in v})
# Re-slice (samples are sliced before adding _bucket and do not include this column)
samples2 = []
for p in PAIR:
    for tag, tl in [("WD", WC), ("DD", DC)]:
        samples2.append((p, tag, df[(df.patient == p) & (df.tissue.isin(tl))]))
A("%-10s %10s %8s   %s" % ("bucket", "Number of cells", "Proportion", "member class"))
for b, v in BUCKETS.items():
    n = int((df._bucket == b).sum())
    A("%-10s %10d %7.2f%%   %s" % (b, n, 100 * n / len(df), ", ".join(v)))
A("")
A("-- The proportion of each bucket in the two components (7 pairs, average) --")
A("%-10s %10s %10s %10s" % ("bucket", "WD average", "DD average", "Difference(DD-WD)"))
for b in BUCKETS:
    ws, ds = [], []
    for p in PAIR:
        sw = df[(df.patient == p) & (df.tissue.isin(WC))]
        sd = df[(df.patient == p) & (df.tissue.isin(DC))]
        ws.append((sw._bucket == b).mean()); ds.append((sd._bucket == b).mean())
    A("%-10s %9.2f%% %9.2f%% %+9.2f%%" % (b, 100*np.mean(ws), 100*np.mean(ds), 100*(np.mean(ds)-np.mean(ws))))
A("")

# Bucket-level sparsity diagnostics
A("-- Bucket-level sparse diagnostics (14 samples × 4 buckets) --")
mat = pd.DataFrame({l: [int((s._bucket == b).sum()) for b in BUCKETS]
                    for l, (_, _, s) in zip(labels, samples2)},
                   index=list(BUCKETS))
A(mat.to_string())
A("empty cells = %d / %d" % (int((mat.values == 0).sum()), mat.size))
A("")

# ---------- [I] Decomposition category set prediction ----------
A("=" * 78)
A("[I] Decomposition feasibility prediction (L2 granularity, number of estimable samples per category)")
A("=" * 78)
rows = []
for ct in df.L2.value_counts().index:
    n_ok = sum(1 for _, _, s in samples if (s.L2 == ct).sum() >= 10)
    n_tot = sum(int((s.L2 == ct).sum()) for _, _, s in samples)
    rows.append({"L2": ct, "n_ok_samples(N>=10)": n_ok, "n_in_pairs": n_tot})
r = pd.DataFrame(rows).sort_values("n_ok_samples(N>=10)", ascending=False)
A(r.to_string(index=False))
A("")
A("→ Strict threshold for “both components estimable” = N>=10 for each patient on both sides of WD and DD.")
strict = []
for ct in df.L2.value_counts().index:
    ok = all((s.L2 == ct).sum() >= 10 for _, _, s in samples)
    strict.append((ct, ok))
n_ok = sum(1 for _, o in strict if o)
A("L2 classes fully estimable (all 14/14 samples N>=10) = %d / 23" % n_ok)
A("Evaluable class: %s" % ", ".join([c for c, o in strict if o]))
A("Not evaluable: %s" % ", ".join([c for c, o in strict if not o]))
A("")

A("DONE_S5_KEYCLASS")
rep = os.path.join(W, "s39_s5_keyclass.txt")
with open(rep, "w", encoding="utf-8") as f:
    f.write("\n".join(OUT))
with open(os.path.join(W, "s5", "bucket_map.json"), "w", encoding="utf-8") as f:
    json.dump(BUCKETS, f, ensure_ascii=False, indent=1)
print("[written]", rep)
