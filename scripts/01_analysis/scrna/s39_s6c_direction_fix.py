# =============================================================================
# DDLPS reconstruction · Single cell #39 Step 6c: §7 Descriptive direction interpretation (label typo correction and recalculation)
#  ---------------------------------------------------------------------------
# Background: s39_s6_score.R Original §7 wrote the tissue label of paired WD as "WDLPS" (clerical error),
# The real label is "DDLPS-WD" → All WD side cannot be obtained → §7 Outputs all NA.
# This bug only affects §7 and does not affect the scoring and pseudobulk products (uniform sample aggregation) of §2–§6.
# Correction: Convention alignment Step 3/Step 4 - Paired WD = DDLPS-WD (highly differentiated component within the tumor),
# DD = DDLPS-DD. WDLPS is an independent pure well-differentiated case and cannot be matched.
# Input: _work/s6/{pseudobulk_sample,pseudobulk_sample_x_L2,pseudobulk_sample_x_bucket}.csv
# Output: s39_s6c_direction.txt/s6/pair_wide_{sample,L2,bucket}.csv
# ★ This paper is all descriptive interpretation, and the judgment belongs to Kitagawa decomposition in Step 7.
# =============================================================================
import os
import numpy as np
import pandas as pd
from scipy import stats

W = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
OUT = os.path.join(W, "s6")
LOG = os.path.join(W, "s39_s6c_direction.txt")

PAIR = ["P1", "P4", "P7", "P10", "P14", "P15", "P16"]
WD_T, DD_T = "DDLPS-WD", "DDLPS-DD"

lines = []


def A(s=""):
    print(s)
    lines.append(s)


def split_sample(s):
    """'P1_DDLPS-WD' -> ('P1', 'DDLPS-WD')"""
    p, _, t = s.partition("_")
    return p, t


A("=" * 79)
A("Step 6c §7 Descriptive direction interpretation - label typo correction and recalculation")
A("=" * 79)
A("")
A("Reason for failure of original §7: WD_T was mistakenly written as 'WDLPS' (independent pure high-differentiation case label)")
A("True pairing label: WD = 'DDLPS-WD' (DDLPS well-differentiated component in tumor) | DD = 'DDLPS-DD'")
A("")

# ------------------------------------------------------------------ Loading
pb_all = pd.read_csv(os.path.join(OUT, "pseudobulk_sample.csv"))
pb_l2 = pd.read_csv(os.path.join(OUT, "pseudobulk_sample_x_L2.csv"))
pb_bk = pd.read_csv(os.path.join(OUT, "pseudobulk_sample_x_bucket.csv"))

for df in (pb_all, pb_l2, pb_bk):
    if "patient" not in df.columns:
        df["patient"] = [split_sample(s)[0] for s in df["sample"]]
        df["tissue"] = [split_sample(s)[1] for s in df["sample"]]

A("-- [0] Sample list check --")
A(f"pseudobulk number of samples = {pb_all['sample'].nunique()} (should be 31)")
A(f"tissue value: {sorted(pb_all['tissue'].unique())}")
A("")
chk = pb_all[pb_all.patient.isin(PAIR) & pb_all.tissue.isin([WD_T, DD_T])]
cnt = chk.groupby("patient")["tissue"].apply(lambda s: tuple(sorted(s)))
A("-- [1] Pairing integrity (completeness check) --")
ok = 0
for p in PAIR:
    got = cnt.get(p, ())
    full = (WD_T in got) and (DD_T in got)
    ok += full
    A(f"  {p:>4}  WD={'✔' if WD_T in got else '✘'}  DD={'✔' if DD_T in got else '✘'}"
      f"{'complete' if full else '★missing'}")
A(f"complete pairs: {ok} / {len(PAIR)}")
A("")

# -------------------------------------------------------------------------- (a) Sample level
A("=" * 79)
A("-- [2] (a) Sample-level (whole cell) score WD → DD —— Paired 7 cases --")
A("=" * 79)


def paired_table(df, value_col, tag):
    rows = []
    for p in PAIR:
        w = df[(df.patient == p) & (df.tissue == WD_T)][value_col]
        d = df[(df.patient == p) & (df.tissue == DD_T)][value_col]
        rows.append({
            "patient": p,
            "WD": float(w.mean()) if len(w) else np.nan,
            "DD": float(d.mean()) if len(d) else np.nan,
        })
    t = pd.DataFrame(rows)
    t["DD_minus_WD"] = t["DD"] - t["WD"]
    if tag:
        A(f"--- {tag} ---")
        A(f"{'pat':>5} {'WD':>12} {'DD':>12} {'DD-WD':>12}")
        for _, r in t.iterrows():
            A(f"{r['patient']:>5} {r['WD']:>12.4f} {r['DD']:>12.4f} {r['DD_minus_WD']:>12.4f}")
        dd = t["DD_minus_WD"].dropna()
        nneg = int((dd < 0).sum())
        A(f"paired DD < WD: {nneg} / {len(dd)}")
        if len(dd) >= 5:
            try:
                _, wp = stats.wilcoxon(t["DD"].to_numpy(), t["WD"].to_numpy())
            except Exception:
                wp = np.nan
            A(f"Paired Wilcoxon (descriptive, non-judgmental): p = {wp:.4f}")
        A("")
    return t


t_ams = paired_table(pb_all, "mean_score_ams", "AddModuleScore")
t_auc = paired_table(pb_all, "mean_score_aucell", "AUCell")

# ---------------------------------------------------------------- (b) Bucket level
A("=" * 79)
A("-- [3] (b) Pedigree bucket-level scoring (paired) --")
A("=" * 79)
A(f"{'bucket':<10} {'WD':>12} {'DD':>12} {'DD-WD':>12}   {'nWD':>4} {'nDD':>4}")
buckets = ["Adipose", "Tumor", "Immune", "Stroma"]
rows_b = []
for b in buckets:
    s = pb_bk[pb_bk.bucket == b]
    w = s[s.patient.isin(PAIR) & (s.tissue == WD_T)]["mean_score_ams"]
    d = s[s.patient.isin(PAIR) & (s.tissue == DD_T)]["mean_score_ams"]
    A(f"{b:<10} {w.mean():>12.4f} {d.mean():>12.4f} {d.mean() - w.mean():>12.4f}"
      f"   {len(w):>4} {len(d):>4}")


def bucket_paired(df, value_col, b):
    s = df[df.bucket == b]
    rows = []
    for p in PAIR:
        w = s[(s.patient == p) & (s.tissue == WD_T)][value_col]
        d = s[(s.patient == p) & (s.tissue == DD_T)][value_col]
        rows.append({"bucket": b, "patient": p,
                     "WD": float(w.mean()) if len(w) else np.nan,
                     "DD": float(d.mean()) if len(d) else np.nan})
    return pd.DataFrame(rows)


bw = pd.concat([bucket_paired(pb_bk, "mean_score_ams", b) for b in buckets])
bw.to_csv(os.path.join(OUT, "pair_wide_bucket.csv"), index=False, encoding="utf-8-sig")
A("")

# ---------------------------------------------------------------- (c) Adipo diff
A("=" * 79)
A("-- [4] (c) Key class Adipo diff (sample level, paired 7 cases) --")
A("=" * 79)


def l2_paired(df, value_col, cls):
    s = df[df.L2 == cls]
    rows = []
    for p in PAIR:
        w = s[(s.patient == p) & (s.tissue == WD_T)][value_col]
        d = s[(s.patient == p) & (s.tissue == DD_T)][value_col]
        rows.append({"L2": cls, "patient": p,
                     "WD": float(w.mean()) if len(w) else np.nan,
                     "DD": float(d.mean()) if len(d) else np.nan,
                     "nW": int(s[(s.patient == p) & (s.tissue == WD_T)]["n_cells"].sum()),
                     "nD": int(s[(s.patient == p) & (s.tissue == DD_T)]["n_cells"].sum())})
    return pd.DataFrame(rows)


for cls in ["Adipo diff", "Normal adipocytes", "Invasion", "ECM remodeling"]:
    t = l2_paired(pb_l2, "mean_score_ams", cls)
    t["DD_minus_WD"] = t["DD"] - t["WD"]
    A(f"--- {cls} (AddModuleScore) ---")
    A(f"{'pat':>5} {'WD':>10} {'DD':>10} {'DD-WD':>10} {'nW':>7} {'nD':>7}")
    for _, r in t.iterrows():
        wv = "NA" if pd.isna(r["WD"]) else f"{r['WD']:.4f}"
        dv = "NA" if pd.isna(r["DD"]) else f"{r['DD']:.4f}"
        dlt = "-" if pd.isna(r["DD_minus_WD"]) else f"{r['DD_minus_WD']:.4f}"
        A(f"{r['patient']:>5} {wv:>10} {dv:>10} {dlt:>10} {r['nW']:>7} {r['nD']:>7}")
    dd = t["DD_minus_WD"].dropna()
    A(f"DD < WD: {int((dd < 0).sum())} / {len(dd)}")
    A("")

# Summary wide table write output
l2_all = pd.concat([l2_paired(pb_l2, "mean_score_ams", c)
                    for c in sorted(pb_l2.L2.unique())])
l2_all.to_csv(os.path.join(OUT, "pair_wide_L2.csv"), index=False, encoding="utf-8-sig")

t_ams.to_csv(os.path.join(OUT, "pair_wide_sample.csv"), index=False, encoding="utf-8-sig")

A("=" * 79)
A("-- [5] write output --")
A("=" * 79)
A("pair_wide_sample.csv / pair_wide_L2.csv / pair_wide_bucket.csv  →  _work/s6/")
A("★ The above are all descriptive interpretations; the judgment of composition vs status belongs to Step 7 Kitagawa decomposition.")
A("")
A("=" * 79)
A("DONE_STEP6C")
A("=" * 79)

with open(LOG, "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
print(f"\n[wrote] {LOG}")
