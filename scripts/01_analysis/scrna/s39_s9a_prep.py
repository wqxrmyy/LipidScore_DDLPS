# -*- coding: utf-8 -*-
# ============================================================
# Step 9a · Fig5 Data layer preparation for twelve images
# Data sources (all are archived products, this script only does "transport + aggregation + cross-checking" and does not change the convention):
# ① Official embedded coordinates + annotation: gse221493/GSE221493_sc_LPS_atlas_normalized_counts_barcodes.tsv.gz
# Column order = barcode | patient | tissue | location | subtype_code | L1 | L2 | L3 | x | y
# ② Cell-by-cell scoring (QC passed 101,890 cells): s6/cell_scores.csv.gz
# ③ Sample × pedigree bucket pseudobulk (Step 6 archived): s6/pseudobulk_sample_x_bucket.csv
# ④ Kitagawa decomposition (Step 7 archived): s7/kitagawa_patient_L2.csv, s24_evidence_pack/T1_main_pooled.csv
# Output: p5_figures/fig5_data/*.csv (for fig5a...fig5f4.R to read; the values in the figure are not hard-coded)
# ============================================================
import io, os, gzip, json
import numpy as np
import pandas as pd

W   = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
OUT = os.path.join(W, "p5_figures", "fig5_data")
os.makedirs(OUT, exist_ok=True)
REP = []            # reporting bank
def A(*a):
    line = " ".join(str(x) for x in a)
    print(line); REP.append(line)

A("=" * 78)
A("Step 9a · Fig5 data layer preparation")
A("=" * 78)

PAIR = ["P1", "P4", "P7", "P10", "P14", "P15", "P16"]
BUCKETS = ["Adipose", "Tumor", "Immune", "Stroma"]

# ---------------------------------------------------------------- ①Official coordinates
bc_path = os.path.join(W, "gse221493",
                       "GSE221493_sc_LPS_atlas_normalized_counts_barcodes.tsv.gz")
cols = ["barcode", "patient", "tissue", "location", "subtype_code",
        "L1", "L2", "L3", "umap1", "umap2"]
bar = pd.read_csv(bc_path, sep="\t", header=None, names=cols,
                  compression="gzip", quoting=3)
A(f"[1] Official barcodes: {bar.shape[0]} row × {bar.shape[1]} column")
assert bar.shape[1] == 10, "The number of barcodes columns is not 10 - the structure has changed and requires manual review"
A(f"Coordinate range umap1 [{bar.umap1.min():.3f}, {bar.umap1.max():.3f}] |"
  f"umap2 [{bar.umap2.min():.3f}, {bar.umap2.max():.3f}]")

# ---------------------------------------------------------------- ② Cell-by-cell scoring
cs = pd.read_csv(os.path.join(W, "s6", "cell_scores.csv.gz"))
A(f"[2] cell_scores: {cs.shape[0]} row (QC passed)")
assert cs.shape[0] == 101890

# Key consistency: barcode is unique and can be fully aligned
assert bar.barcode.is_unique and cs.barcode.is_unique
inter = set(cs.barcode) & set(bar.barcode)
A(f"    barcode intersection = {len(inter)} / cell_scores {len(cs)} / barcodes {len(bar)}")
assert len(inter) == len(cs), "There are cells with QC passes but missing official coordinates"

# Label consistency: L1/L2 must be the same cell by cell (to prevent two sets of annotations from drifting)
m = cs.merge(bar[["barcode", "L1", "L2", "patient", "tissue"]],
             on="barcode", suffixes=("_cs", "_bar"))
assert len(m) == len(cs)
bad1 = int((m.L1_cs != m.L1_bar).sum()); bad2 = int((m.L2_cs != m.L2_bar).sum())
badp = int((m.patient_cs != m.patient_bar).sum()); badt = int((m.tissue_cs != m.tissue_bar).sum())
A(f"★ Annotation consistency: L1 does not match {bad1} | L2 does not match {bad2} | patient {badp} | tissue {badt}")
assert bad1 == 0 and bad2 == 0 and badp == 0 and badt == 0, "The two sets of annotations are inconsistent"

# ---------------------------------------------------------------- ①′ UMAP map data
um = bar[["barcode", "umap1", "umap2", "L1", "L2", "patient", "tissue"]].merge(
    cs[["barcode", "bucket", "score_ams", "score_aucell"]], on="barcode", how="inner")
um = um.rename(columns={"L1": "celltype"})
# L1 category in descending order of average score → same order throughout A legend / C dot plot / D box line
l1_order = (um.groupby("celltype").score_ams.mean()
              .sort_values(ascending=False).index.tolist())
l1_n = um.celltype.value_counts()
A(f"[3] UMAP data: {um.shape[0]} cells | L1 total {len(l1_order)} class")
for c in l1_order:
    A(f"      {c:22} n={l1_n[c]:>6}  mean score A = {um.loc[um.celltype==c,'score_ams'].mean():+.4f}")
um.to_csv(os.path.join(OUT, "umap_cells.csv.gz"), index=False,
          compression="gzip", float_format="%.6f")
A(f"    → umap_cells.csv.gz")

# ---------------------------------------------------------------- ③ Composition layer (proportion)
cnt = cs.groupby(["sample", "patient", "tissue", "bucket"]).size().rename("n_cells").reset_index()
tot = cnt.groupby("sample").n_cells.sum().rename("n_total").reset_index()
cnt = cnt.merge(tot, on="sample")
cnt["frac"] = cnt.n_cells / cnt.n_total
cnt.to_csv(os.path.join(OUT, "comp_sample_bucket.csv"), index=False,
           encoding="utf-8-sig", float_format="%.6f")
A(f"[4] Composition layer: {len(cnt)} rows ({cnt.tissue.nunique()} tissue × {cnt['bucket'].nunique()} bucket)")

# Pairing integrity
pc = cnt[cnt.patient.isin(PAIR) & cnt.tissue.isin(["DDLPS-WD", "DDLPS-DD"])]
n_ok = sum(1 for p in PAIR
           if set(pc.loc[pc.patient == p, "tissue"]) == {"DDLPS-WD", "DDLPS-DD"})
A(f"    pair completeness = {n_ok}/7")
assert n_ok == 7

# ---------------------------------------------------------------- ④ Status layer (mean score within the pedigree)
# Read the archived pseudobulk in Step 6 and cross-check with the cell-by-cell recalculation (must be the same value-by-cell)
pb = pd.read_csv(os.path.join(W, "s6", "pseudobulk_sample_x_bucket.csv"))
chk = (cs.groupby(["sample", "bucket"])
         .agg(mean_score_recalc=("score_ams", "mean"), n_recalc=("score_ams", "size"))
         .reset_index())
pb2 = pb.merge(chk, on=["sample", "bucket"], how="outer")
assert pb2.n_cells.notna().all() and pb2.n_recalc.notna().all(), "pseudobulk does not match cell-by-cell counting"
dmax = float(np.abs(pb2.mean_score_ams - pb2.mean_score_recalc).max())
dn = int((pb2.n_cells.astype(int) != pb2.n_recalc.astype(int)).sum())
A(f"[5] State layer: pseudobulk {len(pb)} rows | ★ vs. cell-by-cell recalculation: maximum deviation {dmax:.3e} | count mismatch {dn} rows")
assert dmax < 1e-12 and dn == 0, "pseudobulk is inconsistent with cell-by-cell recalculation"
st = cnt[["sample", "patient", "tissue", "bucket", "n_cells", "n_total", "frac"]].merge(
    pb[["sample", "bucket", "mean_score_ams", "mean_score_aucell"]], on=["sample", "bucket"])
st.to_csv(os.path.join(OUT, "state_sample_bucket.csv"), index=False,
          encoding="utf-8-sig", float_format="%.6f")
A(f"    → state_sample_bucket.csv")

# Compare with Step 6 report "Bucket-level Δ(DD-WD)" (mean of DD-WD on 7 pairs of patients)
rep6 = {"Adipose": -0.0395, "Tumor": -0.0006, "Immune": -0.0086, "Stroma": -0.0622}
w = st[st.patient.isin(PAIR) & st.tissue.isin(["DDLPS-WD", "DDLPS-DD"])]
piv = w.pivot_table(index=["bucket", "patient"], columns="tissue",
                    values="mean_score_ams").reset_index()
piv["d"] = piv["DDLPS-DD"] - piv["DDLPS-WD"]
A("★ Bucket level Δ(DD−WD) compared with Step 6 report:")
for b in BUCKETS:
    got = piv.loc[piv.bucket == b, "d"].mean()
    A(f"{b:8} This script {got:+.4f} | Step 6 reports {rep6[b]:+.4f} | Difference {abs(got-rep6[b]):.5f}")
    assert abs(got - rep6[b]) < 5e-5, f"{b} Bucket level Δ is inconsistent with the Step 6 report"

# ---------------------------------------------------------------- ⑤ E4 fat proportion gradient
# Reference sequence: nl/lipoma (pure fat cap) → WDLPS → DDLPS-sWD → DDLPS-WD → DDLPS-DD
GRP_ORDER = ["nl", "lipoma", "WDLPS", "DDLPS-sWD", "DDLPS-WD", "DDLPS-DD"]
ad = cnt[cnt["bucket"] == "Adipose"].copy()
excluded = sorted(set(cnt.tissue) - set(GRP_ORDER))
A(f"[6] E4 Gradient: Preserving Tissue {GRP_ORDER}")
A(f"⚠️ Organizations not included in this panel (must be disclosed explicitly, not excluded silently): {excluded}")
ad["grp"] = pd.Categorical(ad.tissue, categories=GRP_ORDER, ordered=True)
ad = ad.dropna(subset=["grp"]).sort_values(["grp", "frac"])
ad[["sample", "patient", "tissue", "grp", "n_cells", "n_total", "frac"]].to_csv(
    os.path.join(OUT, "adipose_gradient.csv"), index=False,
    encoding="utf-8-sig", float_format="%.6f")
A("Proportion of adipocyte-lineage cells in each group (median):")
for g in GRP_ORDER:
    s = ad.loc[ad.grp == g, "frac"]
    A(f"{g:12} n={len(s):>2} Median {s.median():.4f} Range [{s.min():.4f}, {s.max():.4f}]")

# ★ Diagnosis: Which two L2 categories make up the adipocyte-lineage barrel (defines the interpretation rule of E4, preventing "Adipo diff" from being misread as normal adipocytes)
A("    ★ L2 composition of the adipocyte-lineage barrel (share of total cells per sample, group median):")
sub = cs[cs["bucket"] == "Adipose"]
l2cnt = (sub.groupby(["sample", "L2"]).size().rename("n").reset_index()
            .merge(tot, on="sample"))
l2cnt["frac"] = l2cnt.n / l2cnt.n_total
l2cnt["tissue"] = l2cnt["sample"].map(dict(zip(cs["sample"], cs["tissue"])))
l2cnt = l2cnt[l2cnt.tissue.isin(GRP_ORDER)]
l2cnt["grp"] = pd.Categorical(l2cnt.tissue, categories=GRP_ORDER, ordered=True)
pv = l2cnt.pivot_table(index="grp", columns="L2", values="frac", aggfunc="median")
pv = pv.reindex(GRP_ORDER)
for g in GRP_ORDER:
    cells = " | ".join(f"{c}={pv.loc[g, c]:.4f}" for c in pv.columns if pd.notna(pv.loc[g, c]))
    A(f"      {g:12} {cells}")
l2cnt[["sample", "tissue", "grp", "L2", "n", "n_total", "frac"]].to_csv(
    os.path.join(OUT, "adipose_L2_breakdown.csv"), index=False,
    encoding="utf-8-sig", float_format="%.6f")

# ---------------------------------------------------------------- ⑥ F4 Kitagawa
kp = pd.read_csv(os.path.join(W, "s7", "kitagawa_patient_L2.csv"))
t1 = pd.read_csv(os.path.join(W, "s24_evidence_pack", "T1_main_pooled.csv"))
A(f"[7] Kitagawa patient-by-patient list: {list(kp.columns)}")
A(f"Total table columns: {list(t1.columns)}")
A(t1.to_string(index=False))
# Note: kp["T"] must be used - kp.T is the DataFrame transposition attribute and will be silently treated as transposition (abs reports str error)
cC, cT = kp["C"].abs(), kp["T"].abs()
kp["ratio"] = cC / (cC + cT)
kp["dS_check"] = kp["C"] + kp["T"]
assert float((kp["dS_check"] - kp["dS"]).abs().max()) < 1e-12, "dS does not match C+T"
kp = kp.sort_values("dS").reset_index(drop=True)
kp.to_csv(os.path.join(OUT, "kitagawa_patient_F4.csv"), index=False,
          encoding="utf-8-sig", float_format="%.6f")
A("Patient by patient (in ascending order by ΔS):")
for _, r in kp.iterrows():
    A(f"      {r.patient:4} C={r['C']:+.5f} T={r['T']:+.5f} dS={r['dS']:+.5f} ratio={r['ratio']:.4f}")

# Compare the main criterion with the decision value (drift guard)
rat = abs(t1["C_total"].iloc[0]) / (abs(t1["C_total"].iloc[0]) + abs(t1["T_total"].iloc[0]))
A(f"[8] ★ Review main criterion ratio = {rat:.4f} (D23 record 0.8663) | Patient-by-patient median {kp.ratio.median():.4f} (D23 record 0.5370)")
assert abs(rat - 0.8663) < 5e-4 and abs(kp["ratio"].median() - 0.5370) < 5e-4

# L1 sequence (for C/D panel reuse)
with io.open(os.path.join(OUT, "l1_order.json"), "w", encoding="utf-8") as f:
    json.dump(l1_order, f, ensure_ascii=False, indent=1)

with io.open(os.path.join(W, "s39_s9a_prep_report.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(REP) + "\n")
A("")
A("DONE · outputs -> p5_figures/fig5_data/")
