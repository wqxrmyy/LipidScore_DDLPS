# 07_bulk_validation — retained module of the 2026-11 manuscript

> **Not part of the current manuscript.** The values this module computes —
> the paired DD/WD comparison of GSE221492 (n = 8 strictly paired patients,
> paired mean delta, Wilcoxon P, AUC) — are **not reported** in the paper this
> release accompanies. `scripts/09_qc/assert_manuscript_numbers.py` no longer
> reads its output and `run_all.sh` no longer calls it. The module is kept,
> byte-for-byte as published in v1.1.0, for provenance.

Two independent implementations of the same analysis:

| File | Language | Role |
|---|---|---|
| `01_lipid_score_gse221492.py` | Python | written first; source of the 2026-11 numbers |
| `01_lipid_score_bulk.R` | R | independent re-derivation, used as a cross-check |

They were required to agree digit-for-digit; the check that did so lives in
git history at tag `v1.1.0` (`scripts/09_qc/assert_manuscript_numbers.py` of
that release). The two conventions that module depends on — library size taken
before collapsing duplicate gene symbols, and `DDLPS_sWD` kept separate from
`DDLPS_WD` — are described in the top-level README ("Two implementation
pitfalls, documented") and in the LIM records under `governance/limitations/`.

Run (legacy; needs `data/GSE221492_bulk/raw/...`):

```sh
export LPS_ROOT=$PWD
Rscript scripts/07_bulk_validation/01_lipid_score_bulk.R
python  scripts/07_bulk_validation/01_lipid_score_gse221492.py
```

Outputs (git-ignored): `results/tables/`, `results/objects/`,
`results/figures/`. They are not consumed by anything in v1.2.0.
