# Random seeds used across the study

The manuscript states that the analysis scripts, session information and
random seeds are available. This file records the seeds so that the statement
is verifiable.

## Scope: this repository vs. the rest of the study

**The module released in v1.1.0 (`scripts/07_bulk_validation/`, together with
the `scripts/09_qc/` assertions of that release) is deterministic and uses no
random seed at all.** The GSE221492 paired-component statistics are computed by
exact enumeration (Wilcoxon signed-rank), by z-score averaging, and by ranking
(AUC) — none of these draws random numbers. Re-running the module reproduces
the reported values bit-for-bit without any seed being set.

**That is no longer true of the whole tree.** The deconvolution branch and the
figure scripts added in v1.2.0 do draw random numbers, and every draw is seeded
explicitly; the seeds are listed in the second table below. The seeds in the
first table belong to other modules of the study (TCGA-SARC survival /
discrimination analysis, mediation and power analyses, earlier permutation
figures) developed in the project working area and **not** part of this
repository; they are recorded so that those analyses remain reproducible.

## How this table was produced

```sh
# scan every script in the project working area for a seed call
grep -rnoE 'set\.seed\([0-9]+\)|SEED *= *[0-9]+|default_rng\([0-9]+\)|random_state *= *[0-9]+' <project-working-area>
```

Regenerate with `_work/s103_seeds_inventory.py --scan <working-area>`.

## Seeds in the released scripts (v1.2.0)

| Script | Line | Seed | Used for |
|---|---:|---:|---|
| `scripts/01_analysis/deconv/s500_build_ref.R` | 62 | `20261125` | downsampling to <=200 cells per patient x compartment |
| `scripts/01_analysis/deconv/s504_pseudobulk_benchmark.R` | 44 | `20261125` | Poisson sequencing noise of the 72 simulated mixtures |
| `scripts/01_analysis/deconv/s509_loo_bias.R` | 27 | `20261125` | Poisson noise of the 17-patient leave-one-out mixtures |
| `scripts/01_analysis/deconv/s511_cibersort_svr.R` | 32 | `20261125` | gene-label permutations of the nu-SVR null distribution |
| `scripts/02_figures/fig1/fig1.R` | 150 | `7` | point jitter, panel A |
| `scripts/02_figures/fig1/fig1.R` | 183 | `11` | point jitter, panel B |
| `scripts/02_figures/fig1/fig1.R` | 212 | `3` | point jitter, panel C |
| `scripts/02_figures/fig4/fig4.R` | 130 | `11` | point jitter, panel A |
| `scripts/02_figures/fig5/fig5.R` | 145 | `20261126` | point jitter, panel A |

## Seeds recorded from the wider project (v1.1.0 record, kept unchanged)

## Seeds

| Script (project working area) | Line | Seed | Purpose (from adjacent comment) |
|---|---:|---:|---|
| `d12_p4_robustness.py` | 13 | `20260917` | — |
| `p5_figures/fig2/fig2c.R` | 12 | `20260917` | observed r=0.5354, P_perm=0.0001 ============================================================ |
| `p5_figures/figS2/figS2d.R` | 19 | `20260918` | — |
| `s22_harrell_A_baseline.R` | 7 | `20260917` | S22 · recompute the Harrell C benchmark of TCGA-SARC with score A (mean z of the six genes) and also output Harrell C under score C (02_feature_scores.csv), confirming the difference between A and C |
| `s22b_delta_boot.R` | 5 | `20260918` | S22b · Harrell C difference between A and C: paired bootstrap (the same 50 cases resampled, preserving the correlation between the two scores). Purpose: test whether the 0.072 advantage of A over C is real; supplies ΔC and its 95% CI for Fig. 4D |
| `s3_mediation.py` | 37 | `20260917` | — |
| `s3_power.py` | 32 | `20260917` | — |
| `s3_robustness.py` | 27 | `20260917` | — |
| `s4_addendum.R` | 14 | `1` | expose the two conventions directly through the reverse argument of concordancefit |
| `s4_cindex.R` | 13 | `20260917` | cohorts: TCGA-SARC (OS, n=50) / GSE30929 all (DFS, n=140) / GSE30929 DDLPS (DFS, n=40) ============================================================ |

## Distinct seed values

| Seed | Set in | Note |
|---|---:|---|
| `20260917` | 7 scripts | project-wide default (the date the analysis phase opened) |
| `20260918` | 2 scripts | paired bootstrap / permutation figure using the later data cut |
| `1` | 1 script | only this script; value recorded as found, meaning not inferred |

Scanning also surfaced `set.seed(2024)` inside a plain-text note
(`_cprov.txt`). That is a quotation, not an executable seed call, so it is
excluded from the table and the count above.

Total: **10 seed calls across 10 scripts**, distinct values: `1`, `20260917`, `20260918`.
