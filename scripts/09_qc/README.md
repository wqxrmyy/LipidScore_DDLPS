# 09_qc -- assertions for the numbers in the manuscript

`assert_manuscript_numbers.py` uses the per-sample tables in `results/` as its
only source and checks the current manuscript (six-gene lipid-metabolism score,
DDLPS) in three layers:

| Layer | What is checked | Needs |
|----|----------|----------|
| L1 | Every number printed in the manuscript that can be recomputed from the per-sample tables (r, R2, group means/differences, slope, RMSE, Spearman rho, proportions corresponding to zero-value counts) is recomputed from the tables and compared with the printed value | `results/` |
| L2 | Design counts and cross-table consistency: n, partition counts, 31/53 and 22/53, the 72-mixture design (4 patients x 6 proportions x 3 replicates), and identical values of the same column across tables | `results/` |
| L3 | Optional: `--manuscript PATH` supplies a manuscript md file, confirming that the text actually prints these numbers | `results/` + manuscript text (not shipped with this repository) |

```
python scripts/09_qc/assert_manuscript_numbers.py --root "$LPS_DATA_ROOT"
python scripts/09_qc/assert_manuscript_numbers.py --root "$LPS_DATA_ROOT" --manuscript <main.md>
```

Exit code 0 = all checks pass; 1 = at least one failure (printed one by one).
Python standard library only.
Model-based quantities (partial correlation, Cox hazard ratio, C-index
increment) are not refitted in this script: partial correlation is asserted by
`scripts/02_figures/fig4/fig4.R`, Cox by `scripts/01_analysis/deconv/s513_gates_tcga.R`,
which prints it and is cited by `fig4.R`.

Difference from v1.1.0: the v1.1.0 assertions targeted the paired Delta of the
2026-11 manuscript (-0.587 / P=0.078125 / AUC 0.249), which the current
manuscript no longer reports and which was retired together with
`scripts/07_bulk_validation/`; this version was rewritten for the current
manuscript. The v1.1.0 text is preserved in the git history, tag `v1.1.0`.
