# fig_inputs — per-sample tables read by the figure scripts

Two scripts emit the per-sample tables that the figure scripts read back from
`results/`. They do not compute anything differently from the deconvolution
branch: `s518` writes out the per-sample values behind `s514f2`, `s519` the
per-sample 12q13-15 dosage behind the `s513` gate table.

| Script | Writes | Read by |
|---|---|---|
| `s518_dump_panel_scores.R` | `results/fig3_panel_scores.csv` | `scripts/02_figures/fig3/fig3.R` (Fig 3A-E) |
| `s519_tcga_12q_dosage.R` | `results/fig4_12q_dosage.csv` | `scripts/02_figures/fig4/fig4.R` (Fig 4B, 4D) |

`s519` reads the arm-level dosage column `paper_avg.CN.12q13.15` from the
published TCGA-SARC clinical table; it is inherited, not recomputed from
segments (recorded in the script header).
