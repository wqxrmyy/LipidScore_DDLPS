# LipidScore_DDLPS — analysis code

Reproducibility code accompanying the manuscript:

> **Lipid metabolic signature marks adipocyte-like components and metabolic
> heterogeneity in dedifferentiated liposarcoma**

The repository holds the analysis code and the governance locks behind the
reported analysis. It is intentionally **not** a copy of the manuscript.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23274039.svg)](https://doi.org/10.5281/zenodo.23274039)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](LICENSE)

Every published version is archived on Zenodo. **Cite the concept DOI**
`10.5281/zenodo.23274039` — it always resolves to the newest version, so a
citation stays correct when the code is updated. To pin the exact snapshot a
result came from, use that version's own DOI instead (listed on the Zenodo page).
The newest release is **v1.2.1** (this tree).

---

## Scope: what is here, and what is deliberately not

| | Item | Note |
|---|---|---|
| ✅ | `scripts/01_analysis/` | analysis code behind the figures — single-cell, TCGA-SARC, GSE cohorts, score definition, deconvolution and benchmark branch, figure-input tables |
| ✅ | `scripts/02_figures/` | one script per figure (Fig. 1–6, Fig. S1–S2); `panel_manifest.csv` maps each of the 31 main-figure panels to its script and inputs |
| ✅ | `scripts/09_qc/` | assertions that tie the code output to the values the manuscript reports |
| ✅ | `scripts/07_bulk_validation/` | paired-composition module of the previous (2026-11) manuscript, retained for provenance — **not part of this paper**, see its README |
| ✅ | `governance/` | analysis plan, metadata locks, limitations register, seed record |
| ✅ | `reproducibility/session_info/` | environment of record, plus `required_packages.txt` derived from the code |
| ✅ | `README.md`, `DATA_SOURCES.md`, `PROVENANCE.md` | documentation |
| ❌ | manuscript text (`.docx`, `.html`) | excluded — plagiarism-corpus risk |
| ❌ | figures (`.pdf`, `.tif`, `.png`) | excluded — figure-library risk |
| ❌ | `data/` | excluded — third-party; re-download, see `DATA_SOURCES.md` |
| ❌ | `results/` | excluded under the code-only release decision |
| ❌ | internal work snapshots | excluded — contain process artefacts |
| ❌ | scripts that wrote the manuscript, the caption or the limitations register | excluded — they are provenance of the document, not code behind the paper |

The exclusion list is not only a `.gitignore` convention:
`scripts/00_repo_hygiene/check_hygiene.py` asserts against the **git index**, so
a stray `git add -f` or a renamed pattern is caught rather than silently
committed. Run it before every push.

> **What changed in v1.2.1 (2026-12-19).** Language only: every comment,
> docstring and console message is now in English, with a light wording
> polish. No logic, variable, path, algorithm or numeric result changed and
> no file was added or removed.

> **What changed in v1.2.0 (2026-12-18).** The tree now mirrors the current
> manuscript: figures are Fig. 1–6 and Fig. S1–S2 (31 main-figure panels,
> `scripts/02_figures/panel_manifest.csv`); `scripts/01_analysis/deconv/` adds the
> deconvolution and ground-truth benchmark branch the paper rests on;
> `scripts/01_analysis/fig_inputs/` holds the two per-sample tables the figure
> scripts read; `scripts/09_qc/assert_manuscript_numbers.py` asserts the values
> the paper reports; the documents and `CITATION.cff` carry the current title.
> The paired-composition module in `scripts/07_bulk_validation/` belongs to the
> previous manuscript; its values are **no longer reported** and it is kept,
> unchanged, for provenance only.

> **Consequence worth stating plainly.** Because `data/` and `results/` are not
> shipped, **this repository cannot be executed end-to-end as-is**. It is
> auditable as it stands — you can read every step of the analysis and check the
> assertions — but reproducing the numbers requires first downloading the source
> data (`DATA_SOURCES.md`), then running the analysis chain (each module's
> README) and finally `run_all.sh`. The result tables behind every number in the
> manuscript are available from the corresponding author on request.

---

## Data

All datasets are public; **no new sequence data were generated**. Accessions and
per-file provenance (including recorded byte sizes) are in
[`DATA_SOURCES.md`](DATA_SOURCES.md).

| Cohort | Size | Role in this release |
|---|---|---|
| TCGA-SARC | 50 DDLPS, 23 deaths | copy-number clusters, tumour purity, outcome; Fig. 1D, Fig. 4 |
| GSE221493 | 101,890 cells / 17 patients | single-cell reference for every fraction; Fig. 5, deconvolution branch |
| GSE221492 | 53 samples / 41 patients | mixed series; bulk input of the deconvolution branch; Fig. 1B–C, E, Fig. 3 |
| GSE21122 | 158 samples | external cohort; Fig. 1A |
| GSE159659 | 45 samples | external cohort; Fig. 1A |
| GSE30929 | 140 samples (DFS) | outcome cohort, validation scripts |

Downloaded files follow the layout `data/<accession>/raw/...`; the deconvolution
branch also reads a small set of derived single-cell inputs from the work tree
(`_work/` under `LPS_WORK_ROOT`). For GSE221492 the file used is

```
data/GSE221492_bulk/raw/GSE221492_bulk_LPS_atlas_raw_counts_matrix.tsv.gz
```

---

## Requirements

Verified on the environment of record (`reproducibility/session_info/`):

| | Version |
|---|---|
| R | 4.6.0 (2026-04-24 ucrt), x86_64-w64-mingw32 |
| Python | 3.13 |

The code loads more than the base set — the full list that the scripts actually
load is in
[`reproducibility/session_info/required_packages.txt`](reproducibility/session_info/required_packages.txt)
(derived from `library()` / `requireNamespace()` / `import` across the tree,
because the archived sessionInfo files record only base R). The deconvolution
branch additionally needs `MuSiC`, `BayesPrism`, `e1071`, `nnls` and
`S4Vectors`; the single-cell branch needs `Seurat`, `harmony`, `AUCell` and
`SingleCellExperiment`. The retained R implementation in
`scripts/07_bulk_validation/` uses only `data.table`, `ggplot2`, `dplyr` and
`tidyr`.

---

## Quick start

```sh
git clone https://github.com/wqxrmyy/LipidScore_DDLPS.git
cd LipidScore_DDLPS

# 1) fetch the source data (see DATA_SOURCES.md for the accessions)
#    -> data/GSE221492_bulk/raw/... , data/TCGA_SARC/raw/... , GSE221493 inputs

# 2) assertions over the result tables + repository hygiene
sh run_all.sh
```

> **Branch of record: `master`.** The code described here is the repository
> default branch, so a plain `git clone` is all that is needed — no `-b` flag.
>
> **A note on this repository's history.** An earlier, unrelated project — a
> different manuscript and pipeline, with no shared commit ancestry —
> previously occupied this repository. It has been withdrawn and is not
> reachable from any ref.

`run_all.sh` runs, in order: `scripts/09_qc/assert_manuscript_numbers.py` (which
needs `results/`, not shipped — see below) and the repository hygiene check. Any
failing assertion exits non-zero.

To rebuild `results/` first, run the analysis chain (order and dependencies in
`scripts/01_analysis/deconv/README.md` and `scripts/02_figures/README.md`):

```sh
export LPS_DATA_ROOT=$PWD          # holds data/ and results/
export LPS_WORK_ROOT=$PWD          # holds _work/ for the single-cell inputs
export LPS_FIG_ROOT=$PWD/scripts/02_figures

Rscript scripts/01_analysis/deconv/s500_build_ref.R
Rscript scripts/01_analysis/deconv/s502_music5_gse221492.R
Rscript scripts/01_analysis/deconv/s503_bayesprism_gse221492.R
Rscript scripts/01_analysis/deconv/s504_pseudobulk_benchmark.R
Rscript scripts/01_analysis/deconv/s505_prep_cibersortx.R
Rscript scripts/01_analysis/deconv/s506_bayesprism_benchmark.R
Rscript scripts/01_analysis/deconv/s507_nnls_benchmark.R
Rscript scripts/01_analysis/deconv/s511_cibersort_svr.R
Rscript scripts/01_analysis/deconv/s512_benchmark_cibersort.R
Rscript scripts/01_analysis/deconv/s508_compare_methods.R
Rscript scripts/01_analysis/deconv/s509_loo_bias.R
Rscript scripts/01_analysis/deconv/s514b_lopo.R
Rscript scripts/01_analysis/deconv/s514_qc_adj.R
Rscript scripts/01_analysis/deconv/s514_summary.R
Rscript scripts/01_analysis/deconv/s513_gates_tcga.R
Rscript scripts/01_analysis/fig_inputs/s518_dump_panel_scores.R
Rscript scripts/01_analysis/fig_inputs/s519_tcga_12q_dosage.R

Rscript scripts/02_figures/fig5/fig5.R     # writes results/sc_*.csv first
Rscript scripts/02_figures/fig1/fig1.R
Rscript scripts/02_figures/fig2/fig2.R
Rscript scripts/02_figures/fig3/fig3.R
Rscript scripts/02_figures/fig4/fig4.R
Rscript scripts/02_figures/fig6/fig6.R
Rscript scripts/02_figures/figS/figS.R
```

Two steps were run on the authoring machine but are not needed for the
assertions: `s501` (the 10-compartment MuSiC run; its by-compartment check is
superseded by `s502`) and `s514f2` / `s514e` (console-only sensitivity prints).
BayesPrism needs 40+ minutes per run; `s503` and `s506` save every expensive
object before post-processing.

---

## What the manuscript reports, and where each check lives

The paper asks what a six-gene lipid-metabolism score measures in DDLPS, and
whether a deconvolution fraction can stand in for it. The answer rests on four
checks, applied in a fixed order (Fig. 2B):

| Check | What it asks | Where it is shown | Code |
|---|---|---|---|
| External calibration across cohorts | whether the score sits on a common scale | Fig. 1A | `scripts/02_figures/fig1/fig1.R` |
| Response to the expected gradient | whether it tracks adipocyte content where adipocytes are present, and copy-number context where they are absent | Fig. 1B–F, 3A–E, 4A–F | `fig1.R`, `fig3.R`, `fig4.R` |
| A detection floor in the deconvolution | whether a fraction of zero can be told from a small fraction | Fig. 3C–D, 6A | `fig3.R`, `fig6.R` |
| Agreement with truth, not with markers | whether estimates recover known mixtures, and whether marker agreement would reveal their offsets | Fig. 6A–E | `fig6.R` |

### Figure map

| Figure | Panels | Script | Content |
|---|---|---:|---|
| Fig. 1 | 6 (A–F) | `fig1/fig1.R` | The score has no external scale; what it tracks depends on the section |
| Fig. 2 | 3 (A–C) | `fig2/fig2.R` | Two readings of the same score, and the four checks that separate them |
| Fig. 3 | 5 (A–E) | `fig3/fig3.R` | Within adipocyte-containing regions the score tracks adipocyte content |
| Fig. 4 | 6 (A–F) | `fig4/fig4.R` | In adipocyte-poor tumours the score follows copy-number context, not 12q dosage |
| Fig. 5 | 6 (A–F) | `fig5/fig5.R` | The single-cell reference behind every fraction |
| Fig. 6 | 5 (A–E) | `fig6/fig6.R` | Deconvolution fractions carry a predictable offset that marker-gene agreement does not detect |
| Fig. S1 | 3 (A–C) | `figS/figS.R` | Where in the tumour the score can be located — CellChat signalling, RICTOR/CD36 co-localisation, TAM3→tumour ligand–receptor pairs |
| Fig. S2 | 3 (A–C) | `figS/figS.R` | What the score couples to, what the data can power, and paired pseudotime |

31 main-figure panels in six figures, plus six supplementary panels; the
manuscript also carries three tables and a Text S1, which live on the manuscript
side. Each figure script draws every panel of its figure, recomputes every
statistic it prints and asserts it against the reported value (`stopifnot`), so
a figure cannot drift from the text. `scripts/02_figures/panel_manifest.csv`
lists all 31 panels with the script that draws each one and the data files it
reads.

---

## The analysis and figure code

`scripts/01_analysis/` and `scripts/02_figures/` carry the code that produced the
figures and tables. They are published as they were executed, one script per
analytic step or per figure, so a reader can trace any reported number back to
the step that computed it.

| Module | Directory | What it covers |
|---|---|---|
| Single-cell (GSE221493) | `scripts/01_analysis/scrna/` | 10x matrices → QC/normalisation → UMAP → Harmony → L1/L2 annotation → score projection → Kitagawa decomposition |
| TCGA-SARC | `scripts/01_analysis/tcga/` | copy-number clusters, expression, purity, robustness → score revisions → Harrell C and bootstrap |
| GSE cohorts | `scripts/01_analysis/validation/` | HR, C-index and direction checks for GSE30929 / GSE21122 / GSE159659 |
| Acquisition | `scripts/01_analysis/fetch/` | GEO/TCGA download and unpacking, cohort tiering |
| Score definition | `scripts/01_analysis/caliber/` | the six-gene formula, Ensembl checks, four endpoints, subgroup re-checks |
| Deconvolution and benchmark | `scripts/01_analysis/deconv/` | GSE221493 reference → MuSiC / BayesPrism / CIBERSORTx → 72-mixture ground-truth benchmark → LOPO, depth adjustment, TCGA gate (v1.2.0) |
| Figure-input tables | `scripts/01_analysis/fig_inputs/` | per-sample `fig3_panel_scores.csv` and `fig4_12q_dosage.csv` (v1.2.0) |
| Figures | `scripts/02_figures/` | Fig 1–6, Fig S1–S2; `panel_manifest.csv`; README with the run order |

**Paths.** The scripts read their roots from the environment instead of hard-coding
a developer machine:

| Variable | Meaning | Default |
|---|---|---|
| `LPS_DATA_ROOT` | project root holding `data/` and `results/` | `.` |
| `LPS_FIG_ROOT` | figure working root — `scripts/02_figures/` | `.` |
| `LPS_WORK_ROOT` | internal work tree referred to by some analysis steps (`_work/`) | `.` |
| `R_BIN_DIR` | directory holding `Rscript` (only where one script shells out) | `.` |

```sh
export LPS_DATA_ROOT=$PWD
export LPS_FIG_ROOT=$PWD/scripts/02_figures
```

**What is deliberately not here.** The 2026-09 archive contained 141 analysis
scripts and 79 figure scripts. Forty-one of the analysis scripts and twelve of
the figure helpers did not compute anything — they wrote the manuscript, the
figure captions, the limitations register or the project memory, and several of
them carried absolute paths into a personal notes directory. Those are
**provenance of the document, not code behind the paper**, and are not published.
The selection is recorded file by file in
[`scripts/SELECTION.json`](scripts/SELECTION.json), not applied by pattern.
v1.2.0 adds 20 analysis scripts (18 in `deconv/`, 2 in `fig_inputs/`) and
replaces the v1.1.0 figure subtree with 7 scripts that draw the current figures;
the superseded v1.1.0 figure scripts remain in git history at tag `v1.1.0`.

---

## Two implementation pitfalls, documented (retained module)

Both were found and fixed during preparation of v1.1.0, in the retained
`scripts/07_bulk_validation/` module; they are recorded here because either one
silently shifts the paired Δ of that module in its third decimal.

**1. Library size must be computed before collapsing duplicate gene symbols.**
Collapsing duplicate `hgnc_symbol` rows discards 12,873 of 45,473 rows (28.3%)
of counts and shrinks the size factor by 0.47%, inflating CPM uniformly. The
six score genes each have exactly one row, so gene values are unaffected — the
denominator is the *only* downstream effect. It changes the paired mean Δ from
−0.586858 (correct) to −0.586407.

**2. `DDLPS_sWD` is not `DDLPS_WD`.** The strict paired set requires a patient to
have both a genuine `DDLPS_WD` and a `DDLPS_DD` sample → n = 8. Folding
superficial well-differentiated components into the WD group yields n = 10, a
result **that manuscript never reports**. The R implementation previously
labelled the n=10 analysis "Main" and the n=8 analysis "Sensitivity"; the
priority is now reversed to match that manuscript.

---

## Cross-validation

`scripts/09_qc/assert_manuscript_numbers.py` reads the per-sample tables under
`results/` and checks three layers:

- **L1 — reported values**: every headline number that is a function of a
  per-sample table (correlation coefficients, group means, ranges, slopes, RMSE,
  Spearman coefficients) is recomputed from the table and must equal the value
  the manuscript prints, at the printed precision;
- **L2 — design counts and table agreement**: sample counts, cluster sizes, the
  72-mixture design (4 patients x 6 fractions x 3 replicates), the zero-fraction
  counts, and the identity of columns shared by two tables;
- **L3 — manuscript text** (optional, `--manuscript PATH`): the manuscript
  actually prints those numbers — guarding against the failure mode where the
  code is right and the text is wrong.

Model-based quantities (partial correlations, Cox models) are computed in
`scripts/01_analysis/deconv/s513_gates_tcga.R` and asserted inside
`scripts/02_figures/fig4/fig4.R`; the QC script does not refit them. The
assertion output prints one line per check in English and exits non-zero if any
check fails.

---

## Repository layout

```
scripts/
  00_repo_hygiene/check_hygiene.py            no manuscript/figures/snapshots tracked
  01_analysis/                                scrna/ tcga/ validation/ fetch/ caliber/
                                              deconv/ fig_inputs/
  02_figures/                                 fig1…fig6/ figS/ panel_manifest.csv README.md
  07_bulk_validation/                         retained module of the 2026-11 manuscript (not current)
  09_qc/assert_manuscript_numbers.py          three-layer assertion over results/
  SELECTION.json                              what the archive held, what was dropped, what v1.2.0 added
governance/
  analysis_plan/analysis_plan_v1.md           pre-registered analysis plan
  metadata_lock/                              frozen gene sets, sample manifests, annotations
  limitations/                                limitations register per analysis
  reproducibility_seeds.md                    seeds of the released scripts
reproducibility/session_info/                 environment of record + required_packages.txt
run_all.sh                                    assertions + hygiene
DATA_SOURCES.md                               dataset accessions and per-file provenance
PROVENANCE.md                                 how the commit history was reconstructed
```

---

## History

The commit history up to v1.1.0 is **reconstructed from file timestamps** — the
analysis predates any commit, so the history orders artefacts rather than
recording the work as it happened. v1.2.0 (2026-12-18) is a single commit on top
of v1.1.0; v1.2.1 (2026-12-19) adds the English-only language revision and its
wording polish. This is disclosed in full, including what could not be
recovered, in **[`PROVENANCE.md`](PROVENANCE.md)**. Please read it before
drawing conclusions from commit dates.

---

## A note on language

All comments, docstrings and console messages in the released code are in
**English**. Version 1.2.1 translated them from the original Chinese working
notes, rewrote internal review shorthand as plain English and applied a light
wording polish. Logic, variables, paths, algorithms and numeric results were
not changed. A few Chinese characters remain on purpose, where they are
functional data rather than prose: two input directory names and one
reference-heading pattern in `scripts/01_analysis/fetch/`.

If you are reviewing the code and a comment is unclear, please open an issue.
The analysis logic itself is language-independent, and the QC script prints its
assertions in English so the numbers can be checked without reading the code.

---

## Citation

If you use this code, please cite the manuscript (full citation to be added upon
publication) and this archive. The archive DOI is the **concept DOI**, which
resolves to the newest published version:

```
Xiao, W. (2026). Lipid metabolic signature marks adipocyte-like components and
metabolic heterogeneity in dedifferentiated liposarcoma (v1.2.1).
Zenodo. https://doi.org/10.5281/zenodo.23274039
```

BibTeX:

```bibtex
@software{xiao_lipidscore_ddlps_2026,
  author    = {Xiao, Weihua},
  title     = {Lipid metabolic signature marks adipocyte-like components and
               metabolic heterogeneity in dedifferentiated liposarcoma},
  year      = {2026},
  version   = {v1.2.1},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.23274039},
  url       = {https://doi.org/10.5281/zenodo.23274039}
}
```

`CITATION.cff` at the repository root carries the same metadata and can be read
directly by GitHub, Zenodo and reference managers.

## Contact

Corresponding author: **Weihua Xiao** — hua7708@126.com
