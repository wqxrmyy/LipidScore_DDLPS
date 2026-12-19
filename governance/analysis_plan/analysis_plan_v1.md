# Analysis plan (pre-registered, locked before execution)

## Primary endpoints
1. Difference of the lipid-metabolism score between WD and DD tissue (GSE221492 bulk)
2. Distribution of the score across single-cell subsets (GSE221493 scRNA)
3. Uncoupling of the PPARG2 target-gene programme from the score

## Secondary endpoints
1. Whether differences in cell composition drive the bulk score difference
2. Activity of the TGF-β pathway in the DD microenvironment
3. Direction of change of PPARG2 target genes in the trajectory analysis

## Statistical methods
- bulk: paired Wilcoxon (WD vs DD pairs)
- scRNA: AUCell score + mixed-effects model
- multiple comparisons: BH correction

## Stopping rules
- If WD and DD samples remain completely separated after Harmony correction → do not force a merge; analyse strata separately
- If a gene has dropout > 80% in scRNA → trigger a limitation record; do not remove it silently

## Version
- version: v1
- locked_at: "YYYY-MM-DD"
