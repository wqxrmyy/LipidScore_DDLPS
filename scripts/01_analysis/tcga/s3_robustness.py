# -*- coding: utf-8 -*-
"""
S3 · Specification Robustness Grid
--------------------------------------------------------------------------
The manuscript does not provide an intermediary analysis code, so its conclusion that "no intermediary was detected" cannot be reproduced.
This script enumerates reasonable specifications on the same set of original data and tests the sensitivity analysis of the conclusions to the specifications——
This is necessary to determine whether a negative assertion is available.

Enumerated dimensions:
  X form: Continuous (z) / Median split High-Low
  M Normalization: Yes/No
  Covariates: None / Age / Age + Gender
  Indirect effect: coefficient product a*b / coefficient difference c-c'
  CI method: Percentile method/BCa
"""
import sys
import os
import json
import itertools
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s3_mediation import load_data, ols_fit, cox_fit, pct_ci

OUT = os.path.join(os.environ.get("LPS_WORK_ROOT", "."), "_work")
SEED = 20260917
NBOOT = 1000


def zs(v):
    v = np.asarray(v, float)
    s = v.std(ddof=1)
    return (v - v.mean()) / s if s > 0 else v - v.mean()


def fit_mediation(X, M, t, d, covs=None, pt="prod"):
    """Returns (a, b, c, cprime, nie). X/M are already preprocessed per the specification."""
    C = np.zeros((len(X), 0)) if covs is None else np.asarray(covs, float)
    if C.ndim == 1:
        C = C[:, None]
    # a path
    ab, _ = ols_fit(M, np.column_stack([X, C]))
    a = ab[1]
    # b path (X + M + covariates)
    bb, _, _, _ = cox_fit(np.column_stack([X, M, C]), t, d)
    b, cprime = bb[1], bb[0]
    # Total effect (X + covariates)
    cb, _, _, _ = cox_fit(np.column_stack([X, C]), t, d)
    c = cb[0]
    nie = a * b if pt == "prod" else (c - cprime)
    return a, b, c, cprime, nie


def bca_ci(theta_hat, boot_vals, jack_vals, alpha=0.05):
    """BCa interval."""
    b = np.asarray(boot_vals, float)
    b = b[np.isfinite(b)]
    j = np.asarray(jack_vals, float)
    j = j[np.isfinite(j)]
    if b.size < 20 or j.size < 3:
        return pct_ci(b, 100 * alpha / 2, 100 * (1 - alpha / 2))
    from scipy import stats as st
    prop = np.mean(b < theta_hat)
    prop = min(max(prop, 1.0 / (b.size + 1)), 1 - 1.0 / (b.size + 1))
    z0 = st.norm.ppf(prop)
    jm = j.mean()
    num = np.sum((jm - j) ** 3)
    den = 6.0 * (np.sum((jm - j) ** 2)) ** 1.5
    a_hat = num / den if den > 0 else 0.0
    zl, zu = st.norm.ppf(alpha / 2), st.norm.ppf(1 - alpha / 2)

    def adj(z):
        return st.norm.cdf(z0 + (z0 + z) / (1 - a_hat * (z0 + z)))
    pl, pu = adj(zl), adj(zu)
    return float(np.percentile(b, 100 * pl)), float(np.percentile(b, 100 * pu))


def main():
    df = load_data()
    t = df["time"].values.astype(float)
    d = df["event"].values.astype(float)
    n = len(df)
    # load_data does not take age/sex, it is filled directly from the clinical table here.
    clin = pd.read_csv(os.path.join(
        os.path.join(os.environ.get("LPS_DATA_ROOT", "."), "1"), "data", "results",
        "03_clinical_outcomes.csv"), index_col=0)
    clin = clin.loc[df.index]
    age = pd.to_numeric(clin["Age"], errors="coerce").values
    gender = (clin["Gender"].astype(str).str.lower() == "male").astype(float).values
    rng = np.random.default_rng(SEED)

    rows = []
    specs = list(itertools.product(
        ["continuous", "median_split"],   # X form
        ["M_std", "M_raw"],               # M Standardization
        ["none", "age", "age+sex"],       # covariates
    ))
    for mediator in ("PPARG", "CD36"):
        Mraw = df[mediator].values
        print("=" * 78)
        print("mediator = %s" % mediator)
        print("%-14s %-8s %-10s %-10s %-22s %-7s %s"
              % ("X form", "M", "covariates", "Effect definition", "NIE 95%CI", "PM", "in conclusion"))
        print("-" * 78)
        for xmode, mmode, covmode in specs:
            Xb = zs(df["X"].values) if xmode == "continuous" else \
                (df["X"].values > np.median(df["X"].values)).astype(float)
            M = zs(Mraw) if mmode == "M_std" else Mraw - Mraw.mean()
            covs = {"none": None,
                    "age": age - np.nanmean(age),
                    "age+sex": np.column_stack([age - np.nanmean(age), gender])}[covmode]
            # point estimate + jackknife + bootstrap
            a, b, c, cp, nie = fit_mediation(Xb, M, t, d, covs)
            boot = []
            for _ in range(NBOOT):
                idx = rng.integers(0, n, n)
                try:
                    _, _, _, _, v = fit_mediation(Xb[idx], M[idx], t[idx], d[idx],
                                                  None if covs is None else covs[idx])
                    if np.isfinite(v):
                        boot.append(v)
                except Exception:
                    continue
            jack = []
            for i in range(n):
                keep = np.ones(n, bool)
                keep[i] = False
                try:
                    _, _, _, _, v = fit_mediation(Xb[keep], M[keep], t[keep], d[keep],
                                                  None if covs is None else covs[keep])
                    jack.append(v)
                except Exception:
                    continue
            lo_p, hi_p = pct_ci(np.asarray(boot))
            lo_b, hi_b = bca_ci(nie, boot, jack)
            sig = (lo_b > 0 or hi_b < 0)
            pm = nie / c if c != 0 else np.nan
            print("%-14s %-8s %-10s %-10s [%+.3f, %+.3f]  %+7.0f%%  %s"
                  % (xmode, mmode, covmode, "a*b",
                     lo_p, hi_p, 100 * pm,
                     "Significantly" if sig else "Not significant (including 0)"))
            rows.append({"mediator": mediator, "x_mode": xmode, "m_mode": mmode,
                         "covariates": covmode, "effect_def": "a*b",
                         "a": a, "b": b, "c": c, "cprime": cp, "nie": nie, "pm": pm,
                         "ci_pct_lo": lo_p, "ci_pct_hi": hi_p,
                         "ci_bca_lo": lo_b, "ci_bca_hi": hi_b,
                         "significant_bca": bool(sig),
                         "significant_pct": bool(lo_p > 0 or hi_p < 0)})

        # Effect definition: coefficient difference
        Xb = zs(df["X"].values)
        M = zs(Mraw)
        a, b, c, cp, nie = fit_mediation(Xb, M, t, d, None, pt="diff")
        boot = []
        for _ in range(NBOOT):
            idx = rng.integers(0, n, n)
            try:
                _, _, _, _, v = fit_mediation(Xb[idx], M[idx], t[idx], d[idx], None,
                                              pt="diff")
                if np.isfinite(v):
                    boot.append(v)
            except Exception:
                continue
        lo_p, hi_p = pct_ci(np.asarray(boot))
        pm = nie / c if c != 0 else np.nan
        print("%-14s %-8s %-10s %-10s [%+.3f, %+.3f]  %+7.0f%%  %s"
              % ("continuous", "M_std", "none", "c-c'", lo_p, hi_p, 100 * pm,
                 "Significantly" if (lo_p > 0 or hi_p < 0) else "Not significant (including 0)"))
        rows.append({"mediator": mediator, "x_mode": "continuous", "m_mode": "M_std",
                     "covariates": "none", "effect_def": "c-c'",
                     "nie": nie, "pm": pm, "ci_pct_lo": lo_p, "ci_pct_hi": hi_p,
                     "significant_pct": bool(lo_p > 0 or hi_p < 0)})
        print()

    # ---- Additional review: PPARG "Independent Prognosis" asserts whether P=0.019 is attainable ----
    print("=" * 78)
    print("Additional check: manuscript 3.6 states \"high expression of PPARG was independently "
          "associated with poor survival (P=0.019)\"")
    print("-" * 78)
    pp = df["PPARG"].values
    for cut_name, grp in [
        ("Median split", (pp > np.median(pp)).astype(float)),
        ("tertile high (top 1/3)", (pp > np.percentile(pp, 66.667)).astype(float)),
        ("Continuous(z)", zs(pp)),
    ]:
        for adj_name, C in [("Not adjusted", np.zeros((n, 0))),
                            ("Adjusted score", zs(df["X"].values)[:, None]),
                            ("Adjusted score + age", np.column_stack([zs(df["X"].values),
                                                        age - np.nanmean(age)]))]:
            Xd = grp[:, None] if cut_name != "Continuous(z)" else grp[:, None]
            bb, se, _, _ = cox_fit(np.column_stack([Xd, C]) if C.shape[1] else Xd, t, d)
            from scipy import stats as st
            p = 2 * (1 - st.norm.cdf(abs(bb[0] / se[0])))
            print("  %-12s / %-14s HR = %.3f (%.3f-%.3f)  P = %.4f"
                  % (cut_name, adj_name, np.exp(bb[0]),
                     np.exp(bb[0] - 1.96 * se[0]), np.exp(bb[0] + 1.96 * se[0]), p))
    print()
    from s3_mediation import logrank
    print("Median split log-rank P = %.4f (data comes with"
          "PPARG_CD36_analysis_stats.csv records chi-sq=2.87, P=0.0901)"
          % logrank(t, d, (pp > np.median(pp)).astype(int)))
    print("Conclusion: Among the 9 combinations of three cut points × three adjustment methods, the minimum P value is as shown above;"
          "The manuscript's P=0.019 needs to be stated separately.")

    pd.DataFrame(rows).to_csv(os.path.join(OUT, "s3_robustness.csv"),
                              index=False, encoding="utf-8-sig")
    print("\n-> grid results written to s3_robustness.csv")


if __name__ == "__main__":
    main()
