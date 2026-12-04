"""
Step 9 of 9: 09_group_volume_comparison.py
==========================================

Do hippocampal volumes differ between CN, MCI and AD, after controlling for age, sex and head size?
This script produces the paper's Figure 1 and the volume results in Section 4.2.

Syntax (run from the repository root, after step 8)
------
    python code/09_group_volume_comparison.py
    python code/09_group_volume_comparison.py --input PATH/ADNI_Participants.xlsx
    python code/09_group_volume_comparison.py --etiv PATH/head_size_scaling.csv --output FOLDER

Description
-----------
This is a volume-only analysis, separate from step 8 (08_biomarker_subfield_analysis.py). Because it does not use the
CSF biomarkers, it keeps every participant whose HippUnfold segmentation passed quality control,
including the participants who have no CSF measurements. That gives a larger sample (especially in
the AD group) than the biomarker analysis.

Who is included
  * HippUnfold code "PP" (segmentation passed in both hemispheres) and no QC note in column I.
  * Age, sex, group, all six volumes and head size present.
  * CSF values are NOT required.
  * sub-105 (AD, code "MP") is kept by team decision, as in the main analysis (FORCE_INCLUDE).

The model (one per region, ordinary least squares on the measured volume in mm^3)
        volume = b0 + b1*MCI + b2*AD + b3*age + b4*sex + b5*head size + error
  MCI and AD are 0/1 indicators, so b1 is the MCI - CN difference and b2 the AD - CN difference for
  people of the same age, sex and head size; b2 - b1 is the AD - MCI difference.

What is reported for each region
  * Adjusted mean volume of each group (all covariates held at the sample average) with 95% CI.
  * Overall group test: F-test of b1 = b2 = 0 ("do the three groups differ at all?").
  * Three pairwise differences (MCI - CN, AD - CN, AD - MCI) in mm^3 and as % of the reference
    group's mean, with 95% CI and t-test p-value.
  * Standardised difference d = difference / residual SD (a covariate-adjusted Cohen's d).
  * Benjamini-Hochberg FDR q-value (corrected p-value) across all 18 pairwise comparisons
    (6 regions x 3 pairs). The overall group F-test is FDR-corrected across the 6 regions. Only
    corrected values are used for significance, in the figure and in the summary; uncorrected
    p-values are kept in the tables (column names end in _uncorrected) for transparency.
  * Sensitivity: the same p-values with heteroscedasticity-robust (HC3) standard errors, because the
    groups differ in size and may differ in spread.
  * Assumption checks on the residuals: Shapiro-Wilk (normality) and Levene (equal spread by group).

Head size comes from data/derived/head_size_scaling.csv (step 7): the determinant of HippUnfold's
affine registration of each T1w scan to the CITI168 template (see 07_head_size_from_hippunfold.py).

Outputs in results/09_volume_comparison/ (aggregate, committed) unless --output is given:
  table_sample.csv            n, age, sex and head size per group
  adjusted_means.csv          adjusted mean volume per group and region, with 95% CI and overall F
  pairwise_differences.csv    18 pairwise differences with CI, d, p, robust p and FDR q
  assumption_checks.csv       residual normality and equal-variance tests per region
  group_volumes_results.xlsx  all of the above, one sheet each
  fig_group_volumes.png/.pdf  the figure
  results_summary.md          plain-language summary, regenerated on every run
Participant-level lists (git-ignored) in data/derived/volume_comparison/:
  included_participants.csv   who was analysed (ID, group, sex, age, head size, has_CSF)
  excluded_participants.csv   who was not, and why
"""
from __future__ import annotations

import argparse
import sys
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Shared settings (column letters, labels, figure style, sub-105 decision, head-size reader) come from
# the main analysis script, so both analyses always read the spreadsheet in exactly the same way.
# The step-8 file name starts with a digit, so it is loaded by path rather than with a plain import.
import importlib.util  # noqa: E402
_spec = importlib.util.spec_from_file_location(
    "biomarker_analysis", Path(__file__).resolve().parent / "08_biomarker_subfield_analysis.py")
main = importlib.util.module_from_spec(_spec)
sys.modules["biomarker_analysis"] = main
_spec.loader.exec_module(main)

GROUPS, REGIONS, VOLUME_UNITS = main.GROUPS, main.REGIONS, main.VOLUME_UNITS
COLOURS, SHAPES = main.GROUP_COLOURS, main.GROUP_MARKERS
COVARIATES = ["Age", "Sex_male", "eTIV"]
CONTRASTS = [("MCI", "CN"), ("AD", "CN"), ("AD", "MCI")]


# =====================================================================================================
# Step 9.1. Who is analysed
# =====================================================================================================
def select_participants(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    select_participants  Keep everyone who passed segmentation QC; CSF is not required.

    included, excluded = select_participants(df)

    Every reason that applies is recorded. sub-105 is kept as in the main analysis (FORCE_INCLUDE).
    """
    reasons = {}
    for _, r in df.iterrows():
        why = []
        code = r["HippUnfold"] if pd.notna(r["HippUnfold"]) else "missing"
        if code != "PP":
            why.append(f"Failed/flagged HippUnfold segmentation (code '{code}'"
                       + (f"; note: '{r['Notes']}')" if pd.notna(r["Notes"]) else ")"))
        elif pd.notna(r["Notes"]):
            why.append(f"HippUnfold 'PP' but QC note present: '{r['Notes']}'")
        if pd.isna(r["Age"]) or r["Sex"] not in ("M", "F") or r["Group"] not in GROUPS:
            why.append("Missing age, sex or diagnostic group")
        if any(pd.isna(r[v]) for v in REGIONS):
            why.append("Missing hippocampal volume")
        if r["ID"] in main.FORCE_INCLUDE:
            why = []
        if not why and pd.isna(r["eTIV"]):
            why.append("Missing head size (eTIV) in the head-size file")
        reasons[r["ID"]] = why
    df = df.copy()
    df["exclusion_reasons"] = df["ID"].map(lambda i: "; ".join(reasons[i]))
    df["note_on_inclusion"] = df["ID"].map(lambda i: main.FORCE_INCLUDE.get(i, ""))
    df["has_CSF"] = df[list(main.MARKERS)].notna().all(axis=1)
    return df[df.exclusion_reasons == ""].copy(), df[df.exclusion_reasons != ""].copy()


def describe(d: pd.DataFrame) -> pd.DataFrame:
    """describe  n, CSF availability, age, sex and head size per group, with descriptive p-values."""
    t = pd.DataFrame({
        "n": {g: str((d.Group == g).sum()) for g in GROUPS},
        "of whom with CSF": {g: str(int(d.loc[d.Group == g, "has_CSF"].sum())) for g in GROUPS},
        "Age, years, mean (SD)": {g: f"{d.loc[d.Group == g, 'Age'].mean():.1f} ({d.loc[d.Group == g, 'Age'].std():.1f})"
                                  for g in GROUPS},
        "Female, n (%)": {g: f"{(d.loc[d.Group == g, 'Sex'] == 'F').sum()} "
                             f"({100 * (d.loc[d.Group == g, 'Sex'] == 'F').mean():.0f}%)" for g in GROUPS},
        "Head scale (eTIV), mean (SD)": {g: f"{d.loc[d.Group == g, 'eTIV'].mean():.3f} "
                                            f"({d.loc[d.Group == g, 'eTIV'].std():.3f})" for g in GROUPS},
    }).T[GROUPS]
    t["p"] = ["", "",
              f"{stats.f_oneway(*[d.loc[d.Group == g, 'Age'] for g in GROUPS]).pvalue:.3f}",
              f"{stats.chi2_contingency(pd.crosstab(d.Group, d.Sex))[1]:.3f}",
              f"{stats.f_oneway(*[d.loc[d.Group == g, 'eTIV'] for g in GROUPS]).pvalue:.3f}"]
    return t


# =====================================================================================================
# Step 9.2. The models
# =====================================================================================================
def fit_region(d: pd.DataFrame, v: str):
    """fit_region  OLS of one volume on group indicators + age + sex + head size. Returns the fit and X."""
    X = np.column_stack([np.ones(len(d)), (d.Group == "MCI").astype(float), (d.Group == "AD").astype(float),
                         d[COVARIATES].to_numpy(float)])
    return sm.OLS(d[v].to_numpy(float), X).fit(), X


def compare_groups(d: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """
    compare_groups  Adjusted means, pairwise differences and assumption checks for every region.

    means, pairs, checks = compare_groups(d)
    """
    k = 3 + len(COVARIATES)
    pos = {"CN": None, "MCI": 1, "AD": 2}
    cov_means = d[COVARIATES].mean().to_numpy(float)
    m_rows, p_rows, c_rows = [], [], []
    for v, vlab in REGIONS.items():
        fit, X = fit_region(d, v)
        robust = fit.get_robustcov_results(cov_type="HC3")
        b, V, dfr = fit.params, fit.cov_params(), fit.df_resid
        tcrit = stats.t.ppf(0.975, dfr)
        sd_resid = np.sqrt(fit.scale)
        F = fit.f_test(np.eye(k)[[1, 2]])
        for g in GROUPS:
            L = np.r_[1, g == "MCI", g == "AD", cov_means].astype(float)
            est, se = L @ b, np.sqrt(L @ V @ L)
            m_rows.append({"region": vlab, "group": g, "n": int((d.Group == g).sum()),
                           "adjusted_mean_mm3": est, "ci95_low": est - tcrit * se, "ci95_high": est + tcrit * se,
                           "raw_mean_mm3": d.loc[d.Group == g, v].mean(),
                           "group_F": float(np.squeeze(F.fvalue)), "group_F_df": f"2, {int(dfr)}",
                           "group_F_p": float(F.pvalue)})
        for g1, g2 in CONTRASTS:
            L = np.zeros(k)
            if pos[g1]: L[pos[g1]] += 1
            if pos[g2]: L[pos[g2]] -= 1
            est, se = L @ b, np.sqrt(L @ V @ L)
            t = est / se
            se_r = np.sqrt(L @ robust.cov_params() @ L)
            p_rows.append({"region": vlab, "comparison": f"{g1} − {g2}", "difference_mm3": est,
                           "ci95_low": est - tcrit * se, "ci95_high": est + tcrit * se,
                           "percent_of_reference": 100 * est / d.loc[d.Group == g2, v].mean(),
                           "d_adjusted": est / sd_resid, "t": t, "df": int(dfr),
                           "p_uncorrected": 2 * stats.t.sf(abs(t), dfr),
                           "p_robust_HC3_uncorrected": 2 * stats.t.sf(abs(est / se_r), dfr)})
        res = fit.resid
        c_rows.append({"region": vlab, "n": len(d), "R2": fit.rsquared,
                       "shapiro_W": stats.shapiro(res).statistic, "shapiro_p": stats.shapiro(res).pvalue,
                       "levene_p": stats.levene(*[res[(d.Group == g).to_numpy()] for g in GROUPS]).pvalue,
                       "head_size_coef_p": fit.pvalues[5], "age_coef_p": fit.pvalues[3],
                       "sex_coef_p": fit.pvalues[4]})
    pairs = pd.DataFrame(p_rows)
    pairs["q_fdr"] = multipletests(pairs.p_uncorrected, method="fdr_bh")[1]
    pairs["q_fdr_robust"] = multipletests(pairs.p_robust_HC3_uncorrected, method="fdr_bh")[1]
    pairs["significant_fdr"] = pairs.q_fdr < 0.05
    means = pd.DataFrame(m_rows)
    # The overall group test is run once per region (6 tests), so it is FDR-corrected across regions too.
    per_region = means.drop_duplicates("region")[["region", "group_F_p"]]
    q = dict(zip(per_region.region, multipletests(per_region.group_F_p, method="fdr_bh")[1]))
    means = means.rename(columns={"group_F_p": "group_F_p_uncorrected"})
    means["group_F_q_fdr"] = means.region.map(q)
    return means, pairs, pd.DataFrame(c_rows)


def adjusted_points(d: pd.DataFrame) -> pd.DataFrame:
    """adjusted_points  Each volume shifted to the sample-average age, sex and head size (for plotting)."""
    out = d.copy()
    dev = d[COVARIATES].to_numpy(float) - d[COVARIATES].mean().to_numpy(float)
    for v in REGIONS:
        fit, _ = fit_region(d, v)
        out[v] = d[v].to_numpy(float) - dev @ fit.params[3:]
    return out


# =====================================================================================================
# Step 9.3. Figure
# =====================================================================================================
def plot(d: pd.DataFrame, means: pd.DataFrame, pairs: pd.DataFrame, out: Path) -> None:
    """
    plot  Boxplots of covariate-adjusted volume, one panel per region.

    Each box shows one group's volumes after adjusting every participant to the sample-average age, sex
    and head size (adjusted_points). The box spans the interquartile range (25th-75th percentile), the
    line inside is the median, the whiskers reach the most extreme values within 1.5 x IQR of the box,
    and every participant is drawn on top as a point. A white diamond marks the model's adjusted mean.
    Brackets mark pairwise differences that are significant after FDR correction (q < 0.05); the
    panel title gives the overall group test, FDR-corrected across the six regions.
    """
    pts = adjusted_points(d)
    rng = np.random.default_rng(600)
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 9))
    for ax, (v, vlab) in zip(axes.ravel(), REGIONS.items()):
        data = [pts.loc[pts.Group == g, v].to_numpy(float) for g in GROUPS]
        bp = ax.boxplot(data, positions=range(3), widths=0.55, patch_artist=True, showfliers=False,
                        medianprops=dict(color="black", lw=1.6),
                        whiskerprops=dict(color="#444", lw=1), capprops=dict(color="#444", lw=1),
                        boxprops=dict(lw=1, edgecolor="#444"))
        for box, g in zip(bp["boxes"], GROUPS):
            box.set_facecolor(matplotlib.colors.to_rgba(COLOURS[g], 0.25))
        for k, (g, y) in enumerate(zip(GROUPS, data)):
            ax.scatter(k + rng.uniform(-0.15, 0.15, len(y)), y, s=18, marker=SHAPES[g], color=COLOURS[g],
                       alpha=0.8, edgecolor="white", lw=0.4, zorder=3)
            m = means[(means.region == vlab) & (means.group == g)].adjusted_mean_mm3.iloc[0]
            ax.plot(k, m, "D", ms=7, mfc="white", mec="black", mew=1.2, zorder=4)
        lo, hi = pts[v].min(), pts[v].max()
        span = hi - lo
        sig = pairs[(pairs.region == vlab) & pairs.significant_fdr]
        for j, (_, r) in enumerate(sig.iterrows()):
            g1, g2 = r.comparison.split(" − ")
            x1, x2 = GROUPS.index(g2), GROUPS.index(g1)
            yb = hi + span * (0.08 + 0.13 * j)
            ax.plot([x1, x1, x2, x2], [yb - span * .025, yb, yb, yb - span * .025], color="black", lw=1)
            ax.text((x1 + x2) / 2, yb + span * .01, f"q {fmt_q(r.q_fdr, eq=True)}", ha="center", va="bottom")
        ax.set_ylim(lo - span * .06, hi + span * (0.10 + 0.13 * max(len(sig), 1)))
        q = means.loc[means.region == vlab, "group_F_q_fdr"].iloc[0]
        ax.set_title(f"{vlab}\ngroup effect: q {fmt_q(q, eq=True)}", fontweight="bold" if q < .05 else "normal")
        ax.set_xticks(range(3), [f"{g}\n(n = {(d.Group == g).sum()})" for g in GROUPS])
        ax.set_xlim(-.6, 2.6)
        ax.set_ylabel(f"Adjusted volume ({VOLUME_UNITS})")
        ax.grid(axis="y", color="#e6e6e6", lw=.6)
        ax.set_axisbelow(True)
    fig.suptitle("Hippocampal volume by diagnostic group, adjusted for age, sex and head size",
                 fontweight="bold", y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.text(0.02, -0.01, textwrap.fill(
        "Boxes: interquartile range of each group's volumes, adjusted to the sample-average age, sex and head size; "
        "line = median; whiskers = most extreme values within 1.5 × IQR; points = individual participants "
        "(CN circle, MCI square, AD triangle); white diamond = adjusted mean from the model. Brackets: pairwise "
        "differences significant after Benjamini–Hochberg FDR correction across all 18 comparisons. Panel titles: "
        "overall group test, FDR-corrected across the six regions. All q-values are corrected for multiple comparisons.", 125),
        ha="left", va="top")
    fig.savefig(out.with_suffix(".png")); fig.savefig(out.with_suffix(".pdf"))
    plt.close(fig)


# =====================================================================================================
# Step 9.4. Plain-language summary
# =====================================================================================================
def fmt_q(q: float, eq: bool = False) -> str:
    """fmt_q  Format a corrected p-value; values below 0.001 are written as '< 0.001'."""
    if q < 0.001:
        return "< 0.001"
    return f"= {q:.3f}" if eq else f"{q:.3f}"


def write_summary(path: Path, d, excl, sample, means, pairs, checks) -> None:
    n = {g: int((d.Group == g).sum()) for g in GROUPS}
    L = ["# Group comparison of hippocampal volumes (generated automatically)\n",
         "Adjusted for age, sex and head size. Every participant who passed HippUnfold QC is included, "
         "whether or not they have CSF data.\n",
         "## Sample\n",
         f"* Analysed: {len(d)} participants (CN {n['CN']}, MCI {n['MCI']}, AD {n['AD']}); "
         f"{int(d.has_CSF.sum())} of them also have CSF data.",
         f"* Excluded: {len(excl)} (list with reasons in `data/derived/volume_comparison/excluded_participants.csv`, not shared).\n",
         sample.to_markdown(), "",
         "## Pairwise differences (adjusted for age, sex and head size)\n",
         "Report the FDR-corrected q (corrected p-value). The uncorrected p is listed only for transparency.\n",
         "| Region | Comparison | Difference, mm³ [95% CI] | % of reference | d | q (FDR-corrected) | robust q (FDR-corrected) | uncorrected p |",
         "|---|---|---|---|---|---|---|---|"]
    for _, r in pairs.iterrows():
        star = " **" if r.significant_fdr else ""
        L.append(f"| {r.region} | {r.comparison} | {r.difference_mm3:.0f} [{r.ci95_low:.0f}, {r.ci95_high:.0f}] | "
                 f"{r.percent_of_reference:.1f}% | {r.d_adjusted:.2f} | {fmt_q(r.q_fdr)}{star} | "
                 f"{fmt_q(r.q_fdr_robust)} | {r.p_uncorrected:.4f} |")
    L += ["", "## Overall group effect per region (F-test, FDR-corrected across the 6 regions)\n",
          "| Region | F | q (FDR-corrected) | uncorrected p |", "|---|---|---|---|"]
    for _, r in means.drop_duplicates("region").iterrows():
        L.append(f"| {r.region} | F({r.group_F_df}) = {r.group_F:.2f} | {fmt_q(r.group_F_q_fdr)} | {r.group_F_p_uncorrected:.4f} |")
    sig = pairs[pairs.significant_fdr]
    L += ["", "** significant after FDR (q < 0.05). Negative difference = first group smaller.\n",
          "## In plain words\n"]
    if len(sig):
        for _, r in sig.iterrows():
            g1, g2 = r.comparison.split(" − ")
            L.append(f"* {r.region}: {g1} was {abs(r.difference_mm3):.0f} mm³ ({abs(r.percent_of_reference):.0f}%) "
                     f"{'smaller' if r.difference_mm3 < 0 else 'larger'} than {g2} (q {fmt_q(r.q_fdr, eq=True)}).")
    else:
        L.append("* No pairwise difference survived FDR correction.")
    L += ["", "## Assumption checks\n", checks.round(3).to_markdown(index=False), "",
          "Shapiro p < 0.05 means the residuals are not perfectly normal; with these sample sizes the t-tests "
          "are fairly robust to this. Levene p < 0.05 means the groups differ in spread; the robust (HC3) "
          "q-values guard against this. Where both versions agree, the conclusion does not depend on these "
          "assumptions."]
    path.write_text("\n".join(L), encoding="utf-8")


# =====================================================================================================
# Main
# =====================================================================================================
def main_cli() -> None:
    repo = Path(__file__).resolve().parents[1]
    private = repo / "data" / "derived"
    ap = argparse.ArgumentParser(description="Group comparison of hippocampal volumes (age, sex, head size).")
    ap.add_argument("--input", type=Path, default=repo / "data" / "raw" / "ADNI_Participants.xlsx")
    ap.add_argument("--sheet", default="Master_Key")
    ap.add_argument("--etiv", type=Path, default=private / "head_size_scaling.csv")
    ap.add_argument("--output", type=Path, default=repo / "results" / "09_volume_comparison")
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    df = main.load_participants(args.input, args.sheet)
    etiv, key = main.load_etiv(args.etiv)
    df = df.merge(etiv, on=key, how="left")
    d, excl = select_participants(df)
    n = d.Group.value_counts()
    print(f"\nStep 9.1: {len(d)} analysed (CN {n.get('CN', 0)}, MCI {n.get('MCI', 0)}, AD {n.get('AD', 0)}); "
          f"{int(d.has_CSF.sum())} with CSF; {len(excl)} excluded.")

    sample = describe(d)
    means, pairs, checks = compare_groups(d)
    print(f"Step 9.2: {int(pairs.significant_fdr.sum())} of 18 pairwise differences significant after FDR.")
    for _, r in pairs[pairs.significant_fdr].iterrows():
        print(f"   {r.region:<18} {r.comparison:<9} {r.difference_mm3:7.0f} mm3  q (FDR) {fmt_q(r.q_fdr, eq=True)}")

    o = args.output
    p = private / "volume_comparison"                    # participant-level lists stay out of git
    p.mkdir(parents=True, exist_ok=True)
    d[["ID", "Group", "Sex", "Age", "eTIV", "has_CSF", "note_on_inclusion"]].to_csv(p / "included_participants.csv", index=False)
    excl[["ID", "Group", "HippUnfold", "Notes", "exclusion_reasons"]].to_csv(p / "excluded_participants.csv", index=False)
    sample.to_csv(o / "table_sample.csv")
    means.to_csv(o / "adjusted_means.csv", index=False, float_format="%.6g")
    pairs.to_csv(o / "pairwise_differences.csv", index=False, float_format="%.6g")
    checks.to_csv(o / "assumption_checks.csv", index=False, float_format="%.6g")
    with pd.ExcelWriter(o / "group_volumes_results.xlsx") as xw:
        sample.to_excel(xw, sheet_name="Sample")
        means.to_excel(xw, sheet_name="Adjusted_means", index=False)
        pairs.to_excel(xw, sheet_name="Pairwise_differences", index=False)
        checks.to_excel(xw, sheet_name="Assumption_checks", index=False)
    plot(d, means, pairs, o / "fig_group_volumes")
    write_summary(o / "results_summary.md", d, excl, sample, means, pairs, checks)
    print(f"Step 9.3: tables, figure and summary written to {o}")


if __name__ == "__main__":
    main_cli()
