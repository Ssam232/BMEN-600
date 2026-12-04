"""
Step 8 of 9: 08_biomarker_subfield_analysis.py
===============================================

CSF biomarkers versus hippocampal subfield volumes in CN, MCI and AD (ADNI3, HippUnfold).
This script produces the paper's primary result (Figure 2 heatmap, Table 1 counts, Section 4.3).

Research question
-----------------
Do CSF Abeta42, t-tau and p-tau181 levels correlate with hippocampal subfield volumes, and do these
associations differ among cognitively normal (CN) individuals, individuals with mild cognitive
impairment (MCI) and individuals with Alzheimer's disease (AD)?

Syntax (run from the repository root)
------
    python code/08_biomarker_subfield_analysis.py
    python code/08_biomarker_subfield_analysis.py --input PATH/TO/ADNI_Participants.xlsx
    python code/08_biomarker_subfield_analysis.py --n-boot 5000 --seed 600
    python code/08_biomarker_subfield_analysis.py --etiv data/derived/head_size_scaling.csv
    python code/08_biomarker_subfield_analysis.py --no-etiv          (age and sex only; sensitivity check)

Description
-----------
The script runs the whole analysis from one spreadsheet and writes every table, figure and log the
team needs into an output folder. It is organised in nine sub-steps (8.1-8.9); each step is a function below and
each function has its own documentation block.

    8.1  load_participants      Read the sheet, using the column letters the team specified.
    8.2  apply_exclusions       Keep HippUnfold "PP" scans with no QC note and all three CSF values.
    8.3  describe_sample        Table 1: n, age, sex and CSF medians per group.
    8.4  within_group_partial_spearman
                                Partial Spearman correlation of every biomarker with every volume,
                                inside each group, adjusted for age and sex, with 95% CIs.
    8.5  add_fdr                Benjamini-Hochberg false-discovery-rate correction.
    8.6  interaction_tests      Does the biomarker-volume association differ between groups?
                                (rank-based regression with a biomarker x group interaction)
    8.7  group_difference_bootstrap
                                Difference in partial rho between each pair of groups (Fisher z-test
                                with FDR, plus a bootstrap 95% CI).
    8.9  adjusted_group_comparison
                                Do CN, MCI and AD differ in volume once age, sex, head size AND the
                                CSF biomarkers are accounted for? (linear models A and B)
    8.8  figures + report       Fig 1 heatmap (numbers only where p < 0.05); Fig 2 forest plot
                                comparing the groups' correlations; Fig 3 group volumes before and
                                after accounting for the biomarkers; Figs 4-6 every association as
                                covariate-adjusted ranks; Figs S2-S4 the same data in measured units;
                                Fig S1 only for FDR-significant pairs. Excel workbook, exclusion list
                                and a plain-language results summary.

Input arguments
---------------
--input   Path to ADNI_Participants.xlsx. Default: data/raw/ADNI_Participants.xlsx
          (ADNI data are never committed to GitHub).
--sheet   Worksheet to read. Default: "Master_Key".
--output  Folder for results. Default: results/08_biomarker_analysis/.
--n-boot  Number of bootstrap resamples. Default: 5000.
--seed    Random seed, so every run gives identical numbers. Default: 600.
--fdr-q   FDR threshold. Default: 0.05.
--etiv    Head-size file. Three formats are accepted:
            * data/derived/head_size_scaling.csv (columns ID,eTIV), made by step 7
              (07_head_size_from_hippunfold.py) from HippUnfold's own registration logs;
            * ADNI "UCSF - Cross-Sectional FreeSurfer (7.x)" table (UCSFFSX7_*.csv);
            * any CSV with columns ImageID,eTIV.
          If omitted, the newest UCSFFSX7*.csv in data/raw/ is used when present, otherwise
          data/derived/head_size_scaling.csv. Head size is matched by study ID (column D) or image ID
          (column A) and added as a third covariate.
--no-etiv Ignore every head-size file and adjust for age and sex only.

Spreadsheet columns used (Master_Key sheet)
-------------------------------------------
    D  ID           study ID (sub-001 ...)
    E  Group        CN / MCI / AD
    F  Sex          M / F
    G  Age          years
    H  HippUnfold   segmentation QC code ("PP" = passed both hemispheres; "F" = failed; others = flagged)
    I  Notes        QC note; any note on a "PP" scan excludes it
    J  ABETA42      CSF Abeta42 (pg/mL)
    K  TAU          CSF total tau (pg/mL)
    L  PTAU         CSF p-tau181 (pg/mL)
    M  TotalHC      whole hippocampus volume (mm^3, mean of left and right)
    N  Sub          subiculum
    O  CA1
    P  CA2
    Q  CA3
    R  CA4+DG       CA4 + dentate gyrus

Output folder layout
--------------------
    results/08_biomarker_analysis/          (aggregate results, committed)
      results_summary.md   plain-language summary, rewritten on every run
      tables/              table1_sample.csv, within_group_correlations.csv, interaction_tests.csv,
                           group_differences_rho.csv, group_volumes_*.csv, all_results.xlsx
      figures/             fig1_heatmap (paper Figure 2), fig1_heatmap_significant_only,
                           fig2-fig6, figS2-figS4 (PNG and PDF)
    data/derived/exclusions/                (participant-level, git-ignored)
      excluded_participants.csv, included_participants.csv

Requirements
------------
Python >= 3.10, numpy, pandas, scipy, statsmodels, matplotlib, openpyxl.
Figures use Times New Roman 12 pt. If Times New Roman is not installed (e.g. some Linux machines) the
metric-compatible "Liberation Serif" is used, which has identical letter widths.

Authors / AI statement
----------------------
Written with Claude (Anthropic, model claude-opus-5-5) for BMEN 600 Group 13. Every number the
script reports is computed from the spreadsheet at run time; nothing is typed in by hand.
"""

# =====================================================================================================
# 0. Imports and global settings
# =====================================================================================================
from __future__ import annotations

import argparse
import textwrap
import warnings
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # draw straight to files; no window needs to open
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from matplotlib import font_manager
from matplotlib.colors import TwoSlopeNorm
from scipy import stats
from statsmodels.stats.anova import anova_lm
from statsmodels.stats.multitest import multipletests

# ---- What is analysed -------------------------------------------------------------------------------
GROUPS = ["CN", "MCI", "AD"]                       # order used in every table and figure
MARKERS = {                                         # spreadsheet column -> label used in outputs
    "ABETA42": "Aβ42",
    "TAU": "t-tau",
    "PTAU": "p-tau181",
}
REGIONS = {                                         # spreadsheet column -> label used in outputs
    "TotalHC": "Whole hippocampus",
    "Sub": "Subiculum",
    "CA1": "CA1",
    "CA2": "CA2",
    "CA3": "CA3",
    "CA4+DG": "CA4 + DG",
}
CSF_UNITS = "pg/mL"
VOLUME_UNITS = "mm³"

# Column letters given by the team (Excel letters -> zero-based positions)
COLUMN_LETTERS = {
    "ImageID": "A", "ID": "D", "Group": "E", "Sex": "F", "Age": "G", "HippUnfold": "H", "Notes": "I",
    "ABETA42": "J", "TAU": "K", "PTAU": "L",
    "TotalHC": "M", "Sub": "N", "CA1": "O", "CA2": "P", "CA3": "Q", "CA4+DG": "R",
}

# Participants kept even though their QC code is not "PP" (team decision, recorded in the output).
FORCE_INCLUDE = {"sub-105": "Team decision: AD participant kept despite HippUnfold code 'MP' "
                            "(note: 'Left looks wonky')."}

COVARIATES = ["Age", "Sex_male"]   # every correlation and model is adjusted for these
ETIV_SOURCE = [""]                 # filled in by main(): plain-language source of the head-size values
#                                    ("eTIV" is appended automatically when a head-size file is given)


def adjusted_for() -> str:
    """Text naming the covariates in use, for figure labels: 'age and sex' or 'age, sex and head size'."""
    return "age, sex and head size" if "eTIV" in COVARIATES else "age and sex"


# =====================================================================================================
# Step 8.1b. Head size (eTIV): HippUnfold affine head scale or ADNI UCSF FreeSurfer table (optional)
# =====================================================================================================
def load_etiv(path: Path) -> pd.DataFrame:
    """
    load_etiv  Read a head-size value (eTIV) for each participant or MRI scan.

    etiv, key = load_etiv(path)

    Accepts any of
      * data/derived/head_size_scaling.csv from 07_head_size_from_hippunfold.py: columns ID (sub-XXX) and
        eTIV (head scale = determinant of HippUnfold's affine registration to the CITI168 template).
      * the ADNI table "UCSF - Cross-Sectional FreeSurfer (7.x)" (UCSFFSX7_*.csv; download from
        IDA: Search & Download > Study Files > Imaging > MR Image Analysis). Columns used:
        IMAGEUID (image ID without the leading "I") and ST10CV (FreeSurfer intracranial volume, mm^3).
        Rows whose OVERALLQC is "Fail" are dropped when that column exists.
      * or a simple CSV with columns ImageID (e.g. I1190623) and eTIV.
    Returns the table (columns <key>, eTIV) and the key used to match it: "ID" or "ImageID". If one
    key has several rows (e.g. reprocessed runs), the most recent row (last in the file) is kept.
    """
    e = pd.read_csv(path)
    if {"ID", "eTIV"} <= set(e.columns):
        e = e[["ID", "eTIV"]].copy()
        e["ID"] = e["ID"].astype(str).str.strip()
        return e.drop_duplicates("ID", keep="last"), "ID"
    if {"IMAGEUID", "ST10CV"} <= set(e.columns):
        if "OVERALLQC" in e.columns:
            e = e[e["OVERALLQC"].astype(str).str.strip().str.lower() != "fail"]
        e = e.dropna(subset=["IMAGEUID", "ST10CV"])
        e = pd.DataFrame({"ImageID": "I" + e["IMAGEUID"].astype("int64").astype(str),
                          "eTIV": pd.to_numeric(e["ST10CV"], errors="coerce")})
    elif {"ImageID", "eTIV"} <= set(e.columns):
        e = e[["ImageID", "eTIV"]].copy()
        e["ImageID"] = e["ImageID"].astype(str).str.strip()
    else:
        raise ValueError(f"{path.name}: need columns ID + eTIV, IMAGEUID + ST10CV (UCSF FreeSurfer "
                         "table) or ImageID + eTIV")
    return e.drop_duplicates("ImageID", keep="last"), "ImageID"
MIN_N = 6                          # smallest group size for which a correlation is computed

# ---- Figure style: Times New Roman, 12 pt, publication layout ---------------------------------------
_available = {f.name for f in font_manager.fontManager.ttflist}
SERIF = next((f for f in ("Times New Roman", "Liberation Serif", "Times", "Nimbus Roman")
              if f in _available), "serif")
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": [SERIF],
    "mathtext.fontset": "custom",
    "mathtext.rm": SERIF, "mathtext.it": f"{SERIF}:italic", "mathtext.bf": f"{SERIF}:bold",
    "font.size": 12, "axes.titlesize": 12, "axes.labelsize": 12,
    "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12, "figure.titlesize": 12,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.dpi": 600, "savefig.bbox": "tight", "pdf.fonttype": 42, "svg.fonttype": "none",
})
GROUP_COLOURS = {"CN": "#1F5FA8", "MCI": "#C9822B", "AD": "#9E2A2B"}


# =====================================================================================================
# Step 8.1. Load the spreadsheet
# =====================================================================================================
def letter_to_index(letter: str) -> int:
    """Convert an Excel column letter ('A', 'B', ..., 'AA') to a zero-based column position."""
    idx = 0
    for ch in letter.upper():
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return idx - 1


def load_participants(path: Path, sheet: str) -> pd.DataFrame:
    """
    load_participants  Read the participant sheet using the team's column letters.

    df = load_participants(path, sheet)

    The sheet is read by column *position* (letters D-R), not by header text, so a renamed header
    cannot silently change which data are analysed. The header text found in each position is
    printed so it can be checked by eye.

    Cleaning done here:
      * HippUnfold codes and notes are stripped of spaces (one cell reads " PP").
      * Empty notes become missing values; a note that is only spaces counts as no note.
      * Sex is recoded to Sex_male (1 = male, 0 = female) so it can be a numeric covariate.
    """
    raw = pd.read_excel(path, sheet_name=sheet, header=0)
    df = pd.DataFrame()
    print("Columns read from the spreadsheet (letter -> header found -> name used):")
    for name, letter in COLUMN_LETTERS.items():
        pos = letter_to_index(letter)
        print(f"   {letter:>2} -> {str(raw.columns[pos]):<12} -> {name}")
        df[name] = raw.iloc[:, pos]

    df["ID"] = df["ID"].astype(str).str.strip()
    df["ImageID"] = df["ImageID"].astype(str).str.strip()
    df["Group"] = df["Group"].astype(str).str.strip().str.upper()
    df["Sex"] = df["Sex"].astype(str).str.strip().str.upper()
    df["HippUnfold"] = df["HippUnfold"].astype("string").str.strip()
    df["Notes"] = df["Notes"].astype("string").str.strip().replace("", pd.NA)
    df["Sex_male"] = (df["Sex"] == "M").astype(int)
    for c in ["Age", *MARKERS, *REGIONS]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


# =====================================================================================================
# Step 8.2. Exclusions
# =====================================================================================================
def apply_exclusions(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    apply_exclusions  Split participants into an analysis sample and an exclusion list.

    included, excluded = apply_exclusions(df)

    Rules, applied to every participant (all reasons that apply are recorded, not just the first):
      1. Segmentation: the HippUnfold code must be "PP" (passed, both hemispheres).
         "F" = failed; "PF", "PM", "MP", "MM", "X" = failed, uncertain or not found.
      2. QC note: a "PP" scan with any note in column I is excluded (the note signals doubt).
      3. CSF: Abeta42, t-tau and p-tau181 must all be present.
      4. Missing age, sex or group would also exclude a participant (none expected).
    Exception: participants listed in FORCE_INCLUDE are kept if they have complete CSF values; the
    reason is written into the included list so the decision stays visible.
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
        missing = [MARKERS[m] for m in MARKERS if pd.isna(r[m])]
        if missing:
            why.append("Missing CSF value(s): " + ", ".join(missing))
        if pd.isna(r["Age"]) or r["Sex"] not in ("M", "F") or r["Group"] not in GROUPS:
            why.append("Missing age, sex or diagnostic group")
        if any(pd.isna(r[v]) for v in REGIONS):
            why.append("Missing hippocampal volume")
        # Head size is only looked up for otherwise-eligible participants, so it is listed as a
        # reason only when nothing else already excludes the participant.
        if "eTIV" in df.columns and pd.isna(r["eTIV"]) and not why and r["ID"] not in FORCE_INCLUDE:
            why.append("Missing head size (eTIV) in the head-size file")
        if r["ID"] in FORCE_INCLUDE and not missing:
            why = []  # team override (see FORCE_INCLUDE)
        reasons[r["ID"]] = why

    df = df.copy()
    df["exclusion_reasons"] = df["ID"].map(lambda i: "; ".join(reasons[i]))
    df["note_on_inclusion"] = df["ID"].map(lambda i: FORCE_INCLUDE.get(i, ""))
    excluded = df[df["exclusion_reasons"] != ""].copy()
    included = df[df["exclusion_reasons"] == ""].copy()

    def category(text: str) -> str:
        seg = "segmentation" in text or "QC note" in text
        csf = "CSF" in text
        return ("Segmentation/QC + missing CSF" if seg and csf else
                "Segmentation/QC" if seg else "Missing CSF" if csf else "Other")
    excluded["exclusion_category"] = excluded["exclusion_reasons"].map(category)
    return included, excluded


# =====================================================================================================
# Step 8.3. Sample description (Table 1)
# =====================================================================================================
def describe_sample(d: pd.DataFrame) -> pd.DataFrame:
    """
    describe_sample  Table 1 of the analysis sample, one column per group.

    Rows: n, age mean (SD), females n (%), and median [IQR] of each CSF biomarker and volume.
    Group differences are tested with Kruskal-Wallis (continuous) and chi-square (sex); these are
    descriptive only.
    """
    def med_iqr(x):
        q1, q2, q3 = np.nanpercentile(x, [25, 50, 75])
        return f"{q2:.1f} [{q1:.1f}, {q3:.1f}]"

    rows = {}
    rows["n"] = {g: str((d.Group == g).sum()) for g in GROUPS}
    rows["Age, years, mean (SD)"] = {g: f"{d.loc[d.Group == g, 'Age'].mean():.1f} "
                                        f"({d.loc[d.Group == g, 'Age'].std():.1f})" for g in GROUPS}
    rows["Female, n (%)"] = {g: f"{(d.loc[d.Group == g, 'Sex'] == 'F').sum()} "
                                f"({100 * (d.loc[d.Group == g, 'Sex'] == 'F').mean():.0f}%)" for g in GROUPS}
    for m, lab in MARKERS.items():
        rows[f"CSF {lab}, {CSF_UNITS}, median [IQR]"] = {g: med_iqr(d.loc[d.Group == g, m]) for g in GROUPS}
    for v, lab in REGIONS.items():
        rows[f"{lab} volume, {VOLUME_UNITS}, median [IQR]"] = {g: med_iqr(d.loc[d.Group == g, v]) for g in GROUPS}
    if "eTIV" in d.columns:
        rows["Head size (eTIV), median [IQR]"] = {
            g: "{1:.3f} [{0:.3f}, {2:.3f}]".format(*np.nanpercentile(d.loc[d.Group == g, "eTIV"], [25, 50, 75]))
            for g in GROUPS}
    t = pd.DataFrame(rows).T[GROUPS]

    p = {"Age, years, mean (SD)": stats.kruskal(*[d.loc[d.Group == g, "Age"] for g in GROUPS]).pvalue}
    tab = pd.crosstab(d.Group, d.Sex)
    p["Female, n (%)"] = stats.chi2_contingency(tab)[1] if tab.shape == (3, 2) else np.nan
    for m, lab in MARKERS.items():
        p[f"CSF {lab}, {CSF_UNITS}, median [IQR]"] = stats.kruskal(*[d.loc[d.Group == g, m] for g in GROUPS]).pvalue
    for v, lab in REGIONS.items():
        p[f"{lab} volume, {VOLUME_UNITS}, median [IQR]"] = stats.kruskal(*[d.loc[d.Group == g, v] for g in GROUPS]).pvalue
    if "eTIV" in d.columns:
        p["Head size (eTIV), median [IQR]"] = stats.kruskal(*[d.loc[d.Group == g, "eTIV"] for g in GROUPS]).pvalue
    t["p (group difference)"] = [f"{p[i]:.3f}" if i in p and pd.notna(p[i]) else "" for i in t.index]
    t.index.name = "Characteristic"
    return t


# =====================================================================================================
# Step 8.4. Within-group partial Spearman correlations
# =====================================================================================================
def _rank(a: np.ndarray) -> np.ndarray:
    """Average ranks of each column (ties share their mean rank), as Spearman's method requires."""
    return np.column_stack([stats.rankdata(a[:, j]) for j in range(a.shape[1])])


def _usable_covariates(Z: np.ndarray) -> np.ndarray:
    """Drop covariates that do not vary in this subsample (e.g. all one sex) - they cannot be adjusted for."""
    keep = [j for j in range(Z.shape[1]) if np.nanstd(Z[:, j]) > 0]
    return Z[:, keep]


def _residuals(y: np.ndarray, Z: np.ndarray) -> np.ndarray:
    """Residuals of y after least-squares regression on Z plus an intercept."""
    Z1 = np.column_stack([np.ones(len(y)), Z])
    beta, *_ = np.linalg.lstsq(Z1, y, rcond=None)
    return y - Z1 @ beta


def partial_spearman(x: np.ndarray, y: np.ndarray, Z: np.ndarray) -> tuple[float, float, int]:
    """
    partial_spearman  Spearman correlation of x and y with the covariates Z removed.

    [rho, p, k] = partial_spearman(x, y, Z)

    Algorithm (the standard rank-based partial correlation, as in R ppcor and Python pingouin):
      1. Replace x, y and every column of Z by their ranks.
      2. Regress rank(x) on rank(Z) and keep the residuals; do the same for rank(y).
         The residuals are the part of each variable that age and sex cannot explain.
      3. rho = Pearson correlation of the two sets of residuals.
      4. p from the t distribution: t = rho * sqrt(df / (1 - rho^2)), df = n - 2 - k,
         where k is the number of covariates actually used.
    Returns rho, the two-sided p-value and k.
    """
    Zu = _usable_covariates(Z)
    k = Zu.shape[1]
    R = _rank(np.column_stack([x, y, Zu]))
    rx = _residuals(R[:, 0], R[:, 2:])
    ry = _residuals(R[:, 1], R[:, 2:])
    if np.std(rx) == 0 or np.std(ry) == 0:
        return np.nan, np.nan, k
    rho = float(np.corrcoef(rx, ry)[0, 1])
    df = len(x) - 2 - k
    if df < 1:
        return rho, np.nan, k
    t = rho * np.sqrt(df / max(1e-12, 1 - rho ** 2))
    return rho, float(2 * stats.t.sf(abs(t), df)), k


def bootstrap_rho(x, y, Z, n_boot: int, rng: np.random.Generator) -> np.ndarray:
    """
    bootstrap_rho  Partial Spearman rho in n_boot resamples of the participants (with replacement).

    The 2.5th and 97.5th percentiles of the returned values form the percentile 95% confidence
    interval. Resamples in which a variable has no variation return NaN and are ignored.
    """
    n = len(x)
    out = np.empty(n_boot)
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for b in range(n_boot):
            i = rng.integers(0, n, n)
            out[b] = partial_spearman(x[i], y[i], Z[i])[0]
    return out


def fisher_ci(rho: float, n: int, k: int, level: float = 0.95) -> tuple[float, float, float]:
    """
    fisher_ci  Analytic confidence interval for a partial Spearman rho.

    [lo, hi, se] = fisher_ci(rho, n, k)

    rho is transformed with Fisher's z = atanh(rho), whose sampling distribution is close to
    normal. For Spearman's rho the standard error of z is the Bonett-Wright (2000) value
        se = sqrt((1 + rho^2 / 2) / (n - 3 - k)),
    where k is the number of covariates partialled out. The interval z +/- 1.96*se is transformed
    back with tanh. Unlike the bootstrap, this stays usable in very small groups (e.g. n = 8), where
    resampling produces many duplicate participants and near-perfect fits.
    """
    dof = n - 3 - k
    if np.isnan(rho) or dof < 1:
        return np.nan, np.nan, np.nan
    se = np.sqrt((1 + rho ** 2 / 2) / dof)
    z, zc = np.arctanh(np.clip(rho, -0.999999, 0.999999)), stats.norm.ppf(0.5 + level / 2)
    return float(np.tanh(z - zc * se)), float(np.tanh(z + zc * se)), float(se)


def within_group_partial_spearman(d: pd.DataFrame, n_boot: int, seed: int):
    """
    within_group_partial_spearman  Answers part 1 of the question: do the biomarkers correlate with
    the volumes?

    res, boots = within_group_partial_spearman(d, n_boot, seed)

    For each group (CN, MCI, AD), each biomarker (3) and each region (6): partial Spearman rho
    adjusted for age and sex, its p-value and two 95% CIs: the analytic Fisher-z interval (primary;
    columns ci95_low / ci95_high) and the percentile bootstrap interval (boot_ci95_low / boot_ci95_high;
    reliable only in the larger groups). 3 x 3 x 6 = 54 associations.
    `boots` keeps every bootstrap rho so that step 8.7 can compare groups.
    """
    rng = np.random.default_rng(seed)
    rows, boots = [], {}
    for g in GROUPS:
        sub = d[d.Group == g]
        n = len(sub)
        Z = sub[COVARIATES].to_numpy(float)
        for m in MARKERS:
            for v in REGIONS:
                x, y = sub[m].to_numpy(float), sub[v].to_numpy(float)
                if n < MIN_N:
                    rho = p = np.nan; k = 0; bs = np.full(n_boot, np.nan)
                else:
                    rho, p, k = partial_spearman(x, y, Z)
                    bs = bootstrap_rho(x, y, Z, n_boot, rng)
                boots[(g, m, v)] = bs
                ok = bs[~np.isnan(bs)]
                blo, bhi = (np.percentile(ok, [2.5, 97.5]) if len(ok) > 0.5 * n_boot else (np.nan, np.nan))
                lo, hi, se = fisher_ci(rho, n, k)
                rows.append({
                    "group": g, "biomarker": MARKERS[m], "region": REGIONS[v], "n": n,
                    "covariates_used": k, "df": n - 2 - k,
                    "partial_rho": rho, "ci95_low": lo, "ci95_high": hi, "se_fisher_z": se, "p": p,
                    "boot_ci95_low": blo, "boot_ci95_high": bhi,
                    "valid_bootstrap_resamples": len(ok),
                })
    return pd.DataFrame(rows), boots


# =====================================================================================================
# Step 8.5. False discovery rate
# =====================================================================================================
def add_fdr(res: pd.DataFrame, q: float, pcol: str = "p") -> pd.DataFrame:
    """
    add_fdr  Benjamini-Hochberg correction across every test in the table (one family).

    With 54 correlations, about 2.7 would fall below p = 0.05 by chance alone even if no true
    association existed. BH controls the expected proportion of false positives among the results
    called significant. q_fdr is the adjusted p-value; significant_fdr is q_fdr < q.
    """
    res = res.copy()
    ok = res[pcol].notna()
    res["q_fdr"] = np.nan
    if ok.any():
        res.loc[ok, "q_fdr"] = multipletests(res.loc[ok, pcol], method="fdr_bh")[1]
    res["significant_fdr"] = res["q_fdr"] < q
    res["significant_uncorrected"] = res[pcol] < 0.05
    return res


# =====================================================================================================
# Step 8.6. Do associations differ between groups? Interaction tests
# =====================================================================================================
def interaction_tests(d: pd.DataFrame) -> pd.DataFrame:
    """
    interaction_tests  Answers part 2 of the question: does the association differ by group?

    For each biomarker-region pair (18 pairs), on the pooled sample:
        reduced model:  rank(volume) ~ rank(biomarker) + group + rank(age) + sex [+ rank(eTIV)]
        full model:     rank(volume) ~ rank(biomarker) * group + rank(age) + sex [+ rank(eTIV)]
    The '*' adds a separate biomarker slope for each group. An F-test compares the two models: a
    small p means the slopes are not equal across CN, MCI and AD. Ranks keep the test consistent
    with the Spearman analysis (robust to skew and outliers). The slope estimated in each group is
    also reported.
    """
    rows = []
    for m in MARKERS:
        for v in REGIONS:
            t = d[["Group", *COVARIATES, m, v]].copy()
            t["rx"], t["ry"], t["rage"] = stats.rankdata(t[m]), stats.rankdata(t[v]), stats.rankdata(t["Age"])
            extra = ""
            if "eTIV" in COVARIATES:   # head size, ranked like the other continuous covariates
                t["retiv"] = stats.rankdata(t["eTIV"]); extra = " + retiv"
            t["Group"] = pd.Categorical(t["Group"], categories=GROUPS)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                red = smf.ols("ry ~ rx + C(Group) + rage + Sex_male" + extra, t).fit()
                full = smf.ols("ry ~ rx * C(Group) + rage + Sex_male" + extra, t).fit()
                a = anova_lm(red, full)
                slopes = smf.ols("ry ~ C(Group) + C(Group):rx + rage + Sex_male" + extra + " - 1", t).fit()
            row = {"biomarker": MARKERS[m], "region": REGIONS[v], "n": len(t),
                   "F": a["F"].iloc[1], "df_num": int(a["df_diff"].iloc[1]), "df_den": int(full.df_resid),
                   "p": a["Pr(>F)"].iloc[1]}
            for g in GROUPS:
                key = f"C(Group)[{g}]:rx"
                row[f"rank_slope_{g}"] = slopes.params.get(key, np.nan)
            rows.append(row)
    return pd.DataFrame(rows)


# =====================================================================================================
# Step 8.7. Bootstrap difference in rho between groups
# =====================================================================================================
def group_difference_bootstrap(res: pd.DataFrame, boots: dict) -> pd.DataFrame:
    """
    group_difference_bootstrap  Difference in partial rho between every pair of groups.

    For each biomarker-region pair and each group pair (MCI-CN, AD-CN, AD-MCI) the bootstrap rhos
    of the two groups (drawn independently) are subtracted, giving a bootstrap distribution of the
    difference. Its 2.5th-97.5th percentiles are the 95% CI. A CI that excludes 0 means the strength
    of the association differs between the two groups. This complements the F-test in step 8.6 by
    showing which groups differ and by how much.

    Because the bootstrap is unreliable for the AD group (n = 8), an analytic test is also given:
        z = (atanh(rho1) - atanh(rho2)) / sqrt(se1^2 + se2^2)
    using the Bonett-Wright standard errors from fisher_ci. p_fisher is its two-sided p-value and is
    FDR-corrected across all 54 comparisons (q_fdr). The Fisher test is the primary result.
    """
    rows = []
    inv_m = {v: k for k, v in MARKERS.items()}
    inv_v = {v: k for k, v in REGIONS.items()}
    for (m, v), sub in res.groupby(["biomarker", "region"], sort=False):
        for g1, g2 in [("MCI", "CN"), ("AD", "CN"), ("AD", "MCI")]:
            b1, b2 = boots[(g1, inv_m[m], inv_v[v])], boots[(g2, inv_m[m], inv_v[v])]
            diff = b1 - b2
            ok = diff[~np.isnan(diff)]
            r1 = sub.loc[sub.group == g1, "partial_rho"].item()
            r2 = sub.loc[sub.group == g2, "partial_rho"].item()
            lo, hi = np.percentile(ok, [2.5, 97.5]) if len(ok) else (np.nan, np.nan)
            se1 = sub.loc[sub.group == g1, "se_fisher_z"].item()
            se2 = sub.loc[sub.group == g2, "se_fisher_z"].item()
            z = (np.arctanh(r1) - np.arctanh(r2)) / np.sqrt(se1 ** 2 + se2 ** 2)
            rows.append({"biomarker": m, "region": v, "comparison": f"{g1} − {g2}",
                         "rho_difference": r1 - r2, "z_fisher": z, "p_fisher": 2 * stats.norm.sf(abs(z)),
                         "boot_ci95_low": lo, "boot_ci95_high": hi,
                         "boot_ci_excludes_zero": bool(len(ok) and (lo > 0 or hi < 0))})
    out = pd.DataFrame(rows)
    out["q_fdr"] = multipletests(out.p_fisher, method="fdr_bh")[1]
    out["significant_fdr"] = out.q_fdr < 0.05
    return out


# =====================================================================================================
# Step 8.8a. Figure 1: heatmap of all 54 partial correlations
# =====================================================================================================
def plot_heatmap(res: pd.DataFrame, out: Path, significant_only: bool = False) -> None:
    """
    plot_heatmap  One cell per group x biomarker (rows) and region (columns).

    Colour = partial Spearman rho. Red = negative association, blue = positive association,
    white = none (colour scale centred on 0). rho is printed only in cells with p < 0.05 (before or
    after FDR correction). With significant_only=False (the version in the paper, Figure 2) every cell
    is coloured by rho; with significant_only=True only the p < 0.05 cells are coloured and the rest are
    left white. All 54 values are in within_group_correlations.csv.
    A cross (x) marks associations that remain significant after FDR correction; a small dot marks
    associations with uncorrected p < 0.05 that did not survive FDR (exploratory only).
    """
    rows = [(g, m) for g in GROUPS for m in MARKERS.values()]
    cols = list(REGIONS.values())
    M = np.full((len(rows), len(cols)), np.nan)
    S = np.zeros_like(M, dtype=bool)   # significant after FDR -> cross
    U = np.zeros_like(M, dtype=bool)   # uncorrected p < 0.05 only -> small dot
    for i, (g, m) in enumerate(rows):
        for j, v in enumerate(cols):
            r = res[(res.group == g) & (res.biomarker == m) & (res.region == v)].iloc[0]
            M[i, j], S[i, j] = r.partial_rho, bool(r.significant_fdr)
            U[i, j] = bool(r.significant_uncorrected) and not S[i, j]

    lim = max(0.6, np.ceil(np.nanmax(np.abs(M)) * 10) / 10)
    fig, ax = plt.subplots(figsize=(7.5, 7.2))
    cmap = matplotlib.colormaps["RdBu"].copy()
    cmap.set_bad("white")                       # non-significant cells are left white
    shown = np.where(S | U, M, np.nan) if significant_only else M
    im = ax.imshow(shown, cmap=cmap, norm=TwoSlopeNorm(0, -lim, lim), aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            val = M[i, j]
            dark = abs(val) > 0.55 * lim
            if S[i, j]:
                ax.plot([j - .42, j + .42], [i - .42, i + .42], color="black", lw=1.6)
                ax.plot([j - .42, j + .42], [i + .42, i - .42], color="black", lw=1.6)
            if U[i, j]:
                ax.plot(j + .36, i - .30, "o", ms=5, color="black")
            if not (S[i, j] or U[i, j]):
                continue   # numbers only where p < 0.05 (before or after FDR); colour shows the rest
            ax.text(j, i, f"{val:.2f}", ha="center", va="center",
                    color="white" if dark and not S[i, j] else "black",
                    fontweight="bold" if S[i, j] else "normal",
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=.85) if S[i, j] else None)
    ax.set_xticks(range(len(cols)), cols, rotation=35, ha="right")
    ax.set_yticks(range(len(rows)), [m for _, m in rows])
    for k, g in enumerate(GROUPS):  # group labels and separators
        ax.text(-1.55, 3 * k + 1, f"{g}\n(n = {int(res.loc[res.group == g, 'n'].iloc[0])})",
                ha="center", va="center", fontweight="bold", color=GROUP_COLOURS[g])
        if k:
            ax.axhline(3 * k - .5, color="black", lw=1.4)
    ax.axvline(0.5, color="black", lw=0.8, ls="--")
    ax.set_xticks(np.arange(-.5, len(cols)), minor=True)
    ax.set_yticks(np.arange(-.5, len(rows)), minor=True)
    ax.grid(which="minor", color="#d9d9d9", lw=0.8)
    ax.tick_params(which="minor", length=0)
    for s in ax.spines.values():
        s.set_visible(True)
    cb = fig.colorbar(im, ax=ax, fraction=.046, pad=.03)
    cb.set_label(f"Partial Spearman ρ (adjusted for {adjusted_for()})")
    ax.set_title("CSF biomarkers and hippocampal subfield volumes by diagnostic group", pad=10,
                 fontweight="bold")
    lead = ("Only the associations with p < 0.05 are coloured and labelled with ρ; white cells were not "
            "significant. " if significant_only else
            "Colour shows ρ for all 54 associations; ρ is printed only where p < 0.05. ")
    fig.text(0.02, -0.04, textwrap.fill(
        lead + "Red = negative association (higher biomarker, smaller volume); blue = positive "
        "association. • = p < 0.05 before correction only (exploratory); × = significant after "
        "Benjamini–Hochberg FDR correction across all 54 tests (none). Dashed line separates "
        "whole-hippocampus volume from the subfields.", 95), fontsize=12, ha="left", va="top")
    fig.savefig(out.with_suffix(".png"))
    fig.savefig(out.with_suffix(".pdf"))
    plt.close(fig)


# =====================================================================================================
# Step 8.8b. Figure S1: scatter plots for FDR-significant associations only
# =====================================================================================================
def plot_significant(d: pd.DataFrame, res: pd.DataFrame, figdir: Path) -> list[Path]:
    """
    plot_significant  Two panels for every association that survives FDR correction.

      (a) Raw data: biomarker (x) against volume (y) with a Theil-Sen trend line (a robust line
          that, like Spearman's rho, is not pulled by single extreme points).
      (b) What rho is computed on: the ranks of both variables after removing age and sex.
          The Pearson correlation of these points is exactly the partial Spearman rho.
    The statistics (rho, 95% CI, p, FDR q, n) are printed under the title so no data are hidden.
    Nothing is drawn if no association survives FDR; the function then returns an empty list.
    """
    paths = []
    inv_m = {v: k for k, v in MARKERS.items()}
    inv_v = {v: k for k, v in REGIONS.items()}
    sig = res[res.significant_fdr].sort_values("q_fdr")
    for _, r in sig.iterrows():
        g, m, v = r.group, inv_m[r.biomarker], inv_v[r.region]
        sub = d[d.Group == g]
        x, y = sub[m].to_numpy(float), sub[v].to_numpy(float)
        Z = _usable_covariates(sub[COVARIATES].to_numpy(float))
        R = _rank(np.column_stack([x, y, Z]))
        rx, ry = _residuals(R[:, 0], R[:, 2:]), _residuals(R[:, 1], R[:, 2:])
        c = GROUP_COLOURS[g]

        fig, axes = plt.subplots(1, 2, figsize=(10, 4.4))
        ax = axes[0]
        ax.scatter(x, y, s=46, color=c, edgecolor="white", lw=.7, zorder=3)
        slope, icpt, *_ = stats.theilslopes(y, x)
        xs = np.linspace(x.min(), x.max(), 100)
        ax.plot(xs, icpt + slope * xs, color=c, lw=2)
        ax.set_xlabel(f"CSF {r.biomarker} ({CSF_UNITS})")
        ax.set_ylabel(f"{r.region} volume ({VOLUME_UNITS})")
        ax.set_title("(a) Measured values", loc="left", fontweight="bold")

        ax = axes[1]
        ax.scatter(rx, ry, s=46, color=c, edgecolor="white", lw=.7, zorder=3)
        b = np.polyfit(rx, ry, 1)
        xs = np.linspace(rx.min(), rx.max(), 100)
        ax.plot(xs, np.polyval(b, xs), color=c, lw=2)
        ax.axhline(0, color="#999", lw=.6, ls=":"); ax.axvline(0, color="#999", lw=.6, ls=":")
        ax.set_xlabel(f"{r.biomarker} rank, adjusted for {adjusted_for()}")
        ax.set_ylabel(f"{r.region} rank, adjusted")
        ax.set_title("(b) Covariate-adjusted ranks", loc="left", fontweight="bold")
        region_txt = "whole-hippocampus" if r.region == "Whole hippocampus" else r.region
        if r.region == "Subiculum":
            region_txt = "subiculum"
        fig.suptitle(f"{g} group: CSF {r.biomarker} and {region_txt} volume",
                     fontweight="bold", y=1.07)
        fig.text(0.5, 1.0,
                 f"Partial Spearman ρ = {r.partial_rho:.2f} (95% CI {r.ci95_low:.2f} to {r.ci95_high:.2f}), "
                 f"p = {r.p:.4f}, FDR q = {r.q_fdr:.3f}, n = {int(r.n)}; adjusted for {adjusted_for()}",
                 ha="center", va="bottom", fontsize=12)
        fname = figdir / f"figS1_{g}_{m}_{v.replace('+', '_')}".replace(" ", "_")
        fig.savefig(fname.with_suffix(".png")); fig.savefig(fname.with_suffix(".pdf"))
        plt.close(fig)
        paths.append(fname.with_suffix(".png"))
    return paths


# =====================================================================================================
# Step 8.9. Group differences in volume, accounting for the CSF biomarkers
# =====================================================================================================
ADJ_MARKERS = {"ABETA42": "Aβ42", "PTAU": "p-tau181"}   # CSF markers entered in model B (log scale)
MODEL_LABELS = {"A": "age, sex and head size",
                "B": "age, sex, head size, CSF Aβ42 and p-tau181"}
CONTRASTS = [("MCI", "CN"), ("AD", "CN"), ("AD", "MCI")]


def _base_covariates() -> list[str]:
    """Covariates of model A: age, sex and (when available) head size."""
    return ["Age", "Sex_male"] + (["eTIV"] if "eTIV" in COVARIATES else [])


def adjusted_group_comparison(d: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    adjusted_group_comparison  Do CN, MCI and AD differ in volume once the biomarkers are accounted for?

    emm, contrasts = adjusted_group_comparison(d)

    For every region, two ordinary least-squares models are fitted to the measured volume (mm^3):
        model A:  volume ~ group + age + sex + head size
        model B:  volume ~ group + age + sex + head size + log(Abeta42) + log(p-tau181)
    Model A gives the group differences in volume for people of the same age, sex and head size.
    Model B asks whether those differences remain when two people also have the same CSF Abeta42
    and p-tau181. If a group difference shrinks a lot from A to B, the biomarkers account for it;
    if it stays, the volume difference is not explained by the CSF levels.

    t-tau is left out of model B because log t-tau and log p-tau181 correlate at r = 0.98 in this
    sample (they carry the same information; entering both would make the model unstable without
    changing the group estimates). Biomarkers are log-transformed because their distributions are
    right-skewed.

    Outputs
      emm        adjusted mean volume of each group (all covariates held at the sample mean), with
                 95% CI; one row per region x model x group. Also the omnibus F-test for 'group'.
      contrasts  difference in adjusted mean between each pair of groups (MCI-CN, AD-CN, AD-MCI),
                 95% CI, t-test p and Benjamini-Hochberg q (FDR across the 18 contrasts of each model).
    """
    t = d.copy()
    for m in ADJ_MARKERS:
        t[f"log_{m}"] = np.log(t[m].astype(float))
    models = {"A": _base_covariates(), "B": _base_covariates() + [f"log_{m}" for m in ADJ_MARKERS]}
    emm_rows, con_rows = [], []
    for v, vlab in REGIONS.items():
        y = t[v].to_numpy(float)
        for mod, covs in models.items():
            X = np.column_stack([np.ones(len(t)), (t.Group == "MCI").astype(float),
                                 (t.Group == "AD").astype(float), t[covs].to_numpy(float)])
            fit = sm.OLS(y, X).fit()
            V, b, dfr = fit.cov_params(), fit.params, fit.df_resid
            tcrit = stats.t.ppf(0.975, dfr)
            cov_means = t[covs].mean().to_numpy(float)
            F = fit.f_test(np.array([[0, 1, 0] + [0] * len(covs), [0, 0, 1] + [0] * len(covs)]))
            for g in GROUPS:
                L = np.r_[1, g == "MCI", g == "AD", cov_means].astype(float)
                est, se = L @ b, np.sqrt(L @ V @ L)
                emm_rows.append({"region": vlab, "model": mod, "adjusted_for": MODEL_LABELS[mod],
                                 "group": g, "n": int((t.Group == g).sum()),
                                 "adjusted_mean": est, "ci95_low": est - tcrit * se, "ci95_high": est + tcrit * se,
                                 "group_F": float(np.squeeze(F.fvalue)), "group_F_df": f"2, {int(dfr)}",
                                 "group_F_p": float(F.pvalue)})
            pos = {"CN": None, "MCI": 1, "AD": 2}
            for g1, g2 in CONTRASTS:
                L = np.zeros(len(b))
                if pos[g1]: L[pos[g1]] += 1
                if pos[g2]: L[pos[g2]] -= 1
                est, se = L @ b, np.sqrt(L @ V @ L)
                tval = est / se
                ref = t.loc[t.Group == g2, v].mean()
                con_rows.append({"region": vlab, "model": mod, "adjusted_for": MODEL_LABELS[mod],
                                 "comparison": f"{g1} − {g2}", "difference_mm3": est,
                                 "ci95_low": est - tcrit * se, "ci95_high": est + tcrit * se,
                                 "percent_of_" + "reference_mean": 100 * est / ref,
                                 "t": tval, "df": int(dfr), "p": 2 * stats.t.sf(abs(tval), dfr)})
    emm, con = pd.DataFrame(emm_rows), pd.DataFrame(con_rows)
    con["q_fdr"] = np.nan
    for mod in models:
        k = con.model == mod
        con.loc[k, "q_fdr"] = multipletests(con.loc[k, "p"], method="fdr_bh")[1]
    con["significant_fdr"] = con.q_fdr < 0.05
    # The overall group F-test is run once per region in each model, so FDR-correct it across the 6 regions.
    emm["group_F_q_fdr"] = np.nan
    for mod in models:
        per = emm[emm.model == mod].drop_duplicates("region")
        q = dict(zip(per.region, multipletests(per.group_F_p, method="fdr_bh")[1]))
        emm.loc[emm.model == mod, "group_F_q_fdr"] = emm.loc[emm.model == mod, "region"].map(q)
    return emm, con


# =====================================================================================================
# Step 8.8d. Figure 2: group comparison of the associations (forest plot of partial rho)
# =====================================================================================================
GROUP_MARKERS = {"CN": "o", "MCI": "s", "AD": "^"}


def plot_association_forest(res: pd.DataFrame, inter: pd.DataFrame, out: Path) -> None:
    """
    plot_association_forest  All 54 partial correlations with their 95% CIs, side by side by group.

    One column per biomarker, one row per region; in each row the three groups are drawn just above
    one another so their correlations can be compared directly. Filled markers: p < 0.05 before
    correction; open markers: p >= 0.05. A CI that crosses the dashed line at 0 is compatible with
    no association. The text on the right of each row is the biomarker x group interaction p-value
    (step 8.6), the formal test of whether the three groups differ.
    """
    regions, markers = list(REGIONS.values()), list(MARKERS.values())
    offs = {"CN": -0.25, "MCI": 0.0, "AD": 0.25}
    fig, axes = plt.subplots(1, 3, figsize=(13, 7.6), sharey=True)
    for ax, m in zip(axes, markers):
        for i, v in enumerate(regions):
            if i % 2 == 0:
                ax.axhspan(i - .5, i + .5, color="#f3f3f3", zorder=0, lw=0)
            for g in GROUPS:
                r = res[(res.group == g) & (res.biomarker == m) & (res.region == v)].iloc[0]
                y, c = i + offs[g], GROUP_COLOURS[g]
                ax.plot([r.ci95_low, r.ci95_high], [y, y], color=c, lw=1.6, zorder=2)
                ax.plot(r.partial_rho, y, GROUP_MARKERS[g], ms=7.5, zorder=3, mec=c, mew=1.5,
                        mfc=c if r.p < 0.05 else "white")
            ip = inter[(inter.biomarker == m) & (inter.region == v)].p.item()
            ax.text(1.04, i, f"p = {ip:.3f}",
                    transform=ax.get_yaxis_transform(), va="center", ha="left")
        ax.axvline(0, color="#555", lw=.9, ls="--", zorder=1)
        ax.set_xlim(-1.05, 1.05)
        ax.set_xticks([-1, -.5, 0, .5, 1], ["−1", "−0.5", "0", "0.5", "1"])
        ax.set_title(f"CSF {m}", fontweight="bold", pad=8)
        ax.set_xlabel("Partial Spearman ρ (95% CI)")
        ax.text(1.04, -0.62, "Interaction", transform=ax.get_yaxis_transform(), ha="left", va="bottom",
                fontstyle="italic")
    axes[0].set_yticks(range(len(regions)), regions)
    axes[0].set_ylim(len(regions) - .5, -.5)
    handles = [plt.Line2D([], [], marker=GROUP_MARKERS[g], color=GROUP_COLOURS[g], lw=1.6, ms=7.5,
                          mfc=GROUP_COLOURS[g], label=f"{g} (n = {int(res.loc[res.group == g, 'n'].iloc[0])})")
               for g in GROUPS]
    handles += [plt.Line2D([], [], marker="o", color="#555", lw=0, ms=7.5, mfc="#555", label="p < 0.05 (uncorrected)"),
                plt.Line2D([], [], marker="o", color="#555", lw=0, ms=7.5, mfc="white", label="p ≥ 0.05")]
    fig.legend(handles=handles, loc="upper center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 1.0))
    fig.suptitle("Do the biomarker–volume associations differ between CN, MCI and AD?",
                 fontweight="bold", y=1.05)
    fig.subplots_adjust(wspace=0.42, top=0.88)
    fig.text(0.02, -0.02, textwrap.fill(
        f"Each marker is a partial Spearman ρ within one group, adjusted for {adjusted_for()}; the line is its "
        "95% CI (Fisher z). Negative ρ: higher biomarker, smaller volume. For Aβ42, low values mean more "
        "amyloid, so a positive ρ is the direction expected in AD. 'Interaction' is the p-value of the "
        "biomarker × group test (no value survived FDR correction).", 125), ha="left", va="top")
    fig.savefig(out.with_suffix(".png")); fig.savefig(out.with_suffix(".pdf"))
    plt.close(fig)


# =====================================================================================================
# Step 8.8e. Figure 3: group differences in volume, before and after accounting for the biomarkers
# =====================================================================================================
def plot_group_volumes(emm: pd.DataFrame, con: pd.DataFrame, out: Path) -> None:
    """
    plot_group_volumes  Adjusted mean volume of each group, from models A and B (step 8.9).

    One panel per region. Open markers: model A (age, sex, head size). Filled markers: model B
    (also CSF Abeta42 and p-tau181). Bars are 95% CIs. A bracket marks a pairwise difference that is
    significant after FDR correction in model B, labelled with its q-value.
    """
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 8.6))
    for ax, v in zip(axes.ravel(), REGIONS.values()):
        top = -np.inf
        for k, g in enumerate(GROUPS):
            c = GROUP_COLOURS[g]
            for mod, dx in (("A", -0.14), ("B", 0.14)):
                r = emm[(emm.region == v) & (emm.model == mod) & (emm.group == g)].iloc[0]
                ax.plot([k + dx] * 2, [r.ci95_low, r.ci95_high], color=c, lw=1.6)
                ax.plot(k + dx, r.adjusted_mean, GROUP_MARKERS[g], ms=8, mec=c, mew=1.5,
                        mfc=c if mod == "B" else "white", zorder=3)
                top = max(top, r.ci95_high)
        lo = emm.loc[emm.region == v, "ci95_low"].min()
        span = top - lo
        sig = con[(con.region == v) & (con.model == "B") & con.significant_fdr]
        for j, (_, r) in enumerate(sig.iterrows()):
            g1, g2 = r.comparison.split(" − ")
            x1, x2 = GROUPS.index(g2), GROUPS.index(g1)
            yb = top + span * (0.10 + 0.17 * j)
            ax.plot([x1, x1, x2, x2], [yb - span * .03, yb, yb, yb - span * .03], color="black", lw=1)
            ax.text((x1 + x2) / 2, yb + span * .01, f"q = {r.q_fdr:.3f}", ha="center", va="bottom")
        ax.set_ylim(lo - span * .08, top + span * (0.12 + 0.17 * max(len(sig), 1)))
        qB = emm[(emm.region == v) & (emm.model == "B")].group_F_q_fdr.iloc[0]
        ax.set_title(f"{v}\ngroup effect (model B): q = {qB:.3f}", fontweight="bold" if qB < .05 else "normal")
        ax.set_xticks(range(3), GROUPS)
        ax.set_xlim(-.5, 2.5)
        ax.set_ylabel(f"Adjusted volume ({VOLUME_UNITS})")
        ax.grid(axis="y", color="#e6e6e6", lw=.6)
        ax.set_axisbelow(True)
    handles = [plt.Line2D([], [], marker="o", color="#555", lw=0, ms=8, mfc="white",
                          label=f"Model A: adjusted for {MODEL_LABELS['A']}"),
               plt.Line2D([], [], marker="o", color="#555", lw=0, ms=8, mfc="#555",
                          label="Model B: also adjusted for CSF Aβ42 and p-tau181")]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.0))
    fig.suptitle("Hippocampal volume by diagnostic group, before and after accounting for CSF biomarkers",
                 fontweight="bold", y=1.04)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.text(0.02, -0.01, textwrap.fill(
        "Markers are adjusted mean volumes (all covariates held at the sample average) with 95% CIs. "
        "CN = circle, MCI = square, AD = triangle. Brackets: pairwise differences significant after "
        "Benjamini–Hochberg FDR correction in model B (18 comparisons). If a difference survives model B, "
        "the CSF biomarker levels do not account for it.", 125), ha="left", va="top")
    fig.savefig(out.with_suffix(".png")); fig.savefig(out.with_suffix(".pdf"))
    plt.close(fig)


# =====================================================================================================
# Step 8.8f. Figures 4-6: every biomarker-volume association, one figure per biomarker
# =====================================================================================================
def _within_group_adjusted(sub: pd.DataFrame, m: str, v: str) -> tuple[np.ndarray, ...]:
    """
    _within_group_adjusted  The two kinds of adjusted values used for plotting one group.

    rx, ry, x, yv = _within_group_adjusted(sub, biomarker_column, region_column)

    rx, ry  covariate-adjusted ranks, divided by the group size n. They are the residuals of
            rank(biomarker) and rank(volume) after regression on the ranked covariates, exactly as
            in partial_spearman, so the Pearson correlation of (rx, ry) IS the partial Spearman rho.
            Dividing by n puts groups of different size on one scale: 0 = what is typical for a
            person of that age, sex and head size; +0.25 = a quarter of the group higher than that.
    x       the measured biomarker (pg/mL).
    yv      the measured volume adjusted for the covariates inside this group (regression residual
            plus the group mean, in mm^3).
    """
    x, y = sub[m].to_numpy(float), sub[v].to_numpy(float)
    Z = _usable_covariates(sub[COVARIATES].to_numpy(float))
    R = _rank(np.column_stack([x, y, Z]))
    n = len(sub)
    rx, ry = _residuals(R[:, 0], R[:, 2:]) / n, _residuals(R[:, 1], R[:, 2:]) / n
    yv = _residuals(y, Z) + y.mean()
    return rx, ry, x, yv


def plot_association_panels(d: pd.DataFrame, res: pd.DataFrame, inter: pd.DataFrame,
                            figdir: Path, scale: str = "rank") -> list[Path]:
    """
    plot_association_panels  One figure per biomarker; one panel per region; every participant shown.

    paths = plot_association_panels(d, res, inter, figdir, scale)

    scale = "rank" (Figures 4-6, the main figures)
        x and y are the covariate-adjusted ranks from _within_group_adjusted. Each group gets its own
        least-squares line. Because rho is the correlation of exactly these points, the slope of each
        line always has the same sign as the rho printed in the title, and a steeper, tighter cloud
        means a larger |rho|. This is the honest picture of what was tested.
    scale = "measured" (Figures S2-S4, supplementary)
        x is the biomarker in pg/mL (log scale, because values are right-skewed); y is the volume in
        mm^3 adjusted for the covariates within each group. No lines are drawn: a straight line
        through raw values can tilt the other way from a rank correlation, which would mislead.
        These panels show the real ranges, skew and outliers behind the ranks.

    Colour and marker shape identify the group. The title of each panel gives each group's partial
    rho (* p < 0.05 before correction, ** significant after FDR) and the interaction p-value.
    """
    paths = []
    for num, (m, mlab) in enumerate(MARKERS.items(), start=4):
        fig, axes = plt.subplots(2, 3, figsize=(13, 9.4))
        for ax, (v, vlab) in zip(axes.ravel(), REGIONS.items()):
            parts = []
            for g in GROUPS:
                sub = d[d.Group == g]
                rx, ry, x, yv = _within_group_adjusted(sub, m, v)
                c = GROUP_COLOURS[g]
                px, py = (rx, ry) if scale == "rank" else (x, yv)
                ax.scatter(px, py, s=40, marker=GROUP_MARKERS[g], color=c, edgecolor="white", lw=.6,
                           alpha=.9, zorder=3)
                if scale == "rank":
                    b = np.polyfit(rx, ry, 1)
                    xs = np.linspace(rx.min(), rx.max(), 20)
                    ax.plot(xs, np.polyval(b, xs), color=c, lw=2, zorder=4)
                r = res[(res.group == g) & (res.biomarker == mlab) & (res.region == vlab)].iloc[0]
                star = "**" if r.significant_fdr else ("*" if r.p < 0.05 else "")
                parts.append(f"{g} {r.partial_rho:+.2f}{star}".replace("-", "−"))
            ip = inter[(inter.biomarker == mlab) & (inter.region == vlab)].p.item()
            ax.set_title(f"{vlab}\nρ: " + ",  ".join(parts) + f"\ninteraction p = {ip:.3f}", fontsize=12)
            if scale == "rank":
                ax.axhline(0, color="#999", lw=.6, ls=":"); ax.axvline(0, color="#999", lw=.6, ls=":")
                ax.set_xlabel(f"{mlab}, adjusted rank (higher →)")
                ax.set_ylabel("Volume, adjusted rank (larger →)")
            else:
                ax.set_xscale("log")
                ax.xaxis.set_major_locator(matplotlib.ticker.LogLocator(base=10, subs=(1, 2, 3, 5)))
                ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda val, _: f"{val:g}"))
                ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
                ax.set_xlabel(f"CSF {mlab} ({CSF_UNITS}, log scale)")
                ax.set_ylabel(f"Adjusted volume ({VOLUME_UNITS})")
            ax.grid(color="#ececec", lw=.6)
            ax.set_axisbelow(True)
        handles = [plt.Line2D([], [], marker=GROUP_MARKERS[g], color=GROUP_COLOURS[g],
                              lw=2 if scale == "rank" else 0, ms=7,
                              label=f"{g} (n = {int((d.Group == g).sum())})") for g in GROUPS]
        fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.0))
        what = "covariate-adjusted ranks" if scale == "rank" else "measured values"
        fig.suptitle(f"CSF {mlab} and hippocampal volumes in CN, MCI and AD ({what})",
                     fontweight="bold", y=1.04)
        fig.tight_layout(rect=(0, 0, 1, 0.96))
        direction = ("Low Aβ42 means more amyloid in the brain, so a positive ρ (volume rising with Aβ42) "
                     "is the direction expected in AD." if m == "ABETA42" else
                     f"More {mlab} with smaller volume (negative ρ) is the direction expected in AD.")
        if scale == "rank":
            how = (f"Each point is one participant, placed by how high their biomarker and volume rank within "
                   f"their own group once {adjusted_for()} are taken into account (0 = typical; ±0.25 = a quarter "
                   "of the group above or below). The correlation of these points is the partial Spearman ρ, so "
                   "each line slopes the same way as its ρ.")
        else:
            how = (f"Each point is one participant: measured biomarker (log scale) and volume adjusted for "
                   f"{adjusted_for()} within the group. No lines are drawn, because a straight line through raw "
                   "values can disagree with a rank correlation; see Figures 4–6 for the fitted associations.")
        fig.text(0.02, -0.01, textwrap.fill(
            f"{how} ρ: * p < 0.05 before correction, ** significant after FDR (none). Interaction p tests whether "
            f"the association differs between groups. {direction}", 125), ha="left", va="top")
        stem = f"fig{num}_associations_{m.lower()}" if scale == "rank" else f"figS{num - 2}_measured_{m.lower()}"
        fname = figdir / stem
        fig.savefig(fname.with_suffix(".png")); fig.savefig(fname.with_suffix(".pdf"))
        plt.close(fig)
        paths.append(fname.with_suffix(".png"))
    return paths


# =====================================================================================================
# Step 8.8c. Plain-language summary written from the results
# =====================================================================================================
def write_summary(path, n_in, excluded, res, inter, diffs, figs, args, emm=None, con=None) -> None:
    """Write results/08_biomarker_analysis/results_summary.md: sample, every significant finding, and how to read them."""
    L = []
    L.append("# Results summary (generated automatically)\n")
    L.append(f"Generated by `code/08_biomarker_subfield_analysis.py` with {args.n_boot} bootstrap resamples, "
             f"seed {args.seed}, FDR q < {args.fdr_q}.\n")
    L.append("## Sample\n")
    L.append(f"* Analysed: {sum(n_in.values())} participants ("
             + ", ".join(f"{g} {n_in[g]}" for g in GROUPS) + ").")
    L.append(f"* Excluded: {len(excluded)} participants "
             + "(" + ", ".join(f"{k}: {v}" for k, v in excluded.exclusion_category.value_counts().items()) + "). "
             "Full list with reasons: `data/derived/exclusions/excluded_participants.csv` (participant-level, not shared).\n")
    L.append("## Part 1 - Do the biomarkers correlate with subfield volumes? (54 tests)\n")
    sig = res[res.significant_fdr]
    nom = res[res.significant_uncorrected & ~res.significant_fdr]
    if len(sig):
        L.append("Associations that remain significant after FDR correction:\n")
        L.append("| Group | Biomarker | Region | n | partial ρ [95% CI] | p | q (FDR) |")
        L.append("|---|---|---|---|---|---|---|")
        for _, r in sig.sort_values("q_fdr").iterrows():
            L.append(f"| {r.group} | {r.biomarker} | {r.region} | {int(r.n)} | {r.partial_rho:.2f} "
                     f"[{r.ci95_low:.2f}, {r.ci95_high:.2f}] | {r.p:.4f} | {r.q_fdr:.3f} |")
    else:
        L.append("**No association remained significant after FDR correction.**")
    L.append("")
    if len(nom):
        L.append("Associations with uncorrected p < 0.05 that did **not** survive FDR (treat as exploratory):\n")
        L.append("| Group | Biomarker | Region | n | partial ρ [95% CI] | p | q (FDR) |")
        L.append("|---|---|---|---|---|---|---|")
        for _, r in nom.sort_values("p").iterrows():
            L.append(f"| {r.group} | {r.biomarker} | {r.region} | {int(r.n)} | {r.partial_rho:.2f} "
                     f"[{r.ci95_low:.2f}, {r.ci95_high:.2f}] | {r.p:.4f} | {r.q_fdr:.3f} |")
        L.append("")
    L.append("## Part 2 - Do the associations differ between CN, MCI and AD? (18 tests)\n")
    isig = inter[inter.significant_fdr]
    if len(isig):
        L.append("Biomarker × group interactions significant after FDR:\n")
        L.append("| Biomarker | Region | F (df) | p | q (FDR) |")
        L.append("|---|---|---|---|---|")
        for _, r in isig.sort_values("q_fdr").iterrows():
            L.append(f"| {r.biomarker} | {r.region} | {r.F:.2f} ({r.df_num}, {r.df_den}) | {r.p:.4f} | {r.q_fdr:.3f} |")
    else:
        L.append("**No biomarker × group interaction remained significant after FDR correction.**")
    inom = inter[inter.significant_uncorrected & ~inter.significant_fdr]
    if len(inom):
        L.append("\nUncorrected p < 0.05 only (exploratory): " + "; ".join(
            f"{r.biomarker} – {r.region} (F = {r.F:.2f}, p = {r.p:.3f}, q = {r.q_fdr:.3f})"
            for _, r in inom.iterrows()) + ".")
    L.append("")
    L.append(f"Pairwise group differences in ρ (54 comparisons, Fisher z-test): "
             f"{int(diffs.significant_fdr.sum())} significant after FDR, "
             f"{int((diffs.p_fisher < 0.05).sum())} at uncorrected p < 0.05. "
             "See `tables/group_differences_rho.csv`.\n")
    for _, r in diffs[diffs.p_fisher < 0.05].iterrows():
        L.append(f"* {r.biomarker} – {r.region}, {r.comparison}: Δρ = {r.rho_difference:.2f}, "
                 f"z = {r.z_fisher:.2f}, p = {r.p_fisher:.3f}, q = {r.q_fdr:.3f}")
    L.append("")
    if con is not None:
        L.append("## Part 3 - Do the groups differ in volume once the biomarkers are accounted for?\n")
        L.append(f"Model A adjusts for {MODEL_LABELS['A']}; model B also adjusts for CSF Aβ42 and p-tau181 "
                 "(log scale). Pairwise differences in adjusted mean volume, FDR-corrected across the 18 "
                 "comparisons of each model:\n")
        L.append("| Region | Comparison | Model A: difference, mm³ [95% CI], q | Model B: difference, mm³ [95% CI], q |")
        L.append("|---|---|---|---|")
        for (v, c), sub in con.groupby(["region", "comparison"], sort=False):
            a, b = sub[sub.model == "A"].iloc[0], sub[sub.model == "B"].iloc[0]
            fmt = lambda r: (f"{r.difference_mm3:.0f} [{r.ci95_low:.0f}, {r.ci95_high:.0f}], q = {r.q_fdr:.3f}"
                             + (" **" if r.significant_fdr else ""))
            L.append(f"| {v} | {c} | {fmt(a)} | {fmt(b)} |")
        L.append("\n** significant after FDR. A difference that stays in model B is not explained by the "
                 "participants' CSF Aβ42 and p-tau181 levels.\n")
    L.append("## Figures\n")
    L.append("* `figures/fig1_heatmap.png` – all 54 partial correlations; numbers shown only where p < 0.05.")
    L.append("* `figures/fig2_group_comparison_of_associations.png` – each group's ρ with 95% CI, side by side, "
             "with the interaction p-value.")
    L.append("* `figures/fig3_group_volumes_adjusted.png` – adjusted mean volume per group, before (model A) "
             "and after (model B) accounting for the CSF biomarkers.")
    L.append("* `figures/fig4-6_associations_*.png` – every biomarker–volume association, as the covariate-"
             "adjusted ranks that ρ is computed from.")
    L.append("* `figures/figS2-S4_measured_*.png` – the same participants in measured units.")
    if figs:
        for f in figs:
            L.append(f"* `figures/{f.name}` – scatter plots for an FDR-significant association.")
    else:
        L.append("* No Figure S1: no association survived FDR correction.")
    L.append("\n## Caution\n")
    L.append(f"The AD group has n = {n_in['AD']}. With {adjusted_for()} removed, each AD correlation rests on "
             f"{n_in['AD'] - 2 - len(COVARIATES)} degrees of freedom, so its confidence interval is wide and only very strong "
             "associations can reach significance. A non-significant result in AD is not evidence of no "
             "association, and a large AD ρ can be produced by one or two participants. Bootstrap CIs are "
             "not reliable at this size, so the Fisher-z CI is reported as the primary interval. " + (f"Volumes are adjusted for head size ({ETIV_SOURCE[0]})." if "eTIV" in COVARIATES
                  else "Volumes are not adjusted for head size (no eTIV file was given)."))
    path.write_text("\n".join(L), encoding="utf-8")


# =====================================================================================================
# Main: run every step in order
# =====================================================================================================
def main() -> None:
    here = Path(__file__).resolve()
    repo = here.parents[1]                                   # repository root
    final_results = repo / "results" / "08_biomarker_analysis"  # aggregate outputs (committed)
    private = repo / "data" / "derived"                      # participant-level outputs (git-ignored)
    default_input = repo / "data" / "raw" / "ADNI_Participants.xlsx"

    ap = argparse.ArgumentParser(description=__doc__.split("Syntax")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", type=Path, default=default_input)
    ap.add_argument("--sheet", default="Master_Key")
    ap.add_argument("--output", type=Path, default=final_results)
    ap.add_argument("--n-boot", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=600)
    ap.add_argument("--fdr-q", type=float, default=0.05)
    ap.add_argument("--etiv", type=Path, default=None,
                    help="Head-size file (head_size_scaling.csv, UCSFFSX7_*.csv or ImageID,eTIV CSV). "
                         "Default: newest UCSFFSX7*.csv in data/raw/, else data/derived/head_size_scaling.csv (step 7).")
    ap.add_argument("--no-etiv", action="store_true", help="Adjust for age and sex only.")
    args = ap.parse_args()

    out = args.output
    dirs = {k: out / k for k in ("tables", "figures")}
    dirs["docs"] = out                                  # results_summary.md sits at the top of the folder
    dirs["exclusions"] = private / "exclusions"         # participant-level lists stay out of git
    for p in dirs.values():
        p.mkdir(parents=True, exist_ok=True)
    print(f"Figure font: {SERIF}")

    # Step 8.1
    df = load_participants(args.input, args.sheet)
    print(f"\nStep 8.1: {len(df)} participants read ({', '.join(f'{g} {(df.Group == g).sum()}' for g in GROUPS)}).")

    # Step 8.1b: head size. Use the file given, else the newest UCSFFSX7*.csv in data/raw/.
    etiv_path = None if args.no_etiv else args.etiv
    if etiv_path is None and not args.no_etiv:
        found = sorted((repo / "data" / "raw").glob("UCSFFSX7*.csv"))
        hippunfold_file = private / "head_size_scaling.csv"      # written by step 7
        etiv_path = found[-1] if found else (hippunfold_file if hippunfold_file.exists() else None)
    if etiv_path is not None:
        etiv, key = load_etiv(etiv_path)
        df = df.merge(etiv, on=key, how="left")
        if "eTIV" not in COVARIATES:
            COVARIATES.append("eTIV")
        ETIV_SOURCE[0] = ("affine head scale from HippUnfold's registration to the CITI168 template"
                          if key == "ID" else "eTIV from the UCSF FreeSurfer table")
        print(f"Step 8.1b: head size from {etiv_path.name} (matched on {key}): found for "
              f"{df.eTIV.notna().sum()} of {len(df)} participants; added as a covariate.")
    else:
        print("Step 8.1b: no eTIV file given - volumes adjusted for age and sex only.")

    # Step 8.2
    d, excluded = apply_exclusions(df)
    n_in = {g: int((d.Group == g).sum()) for g in GROUPS}
    print(f"Step 8.2: {len(d)} included ({', '.join(f'{g} {n}' for g, n in n_in.items())}); {len(excluded)} excluded.")
    keep_cols = ["ID", "Group", "HippUnfold", "Notes", "exclusion_category", "exclusion_reasons"]
    excluded[keep_cols].sort_values(["exclusion_category", "Group", "ID"]).to_csv(
        dirs["exclusions"] / "excluded_participants.csv", index=False)
    d[["ID", "Group", "Sex", "Age", "HippUnfold", "note_on_inclusion"]
      + (["eTIV"] if "eTIV" in d.columns else [])].to_csv(
        dirs["exclusions"] / "included_participants.csv", index=False)

    # Step 8.3
    t1 = describe_sample(d)
    t1.to_csv(dirs["tables"] / "table1_sample.csv")
    print("Step 8.3: Table 1 written.")

    # Step 8.4-8.5
    print(f"Step 8.4: partial Spearman correlations with {args.n_boot} bootstrap resamples ...")
    res, boots = within_group_partial_spearman(d, args.n_boot, args.seed)
    res = add_fdr(res, args.fdr_q)
    res.to_csv(dirs["tables"] / "within_group_correlations.csv", index=False, float_format="%.6g")
    print(f"Step 8.5: {int(res.significant_fdr.sum())} of {len(res)} associations significant after FDR "
          f"({int(res.significant_uncorrected.sum())} at uncorrected p < 0.05).")

    # Step 8.6
    inter = add_fdr(interaction_tests(d), args.fdr_q)
    inter.to_csv(dirs["tables"] / "interaction_tests.csv", index=False, float_format="%.6g")
    print(f"Step 8.6: {int(inter.significant_fdr.sum())} of {len(inter)} biomarker x group interactions "
          f"significant after FDR ({int(inter.significant_uncorrected.sum())} at uncorrected p < 0.05).")

    # Step 8.7
    diffs = group_difference_bootstrap(res, boots)
    diffs.to_csv(dirs["tables"] / "group_differences_rho.csv", index=False, float_format="%.6g")
    print(f"Step 8.7: {int(diffs.significant_fdr.sum())} of {len(diffs)} pairwise differences in rho significant "
          f"after FDR ({int((diffs.p_fisher < 0.05).sum())} at uncorrected p < 0.05).")

    # Step 8.9 (run before the figures that use it)
    emm, con = adjusted_group_comparison(d)
    emm.to_csv(dirs["tables"] / "group_volumes_adjusted_means.csv", index=False, float_format="%.6g")
    con.to_csv(dirs["tables"] / "group_volumes_contrasts.csv", index=False, float_format="%.6g")
    nB = int(con[con.model == "B"].significant_fdr.sum())
    print(f"Step 8.9: group differences in volume: {int(con[con.model == 'A'].significant_fdr.sum())} of 18 "
          f"significant after FDR in model A, {nB} of 18 in model B (also adjusted for CSF biomarkers).")

    # Step 8.8
    plot_heatmap(res, dirs["figures"] / "fig1_heatmap")                     # paper Figure 2
    plot_heatmap(res, dirs["figures"] / "fig1_heatmap_significant_only", significant_only=True)
    plot_association_forest(res, inter, dirs["figures"] / "fig2_group_comparison_of_associations")
    plot_group_volumes(emm, con, dirs["figures"] / "fig3_group_volumes_adjusted")
    plot_association_panels(d, res, inter, dirs["figures"], "rank")
    plot_association_panels(d, res, inter, dirs["figures"], "measured")
    figs = plot_significant(d, res, dirs["figures"])
    with pd.ExcelWriter(dirs["tables"] / "all_results.xlsx") as xw:
        t1.to_excel(xw, sheet_name="Table1_sample")
        res.to_excel(xw, sheet_name="Within_group_correlations", index=False)
        inter.to_excel(xw, sheet_name="Interaction_tests", index=False)
        diffs.to_excel(xw, sheet_name="Group_differences_rho", index=False)
        emm.to_excel(xw, sheet_name="Group_volumes_adj_means", index=False)
        con.to_excel(xw, sheet_name="Group_volumes_contrasts", index=False)
    write_summary(dirs["docs"] / "results_summary.md", n_in, excluded, res, inter, diffs, figs, args, emm, con)
    print(f"Step 8.8: Figures 1-6 and S2-S4 + {len(figs)} FDR-significant scatter figure(s), Excel workbook "
          "and summary written.")

    # Final printout: who was excluded and why (as the team asked)
    print("\n" + "=" * 100)
    print(f"EXCLUDED PARTICIPANTS ({len(excluded)})")
    print("=" * 100)
    for cat, grp in excluded.sort_values(["Group", "ID"]).groupby("exclusion_category"):
        print(f"\n{cat} ({len(grp)}):")
        for _, r in grp.iterrows():
            print(f"  {r.ID:<8} {r.Group:<4} {r.exclusion_reasons}")
    forced = d[d.note_on_inclusion != ""]
    if len(forced):
        print("\nKept by team decision:")
        for _, r in forced.iterrows():
            print(f"  {r.ID:<8} {r.Group:<4} {r.note_on_inclusion}")
    print(f"\nAll outputs are in: {out}")


if __name__ == "__main__":
    main()
