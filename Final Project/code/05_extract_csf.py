"""Extract CSF Abeta42, t-tau and p-tau181 (Roche Elecsys, UPenn) for the study participants.

Runs locally; nothing leaves your computer.

    python code/05_extract_csf.py                    # one CSF sample per participant: the one closest to their MRI
    python code/05_extract_csf.py --rule earliest    # their first (baseline) CSF sample instead
    python code/05_extract_csf.py --rule all         # every CSF sample (one row per sample)
    python code/05_extract_csf.py --max-gap-days 365 # leave values blank when the closest sample is > 1 year from the MRI
    python code/05_extract_csf.py --full             # also dates, visit, gap to MRI, out-of-range flags and ratios

Inputs (defaults from config.py, override with --participants / --csf):
  data/raw/ADNI_Participants.xlsx                 Subject (ADNI ID), ID, Group, Sex, Age, Acq Date
  data/raw/UPENNBIOMK_ROCHE_ELECSYS_06Oct2026.csv PTID, EXAMDATE, PHASE, VISCODE2, ABETA42, TAU, PTAU, COMMENT
Outputs: data/derived/csf_values.csv and .xlsx (participant-level - stays out of git)
  Default columns: Subject, ID, Group, ABETA42, TAU, PTAU (pg/mL), one row per participant in the spreadsheet;
  blank values = no usable CSF sample.

Rules
  * Samples marked "Sample Hemolyzed" are not used.
  * Values outside the Elecsys measuring range (Abeta42 200-1700, t-tau 80-1300, p-tau181 8-120 pg/mL) are flagged
    in <marker>_censored ("<" below, ">" above). UPenn supplies extrapolated values for Abeta42 > 1700; those are
    kept. Where UPenn left a censored value blank, it is set to the range limit.
  * Ratios p-tau181/Abeta42 and t-tau/Abeta42 are added (common AD-positivity measures).
  * CSF_gap_days = CSF exam date - MRI date (negative = CSF taken before the MRI).
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as cfg

MARKERS = ["ABETA42", "TAU", "PTAU"]
_TOKEN = re.compile(r"^\s*(abeta42|tau|ptau)\s*([<>])\s*([\d.]+)", re.I)


def load_participants(path):
    p = pd.read_excel(path, dtype=str)
    p = p.rename(columns={"Acq Date": "MRI_date", "Image Data ID": "Image_ID"})
    p["MRI_date"] = pd.to_datetime(p["MRI_date"])
    p["Age"] = pd.to_numeric(p["Age"])
    assert p.Subject.is_unique, "a participant appears twice in the spreadsheet"
    return p[[c for c in ["Subject", "ID", "Group", "Sex", "Age", "MRI_date", "Image_ID"] if c in p]]


def clean_csf(path):
    """All usable CSF samples with censoring handled."""
    c = pd.read_csv(path)
    c["COMMENT"] = c["COMMENT"].fillna("").astype(str)
    c = c[~c.COMMENT.str.contains("hemolyz", case=False)].copy()
    c["EXAMDATE"] = pd.to_datetime(c["EXAMDATE"])
    for m in MARKERS:
        c[m] = pd.to_numeric(c[m], errors="coerce")
        c[f"{m}_censored"] = ""
    for i, comment in c.COMMENT.items():
        for tok in comment.split(","):
            hit = _TOKEN.match(tok)
            if not hit:
                continue
            m = {"abeta42": "ABETA42", "tau": "TAU", "ptau": "PTAU"}[hit.group(1).lower()]
            c.at[i, f"{m}_censored"] = hit.group(2)
            if pd.isna(c.at[i, m]):
                c.at[i, m] = float(hit.group(3))
    return c


def select_csf(participants, csf, rule="nearest", max_gap_days=None):
    """Join CSF samples to participants by ADNI ID using the chosen rule."""
    j = participants.merge(csf, left_on="Subject", right_on="PTID", how="left")
    j["CSF_gap_days"] = (j.EXAMDATE - j.MRI_date).dt.days
    j["n_csf_samples"] = j.groupby("Subject").EXAMDATE.transform("count")
    if rule == "nearest":
        j = j.assign(_abs=j.CSF_gap_days.abs()).sort_values(["Subject", "_abs", "EXAMDATE"]).drop(columns="_abs")
        j = j.drop_duplicates("Subject")
    elif rule == "earliest":
        j = j.sort_values(["Subject", "EXAMDATE"]).drop_duplicates("Subject")
    elif rule != "all":
        raise ValueError("rule must be nearest, earliest or all")
    if max_gap_days is not None:
        far = j.CSF_gap_days.abs() > max_gap_days
        j.loc[far, MARKERS] = np.nan
        j["beyond_max_gap"] = far
    j["PTAU_ABETA42_ratio"] = j.PTAU / j.ABETA42
    j["TAU_ABETA42_ratio"] = j.TAU / j.ABETA42
    j["CSF_visit"] = (j.PHASE.fillna("") + " " + j.VISCODE2.fillna("")).str.strip()
    j["CSF_examdate"] = j.EXAMDATE.dt.date
    j["MRI_date"] = j.MRI_date.dt.date
    j["CSF_out_of_range"] = (j[[f"{m}_censored" for m in MARKERS]].fillna("") != "").any(axis=1)
    cols = (list(participants.columns) + ["CSF_examdate", "CSF_visit", "CSF_gap_days", "n_csf_samples"] + MARKERS
            + [f"{m}_censored" for m in MARKERS] + ["CSF_out_of_range", "PTAU_ABETA42_ratio", "TAU_ABETA42_ratio"]
            + (["beyond_max_gap"] if max_gap_days is not None else []) + ["COMMENT"])
    out = j[[c for c in cols if c in j]].rename(columns={"COMMENT": "CSF_comment"})
    order = {g: i for i, g in enumerate(["AD", "MCI", "CN"])}
    return out.sort_values(["Group", "Subject"], key=lambda s: s.map(order) if s.name == "Group" else s).reset_index(drop=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--participants", type=Path, default=cfg.PARTICIPANTS_FILE)
    ap.add_argument("--csf", type=Path, default=cfg.CSF_FILE)
    ap.add_argument("--rule", choices=["nearest", "earliest", "all"], default="nearest")
    ap.add_argument("--max-gap-days", type=int, default=None)
    ap.add_argument("--out", type=Path, default=cfg.DERIVED / "csf_values.csv")
    ap.add_argument("--full", action="store_true", help="include dates, gap, flags and ratios")
    a = ap.parse_args(argv)

    p = load_participants(a.participants)
    res = select_csf(p, clean_csf(a.csf), a.rule, a.max_gap_days)
    save = res if a.full else res[["Subject", "ID", "Group"] + (["CSF_examdate"] if a.rule == "all" else []) + MARKERS]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    save.to_csv(a.out, index=False)
    save.to_excel(a.out.with_suffix(".xlsx"), index=False)

    one = res.drop_duplicates("Subject")
    has = one[MARKERS].notna().any(axis=1)
    print(f"Rule: {a.rule}" + (f", max gap {a.max_gap_days} days" if a.max_gap_days else ""))
    print("Participants with CSF values, by group:")
    for g in ["AD", "MCI", "CN"]:
        x = has[one.Group == g]
        print(f"  {g:4s} {int(x.sum())} of {len(x)}")
    if a.rule != "all":
        gap = res.CSF_gap_days.dropna()
        print(f"CSF-to-MRI gap: median {gap.median():.0f} days (range {gap.min():.0f} to {gap.max():.0f}); "
              f"within 6 months: {(gap.abs() <= 183).sum()} of {len(gap)}")
        print(f"Samples with a value outside the assay range: {int(res.CSF_out_of_range.sum())}")
    print(f"Saved {a.out} and {a.out.with_suffix('.xlsx').name}")


if __name__ == "__main__":
    main()
