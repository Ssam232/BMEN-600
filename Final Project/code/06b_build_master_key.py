"""Step 6b of 9: fill the Master_Key sheet that steps 8 and 9 read.

This replaces the hand-copying the team originally did. It takes the outputs of steps 4 to 6 and writes
them into the Master_Key sheet of data/raw/ADNI_Participants.xlsx, in the column positions that
08_biomarker_subfield_analysis.py and 09_group_volume_comparison.py read.

Syntax (run from the Final Project folder)
------
    python code/06b_build_master_key.py              # fill Master_Key (a backup is saved first)
    python code/06b_build_master_key.py --check      # compare with the existing sheet, change nothing

Inputs
------
  * data/raw/ADNI_Participants.xlsx, sheet Master_Key, columns A-G (Image Data ID, Acq Date, Subject,
    ID, Group, Sex, Age): the study sample fixed after step 1 (one scan per individual). Steps 2 and 6
    already read these columns, so the file exists before this step runs.
  * data/derived/qc.csv from step 4 (see code/04_quality_control.md): ID, HippUnfold (QC code, e.g. PP),
    Notes (reviewer note, may be blank).
  * data/derived/analysis_dataset.csv from step 6: left and right subfield volumes (subiculum, CA1, CA2,
    CA3, CA4, DG) and the CSF values (ABETA42, TAU, PTAU) from the sample closest in time to the scan.

What it writes (one row per individual, matched on the study ID in column D)
------------------------------------------------------------------------------
  H HippUnfold, I Notes                QC code and note from step 4
  J ABETA42, K TAU, L PTAU             CSF values in pg/mL (blank when no CSF sample)
  M TotalHC, N Sub, O CA1, P CA2,      mean of the left and right hemispheres, mm^3. CA4+DG = CA4 + DG.
  Q CA3, R CA4+DG                      TotalHC = Sub + CA1 + CA2 + CA3 + CA4 + DG (the analysed labels;
                                       SRLM and cysts are not included)
  S-X  left-hemisphere values, Y-AD right-hemisphere values (same order: TotalHC, Sub, CA1, CA2, CA3, CA4+DG)

Values are written as numbers, not formulas, so pandas reads them directly. Every other sheet and
column is left as it is. Nothing here is uploaded anywhere; the workbook is git-ignored.

Next: python code/07_head_size_from_hippunfold.py --logs data/hippunfold
"""
import argparse
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as cfg  # noqa: E402

SHEET = "Master_Key"
HEADERS = ["Image Data ID", "Acq Date", "Subject", "ID", "Group", "Sex", "Age", "HippUnfold", "Notes",
           "ABETA42", "TAU", "PTAU", "TotalHC", "Sub", "CA1", "CA2", "CA3", "CA4+DG",
           "LTotalHC", "LSub", "LCA1", "LCA2", "LCA3", "LCA4+DG",
           "RTotalHC", "RSub", "RCA1", "RCA2", "RCA3", "RCA4+DG"]
VOL = ["TotalHC", "Sub", "CA1", "CA2", "CA3", "CA4+DG"]          # columns M-R (and the L/R blocks)
FIRST_FILLED = HEADERS.index("HippUnfold") + 1                   # Excel column H (1-based = 8)


def hemisphere_volumes(df, h):
    """Six analysis volumes for hemisphere h ('L' or 'R') from step 6's per-label columns."""
    v = pd.DataFrame(index=df.index)
    v["Sub"] = df[f"subiculum_{h}"]
    for k in ("CA1", "CA2", "CA3"):
        v[k] = df[f"{k}_{h}"]
    v["CA4+DG"] = df[f"CA4_{h}"] + df[f"DG_{h}"]
    v["TotalHC"] = v[["Sub", "CA1", "CA2", "CA3", "CA4+DG"]].sum(axis=1, min_count=5)
    return v[VOL]


def build_rows(sample, qc, data):
    """Master_Key columns H onward for every individual in `sample` (indexed by study ID)."""
    d = data.set_index("ID")
    L, R = hemisphere_volumes(d, "L"), hemisphere_volumes(d, "R")
    out = pd.DataFrame(index=sample.ID)
    q = qc.set_index("ID")
    out["HippUnfold"] = q["HippUnfold"].reindex(out.index)
    out["Notes"] = q["Notes"].reindex(out.index) if "Notes" in q else np.nan
    for c in ("ABETA42", "TAU", "PTAU"):
        out[c] = d[c].reindex(out.index) if c in d else np.nan
    for k in VOL:
        out[k] = ((L[k] + R[k]) / 2).reindex(out.index)
    for k in VOL:
        out["L" + k] = L[k].reindex(out.index)
    for k in VOL:
        out["R" + k] = R[k].reindex(out.index)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workbook", type=Path, default=cfg.PARTICIPANTS_FILE)
    ap.add_argument("--qc", type=Path, default=cfg.DERIVED / "qc.csv")
    ap.add_argument("--data", type=Path, default=cfg.DERIVED / "analysis_dataset.csv")
    ap.add_argument("--check", action="store_true", help="compare with the existing sheet; write nothing")
    a = ap.parse_args(argv)

    qc = pd.read_csv(a.qc, dtype={"ID": str, "HippUnfold": str, "Notes": str})
    missing = {"ID", "HippUnfold"} - set(qc.columns)
    assert not missing, f"{a.qc.name} needs columns ID and HippUnfold (and optionally Notes); missing {missing}"
    qc["HippUnfold"] = qc["HippUnfold"].str.strip()
    data = pd.read_csv(a.data)
    data["ID"] = data["ID"].astype(str).str.strip()

    import openpyxl
    assert a.workbook.exists(), (f"{a.workbook} not found: put the study sample (columns A-G of {SHEET}) "
                                 "there first; see data/README.md")
    wb = openpyxl.load_workbook(a.workbook)
    ws = wb[SHEET]
    ids = [str(ws.cell(r, 4).value).strip() for r in range(2, ws.max_row + 1)]
    sample = pd.DataFrame({"ID": [i for i in ids if i and i != "None"]})
    rows_by_id = {i: r for r, i in zip(range(2, ws.max_row + 1), ids)}

    new = build_rows(sample, qc, data)
    no_qc = new.HippUnfold.isna().sum()
    no_vol = new.TotalHC.isna().sum()
    no_csf = new.ABETA42.isna().sum()
    print(f"Master_Key: {len(new)} individuals; missing QC code {no_qc}, missing volumes {no_vol}, "
          f"no CSF sample {no_csf}.")

    if a.check:
        old = pd.read_excel(a.workbook, sheet_name=SHEET).set_index("ID")
        old.index = old.index.astype(str).str.strip()
        print("Comparison with the existing sheet (largest absolute difference per column):")
        for col in ["ABETA42", "TAU", "PTAU"] + VOL:
            diff = (new[col] - pd.to_numeric(old[col].reindex(new.index), errors="coerce")).abs().max()
            print(f"  {col:<8} {diff:.6g}")
        codes = (new.HippUnfold.fillna("") != old["HippUnfold"].reindex(new.index).astype(str).str.strip()
                 .replace("nan", "")).sum()
        print(f"  QC codes that differ: {codes}")
        return

    backup = cfg.DERIVED / f"{a.workbook.stem}_before_06b{a.workbook.suffix}"
    cfg.DERIVED.mkdir(parents=True, exist_ok=True)
    shutil.copy2(a.workbook, backup)
    for c, h in enumerate(HEADERS[FIRST_FILLED - 1:], start=FIRST_FILLED):
        ws.cell(1, c, h)
    for i, row in new.iterrows():
        r = rows_by_id[i]
        for c, h in enumerate(HEADERS[FIRST_FILLED - 1:], start=FIRST_FILLED):
            v = row[h]
            ws.cell(r, c, None if (isinstance(v, float) and np.isnan(v)) or v is None or v is pd.NA else
                    (float(v) if isinstance(v, (int, float, np.floating)) else v))
    wb.save(a.workbook)
    print(f"Wrote columns H-AD of {SHEET} in {a.workbook} (backup of the previous file: {backup})")
    print("Next: python code/07_head_size_from_hippunfold.py --logs data/hippunfold")


if __name__ == "__main__":
    main()
