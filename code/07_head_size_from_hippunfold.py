"""
Step 7 of 9: 07_head_size_from_hippunfold.py
============================================

Estimate each participant's head size from the affine registration HippUnfold already ran.

Syntax
------
    python code/07_head_size_from_hippunfold.py --logs data/hippunfold [--out data/derived/head_size_scaling.csv]

Description
-----------
Before segmenting the hippocampus, HippUnfold registers every T1-weighted scan
(sub-XXX_desc-preproc_T1w.nii.gz) to its CITI168 head template with NiftyReg reg_aladin, using a
12-parameter affine transform. The log of that step (sub-XXX_from-T1w_to-CITI168_log.txt, found in
each subject's HippUnfold output) prints the transform at the end of every resolution level.

reg_aladin is run with the template as the reference (-ref) and the participant's scan as the
floating image (-flo). The printed "forward" matrix maps template coordinates onto the participant's
scan, so the determinant of its 3 x 3 linear part is

        head scale = det(A) = (participant head volume) / (template head volume).

A participant whose head is 10% larger in volume than the template gets 1.10. Because every
participant is compared with the same template, the template volume is a constant: multiplying by it
would turn the scale into mm^3 but would not change any correlation, rank or regression result in
this analysis. The scale is therefore used as it is.

This is the same idea as FreeSurfer's estimated total intracranial volume (eTIV), which is computed
from the determinant of the affine transform to the MNI305 atlas (Buckner et al., 2004,
NeuroImage 23:724-738, doi:10.1016/j.neuroimage.2004.06.018). It differs from FreeSurfer's eTIV in
the template (CITI168 head template, not MNI305) and in that no atlas scaling constant is applied.

Why not whole-brain volume? Brain tissue shrinks with Alzheimer's disease, so adjusting hippocampal
volume for brain volume would remove part of the disease effect the study is trying to measure. The
skull does not shrink, so intracranial (head) size is the standard covariate.

Input
-----
--logs    Folder searched recursively for files named *_from-T1w_to-CITI168_log.txt.
--out     Output CSV. Default: data/derived/head_size_scaling.csv (git-ignored; read by steps 8 and 9).

Output
------
A CSV with one row per participant:
    ID          study ID (sub-XXX), taken from the log file name
    eTIV        head scale, det(A) (dimensionless; 1.00 = same size as the template)
    a11 ... a33 the 3 x 3 linear part of the final (level 3/3) forward matrix, for checking
    tx, ty, tz  the translation part (mm), for checking

Example
-------
    python code/07_head_size_from_hippunfold.py --logs "/path/to/BMEN 600 Group/hippunfold"
    python code/08_biomarker_subfield_analysis.py      (picks up data/derived/head_size_scaling.csv)
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

HEADER = "Final forward transformation matrix::"
LOG_GLOB = "*_from-T1w_to-CITI168_log.txt"


def final_forward_matrix(text: str) -> np.ndarray:
    """
    final_forward_matrix  Return the last 'Final forward transformation matrix' in a reg_aladin log.

    A = final_forward_matrix(text)

    reg_aladin prints one forward matrix per resolution level (3 levels). The last one is the
    finished registration. Returns a 4 x 4 array. Raises ValueError if no matrix is found.
    """
    # Google Drive exports may escape '-' as '\-'; remove backslashes before parsing numbers.
    lines = [ln.replace("\\", "").strip() for ln in text.splitlines()]
    starts = [i for i, ln in enumerate(lines) if ln.endswith(HEADER)]
    if not starts:
        raise ValueError("no 'Final forward transformation matrix' found")
    i = starts[-1]
    rows = []
    for ln in lines[i + 1:i + 5]:
        nums = re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", ln)
        rows.append([float(x) for x in nums[:4]])
    A = np.array(rows)
    if A.shape != (4, 4):
        raise ValueError(f"matrix has shape {A.shape}, expected (4, 4)")
    return A


def head_scale(A: np.ndarray) -> float:
    """head_scale  Determinant of the 3 x 3 linear part: participant / template volume ratio."""
    return float(np.linalg.det(A[:3, :3]))


def collect(log_dir: Path) -> pd.DataFrame:
    """
    collect  Parse every CITI168 registration log under log_dir.

    T = collect(log_dir)

    The study ID is read from the start of the file name (sub-XXX). If the same ID appears twice
    (for example a re-run), the file found last in sorted path order is kept and a warning printed.
    """
    rows = {}
    for f in sorted(log_dir.rglob(LOG_GLOB)):
        sid = re.match(r"(sub-[A-Za-z0-9]+)", f.name)
        if not sid:
            continue
        A = final_forward_matrix(f.read_text(errors="replace"))
        if sid.group(1) in rows:
            print(f"warning: {sid.group(1)} found more than once; using {f}")
        rec = {"ID": sid.group(1), "eTIV": head_scale(A)}
        rec.update({f"a{r + 1}{c + 1}": A[r, c] for r in range(3) for c in range(3)})
        rec.update({"tx": A[0, 3], "ty": A[1, 3], "tz": A[2, 3]})
        rows[sid.group(1)] = rec
    if not rows:
        raise FileNotFoundError(f"no files matching {LOG_GLOB} under {log_dir}")
    return pd.DataFrame(rows.values()).sort_values("ID").reset_index(drop=True)


def main() -> None:
    here = Path(__file__).resolve()
    ap = argparse.ArgumentParser(description=__doc__.split("Syntax")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--logs", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=here.parents[1] / "data" / "derived" / "head_size_scaling.csv")
    args = ap.parse_args()

    t = collect(args.logs)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(args.out, index=False, float_format="%.7g")
    print(f"{len(t)} participants written to {args.out}")
    print(t["eTIV"].describe().round(3).to_string())


if __name__ == "__main__":
    main()
