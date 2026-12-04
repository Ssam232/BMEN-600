"""Helper functions for step 2 (preparing scans for HippUnfold) and step 6 (collecting its subfield volumes).

Used by 02_prepare_scans_for_hippunfold.ipynb (run the notebook, not this file). Based on the team's original
BMEN600.ipynb (DICOM -> NIfTI conversion, BIDS restructuring, renaming), generalised to all three
groups, driven by the participant spreadsheet and the paths in config.py.

Workflow
  1. convert_to_bids()      DICOM (or an already-converted NIfTI) -> BIDS_DIR/sub-XXX/anat/sub-XXX_T1w.nii.gz
  2. hippunfold_command()   prints the HippUnfold command to run (outside Python)
  3. make_hippunfold_folders() / collect_volumes()
                            folders for each HippUnfold batch (AD/1-10, CN/1-10, MCI/1); subfield volumes per
                            hemisphere from HippUnfold's label maps, searched across all batch folders
  4. add_etiv()             adds intracranial volume (eTIV) to the volumes table
  5. make_qc_template()     data/derived/qc.csv for the visual quality check
Source DICOMs are never moved or deleted; finished subjects are skipped on re-runs.
"""
import json
import re
import shutil
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

import config as cfg


# --------------------------------------------------------------------------- participants
def load_participants(path=None):
    """Final study sample -> DataFrame with Subject (ADNI ID), ID (sub-XXX), Group, Sex, Age, ScanDate, Image_ID."""
    p = pd.read_excel(path or cfg.PARTICIPANTS_FILE, dtype=str)
    p = p.rename(columns={"Image Data ID": "Image_ID", "Acq Date": "ScanDate"})
    p["Age"] = p["Age"].astype(int)
    p["ScanDate"] = pd.to_datetime(p["ScanDate"])
    for col in ("Subject", "ID", "Image_ID"):
        assert p[col].is_unique, f"duplicate {col} in participant list"
    return p[["Subject", "ID", "Group", "Sex", "Age", "ScanDate", "Image_ID"]]


# --------------------------------------------------------------------------- 1. DICOM -> BIDS
def _subject_root(row):
    for cand in (cfg.DICOM_DIR / row.Group / row.ID, cfg.DICOM_DIR / row.Group / row.Subject,
                 cfg.DICOM_DIR / row.ID, cfg.DICOM_DIR / row.Subject):
        if cand.is_dir():
            return cand
    return None


def _find_source(row):
    """Return ('nifti', file) or ('dicom', folder) for one participant, or (None, reason)."""
    root = _subject_root(row)
    if root is None:
        return None, f"no folder named {row.ID} or {row.Subject} under {cfg.DICOM_DIR}"
    niftis = sorted(set(root.rglob(f"{row.ID}*T1w.nii.gz")) | set(root.rglob(f"{row.Subject}*T1w.nii.gz")))  # converted earlier
    if niftis:
        return "nifti", niftis[0]
    dirs = sorted({f.parent for f in root.rglob("*") if f.is_file() and f.suffix.lower() == ".dcm"})
    if not dirs:
        return None, f"no .dcm files under {root}"
    if len(dirs) > 1:  # several series: prefer the one for the selected image ID
        match = [d for d in dirs if row.Image_ID in str(d)]
        if len(match) != 1:
            return None, f"{len(dirs)} DICOM series under {root}; could not pick {row.Image_ID}"
        dirs = match
    return "dicom", dirs[0]


def convert_to_bids(participants, overwrite=False):
    """Create BIDS_DIR/sub-XXX/anat/sub-XXX_T1w.nii.gz for every participant. Returns a status table."""
    import dicom2nifti  # imported here so the rest of the module works without it
    cfg.BIDS_DIR.mkdir(parents=True, exist_ok=True)
    status = []
    for row in participants.itertuples():
        target = cfg.BIDS_DIR / row.ID / "anat" / f"{row.ID}_T1w.nii.gz"
        if target.exists() and not overwrite:
            status.append((row.ID, "already done")); continue
        kind, src = _find_source(row)
        if kind is None:
            status.append((row.ID, f"MISSING: {src}")); continue
        target.parent.mkdir(parents=True, exist_ok=True)
        try:
            if kind == "nifti":
                shutil.copy2(src, target)
            else:
                with tempfile.TemporaryDirectory() as tmp:
                    dicom2nifti.convert_directory(str(src), tmp, compression=True, reorient=True)
                    out = sorted(Path(tmp).glob("*.nii.gz"))
                    if len(out) != 1:
                        raise RuntimeError(f"expected 1 NIfTI, got {len(out)}")
                    shutil.move(str(out[0]), target)
            status.append((row.ID, f"converted from {kind}"))
        except Exception as e:  # keep going; report at the end
            status.append((row.ID, f"FAILED: {e}"))
    desc = cfg.BIDS_DIR / "dataset_description.json"
    if not desc.exists():
        desc.write_text(json.dumps({"Name": "BMEN600 ADNI3 year-1 T1w", "BIDSVersion": "1.8.0"}, indent=2))
    return pd.DataFrame(status, columns=["ID", "status"])


# --------------------------------------------------------------------------- 2. HippUnfold
def hippunfold_command(participant_ids=None, docker=True):
    """The command to run HippUnfold on the BIDS folder (run it in a terminal, not here)."""
    out = cfg.HIPPUNFOLD_DIRS[0]
    labels = f" --participant-label {' '.join(i.replace('sub-', '') for i in participant_ids)}" if participant_ids else ""
    args = f"participant --modality T1w -p --cores all{labels}"
    if docker:
        return (f'docker run -it --rm -v "{cfg.BIDS_DIR}:/bids" -v "{out}:/output" '
                f"khanlab/hippunfold:latest /bids /output {args}")
    return f'hippunfold "{cfg.BIDS_DIR}" "{out}" {args}'


# --------------------------------------------------------------------------- 3. volumes
def _label_table(dseg_file):
    """Label number -> name, from HippUnfold's *_dseg.tsv next to the map if present, else config defaults."""
    for tsv in (dseg_file.with_name(dseg_file.name.replace(".nii.gz", ".tsv")),
                *sorted(dseg_file.parent.glob("*desc-subfields*dseg.tsv"))):
        if tsv.exists():
            t = pd.read_csv(tsv, sep="\t")
            idx = next((c for c in t.columns if c.lower() in ("index", "label", "value")), None)
            name = next((c for c in t.columns if c.lower() in ("abbreviation", "name", "label_name")), None)
            if idx and name:
                return {int(i): str(n) for i, n in zip(t[idx], t[name])}
    return dict(cfg.HIPPUNFOLD_LABELS)


SPACE_PRIORITY = ("cropT1w", "T1w", "corobl")   # cropT1w is HippUnfold's recommended space for volumetry
_DSEG = re.compile(r"^(sub-[^_]+)_hemi-([LR])_(?:.*_)?desc-subfields_.*dseg\.nii\.gz$")


def make_hippunfold_folders(batches=None):
    """Create HIPPUNFOLD_DIRS[0]/<Group>/<batch>/ to drop each HippUnfold run's output into."""
    root = cfg.HIPPUNFOLD_DIRS[0]
    for group, n in (batches or cfg.HIPPUNFOLD_BATCHES).items():
        for b in range(1, n + 1):
            (root / group / str(b)).mkdir(parents=True, exist_ok=True)
    return root


def index_hippunfold_outputs():
    """One pass over all HippUnfold output folders -> every subfield label map found.

    Returns a DataFrame: ID, hemi, space, file, group_folder, batch_folder.
    group_folder/batch_folder are the first two folder names below the output root (e.g. AD, 3).
    """
    rows = []
    for root in map(Path, cfg.HIPPUNFOLD_DIRS):
        if not root.exists():
            continue
        for f in root.rglob("*desc-subfields*dseg.nii.gz"):
            m = _DSEG.match(f.name)
            space = re.search(r"_space-([^_]+)_", f.name)
            if not m or not space or space.group(1) not in SPACE_PRIORITY:
                continue
            parts = f.relative_to(root).parts
            rows.append({"ID": m.group(1), "hemi": m.group(2), "space": space.group(1), "file": f,
                         "group_folder": parts[0] if len(parts) > 1 else "",
                         "batch_folder": parts[1] if len(parts) > 2 else ""})
    return pd.DataFrame(rows, columns=["ID", "hemi", "space", "file", "group_folder", "batch_folder"])


def _choose(hits, group):
    """Pick one label map for a participant/hemisphere; return (file, issue or '')."""
    hits = hits.assign(rank=hits.space.map(SPACE_PRIORITY.index)).sort_values(["rank", "file"])
    best = hits[hits["rank"] == hits["rank"].min()]
    issue = ""
    if best.file.nunique() > 1:
        issue = "found in several folders: " + ", ".join(sorted(f"{g}/{b}" for g, b in zip(best.group_folder, best.batch_folder)))
    elif best.group_folder.iloc[0] not in ("", group) and best.group_folder.iloc[0] in cfg.HIPPUNFOLD_BATCHES:
        issue = f"filed under {best.group_folder.iloc[0]} but participant is {group}"
    return best.file.iloc[0], issue


def subfield_volumes(dseg_file):
    """Volume (mm^3) of each analysis region in one hemisphere's HippUnfold label map."""
    import nibabel as nib
    img = nib.load(str(dseg_file))
    data = np.asarray(img.dataobj).astype(int)
    voxel = float(np.prod(img.header.get_zooms()[:3]))
    names = _label_table(dseg_file)
    by_name = {names[i]: (data == i).sum() * voxel for i in names}
    out = {k: by_name.get(lbl, np.nan) for k, lbl in cfg.SUBFIELDS.items()}
    for k, lbls in cfg.WHOLE.items():
        out[k] = sum(by_name.get(lbl, 0.0) for lbl in lbls)
    missing = [lbl for lbl in cfg.SUBFIELDS.values() if lbl not in by_name]
    if missing:
        raise ValueError(f"{dseg_file.name}: labels {missing} not found; check config.HIPPUNFOLD_LABELS")
    return out


def collect_volumes(participants):
    """Read every participant's left and right subfield label maps -> data/derived/volumes.csv.

    Works with HippUnfold run in batches (e.g. data/hippunfold/AD/1 ... AD/10, CN/1 ... CN/10, MCI/1):
    all folders under config.HIPPUNFOLD_DIRS are searched in one pass. Returns (volumes, problems), where
    problems lists missing hemispheres, duplicates across batches and participants filed under the wrong group.
    A per-participant record is saved to data/derived/hippunfold_collection.csv.
    """
    idx = index_hippunfold_outputs()
    rows, problems, log = [], [], []
    for row in participants.itertuples():
        r = {"Subject": row.Subject, "ID": row.ID}
        for hemi in ("L", "R"):
            hits = idx[(idx.ID == row.ID) & (idx.hemi == hemi)]
            if hits.empty:
                problems.append(f"{row.ID} ({row.Group}) hemi-{hemi}: not found")
                log.append({"ID": row.ID, "Group": row.Group, "hemi": hemi, "file": "", "issue": "not found"})
                continue
            f, issue = _choose(hits, row.Group)
            if issue:
                problems.append(f"{row.ID} ({row.Group}) hemi-{hemi}: {issue}")
            r.update({f"{k}_{hemi}": v for k, v in subfield_volumes(f).items()})
            log.append({"ID": row.ID, "Group": row.Group, "hemi": hemi, "file": str(f), "issue": issue})
        rows.append(r)
    extra = sorted(set(idx.ID) - set(participants.ID))
    if extra:
        problems.append(f"{len(extra)} participant(s) in the HippUnfold folders but not in the spreadsheet (ignored): "
                        + ", ".join(extra[:10]) + (" ..." if len(extra) > 10 else ""))
    vols = pd.DataFrame(rows)
    cfg.DERIVED.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(log).to_csv(cfg.DERIVED / "hippunfold_collection.csv", index=False)
    out = cfg.DERIVED / "volumes.csv"
    if out.exists() and "eTIV" in pd.read_csv(out).columns:   # keep eTIV already added
        vols = vols.merge(pd.read_csv(out)[["Subject", "eTIV"]], on="Subject", how="left")
    vols.to_csv(out, index=False)
    return vols, problems


def etiv_source():
    """The eTIV file to use: config.ETIV_FILE, else an ADNI UCSF FreeSurfer 7 table in data/raw, else None."""
    if cfg.ETIV_FILE.exists():
        return cfg.ETIV_FILE
    tables = sorted(cfg.RAW.glob("UCSFFSX7*.csv"))
    return tables[-1] if tables else None


# --------------------------------------------------------------------------- 4. eTIV
def add_etiv(participants, source=None):
    """Add eTIV to volumes.csv.

    source: CSV with Subject,eTIV or ID,eTIV (default config.ETIV_FILE, e.g. written by run_synthseg.py), or an ADNI UCSF FreeSurfer table
    (e.g. UCSFFSX7*.csv) with PTID/IMAGEUID/ST10CV columns - matched on the image ID of the scan used.
    """
    src = Path(source or etiv_source() or cfg.ETIV_FILE)
    e = pd.read_csv(src)
    if {"Subject", "eTIV"} <= set(e.columns):
        e = e[["Subject", "eTIV"]]
    elif {"ID", "eTIV"} <= set(e.columns):            # sub-XXX IDs (e.g. SynthSeg output) -> ADNI Subject
        e = participants[["Subject", "ID"]].merge(e[["ID", "eTIV"]], on="ID", how="inner")[["Subject", "eTIV"]]
    elif {"PTID", "IMAGEUID", "ST10CV"} <= set(e.columns):
        img = participants.assign(IMAGEUID=participants.Image_ID.str.lstrip("I").astype(int))
        e = e.assign(IMAGEUID=pd.to_numeric(e.IMAGEUID, errors="coerce"))
        e = img.merge(e[["PTID", "IMAGEUID", "ST10CV"]], left_on=["Subject", "IMAGEUID"],
                      right_on=["PTID", "IMAGEUID"], how="inner")[["Subject", "ST10CV"]].rename(columns={"ST10CV": "eTIV"})
    else:
        raise ValueError(f"{src.name}: need columns Subject,eTIV / ID,eTIV / PTID,IMAGEUID,ST10CV")
    e = e.dropna(subset=["eTIV"])
    assert e.Subject.is_unique, "more than one eTIV per participant"
    path = cfg.DERIVED / "volumes.csv"
    vols = pd.read_csv(path).drop(columns="eTIV", errors="ignore").merge(e, on="Subject", how="left")
    vols.to_csv(path, index=False)
    return vols


# --------------------------------------------------------------------------- 5. QC
def make_qc_template(participants):
    """data/derived/qc.csv with an empty QC_pass column (1 = pass, 0 = fail). Never overwrites."""
    path = cfg.DERIVED / "qc.csv"
    if path.exists():
        return path, False
    cfg.DERIVED.mkdir(parents=True, exist_ok=True)
    participants[["Subject", "ID", "Group"]].assign(QC_pass="", QC_notes="").to_csv(path, index=False)
    return path, True
