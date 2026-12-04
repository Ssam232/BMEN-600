"""Shared settings for the BMEN 600 ADNI pipeline.

Every script and notebook imports this file, so paths and analysis choices are set in one place.
Data live under data/ (never committed - see data/README.md). If your images are on another drive,
change DICOM_DIR / BIDS_DIR / HIPPUNFOLD_DIRS below (e.g. Path("D:/BMEN_600/ADNI")).
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"          # ADNI/IDA downloads (git-ignored)
DERIVED = ROOT / "data" / "derived"  # subject-level outputs (git-ignored)
OUTPUTS = ROOT / "results"           # aggregate tables and figures (safe to commit)

# ---- Final study sample (one row per participant / scan), set by the team ----
# Columns used: Image Data ID, Acq Date, Subject, ID (sub-001...), Group, Sex, Age
PARTICIPANTS_FILE = RAW / "ADNI_Participants.xlsx"

# ---- IDA exports (Advanced Image Search -> CSV), one per diagnostic group (step 1 only) ----
IDA_EXPORTS = {
    "AD": RAW / "BMEN_AD_10_09_2026.csv",
    "MCI": RAW / "BMEN_MCI_10_09_2026.csv",
    "CN": RAW / "BMEN_CN_10_09_2026.csv",
}
# ---- UPenn Roche Elecsys CSF biomarkers (ADNI download) ----
CSF_FILE = RAW / "UPENNBIOMK_ROCHE_ELECSYS_06Oct2026.csv"

# ---- Step 2: image folders (change to your drive if needed) ----
DICOM_DIR = ROOT / "data" / "dicom"            # DICOM_DIR/<Group>/<sub-XXX or ADNI subject>/.../*.dcm
BIDS_DIR = ROOT / "data" / "bids"              # HippUnfold input: BIDS_DIR/sub-XXX/anat/sub-XXX_T1w.nii.gz
HIPPUNFOLD_DIRS = [ROOT / "data" / "hippunfold"]  # HippUnfold output root(s); every folder below is searched
# HippUnfold was run in batches; drop each run's output folder into HIPPUNFOLD_DIRS[0]/<Group>/<batch>/
HIPPUNFOLD_BATCHES = {"AD": 10, "CN": 10, "MCI": 1}
# HippUnfold input: one BIDS folder per batch, HIPPUNFOLD_INPUT_DIR/<Group>/<batch>/sub-XXX/anat/sub-XXX_T1w.nii.gz
# (the layout made by the team's original preprocessing notebook). Change to your drive, e.g. Path("D:/BMEN_600/hippunfold/input")
HIPPUNFOLD_INPUT_DIR = ROOT / "data" / "hippunfold_input"
HIPPUNFOLD_RUNNER = "docker"                     # "docker" (Docker Desktop) or "local" (hippunfold command installed)
HIPPUNFOLD_IMAGE = "khanlab/hippunfold:latest"   # Docker image
HIPPUNFOLD_CORES = "all"
# Intracranial volume: CSV with columns Subject,eTIV (or ID,eTIV); if absent, an ADNI UCSFFSX7*.csv table in
# data/raw is used. code/archive/run_synthseg.py (not used) wrote this file from SynthSeg's "total intracranial" volume (mm^3).
ETIV_FILE = RAW / "etiv.csv"
# SynthSeg (FreeSurfer 7.4.1, Docker) for total intracranial volume - code/archive/run_synthseg.py (not used; head size comes from 07_head_size_from_hippunfold.py)
SYNTHSEG_DIR = ROOT / "data" / "synthseg"        # work folder: input/, output/, volumes/, license.txt, log
SYNTHSEG_IMAGE = "freesurfer/freesurfer:7.4.1"
SYNTHSEG_THREADS = 8

# ---- Matching rules (step 1) ----
AGE_CALIPER = 3            # controls must be within +/- this many years
CONTROLS_PER_CASE = 2      # 2 controls per AD and per MCI participant
# Participants kept with a single control because only one eligible control exists (team decision, Oct 2026).
# ADNI subject numbers are kept out of the public repository, so the list is read from a git-ignored file:
# data/raw/allow_one_control.txt, one ADNI subject number per line (the team's copy has one AD participant).
_ONE_CONTROL_FILE = RAW / "allow_one_control.txt"
ALLOW_ONE_CONTROL = ([l.strip() for l in _ONE_CONTROL_FILE.read_text().splitlines() if l.strip()]
                     if _ONE_CONTROL_FILE.exists() else [])

# ---- HippUnfold subfields (bigbrain atlas) ----
# Default label numbers of the HippUnfold subfield map; overridden by the label table HippUnfold writes
# next to the map (*_dseg.tsv) when present.
HIPPUNFOLD_LABELS = {1: "Sub", 2: "CA1", 3: "CA2", 4: "CA3", 5: "CA4", 6: "DG", 7: "SRLM", 8: "Cyst"}
# Analysis name -> HippUnfold label name
SUBFIELDS = {"subiculum": "Sub", "CA1": "CA1", "CA2": "CA2", "CA3": "CA3", "CA4": "CA4", "DG": "DG"}
# Whole hippocampus = all hippocampal labels (cysts excluded)
WHOLE = {"whole_hippocampus": ["Sub", "CA1", "CA2", "CA3", "CA4", "DG", "SRLM"]}

# ---- Analysis choices (steps 3 and 4) ----
# CSF markers analysed: column name -> label. t-tau and p-tau181 are log-transformed in step 6.
MARKERS = {"ABETA42": "Abeta42", "log_TAU": "log t-tau", "log_PTAU": "log p-tau181"}
COVARIATES = ["Age", "sex_male", "eTIV"]

# Roche Elecsys measuring ranges (pg/mL); values outside are flagged in the CSF file COMMENT column.
ASSAY_RANGE = {"ABETA42": (200, 1700), "TAU": (80, 1300), "PTAU": (8, 120)}

N_BOOT = 5000
SEED = 600
FDR_Q = 0.05
MIN_N = 8   # skip a group-level estimate with fewer participants than this
