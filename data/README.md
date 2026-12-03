# Data (not in git)

ADNI data cannot be redistributed, so nothing in this folder except the README files is committed.
Each team member downloads the files from ADNI/IDA and places them here. All paths are set in `code/config.py`.

## `data/raw/` - downloads and team files

| File | Source |
|---|---|
| `ADNI_Participants.xlsx` | Final study sample (team): Image Data ID, Acq Date, Subject, ID (sub-001...), Group, Sex, Age |
| `UPENNBIOMK_ROCHE_ELECSYS_06Oct2026.csv` | ADNI download: UPenn Roche Elecsys CSF biomarkers |
| `etiv.csv` *or* an ADNI `UCSFFSX7*.csv` table | Intracranial volume: from `code/06_head_size_from_hippunfold.py` (used) or `code/archive/run_synthseg.py` (not used) (SynthSeg total intracranial volume, `Subject,ID,eTIV`, mm³), or an ADNI FreeSurfer table with `PTID, IMAGEUID, ST10CV` |
| `BMEN_AD_10_09_2026.csv`, `BMEN_MCI_10_09_2026.csv`, `BMEN_CN_10_09_2026.csv` | IDA Advanced Image Search exports (ADNI3, year-1, MPRAGE) - step 1 only |

## `data/hippunfold/` - HippUnfold outputs, one folder per batch

```
data/hippunfold/AD/1 ... AD/10
data/hippunfold/CN/1 ... CN/10
data/hippunfold/MCI/1
```

Copy each HippUnfold run's whole output folder into its batch folder. Step 3 searches all of them
(details in `data/hippunfold/README.md`).

## Other image folders (step 2) - can live on another drive (set in `config.py`)

| Folder | Contents |
|---|---|
| `data/dicom/` (`DICOM_DIR`) | `<Group>/<sub-XXX>/.../*.dcm` as downloaded (or already-converted `sub-XXX_*T1w.nii.gz`) |
| `data/bids/` (`BIDS_DIR`) | HippUnfold input, created by step 2: `sub-XXX/anat/sub-XXX_T1w.nii.gz` |
| `data/hippunfold_input/` (`HIPPUNFOLD_INPUT_DIR`) | HippUnfold input split into batches for `03_run_hippunfold.py`: `<Group>/<batch>/sub-XXX/anat/sub-XXX_T1w.nii.gz` |

## `data/synthseg/` - SynthSeg work folder (`code/archive/run_synthseg.py`, not used in the final analysis)

`input/` (copies of the T1s), `output/` (segmentations), `resampled/` (T1s on the segmentation grid, for QC),
`volumes/` (SynthSeg volume tables), `license.txt` (your FreeSurfer licence), `synthseg_run.log`. Never committed.

## `data/derived/` - created by the scripts

| File | Made by | Contents |
|---|---|---|
| `subjects.csv`, `matches_AD.csv`, `matches_MCI.csv` | step 1 | matching results with reasons |
| `volumes.csv` | step 3 (or step 2 cell D) | `Subject, ID, <region>_L, <region>_R, eTIV` |
| `hippunfold_collection.csv` | step 3 (or step 2 cell D) | which label map was used for each participant and hemisphere, and any issue |
| `qc.csv` | step 2 (filled in by hand) | `Subject, ID, Group, QC_pass (1/0), QC_notes` |
| `analysis_dataset.csv` | step 3 | one row per participant: demographics, volumes, CSF |
