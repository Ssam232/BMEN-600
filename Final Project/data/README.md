# Data (not in git)

ADNI data cannot be redistributed, so nothing in this folder except the README files is committed.
Each team member downloads the files from ADNI/IDA and places them here. All paths are set in `code/config.py`.

## `data/raw/` - downloads and team files

| File | Source |
|---|---|
| `ADNI_Participants.xlsx` | Sheet `Master_Key`. Columns A-G: the final study sample fixed by the team after step 1 (Image Data ID, Acq Date, Subject, ID sub-001..., Group, Sex, Age). Columns H-AD (QC code and note, CSF, volumes) are filled by step 6b |
| `UPENNBIOMK_ROCHE_ELECSYS_06Oct2026.csv` | ADNI download: UPenn Roche Elecsys CSF biomarkers |
| `etiv.csv` *or* an ADNI `UCSFFSX7*.csv` table | Optional, not used for the paper (head size comes from step 7, `data/derived/head_size_scaling.csv`): an intracranial volume file `Subject,ID,eTIV`, or an ADNI FreeSurfer table with `PTID, IMAGEUID, ST10CV`, read by step 6 |
| `BMEN_AD_10_09_2026.csv`, `BMEN_MCI_10_09_2026.csv`, `BMEN_CN_10_09_2026.csv` | IDA Advanced Image Search exports (ADNI3, year-1, MPRAGE) - step 1 only |

## `data/hippunfold/` - HippUnfold outputs, one folder per batch

```
data/hippunfold/AD/1 ... AD/10
data/hippunfold/CN/1 ... CN/10
data/hippunfold/MCI/1
```

Copy each HippUnfold run's whole output folder into its batch folder. Step 6 searches all of them
(details in `data/hippunfold/README.md`).

## Other image folders (step 2) - can live on another drive (set in `config.py`)

| Folder | Contents |
|---|---|
| `data/dicom/` (`DICOM_DIR`) | `<Group>/<sub-XXX>/.../*.dcm` as downloaded (or already-converted `sub-XXX_*T1w.nii.gz`) |
| `data/bids/` (`BIDS_DIR`) | HippUnfold input, created by step 2: `sub-XXX/anat/sub-XXX_T1w.nii.gz` |
| `data/hippunfold_input/` (`HIPPUNFOLD_INPUT_DIR`) | HippUnfold input split into batches for `03_run_hippunfold.py`: `<Group>/<batch>/sub-XXX/anat/sub-XXX_T1w.nii.gz` |

## `data/derived/` - created by the scripts

| File | Made by | Contents |
|---|---|---|
| `subjects.csv`, `matches_AD.csv`, `matches_MCI.csv` | step 1 | matching results with reasons |
| `volumes.csv` | step 6 (or step 2 cell D) | `Subject, ID, <region>_L, <region>_R, eTIV` |
| `hippunfold_collection.csv` | step 6 (or step 2 cell D) | which label map was used for each participant and hemisphere, and any issue |
| `qc.csv` | step 4 (filled in by hand) | `ID, HippUnfold, Notes`: QC code per hemisphere (`PP` = both passed) and reviewer note |
| `analysis_dataset.csv` | step 6 | one row per participant: demographics, volumes, CSF |
| `head_size_scaling.csv` | step 7 | `ID, eTIV` (head scale = determinant of HippUnfold's affine to CITI168) plus the affine matrix entries |
| `exclusions/included_participants.csv`, `exclusions/excluded_participants.csv` | step 8 | who entered the biomarker analysis and why the others did not |
| `volume_comparison/included_participants.csv`, `volume_comparison/excluded_participants.csv` | step 9 | the same for the volume comparison |
