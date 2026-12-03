# Tau Much, Too Late? CSF Biomarkers and Hippocampal Subfield Volumes from Healthy Aging to Alzheimer's Disease

**BMEN 600 · Group 13** · Miaesha Khairul, Adithi Madireddy, Abdul-Samad Ahmed, Moustafa Abbadi

**Research question.** Do CSF amyloid-β42 (Aβ42), total tau (t-tau) and phosphorylated tau-181 (p-tau181) relate to hippocampal subfield volumes, and does this differ between cognitively normal (CN), mild cognitive impairment (MCI) and Alzheimer's disease (AD) groups?

**Answer from this sample** (ADNI3, 66 participants: CN 34, MCI 24, AD 8; adjusted for age, sex and head size):

1. No biomarker–volume correlation survived false-discovery-rate (FDR) correction (0 of 54). Five reached p < 0.05 before correction and are treated as exploratory.
2. The associations did not differ between groups (0 of 18 biomarker × group interactions).
3. CA4 + dentate gyrus was 22% smaller in AD than CN (q = 0.017), and stayed smaller with CSF Aβ42 and p-tau181 held equal (q = 0.040).

Full results: [`results/results_summary.md`](results/results_summary.md) · full method documentation: [`docs/Documentation.md`](docs/Documentation.md)

---

## Quick start: reproduce the results

You need approved ADNI access (the data cannot be shared here), Python 3.10+, and for steps 2–3 Docker Desktop.

**To reproduce the final statistics only** (fastest; about 3 minutes):

```bash
git clone https://github.com/Ssam232/BMEN-600.git
cd BMEN-600
pip install -r requirements.txt
# put the team spreadsheet ADNI_Participants.xlsx (sheet "Master_Key") in data/raw/
# put head_size_scaling.csv in data/derived/  (or run step 6 below)
python code/07_csf_subfield_analysis.py
```

Tables and figures are written to `results/`. The same seed (600) gives identical numbers every run.

**To reproduce everything from the ADNI downloads**, run the steps below in order. Each script prints what it read and wrote, and every path is set in [`code/config.py`](code/config.py).

| Step | Run | What it does | Needs | Writes |
|---|---|---|---|---|
| 1 | `python code/01_select_and_match.py` | Picks the ADNI3 year-1 MPRAGE scans and matches 2 CN controls to each AD participant by sex and age (±3 y) | IDA search exports in `data/raw/` | keep/remove lists (`data/derived/`), `results/cohort/` |
| 2 | open `code/02_preprocessing.ipynb` | Converts DICOM to NIfTI (dicom2nifti) and lays the scans out in BIDS batches for HippUnfold | DICOMs in `data/dicom/` | `data/hippunfold_input/` |
| 3 | `python code/03_run_hippunfold.py --gpu` | Runs HippUnfold (Docker, T1w mode) on every batch; skips finished batches | Docker; see [`docs/HIPPUNFOLD_GPU_SETUP.md`](docs/HIPPUNFOLD_GPU_SETUP.md) for GPU setup | `data/hippunfold/<Group>/<batch>/` |
| 4 | *(manual)* visual QC | Each segmentation is inspected in both hemispheres and coded (`PP` = passed both) | HippUnfold QC images | QC column of the spreadsheet |
| 5 | `python code/04_extract_csf.py`, then `python code/05_merge_volumes.py` | CSF Aβ42, t-tau, p-tau181 (sample closest to the MRI, haemolysed samples removed); subfield volumes from the HippUnfold label maps | UPenn Elecsys CSV, HippUnfold outputs | `data/derived/` |
| 6 | `python code/06_head_size_from_hippunfold.py --logs data/hippunfold` | Head size from the determinant of HippUnfold's affine registration (the eTIV principle) | HippUnfold logs | `data/derived/head_size_scaling.csv` |
| 7 | `python code/07_csf_subfield_analysis.py` | Exclusions, Table 1, partial Spearman correlations with CIs and FDR, interaction tests, group volume models, all figures | `data/raw/ADNI_Participants.xlsx` | `results/` |

Between steps 5 and 7, the team compiled QC codes, CSF values and volumes into the `Master_Key` sheet of `ADNI_Participants.xlsx`; the expected columns are listed in [`docs/Documentation.md`](docs/Documentation.md#spreadsheet-columns-read-by-column-letter-not-by-header). [`run_pipeline.ipynb`](run_pipeline.ipynb) runs steps 1, 5, 6 and 7 from one notebook.

---

## Repository layout

```text
BMEN-600/
├── README.md                 you are here
├── requirements.txt          Python packages
├── run_pipeline.ipynb        runs the scripted steps in order
├── code/                     numbered in run order (see the table above)
│   ├── config.py             every path and setting in one place
│   ├── 01_select_and_match.py
│   ├── 02_preprocessing.ipynb    (+ preprocess_hippunfold.py, its helper functions)
│   ├── 03_run_hippunfold.py
│   ├── 04_extract_csf.py
│   ├── 05_merge_volumes.py
│   ├── 06_head_size_from_hippunfold.py
│   ├── 07_csf_subfield_analysis.py   the final analysis
│   └── archive/              earlier versions kept for the record (not used for the final results)
├── results/                  aggregate outputs only (safe to share)
│   ├── results_summary.md    plain-language summary, regenerated on every run
│   ├── cohort/               Table 1 of the 112-participant starting sample
│   ├── tables/               all 54 correlations, interaction tests, group volumes, all_results.xlsx
│   └── figures/              figures 1–6 and S2–S4 (PNG and PDF)
├── docs/
│   ├── Documentation.md      full method documentation and how to read every figure
│   ├── HIPPUNFOLD_GPU_SETUP.md / .html   step-by-step GPU setup for HippUnfold on Windows
│   ├── demographics.md       demographics table (midterm)
│   └── project_plan.md       original project ideas and task plan
└── data/                     NOT on GitHub except the READMEs (ADNI Data Use Agreement)
    ├── README.md             which files to download and where they go
    ├── raw/                  ADNI/IDA downloads and the team spreadsheet
    ├── derived/              participant-level outputs (CSF, volumes, head size, exclusions)
    └── hippunfold/           HippUnfold outputs
```

## Data and code availability

Data come from the Alzheimer's Disease Neuroimaging Initiative (ADNI3; adni.loni.usc.edu), accessed 2 October 2026 through the LONI Image and Data Archive; CSF biomarkers from the UPenn Roche Elecsys table (downloaded 6 October 2026). ADNI data are available to approved researchers by application and **are not redistributed here**: the `.gitignore` blocks raw data, images, spreadsheets and every participant-level derived file, and the outputs in `results/` are group-level statistics only. All code is in this repository.

## AI-assisted work

HippUnfold uses a deep-learning segmentation network (nnU-Net) that labelled the hippocampal subfields; every segmentation was checked visually by the team. Claude (Anthropic) assisted with writing and debugging code, participant matching and documentation; all outputs were reviewed and run by the team.

## Author contributions

*[Team: fill in each member's role, e.g. study design, matching, preprocessing and segmentation, QC, statistics, figures, writing.]*
