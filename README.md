# Tau Much, Too Late? CSF Biomarkers and Hippocampal Subfield Volumes from Healthy Aging to Alzheimer's Disease

**BMEN 600, Group 13** · Miaesha Khairul, Adithi Madireddy, Samad Ahmed, Moustafa Abbadi · University of Calgary, Fall 2026

This repository holds the code for our final paper. The `main` branch is the final version. The midterm version (October 2026) is kept unchanged on the [`midterm`](https://github.com/Ssam232/BMEN-600/tree/midterm) branch.

---

## How to run it

You need approved ADNI access (the data cannot be shared here; see [Data access](#data-access)), Python 3.10 or newer, and, for step 3 only, Docker.

### Option A: reproduce the paper's results (about 3 minutes)

```bash
git clone https://github.com/Ssam232/BMEN-600.git
cd BMEN-600
pip install -r requirements.txt

# 1. put the team spreadsheet ADNI_Participants.xlsx (sheet "Master_Key") in data/raw/
# 2. put head_size_scaling.csv in data/derived/   (made by step 7; see Option B)

python code/08_biomarker_subfield_analysis.py   # primary result: Table 1, Figure 2, Section 4.3
python code/09_group_volume_comparison.py       # Figure 1, Section 4.2
```

Both scripts print what they read, who was excluded and why, and where every output went. The random seed is fixed (600), so every run gives the same numbers.

### Option B: rebuild everything from the ADNI downloads

Run the steps in order. Every path and setting is in [`code/config.py`](code/config.py), and [`run_pipeline.ipynb`](run_pipeline.ipynb) runs all the scripted steps from one notebook.

| Step | Run | What it does | Input | Output |
|---|---|---|---|---|
| 1 | `python code/01_select_and_match.py` | Selects the ADNI3 year-1 MPRAGE scans and matches 2 CN controls to each AD and MCI individual by sex and age (±3 years) | IDA search exports in `data/raw/` | `data/derived/` match lists, `results/01_cohort/` |
| 2 | open `code/02_prepare_scans_for_hippunfold.ipynb` | Converts DICOM to NIfTI and arranges the scans in BIDS batches | DICOMs in `data/dicom/` | `data/hippunfold_input/` |
| 3 | `python code/03_run_hippunfold.py --gpu` | Runs HippUnfold (Docker, T1w mode) on every batch and skips finished ones | Docker ([GPU setup guide](docs/HIPPUNFOLD_GPU_SETUP.md)) | `data/hippunfold/<Group>/<batch>/` |
| 4 | read `code/04_quality_control.md` (manual) | Visual check of every segmentation, coded per hemisphere (`PP` = both passed) | HippUnfold outputs | QC columns of `ADNI_Participants.xlsx` |
| 5 | `python code/05_extract_csf.py` | CSF Aβ42, t-tau and p-tau181: the sample closest to the MRI, haemolysed samples removed | UPenn Roche Elecsys CSV | `data/derived/` |
| 6 | `python code/06_collect_volumes.py` | Subfield volumes from the HippUnfold label maps, merged with CSF and demographics | steps 3 and 5 | `data/derived/analysis_dataset.csv`, `results/06_volumes/` |
| 7 | `python code/07_head_size_from_hippunfold.py --logs data/hippunfold` | Head size from the determinant of HippUnfold's affine registration to the CITI168 template | HippUnfold logs | `data/derived/head_size_scaling.csv` |
| 8 | `python code/08_biomarker_subfield_analysis.py` | Exclusions, Table 1, partial Spearman correlations with CIs and FDR, interaction tests, figures | `ADNI_Participants.xlsx`, step 7 | `results/08_biomarker_analysis/` |
| 9 | `python code/09_group_volume_comparison.py` | Adjusted volume differences between CN, MCI and AD in everyone who passed QC | `ADNI_Participants.xlsx`, step 7 | `results/09_volume_comparison/` |

After step 6 the team entered the QC codes, CSF values and volumes into the `Master_Key` sheet of `ADNI_Participants.xlsx`, which steps 8 and 9 read. The columns it must have are listed in [`docs/Documentation.md`](docs/Documentation.md).

---

## Research question

Do CSF Aβ42, total tau (t-tau) and phosphorylated tau-181 (p-tau181) correlate with HippUnfold hippocampal subfield volumes (subiculum, CA1, CA2, CA3, CA4 + dentate gyrus), and do these associations differ between cognitively normal (CN), mild cognitive impairment (MCI) and Alzheimer's disease (AD) groups?

**What we found** (all models adjusted for age, sex and head size):

* No biomarker-volume correlation survived FDR correction (0 of 54; 66 individuals: CN 34, MCI 24, AD 8). Five had uncorrected p < 0.05 and are treated as exploratory.
* No association differed between groups (0 of 18 biomarker × group interactions).
* In the 80 individuals who passed QC (CN 41, MCI 25, AD 14), CA4 + dentate gyrus was smaller in AD than in CN (−141 mm³, q < 0.001) and than in MCI (−118 mm³, q = 0.002).

## Dataset

Alzheimer's Disease Neuroimaging Initiative, phase 3 (ADNI3): 3T sagittal MPRAGE T1-weighted scans from the year-1 visit and the UPenn Roche Elecsys CSF table (Aβ42, t-tau, p-tau181). The starting sample was 112 individuals (24 AD, 41 MCI and 47 sex- and age-matched CN); 80 passed segmentation QC and 66 of those had CSF data.

## Data access

ADNI data are free to approved researchers but cannot be redistributed. Apply at [adni.loni.usc.edu](https://adni.loni.usc.edu), then download the scans and the CSF table from the LONI Image and Data Archive. [`data/README.md`](data/README.md) lists every file and where it goes.

Nothing participant-level is in this repository. The `.gitignore` blocks `data/raw/`, `data/derived/`, all images and all spreadsheets except the two summary workbooks in `results/`. Everything in `results/` is a group-level statistic. Participants are referred to only by study ID (`sub-001` …).

## Expected outputs: where each result in the paper comes from

| In the paper | File | Made by |
|---|---|---|
| Table 1 (sample characteristics) | `results/08_biomarker_analysis/tables/table1_sample.csv` (CSF sample, n = 66) and `results/09_volume_comparison/table_sample.csv` (volume sample, n = 80) | steps 8, 9 |
| Figure 1 (subfield volumes by group) | `results/09_volume_comparison/fig_group_volumes.png` | step 9 |
| Figure 2 (biomarker-volume correlation heatmap) | `results/08_biomarker_analysis/figures/fig1_heatmap.png` | step 8 |
| Section 4.2 (volume differences) | `results/09_volume_comparison/pairwise_differences.csv`, `adjusted_means.csv`, `assumption_checks.csv` | step 9 |
| Section 4.3 (correlations, the primary result) | `results/08_biomarker_analysis/tables/within_group_correlations.csv` | step 8 |
| Section 4.3 (group interactions) | `results/08_biomarker_analysis/tables/interaction_tests.csv`, `group_differences_rho.csv` | step 8 |
| Figure A1 (QC examples) | screenshots taken during step 4 | manual |
| Plain-language summaries | `results/08_biomarker_analysis/results_summary.md`, `results/09_volume_comparison/results_summary.md` | steps 8, 9 |

Step 8 also writes supporting figures that are not in the paper (`fig2` to `fig6`, `figS2` to `figS4`, and a heatmap with only the p < 0.05 cells coloured). All tables are also collected in one workbook per step (`all_results.xlsx`, `group_volumes_results.xlsx`).

## Repository layout

```text
BMEN-600/
├── README.md                  you are here
├── requirements.txt           Python packages
├── run_pipeline.ipynb         runs the scripted steps in order
├── code/                      one file per step, numbered in run order
│   ├── config.py              every path and setting
│   ├── 01_select_and_match.py
│   ├── 02_prepare_scans_for_hippunfold.ipynb   (helper functions in preprocess_hippunfold.py)
│   ├── 03_run_hippunfold.py
│   ├── 04_quality_control.md  the manual QC protocol and how its codes are used
│   ├── 05_extract_csf.py
│   ├── 06_collect_volumes.py
│   ├── 07_head_size_from_hippunfold.py
│   ├── 08_biomarker_subfield_analysis.py      primary analysis
│   ├── 09_group_volume_comparison.py
│   └── archive/               earlier code kept for the record (midterm statistics, SynthSeg); not used
├── results/                   group-level outputs only, one folder per step
│   ├── 01_cohort/             starting sample (n = 112)
│   ├── 08_biomarker_analysis/ tables/, figures/, results_summary.md
│   └── 09_volume_comparison/  tables, Figure 1, results_summary.md
├── docs/
│   ├── Documentation.md       full statistical methods for steps 8 and 9, and how to read each output
│   ├── HIPPUNFOLD_GPU_SETUP.md / .html
│   ├── demographics.md        midterm demographics table
│   └── project_plan.md        original project plan
└── data/                      not on GitHub except the READMEs (ADNI Data Use Agreement)
    ├── README.md
    ├── raw/                   ADNI downloads and the team spreadsheet
    ├── derived/               participant-level files made by the scripts
    └── hippunfold/            HippUnfold outputs
```

## Setup

* Python 3.10+ and `pip install -r requirements.txt` (numpy, pandas, scipy, statsmodels, matplotlib, openpyxl, nibabel, dicom2nifti, jupyter).
* Step 3 only: Docker with the `khanlab/hippunfold` image. A GPU is optional but makes it much faster; see [`docs/HIPPUNFOLD_GPU_SETUP.md`](docs/HIPPUNFOLD_GPU_SETUP.md).

## AI-assisted work

HippUnfold's subfield labels come from a deep-learning network (nnU-Net), and every segmentation was checked by eye (step 4). ChatGPT (OpenAI) was used to brainstorm research directions, plan the team's work and help with writing. Claude (Anthropic) was used to write and run the analysis code. The team checked this work independently: every matched pair was confirmed to meet the sex and age criteria, the partial Spearman correlations were reproduced with a separate library (pingouin; agreement within 5 × 10⁻⁷), and the volume models were reproduced with a separate statsmodels implementation. The team made all design and analysis decisions and is responsible for the results.

## Author contributions

Miaesha Khairul, Adithi Madireddy, Samad Ahmed and Moustafa Abbadi conceived, designed and oversaw the project. Adithi Madireddy identified and prepared the dataset, organised it in BIDS format and wrote the first HippUnfold segmentation code. Samad Ahmed proposed the statistical methods, ran the hippocampal segmentation, contributed to the code and maintained this repository. All authors preprocessed and quality-checked their assigned participants. Adithi Madireddy and Moustafa Abbadi contributed to the analysis and results, and Miaesha Khairul to interpreting the findings. Full contributions are listed in the paper.

## Citation

Data used in this project were obtained from the Alzheimer's Disease Neuroimaging Initiative (ADNI) database (adni.loni.usc.edu). The investigators within ADNI contributed to the design and implementation of ADNI and/or provided data but did not participate in the analysis or writing of this report.
