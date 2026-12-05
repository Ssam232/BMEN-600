# Final Project: CSF Biomarkers and Hippocampal Subfield Volumes from Healthy Aging to Alzheimer's Disease

**Paper:** *Tau Much, Too Late? CSF Biomarkers and Hippocampal Subfield Volumes from Healthy Aging to Alzheimer's Disease*
**BMEN 600, Group 13:** Miaesha Khairul, Adithi Madireddy, Samad Ahmed, Moustafa Abbadi · Department of Biomedical Engineering, University of Calgary · December 4, 2026

This folder holds everything used to produce the final paper.

> **Just want to run it?** Go to [Steps to run the analysis](#5-steps-to-run-the-analysis). Option A reproduces every number, table and figure in the paper in about 3 minutes.

Contents, in the order of the course requirements:

1. [Research question](#1-research-question)
2. [Dataset](#2-dataset)
3. [How to access the data](#3-how-to-access-the-data)
4. [File map](#4-file-map)
5. [Steps to run the analysis](#5-steps-to-run-the-analysis)
6. [Analysis code](#6-analysis-code)
7. [Software and setup](#7-software-and-setup)
8. [Organized files](#8-organized-files)
9. [Expected outputs](#9-expected-outputs)
10. [Submitted version](#10-submitted-version)
11. [AI-assisted work and author contributions](#11-ai-assisted-work-and-author-contributions)

---

## 1. Research question

Do cerebrospinal fluid (CSF) amyloid-β42 (Aβ42), total tau (t-tau) and phosphorylated tau-181 (p-tau181) correlate with hippocampal subfield volumes (whole hippocampus, subiculum, CA1, CA2, CA3, and CA4 + dentate gyrus), and do these associations differ among cognitively normal (CN), mild cognitive impairment (MCI) and Alzheimer's disease (AD) groups?

**Main findings** (all models adjusted for age, sex and estimated head size):

* **Primary result:** none of the 54 within-group partial Spearman correlations between a CSF biomarker and a hippocampal volume remained significant after false discovery rate (FDR) correction (66 individuals: 34 CN, 24 MCI, 8 AD). Five were significant before correction (p < 0.05) and are treated as exploratory.
* None of the 18 biomarker-by-group interaction tests was significant, so the associations did not differ detectably between groups.
* In the 80 individuals who passed quality control (41 CN, 25 MCI, 14 AD), CA4 + DG volume was smaller in AD than in CN (−141.0 mm³, 95% CI [−196.6, −85.4], q < 0.001, d = −1.60) and than in MCI (−117.7 mm³ [−177.1, −58.2], q = 0.002, d = −1.34). Whole-hippocampus volume did not differ significantly after correction (AD − CN, q = 0.062).

## 2. Dataset

| | |
|---|---|
| Source | Alzheimer's Disease Neuroimaging Initiative, phase 3 (ADNI3), through the LONI Image and Data Archive (IDA), accessed October 2, 2026 |
| Images | One year-1 T1-weighted scan per individual: 3T accelerated sagittal MPRAGE, 1 mm isotropic |
| CSF | Aβ42, t-tau and p-tau181 (pg/mL), Roche Elecsys assays, UPenn ADNI Biomarker Core (`UPENNBIOMK_ROCHE_ELECSYS` table, downloaded October 6, 2026) |
| Starting sample | 112 older adults aged 61 to 91: 24 AD, 41 MCI, 47 CN. Each individual with AD was matched to CN individuals by sex and age (±3 years) |
| Volume analysis | 80 individuals who passed segmentation quality control in both hemispheres (41 CN, 25 MCI, 14 AD) |
| Biomarker analysis | 66 of those 80 who also had CSF data (34 CN, 24 MCI, 8 AD) |
| Outcomes | Volumes (mm³) of the whole hippocampus, subiculum, CA1, CA2, CA3 and CA4 + DG, each the mean of left and right, from HippUnfold v2.0 |
| Covariates | Age at scan, sex, and estimated head size (from HippUnfold's registration to the CITI168 template) |

Each individual has a study ID (`sub-001` to `sub-112`). ADNI subject numbers do not appear in any committed file.

## 3. How to access the data

ADNI data are free for approved researchers, but the ADNI Data Use Agreement does not allow them to be shared. **No ADNI data are in this repository.** To reproduce the analysis:

1. Apply for access at <https://adni.loni.usc.edu> and sign the ADNI Data Use Agreement.
2. Log in to the IDA (<https://ida.loni.usc.edu>) and download:
   * **Scans:** Advanced Image Search, project ADNI, phase ADNI3, visit year 1, description containing "MPRAGE", one search each for AD, MCI and CN. Save the three result CSVs and download the DICOMs.
   * **CSF:** from the IDA study data downloads, the UPenn Roche Elecsys CSF table (`UPENNBIOMK_ROCHE_ELECSYS`).
3. Put the files where [`data/README.md`](data/README.md) says (mostly `data/raw/`). Everything in `data/` except the README files is git-ignored, so it cannot be uploaded by accident.

To reproduce only the statistics (Option A below), the team's spreadsheet `ADNI_Participants.xlsx` and the head-size file `head_size_scaling.csv` are enough. Group members can get both from the team's shared drive; anyone else rebuilds them with steps 1 to 7.

## 4. File map

```text
Final Project/
├── README.md                    this file
├── requirements.txt             Python packages
├── run_pipeline.ipynb           runs every scripted step in order from one notebook
├── code/                        analysis code, one file per step, numbered in run order
│   ├── config.py                all paths and settings used by steps 1 to 7
│   ├── 01_select_and_match.py
│   ├── 02_prepare_scans_for_hippunfold.ipynb
│   ├── preprocess_hippunfold.py helper functions for step 2
│   ├── 03_run_hippunfold.py
│   ├── 04_quality_control.md    manual QC protocol (no code)
│   ├── 05_extract_csf.py
│   ├── 06_collect_volumes.py
│   ├── 06b_build_master_key.py  fills the spreadsheet that steps 8 and 9 read
│   ├── 07_head_size_from_hippunfold.py
│   ├── 08_biomarker_subfield_analysis.py    primary analysis
│   ├── 09_group_volume_comparison.py
├── results/                     group-level results only, one folder per step that writes them
│   ├── 01_cohort/               starting sample of 112
│   ├── 06_volumes/              created by step 6 (merge report, demographics)
│   ├── 08_biomarker_analysis/
│   │   ├── tables/              correlations, interaction tests, Table 1, all_results.xlsx
│   │   ├── figures/             paper Figure 2 and supporting figures (PNG and PDF)
│   │   └── results_summary.md   plain-language summary of every result
│   └── 09_volume_comparison/    paper Figure 1, volume tables, assumption checks, results_summary.md
├── docs/
│   ├── Documentation.md         full statistical methods for steps 8 and 9 and how to read each output
│   ├── HIPPUNFOLD_GPU_SETUP.md  step-by-step Docker and GPU setup for HippUnfold (also as .html)
│   ├── hippunfold_run_config.yml  the exact HippUnfold settings used for the paper (written by HippUnfold)
│   ├── demographics.md          demographics of the starting sample
│   └── project_plan.md          original project plan
└── data/                        not on GitHub except the READMEs
    ├── README.md                every file to download and where it goes
    ├── raw/                     ADNI downloads and ADNI_Participants.xlsx
    ├── derived/                 participant-level files made by the scripts
    └── hippunfold/              HippUnfold outputs (README explains the batch layout)
```

## 5. Steps to run the analysis

All commands are run from inside the `Final Project` folder.

```bash
git clone https://github.com/Ssam232/BMEN-600.git
cd "BMEN-600/Final Project"
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

### Option A: reproduce the paper's results from the team spreadsheet (about 3 minutes)

1. Copy `ADNI_Participants.xlsx` into `data/raw/`. The scripts read its `Master_Key` sheet; the columns they need are listed in [`docs/Documentation.md`](docs/Documentation.md).
2. Copy `head_size_scaling.csv` into `data/derived/` (or make it with step 7).
3. Run the primary analysis:
   ```bash
   python code/08_biomarker_subfield_analysis.py
   ```
   It prints the columns it read, every excluded individual and the reason, a summary of each sub-step (8.1 to 8.9) and where each file went. Output: `results/08_biomarker_analysis/`.
4. Run the volume comparison:
   ```bash
   python code/09_group_volume_comparison.py
   ```
   Output: `results/09_volume_comparison/`.
5. Check the run: open `results/08_biomarker_analysis/results_summary.md` and `results/09_volume_comparison/results_summary.md`. They should report 66 individuals in the biomarker analysis, 80 in the volume comparison, 0 of 54 correlations significant after FDR, and CA4 + DG AD − CN = −141 mm³ (q < 0.001). The bootstrap seed is fixed at 600, so every run gives the same numbers.

Sensitivity analysis reported in the paper (biomarker analysis without head size as a covariate):

```bash
python code/08_biomarker_subfield_analysis.py --no-etiv --output results/08_biomarker_analysis_no_head_size
```

### Option B: rebuild everything from the ADNI downloads

Run the steps in order. Each script prints what it read and wrote. Paths are set in [`code/config.py`](code/config.py); change them there if your images are on another drive. [`run_pipeline.ipynb`](run_pipeline.ipynb) runs all the scripted steps from one notebook.

| Step | Command | What it does | Needs | Writes |
|---|---|---|---|---|
| 1 | `python code/01_select_and_match.py` | Selects the ADNI3 year-1 MPRAGE scans, one per individual, and matches CN controls to each individual with AD by sex and age (±3 years). The team then fixed the final sample of 112 (one scan per individual, study IDs sub-001 to sub-112) as columns A-G of the `Master_Key` sheet in `data/raw/ADNI_Participants.xlsx`; every later step reads that list | the 3 IDA search CSVs and the CSF table in `data/raw/` | match lists in `data/derived/`, `results/01_cohort/` |
| 2 | open `code/02_prepare_scans_for_hippunfold.ipynb` and run the cells in order | DICOM to NIfTI, renamed to study IDs, arranged in BIDS batches | DICOMs in `data/dicom/` | `data/bids/`, `data/hippunfold_input/` |
| 3 | `python code/03_run_hippunfold.py --gpu` (leave out `--gpu` without an NVIDIA card) | Runs HippUnfold in Docker (T1w mode) on every batch: bias correction, registration to CITI168, 0.2 mm resampling, nnU-Net tissue segmentation, subfield labels. Finished batches are skipped | Docker; set-up guide in [`docs/HIPPUNFOLD_GPU_SETUP.md`](docs/HIPPUNFOLD_GPU_SETUP.md) | `data/hippunfold/<Group>/<batch>/` |
| 4 | follow [`code/04_quality_control.md`](code/04_quality_control.md) | Each segmentation is inspected by eye and given one code per hemisphere (`PP` = both passed). The code then keeps only `PP` with no reviewer note | HippUnfold outputs | `data/derived/qc.csv` (ID, code, note) |
| 5 | `python code/05_extract_csf.py` | Picks the CSF sample closest in time to the scan and drops haemolysed samples | CSF table | `data/derived/` |
| 6 | `python code/06_collect_volumes.py` | Reads every HippUnfold label map, computes subfield volumes and merges them with demographics and CSF | steps 3 and 5 | `data/derived/analysis_dataset.csv`, `results/06_volumes/` |
| 7 | `python code/07_head_size_from_hippunfold.py --logs data/hippunfold` | Head size = determinant of the 3 × 3 linear part of HippUnfold's final affine registration (NiftyReg reg_aladin) to CITI168; 1.00 = template size | HippUnfold logs | `data/derived/head_size_scaling.csv` |
| 6b | `python code/06b_build_master_key.py` | Fills the `Master_Key` sheet that steps 8 and 9 read: QC code and note, CSF values, and the six volumes (mean of left and right; CA4 + DG = CA4 + DG labels; whole hippocampus = Sub + CA1 + CA2 + CA3 + CA4 + DG). Saves a backup first; `--check` compares with an existing sheet without changing it | steps 4 and 6 | `data/raw/ADNI_Participants.xlsx` |
| 8 | `python code/08_biomarker_subfield_analysis.py` | Primary analysis (see [section 6](#6-analysis-code)) | spreadsheet, step 7 | `results/08_biomarker_analysis/` |
| 9 | `python code/09_group_volume_comparison.py` | Volume comparison between groups | spreadsheet, step 7 | `results/09_volume_comparison/` |

Scripts 03 and 05 to 09 (including 06b) accept `--help` to list their options. How each part of the code works is explained in [`docs/Documentation.md`](docs/Documentation.md).

## 6. Analysis code

| Purpose | File | Main methods |
|---|---|---|
| Sample selection | `code/01_select_and_match.py` | One year-1 scan per individual; exact sex and age (±3 years) matching as an integer linear program |
| Preprocessing | `code/02_prepare_scans_for_hippunfold.ipynb`, `code/03_run_hippunfold.py` | DICOM to NIfTI and BIDS; HippUnfold v2.0 segmentation |
| Quality control | `code/04_quality_control.md` | Visual inspection, codes applied as exclusion rules in step 8 with every reason recorded |
| Cleaning and feature extraction | `code/05_extract_csf.py`, `code/06_collect_volumes.py`, `code/06b_build_master_key.py`, `code/07_head_size_from_hippunfold.py` | CSF sample selection; volumes from label maps; one analysis row per individual in the spreadsheet; head size from the affine determinant |
| **Main analysis** | **`code/08_biomarker_subfield_analysis.py`** | Kruskal-Wallis and chi-square group tests (Table 1); partial Spearman correlations adjusted for age, sex and head size (ranks residualised on the covariates, then correlated); 95% CIs by Fisher z with the Bonett-Wright standard error; biomarker-by-group interaction F-tests in pooled rank-based regression; pairwise Fisher z-tests; Benjamini-Hochberg FDR within each family (54 correlations, 18 interactions, 54 pairwise comparisons) |
| Volume comparison | `code/09_group_volume_comparison.py` | OLS adjusted for age, sex and head size; adjusted means, pairwise differences, covariate-adjusted Cohen's d; Shapiro-Wilk and Levene checks; HC3 robust standard errors; FDR over 6 overall tests and 18 pairwise contrasts |
| Tables and figures | steps 8 and 9 | Written automatically with every run (see [section 9](#9-expected-outputs)) |

The statistical methods are explained step by step, with the reasoning for each choice, in [`docs/Documentation.md`](docs/Documentation.md). The results were checked independently: the partial correlations matched pingouin to within 5 × 10⁻⁷, and the volume models matched a separate statsmodels formula implementation.

## 7. Software and setup

| | |
|---|---|
| Platform | Any system that runs Python 3 (Windows, macOS or Linux). HippUnfold (step 3) was run with Docker Desktop on Windows; the GPU guide is written for Windows 10/11 |
| Language | Python 3 (3.10 or newer) |
| Packages | `pip install -r requirements.txt`: pandas, NumPy, SciPy, statsmodels, matplotlib, openpyxl (steps 1 and 5 to 9); nibabel and dicom2nifti (steps 2 and 6); jupyter (notebooks) |
| Segmentation | HippUnfold 2.0.0 in Docker (image `khanlab/hippunfold`), step 3 only, run with `--modality T1w` and the defaults: CITI168 template, multihist7 subfield atlas, 8k surface density. The full settings HippUnfold recorded for our runs are in [`docs/hippunfold_run_config.yml`](docs/hippunfold_run_config.yml). The `latest` image tag has since moved on (2.4.0 in November 2026), so pin a 2.0-series tag to repeat the paper exactly. A GPU is optional and makes it much faster: see [`docs/HIPPUNFOLD_GPU_SETUP.md`](docs/HIPPUNFOLD_GPU_SETUP.md) |
| Fonts | Figures use Times New Roman. Where it is not installed (some Linux machines), the metric-compatible Liberation Serif is used |

Steps 8 and 9 need only the six packages in the first row, so Option A works without Docker or a GPU.

## 8. Organized files

* **Code** is in `code/`, one file per step, and the number in each file name is the order you run it in.
* **Results** are in `results/`, in a folder named after the step that wrote it. Tables are CSV (also gathered in one Excel workbook per step), and every figure is saved as PNG and PDF.
* **Figures** for the paper are in `results/08_biomarker_analysis/figures/` and `results/09_volume_comparison/`.
* **Documentation** is in `docs/`, and each data folder has its own README.
* **Data** are in `data/`, which is never committed (see `.gitignore`). Participant-level outputs (for example the lists of who was excluded and why) go to `data/derived/`, so `results/` contains only group-level statistics.

## 9. Expected outputs

**The primary result** (within-group partial Spearman correlations, paper Section 4.3) is generated by `code/08_biomarker_subfield_analysis.py` and saved as `results/08_biomarker_analysis/tables/within_group_correlations.csv`.

| In the paper | File | Script |
|---|---|---|
| Table 1, biomarker sample (n = 66: group sizes, age, sex) | `results/08_biomarker_analysis/tables/table1_sample.csv` | `08_biomarker_subfield_analysis.py` |
| Table 1, volume sample (n = 80) | `results/09_volume_comparison/table_sample.csv` | `09_group_volume_comparison.py` |
| Table 1, initial sample (n = 112) | `results/01_cohort/table1_starting_sample.csv` | `01_select_and_match.py` |
| Figure 1, subfield volumes by group | `results/09_volume_comparison/fig_group_volumes.png` (.pdf) | `09_group_volume_comparison.py` |
| Figure 2, correlation heatmap | `results/08_biomarker_analysis/figures/fig1_heatmap.png` (.pdf) | `08_biomarker_subfield_analysis.py` |
| Section 4.1, group comparisons of age, sex and head size | p column of the two Table 1 files above | 08 and 09 |
| Section 4.2, volume differences, Cohen's d, assumption checks | `results/09_volume_comparison/pairwise_differences.csv`, `adjusted_means.csv`, `assumption_checks.csv` | `09_group_volume_comparison.py` |
| Section 4.3, correlations with 95% CIs, p and q | `results/08_biomarker_analysis/tables/within_group_correlations.csv` | `08_biomarker_subfield_analysis.py` |
| Section 4.3, interaction tests and pairwise comparisons | `results/08_biomarker_analysis/tables/interaction_tests.csv`, `group_differences_rho.csv` | `08_biomarker_subfield_analysis.py` |
| Figure A1, QC examples | screenshots taken during step 4 | manual |

Step 8 also writes supporting outputs that are not in the paper: figures 2 to 6 and S2 to S4, a heatmap colouring only the p < 0.05 cells, and volume models within the CSF sample (`group_volumes_*.csv`). Each step writes a plain-language `results_summary.md` and an Excel workbook with all its tables.

## 10. Submitted version

The version submitted for grading is the commit that the paper's Data and Code Availability section links to. That link opens this README at the submitted commit, so the commit identifier is in the link itself (`.../blob/<commit ID>/Final%20Project/README.md`) and is shown at the top of the page on GitHub. All later commits, if any, are listed under **Commits** on the repository page.

The midterm version is kept unchanged in [`../Midterm Project`](../Midterm%20Project).

## 11. AI-assisted work and author contributions

**AI-assisted work.** ChatGPT (OpenAI) was used to brainstorm research directions, plan and divide the team's workload, and help with writing and revision. Claude (Anthropic; Claude Opus 5.5) was used to write and run the analysis code, including participant matching, head-size estimation from HippUnfold registration logs, descriptive statistics, correlation and interaction analyses, volume comparisons and figure generation; it did not label or modify the data. HippUnfold's nnU-Net model produced the hippocampal segmentations, and every segmentation was checked by the team. The team verified the work independently (matched pairs checked against the sex and age criteria; correlations reproduced with pingouin; volume models reproduced with a separate statsmodels implementation; reported values checked against the output tables). The research question, study design, analytical decisions, interpretation and final text were decided by the team, which is responsible for the accuracy and integrity of the work.

**Author contributions.** Miaesha Khairul, Adithi Madireddy, Samad Ahmed and Moustafa Abbadi conceived, designed and oversaw the project. Miaesha Khairul developed the initial research concept, which Moustafa Abbadi refined into the final research question. All authors contributed to the literature review. Adithi Madireddy identified and prepared the dataset, organised participant data into BIDS format and developed the initial HippUnfold segmentation code. Samad Ahmed proposed the statistical methods, performed hippocampal segmentation, contributed to code development and maintained this GitHub repository. All authors preprocessed and quality-checked their assigned participants. Adithi Madireddy and Moustafa Abbadi contributed to the analysis and results, and Miaesha Khairul focused on interpreting the findings and developing the project plan. All authors contributed to figure generation and to writing and revising the report.

## Acknowledgement

Data used in this project were obtained from the Alzheimer's Disease Neuroimaging Initiative (ADNI) database (adni.loni.usc.edu). The ADNI investigators contributed to the design and implementation of ADNI and/or provided data but did not participate in the analysis or writing of this report.
