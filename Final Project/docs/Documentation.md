# Documentation: steps 8 and 9 (statistical analysis)

CSF biomarkers and HippUnfold hippocampal subfield volumes in cognitively normal (CN) older adults, mild cognitive impairment (MCI) and Alzheimer's disease (AD), ADNI3.

BMEN 600, Group 13 · Python 3.10+ · Scripts: [`code/08_biomarker_subfield_analysis.py`](../code/08_biomarker_subfield_analysis.py), [`code/09_group_volume_comparison.py`](../code/09_group_volume_comparison.py), [`code/07_head_size_from_hippunfold.py`](../code/07_head_size_from_hippunfold.py)

---

## Contents

1. [Key findings](#key-findings)
2. [Syntax](#syntax)
3. [Description: the three questions the script answers](#description-the-three-questions-the-script-answers)
4. [Examples](#examples)
5. [Input arguments](#input-arguments)
6. [Output files](#output-files)
7. [Methods: what each statistic does](#methods-what-each-statistic-does)
8. [How to read each figure](#how-to-read-each-figure)
9. [How the code works, step by step](#how-the-code-works-step-by-step)
10. [Results](#results)
11. [What the results mean](#what-the-results-mean)
12. [Limitations](#limitations)
13. [Does this analysis answer the research question?](#does-this-analysis-answer-the-research-question)
14. [References](#references)
15. [Version history](#version-history)

---

## Key findings

66 participants were analysed (CN 34, MCI 24, AD 8). Every result is adjusted for age, sex and head size.

1. **No CSF biomarker was reliably associated with any hippocampal volume in any group.** None of the 54 within-group correlations survived correction for multiple testing. Five reached p < 0.05 before correction, close to the 2.7 expected by chance.
2. **The associations did not differ detectably between CN, MCI and AD.** None of the 18 biomarker × group interaction tests reached p < 0.05, even before correction. The tau results lean in a consistent direction (positive in CN, near zero in MCI, mostly negative in AD; p = 0.05 to 0.13), but this is a trend, not a finding.
3. **AD participants had a smaller CA4 + dentate gyrus, and the CSF biomarkers do not explain it.** AD's CA4 + DG was 130 mm³ (22%) smaller than CN's. With CSF Aβ42 and p-tau181 also held equal, the gap was 127 mm³ (FDR q = 0.040). No other group difference in volume survived correction.

So HippUnfold detects AD-related atrophy in this sample. What the sample does not show is a link between that atrophy and the CSF biomarker levels.

---

## Syntax

```bash
python code/08_biomarker_subfield_analysis.py
python code/08_biomarker_subfield_analysis.py --input PATH/ADNI_Participants.xlsx
python code/08_biomarker_subfield_analysis.py --input FILE.xlsx --output FOLDER --n-boot 5000 --seed 600 --fdr-q 0.05
python code/08_biomarker_subfield_analysis.py --etiv PATH/head_size_scaling.csv   # choose the head-size file
python code/08_biomarker_subfield_analysis.py --no-etiv                            # age and sex only (sensitivity check)
python code/07_head_size_from_hippunfold.py --logs FOLDER         # rebuild head size from HippUnfold logs
```

## Description: the three questions the script answers

The research question is

> *Do CSF Aβ42, t-tau, and p-tau181 levels correlate with hippocampal subfield volumes, and do these associations differ among CN controls, individuals with MCI, and individuals with AD?*

The script splits it into three questions, each with its own test and figure.

| Question | In plain terms | Test | Figure |
|---|---|---|---|
| **1. Within a group, do the biomarkers track volume?** | Among people with the same diagnosis, do those with more tau (or less Aβ42) have smaller subfields? | Partial Spearman correlation, 54 tests, FDR-corrected | 1, 4–6 (S2–S4) |
| **2. Is that relationship different in CN, MCI and AD?** | Is the link between tau and CA1, for example, stronger in AD than in CN? | Biomarker × group interaction (18 tests) + pairwise Fisher z-tests (54) | 2 |
| **3. Do the groups differ in volume once the biomarkers are accounted for?** | If an AD and a CN participant had the same CSF levels, would the AD participant still have smaller subfields? | Linear models A and B, 18 pairwise contrasts each, FDR-corrected | 3 |

Questions 1 and 2 are the research question itself. Question 3 answers the team's request to compare the groups while accounting for the biomarkers. It also gives context: it shows whether there is a disease effect on volume for the biomarkers to explain.

## Examples

### Run with the team's data folder

Place `ADNI_Participants.xlsx` in `data/raw/` (this folder is never uploaded to GitHub). Then, from the repository root:

```bash
pip install -r requirements.txt
python code/08_biomarker_subfield_analysis.py
```

The console reports each step, then lists every excluded participant and why:

```text
Step 1: 112 participants read (CN 47, MCI 41, AD 24).
Step 1b: head size from head_size_scaling.csv (matched on ID): found for 66 of 112 participants; added as a covariate.
Step 2: 66 included (CN 34, MCI 24, AD 8); 46 excluded.
Step 3: Table 1 written.
Step 4: partial Spearman correlations with 5000 bootstrap resamples ...
Step 5: 0 of 54 associations significant after FDR (5 at uncorrected p < 0.05).
Step 6: 0 of 18 biomarker x group interactions significant after FDR (0 at uncorrected p < 0.05).
Step 7: 0 of 54 pairwise differences in rho significant after FDR (1 at uncorrected p < 0.05).
Step 9: group differences in volume: 1 of 18 significant after FDR in model A, 1 of 18 in model B (also adjusted for CSF biomarkers).
Step 8: Figures 1-6 and S2-S4 + 0 FDR-significant scatter figure(s), Excel workbook and summary written.

EXCLUDED PARTICIPANTS (46)
Missing CSF (14):
  sub-094  AD   Missing CSF value(s): Aβ42, t-tau, p-tau181
  ...
```

### Run on a file stored somewhere else

```bash
python code/08_biomarker_subfield_analysis.py --input "/Users/me/Downloads/ADNI_Participants.xlsx"
```

### Head size (eTIV)

Head size is a covariate in every analysis. It comes from HippUnfold itself, so no extra download or software is needed.

**Where it comes from.** Before segmenting, HippUnfold aligns every `sub-XXX_desc-preproc_T1w.nii.gz` to its CITI168 head template with a 12-parameter affine registration (NiftyReg `reg_aladin`). The log of that step, `sub-XXX_from-T1w_to-CITI168_log.txt`, is saved in each participant's HippUnfold output on the team Drive (*BMEN 600 Group › hippunfold*), and it prints the final 4 × 4 transform. The determinant of the transform's 3 × 3 part says how much the template had to be stretched or shrunk, in volume, to fit the participant's head:

```text
head scale = det(A) = participant head volume / template head volume
```

A value of 1.10 means a head 10% larger in volume than the template. FreeSurfer computes its eTIV the same way (Buckner et al., 2004), from a registration to its own atlas. The template's volume is the same constant for everyone, so it does not change any correlation; the scale is therefore used as it is rather than converted to mm³.

**To rebuild the file** (only needed if HippUnfold is rerun):

```bash
python code/07_head_size_from_hippunfold.py --logs "/path/to/BMEN 600 Group/hippunfold"
```

This writes `data/derived/head_size_scaling.csv` (columns `ID`, `eTIV`, and the matrix entries for checking), which the analysis then picks up automatically.

**Checks that it measures head size.** Men's values were 12% larger than women's (median 1.12 vs 1.01; Mann–Whitney p < 0.001), matching the known sex difference in intracranial volume. Head scale correlated with whole-hippocampus volume (ρ = 0.47), did not change with age (ρ = 0.03) and did not differ between the groups (Table 1, p = 0.19).

**Why not whole-brain volume?** Brain tissue shrinks in AD, so adjusting for brain volume would remove part of the disease effect under study. The skull does not shrink, which is why intracranial (head) size is the standard covariate.

**Other head-size files.** `--etiv` also accepts ADNI's *UCSF – Cross-Sectional FreeSurfer (7.x)* table (`UCSFFSX7_<date>.csv`, column `ST10CV`, matched on image ID in column A) or any CSV with columns `ImageID,eTIV`. A `UCSFFSX7*.csv` placed in `data/raw/` is used in preference to the HippUnfold file. `--no-etiv` switches head size off, which is a useful sensitivity check.

### Quick test run (fewer bootstrap resamples)

```bash
python code/08_biomarker_subfield_analysis.py --n-boot 500 --output /tmp/test_run
```

The full run (5,000 resamples) takes about 2–3 minutes on a laptop.

## Input arguments

| Argument | Default | Description |
|---|---|---|
| `--input` | `data/raw/ADNI_Participants.xlsx` | Participant spreadsheet. |
| `--sheet` | `Master_Key` | Worksheet that holds columns A–R. |
| `--output` | `results/08_biomarker_analysis/` | Where `tables/`, `figures/` and `results_summary.md` are written (exclusion lists go to `data/derived/exclusions/`, never committed). |
| `--n-boot` | `5000` | Bootstrap resamples per correlation. |
| `--seed` | `600` | Random seed. The same seed always gives the same numbers. |
| `--fdr-q` | `0.05` | FDR threshold for calling a result significant. |
| `--etiv` | `UCSFFSX7*.csv` in `data/raw/` if present, else `data/derived/head_size_scaling.csv` | Head-size file; adds head size as a covariate. |
| `--no-etiv` | off | Ignore head size; adjust for age and sex only. |

### Spreadsheet columns (read by column letter, not by header)

| Column | Header | Meaning |
|---|---|---|
| A | Image Data ID | MRI image ID (used only to match ADNI's FreeSurfer table) |
| D | ID | Study ID (`sub-001` …) |
| E | Group | CN, MCI or AD |
| F | Sex | M or F (coded 1 = male, 0 = female) |
| G | Age | Years at scan |
| H | HippUnfold | Segmentation QC code; `PP` = passed both hemispheres |
| I | Notes | QC note |
| J | ABETA42 | CSF Aβ42 (pg/mL) |
| K | TAU | CSF total tau (pg/mL) |
| L | PTAU | CSF p-tau181 (pg/mL) |
| M | TotalHC | Whole-hippocampus volume (mm³) |
| N | Sub | Subiculum |
| O | CA1 | CA1 |
| P | CA2 | CA2 |
| Q | CA3 | CA3 |
| R | CA4+DG | CA4 and dentate gyrus combined |

Columns A-G hold the study sample; columns H-R (and the left/right blocks S-AD) are filled by `code/06b_build_master_key.py` from steps 4 and 6. Columns are read by position, so a renamed header cannot silently change what is analysed. The script prints the header it finds in each column so this can be checked.

## Output files

```text
results/08_biomarker_analysis/          written by code/08_biomarker_subfield_analysis.py (committed)
├── results_summary.md                 written automatically on every run
├── tables/
│   ├── table1_sample.csv              sample description (Table 1)
│   ├── within_group_correlations.csv  Question 1: all 54 partial Spearman correlations
│   ├── interaction_tests.csv          Question 2: 18 biomarker × group interaction tests
│   ├── group_differences_rho.csv      Question 2: 54 pairwise group differences in ρ
│   ├── group_volumes_adjusted_means.csv  Question 3: adjusted mean volume per group, models A and B
│   ├── group_volumes_contrasts.csv    Question 3: 36 pairwise volume differences (18 per model)
│   └── all_results.xlsx               all of the above, one sheet each
└── figures/                           every figure as 600-dpi PNG and vector PDF
    ├── fig1_heatmap                   paper Figure 2: all 54 correlations; numbers only where p < 0.05
    ├── fig1_heatmap_significant_only  the same, with non-significant cells left white
    ├── fig2_group_comparison_of_associations   the groups' correlations side by side
    ├── fig3_group_volumes_adjusted    group volumes before and after accounting for biomarkers
    ├── fig4_associations_abeta42      every Aβ42-volume association (adjusted ranks)
    ├── fig5_associations_tau          every t-tau-volume association
    ├── fig6_associations_ptau         every p-tau181-volume association
    ├── figS2-S4_measured_*            the same participants in measured units
    └── figS1_*                        only for FDR-significant associations (none in this run)

data/derived/                           participant-level, NEVER committed (ADNI Data Use Agreement)
├── head_size_scaling.csv              head scale (eTIV) per participant, from step 7
└── exclusions/
    ├── excluded_participants.csv      every excluded participant and every reason
    └── included_participants.csv      the 66 analysed participants
```

### Columns in `within_group_correlations.csv`

| Column | Meaning |
|---|---|
| `group`, `biomarker`, `region` | Which association this row is |
| `n` | Participants in the group |
| `covariates_used`, `df` | Covariates adjusted for (3: age, sex, head size) and degrees of freedom (n − 2 − 3) |
| `partial_rho` | Partial Spearman ρ, from −1 to +1 |
| `ci95_low`, `ci95_high` | **Primary** 95% CI (Fisher z, Bonett–Wright standard error) |
| `se_fisher_z` | Standard error of Fisher's z, used for the group comparisons |
| `p` | Two-sided p-value |
| `boot_ci95_low`, `boot_ci95_high` | Percentile bootstrap 95% CI (secondary; unreliable for AD, n = 8) |
| `valid_bootstrap_resamples` | Resamples that produced a finite ρ |
| `q_fdr` | Benjamini–Hochberg adjusted p-value |
| `significant_fdr` | `True` if `q_fdr` < 0.05 |
| `significant_uncorrected` | `True` if `p` < 0.05 (exploratory only) |

### Other tables

- **`interaction_tests.csv`**: `F`, `df_num`, `df_den`, `p` for the biomarker × group interaction; `rank_slope_CN/MCI/AD`, the slope of rank(volume) on rank(biomarker) in each group; `q_fdr`, `significant_fdr` across the 18 tests.
- **`group_differences_rho.csv`**: `rho_difference` (ρ in the first group minus ρ in the second); `z_fisher`, `p_fisher` (primary test); `q_fdr`, `significant_fdr` across 54 comparisons; `boot_ci95_low/high` (secondary).
- **`group_volumes_adjusted_means.csv`**: `adjusted_mean` and 95% CI of each group's volume (mm³) with all covariates held at the sample average; `group_F`, `group_F_p` (uncorrected) and `group_F_q_fdr` (FDR-corrected across the six regions), the overall test of whether the three groups differ. Report the q-value.
- **`group_volumes_contrasts.csv`**: `difference_mm3` between two groups with 95% CI, `percent_of_reference_mean` (difference as a percentage of the second group's mean), `t`, `df`, `p`, and `q_fdr` (FDR across the 18 contrasts of the same model).

---

## Methods: what each statistic does

### 1. Exclusions

A participant is analysed only if **all** of these hold:

1. **HippUnfold code is `PP`** (segmentation passed in both hemispheres). `F` = failed; `PF`, `PM`, `MP`, `MM` = failed or uncertain in one hemisphere; `X` = scan not found.
2. **No QC note** on a `PP` scan. A note means a rater doubted the segmentation (e.g. sub-057, "Right ?").
3. **All three CSF values present** (Aβ42, t-tau, p-tau181).

**Team exception:** sub-105 (AD, code `MP`, note "Left looks wonky") is kept by team decision. The exception is set in one place in the code (`FORCE_INCLUDE`) and is printed and saved with the results, so the decision stays visible.

Every applicable reason is recorded, not just the first; three AD participants, for example, both failed segmentation and lacked CSF.

### 2. Spearman correlation

Spearman's ρ is the ordinary (Pearson) correlation computed on **ranks** instead of raw values: the smallest value gets rank 1, the next rank 2, and so on. It asks *"do participants with higher biomarker levels tend to have larger (or smaller) volumes?"* without assuming a straight-line relationship or normally distributed data.

- ρ = +1: perfect agreement in order (higher biomarker, always larger volume)
- ρ = 0: no consistent ordering
- ρ = −1: perfect opposite order (higher biomarker, always smaller volume)

As a rough guide, |ρ| around 0.1 is small, 0.3 moderate and 0.5 or more large. Spearman was chosen for two reasons. CSF biomarkers are skewed: t-tau and p-tau181 have long right tails, and Aβ42 spans 246 to 4,779 pg/mL here. And a single extreme value moves a rank by at most one place, which matters in small groups.

### 3. Partial correlation (adjusting for age, sex and head size)

Older people have smaller hippocampi and different CSF levels, and people with larger heads have larger hippocampi. A plain correlation could therefore reflect age, sex or head size rather than the biomarker. The partial correlation removes these influences:

1. Rank the biomarker, the volume, age, sex and head size within the group.
2. Regress the biomarker ranks on the covariate ranks and keep the **residuals**: the part of each person's biomarker rank that age, sex and head size cannot predict. Do the same for the volume ranks.
3. ρ is the correlation of the two sets of residuals. Figures 4–6 plot exactly these residuals.
4. p-value: t = ρ·√(df / (1 − ρ²)), with df = n − 2 − k (k = 3 covariates), compared with the t distribution.

This is the standard method in R's `ppcor` and Python's `pingouin`. The script's values agree with `pingouin.partial_corr` to within 5 × 10⁻⁷.

### 4. 95% confidence intervals

A confidence interval is the range of ρ values compatible with the data. An interval that includes 0 means the data cannot rule out no association. Two intervals are reported:

- **Primary: Fisher z interval.** ρ is converted to z = atanh(ρ), whose sampling distribution is close to normal. For Spearman's ρ the standard error is se = √((1 + ρ²/2) / (n − 3 − k)) (Bonett & Wright, 2000). The interval z ± 1.96·se is converted back with tanh.
- **Secondary: percentile bootstrap.** Participants are resampled with replacement 5,000 times and ρ is recomputed each time; the middle 95% of those values is the interval. It works in CN (n = 34) and MCI (n = 24) but **breaks down in AD (n = 8)**. Resampling 8 people produces many duplicates, the three-covariate adjustment then fits almost perfectly, and the interval spreads to nearly −1 to +1. That is why the Fisher interval is the primary one.

### 5. False discovery rate (Benjamini–Hochberg)

Running 54 tests at p < 0.05 would give about 2.7 "significant" results by chance alone. The Benjamini–Hochberg procedure ranks the p-values and adjusts them so that, among results called significant, the expected share of false positives is at most 5%. The adjusted value is **q**. A result is called significant only if q < 0.05; results with p < 0.05 but q ≥ 0.05 are reported as exploratory.

FDR is applied separately to each family of tests: the 54 correlations, the 18 interaction tests, the 54 pairwise ρ differences, and the 18 volume contrasts of each model in Question 3.

### 6. Biomarker × group interaction (Question 2)

For each biomarker–region pair, the whole sample (66 participants) is analysed in two linear models on ranks:

```text
reduced:  rank(volume) ~ rank(biomarker) + group + rank(age) + sex + rank(head size)
full:     rank(volume) ~ rank(biomarker) × group + rank(age) + sex + rank(head size)
```

The full model gives each group its own biomarker slope; the reduced model forces one shared slope. An F-test asks whether separate slopes fit significantly better. **A small p-value means the association is not the same in all three groups.**

This is the correct way to test the second half of the research question. Comparing which groups have a "significant" correlation is not: a significant correlation in one group and a non-significant one in another are not necessarily different from each other.

### 7. Pairwise group differences in ρ (Question 2, follow-up)

To see *which* groups differ, each pair (MCI − CN, AD − CN, AD − MCI) is compared with a Fisher z-test:

z = (atanh ρ₁ − atanh ρ₂) / √(se₁² + se₂²)

using the Bonett–Wright standard errors above. A bootstrap interval for the difference is also saved (secondary, for the reason given in Method 4).

### 8. Group differences in volume, accounting for the biomarkers (Question 3)

For each region, two ordinary least-squares models are fitted to the measured volume in mm³:

```text
model A:  volume ~ group + age + sex + head size
model B:  volume ~ group + age + sex + head size + log(Aβ42) + log(p-tau181)
```

- **Model A** compares the groups as if everyone had the same age, sex and head size.
- **Model B** also holds CSF Aβ42 and p-tau181 equal. It asks: *if an AD and a CN participant had the same CSF levels, would their volumes still differ?*

Reading the two together:

- A difference in A that **shrinks or disappears** in B is, statistically, accounted for by the biomarkers.
- A difference that **stays** in B is not explained by the CSF levels. Something else separates the groups: disease stage, other changes, or biomarker timing.

For each group the script reports the **adjusted mean** (predicted volume with every covariate at the sample average) and its 95% CI, an overall F-test for "group", and the three pairwise differences with t-tests and FDR correction.

Two choices need explaining:

- **Logs.** The biomarkers are log-transformed because they are right-skewed. A linear model on raw values would let the few highest values dominate.
- **t-tau is left out of model B.** On the log scale, t-tau and p-tau181 correlate at r = 0.98 in this sample, so they carry the same information. Swapping t-tau in for p-tau181 gives the same result (CA4 + DG, AD − CN: −126 mm³, q = 0.045). Entering both barely moves the estimate (−121 mm³, p = 0.005), but the duplicated predictor widens the intervals, and q rises to 0.083.

---

## How to read each figure

Figure numbers in this section follow the file names written by step 8. In the paper, Figure 1 is `results/09_volume_comparison/fig_group_volumes.png` (step 9) and Figure 2 is the heatmap below (`fig1_heatmap.png`).

All figures use Times New Roman, 12 pt; they are saved as 600-dpi PNG and as vector PDF for the paper. Groups always have the same colour and shape: **CN blue circle, MCI orange square, AD red triangle**. The palette passed a colour-vision-deficiency check, and the shapes repeat the group identity, so nothing relies on colour alone.

### Figure 1: heatmap of all 54 correlations

![Figure 1](../results/08_biomarker_analysis/figures/fig1_heatmap.png)

- **What it shows.** One cell for every group × biomarker (rows) × region (columns). The colour is the partial Spearman ρ.
- **How to read it.** Red = negative association (higher biomarker, smaller volume); blue = positive; white = none. The darker the colour, the stronger ρ. **A number appears only where p < 0.05:** • = p < 0.05 before correction only, × = significant after FDR (none in this run). Blank cells were not significant, but their colour still shows ρ. The dashed line separates whole-hippocampus volume (left) from the subfields.
- **Use it for** the overall pattern at a glance. It shows the blue CN tau rows, the mixed AD rows and the near-white Aβ42 rows in CN and MCI.

### Figure 2: do the associations differ between groups?

![Figure 2](../results/08_biomarker_analysis/figures/fig2_group_comparison_of_associations.png)

- **What it shows.** The same 54 correlations as Figure 1, now with their 95% CIs. The three groups are drawn one above the other in each row so they can be compared directly. The p-value on the right of each row is the biomarker × group interaction test (Method 6).
- **How to read it.** If the three intervals overlap heavily and the interaction p is large, the groups look alike. Filled markers had p < 0.05 within that group; open markers did not. An interval crossing the dashed zero line is compatible with no association.
- **What to notice.** AD's intervals are much wider than CN's or MCI's because n = 8, so even a large AD ρ is uncertain. The tau rows show CN to the right of zero and AD mostly to the left, yet no interaction reached p < 0.05.

### Figure 3: group volumes before and after accounting for the biomarkers

![Figure 3](../results/08_biomarker_analysis/figures/fig3_group_volumes_adjusted.png)

- **What it shows.** One panel per region, with each group's adjusted mean volume (mm³) and 95% CI. Open markers come from model A (age, sex, head size); filled markers from model B (also CSF Aβ42 and p-tau181).
- **How to read it.** Compare the groups along the x-axis, then compare each open marker with its filled neighbour. If the gap between groups is the same for open and filled markers, the biomarkers do not explain it. A bracket marks a pairwise difference significant after FDR in model B, labelled with its q-value. The panel title gives model B's overall group test, FDR-corrected across the six regions; bold titles have q < 0.05.
- **What to notice.** In CA4 + DG the AD triangle sits far below CN and MCI, in both models. That is the one group difference that survives correction (q = 0.040).

### Figures 4–6: every biomarker–volume association

![Figure 5](../results/08_biomarker_analysis/figures/fig5_associations_tau.png)

*(Figure 5, t-tau, is shown; Figure 4 is Aβ42 and Figure 6 is p-tau181.)*

- **What they show.** One figure per biomarker, one panel per region, with all 66 participants. These are exactly the numbers ρ is computed from: each participant's biomarker rank (x) and volume rank (y) within their own group, after removing what age, sex and head size predict (Method 3). Ranks are divided by the group size so groups of different size share one scale.
- **How to read them.** 0 on either axis means typical for someone of that age, sex and head size; +0.25 means a quarter of the group higher than that. Each group has its own straight line. Because ρ is the correlation of these points, **the line always slopes the same way as the ρ in the panel title, and a steeper line through a tighter cloud means a larger |ρ|.** The title also gives the interaction p.
- **Direction to expect in AD.** For t-tau and p-tau181, a line sloping **down** (more tau, smaller volume). For Aβ42 it is the reverse: low CSF Aβ42 means more amyloid in the brain, so the expected line slopes **up**.
- **What to notice.** The AD lines come from 8 points, so one participant can tilt them. In Figure 5's CA3 panel, the steep AD line (ρ = 0.84) rests on a handful of triangles.

### Figures S2–S4: the same participants in measured units

- **What they show.** The same panels as Figures 4–6, but in real units: the biomarker in pg/mL on a log axis, and volume in mm³ adjusted for age, sex and head size within each group.
- **Why there are no lines.** A straight line through raw values can tilt the opposite way to a rank correlation. In this sample it did so for 4 of the 54 associations, so drawing one would contradict the reported ρ. Use these panels to see the real ranges, the skew of the biomarkers and any outliers; use Figures 4–6 for the associations themselves.

### Figure S1: FDR-significant associations

Drawn only for associations that survive FDR correction, as the team specified, so none exists for this run.

---

## How the code works, step by step

The script is one file split into numbered sections. Each function starts with a documentation block in the style of a MATLAB help page: its name, how to call it, and what it does.

| Step | Function | What it does, in plain terms |
|---|---|---|
| 0 | settings block | Lists the groups, biomarkers, regions, column letters, covariates, the sub-105 exception and the figure style. Change analysis choices here, nowhere else. |
| 1 | `load_participants` | Opens the Excel sheet, takes the columns by letter, trims stray spaces (one code reads `" PP"`), codes sex as 1/0 and makes sure numbers are numbers. |
| 1b | `load_etiv` | Reads the head-size file and matches it to each participant by study ID (or by image ID for ADNI's FreeSurfer table). |
| 2 | `apply_exclusions` | Checks every participant against the rules, records *every* reason that applies, and splits the data into included and excluded tables. Applies the sub-105 exception. |
| 3 | `describe_sample` | Builds Table 1: n, age, sex, and median [IQR] of each biomarker, volume and head size per group, with Kruskal–Wallis and chi-square tests. |
| 4 | `partial_spearman`, `fisher_ci`, `bootstrap_rho`, `within_group_partial_spearman` | For each group, biomarker and region: ranks, removes age, sex and head size, correlates the residuals, and computes p, the Fisher CI and the bootstrap CI. |
| 5 | `add_fdr` | Adds the Benjamini–Hochberg q-value and the significance flags. |
| 6 | `interaction_tests` | Fits the reduced and full rank regressions on the pooled sample and runs the F-test for each of the 18 pairs. |
| 7 | `group_difference_bootstrap` | Compares ρ between every pair of groups (Fisher z-test with FDR, plus a bootstrap CI). |
| 9 | `adjusted_group_comparison` | Fits models A and B for each region; returns adjusted means, the overall group test and the FDR-corrected pairwise differences. |
| 8 | `plot_heatmap`, `plot_association_forest`, `plot_group_volumes`, `plot_association_panels`, `plot_significant`, `write_summary` | Draws Figures 1–6, S2–S4 and (when needed) S1; saves every table to CSV and Excel; writes `results_summary.md`; prints the excluded participants and why. |

Step 9 runs before Step 8 because Figure 3 needs its results.

Helper functions:

- `letter_to_index` turns an Excel letter into a column number (D → 3).
- `_rank` gives average ranks; tied values share their mean rank, as Spearman's method requires.
- `_residuals` performs the least-squares regression used to remove covariates.
- `_usable_covariates` drops a covariate that does not vary in a subgroup (e.g. a group that is all one sex), so the model does not fail.
- `_within_group_adjusted` produces the adjusted ranks (Figures 4–6) and adjusted volumes (S2–S4) for one group.
- `07_head_size_from_hippunfold.py` parses each registration log, takes the last "Final forward transformation matrix" and stores its determinant.

**Reproducibility.** The random seed (600) fixes every bootstrap resample, so rerunning the script gives identical numbers. Nothing is typed in by hand: every number in the tables, figures and summary is computed from the spreadsheet and the head-size file at run time.

**Data privacy.** The spreadsheet holds ADNI participant data and must not be uploaded (ADNI Data Use Agreement). The repository's `.gitignore` blocks spreadsheets, images and every participant-level file in `data/`. Outputs use only study IDs (`sub-XXX`), never ADNI subject numbers.

---

## Results

*(Values from the run of 27 Nov 2026, adjusted for age, sex and head size; `results/08_biomarker_analysis/results_summary.md` is regenerated on every run.)*

### Sample

112 participants were in the spreadsheet; **66 were analysed** (CN 34, MCI 24, AD 8) and **46 were excluded**.

| Exclusion reason | AD | CN | MCI | Total |
|---|---|---|---|---|
| Failed or flagged segmentation / QC note | 7 | 6 | 16 | 29 |
| Missing CSF | 6 | 7 | 1 | 14 |
| Both | 3 | 0 | 0 | 3 |
| **Total** | **16** | **13** | **17** | **46** |

The full list, with every reason, is written to `data/derived/exclusions/excluded_participants.csv` (participant-level, not shared). sub-105 (AD) is included by team decision. AD lost two-thirds of its participants (16 of 24), which is why its group is so small.

**Table 1. Analysis sample**

| Characteristic | CN | MCI | AD | p |
|---|---|---|---|---|
| n | 34 | 24 | 8 | |
| Age, years, mean (SD) | 77.7 (6.3) | 76.4 (7.5) | 77.5 (6.4) | 0.808 |
| Female, n (%) | 18 (53%) | 12 (50%) | 4 (50%) | 0.972 |
| CSF Aβ42, pg/mL, median [IQR] | 1055.0 [723.5, 1609.5] | 711.5 [520.1, 1324.5] | 695.2 [654.0, 739.3] | 0.103 |
| CSF t-tau, pg/mL, median [IQR] | 243.7 [175.8, 300.6] | 235.3 [188.4, 315.4] | 326.6 [285.9, 341.6] | 0.320 |
| CSF p-tau181, pg/mL, median [IQR] | 22.0 [15.5, 28.5] | 21.2 [16.7, 30.9] | 31.5 [25.1, 33.7] | 0.344 |
| Whole hippocampus, mm³, median [IQR] | 2305.6 [2181.8, 2780.3] | 2320.9 [2079.7, 2453.1] | 2042.2 [1877.9, 2360.2] | 0.118 |
| Subiculum, mm³ | 703.2 [636.6, 769.3] | 661.5 [617.0, 737.0] | 600.6 [582.0, 697.1] | 0.130 |
| CA1, mm³ | 886.1 [802.7, 1058.7] | 874.6 [787.0, 930.5] | 869.7 [756.8, 933.5] | 0.511 |
| CA2, mm³ | 82.7 [73.0, 94.7] | 71.1 [58.6, 81.5] | 77.8 [57.4, 91.9] | 0.052 |
| CA3, mm³ | 132.6 [96.6, 160.7] | 119.8 [92.2, 145.1] | 86.7 [78.1, 113.8] | 0.067 |
| CA4 + DG, mm³ | 562.7 [526.9, 612.5] | 576.9 [513.7, 598.2] | 423.4 [405.5, 448.1] | 0.003 |
| Head scale (eTIV), median [IQR] | 1.069 [1.024, 1.117] | 1.067 [0.997, 1.169] | 0.978 [0.956, 1.063] | 0.191 |

p: Kruskal–Wallis (continuous) or chi-square (sex), unadjusted. Volumes are the mean of left and right. Head scale: 1.00 = same head volume as the CITI168 template.

The groups are well matched on age and sex. The CSF medians move in the expected direction (lower Aβ42 and higher tau in AD), but the group differences are not significant. That is unusual for a CN/AD comparison and probably reflects the small, filtered AD group.

### Question 1: do the biomarkers track volume within each group?

**No association remained significant after FDR correction (0 of 54).** Five had p < 0.05 before correction (Figure 1, dots):

| Group | Biomarker | Region | n | partial ρ [95% CI] | p | q (FDR) |
|---|---|---|---|---|---|---|
| CN | p-tau181 | CA1 | 34 | 0.46 [0.10, 0.71] | 0.010 | 0.320 |
| CN | t-tau | CA1 | 34 | 0.45 [0.09, 0.70] | 0.012 | 0.320 |
| AD | p-tau181 | CA3 | 8 | 0.92 [−0.06, 1.00] | 0.026 | 0.400 |
| MCI | Aβ42 | CA2 | 24 | −0.45 [−0.75, 0.00] | 0.042 | 0.400 |
| AD | t-tau | CA2 | 8 | −0.89 [−1.00, 0.21] | 0.043 | 0.400 |

Four of the five point the opposite way to what AD would predict (positive ρ for tau, negative ρ for Aβ42); only AD t-tau–CA2 runs the expected way. Two of the five rest on 8 people, and their intervals include zero. Figures 4–6 show every one of the 54 associations, including the 49 that were not significant.

**Effect of adding head size.** Compared with the age-and-sex-only run, the median change in ρ was 0.04, and the two CN tau–CA1 results barely moved (0.44 → 0.46 and 0.44 → 0.45). One AD result (t-tau–CA3, ρ = 0.85) dropped below significance. The age-and-sex-only results can be reproduced with `--no-etiv`.

### Question 2: do the associations differ between CN, MCI and AD?

**No biomarker × group interaction was significant after FDR (0 of 18), and none reached p < 0.05 before correction** (Figure 2). The smallest p-value was for p-tau181 and CA1 (F(2, 57) = 3.08, p = 0.054, q = 0.261). The tau interactions for whole hippocampus, subiculum, CA1 and CA2 all had p between 0.054 and 0.13, and their group slopes follow one pattern: positive in CN, near zero in MCI, negative in AD (`rank_slope_*` columns). Aβ42 and CA4 + DG showed no sign of a group difference (all p > 0.28).

**No pairwise difference in ρ was significant after FDR (0 of 54).** One had p < 0.05 before correction: t-tau and CA2, AD − CN (Δρ = −1.24, p = 0.037, q = 0.957).

### Question 3: do the groups differ in volume once the biomarkers are accounted for?

Figure 3 and `results/08_biomarker_analysis/tables/group_volumes_contrasts.csv`. Differences in adjusted mean volume, mm³ [95% CI]:

| Region | Comparison | Model A (age, sex, head size) | Model B (+ CSF Aβ42, p-tau181) |
|---|---|---|---|
| CA4 + DG | AD − CN | **−130 [−205, −55], q = 0.017** | **−127 [−206, −48], q = 0.040** |
| CA4 + DG | AD − MCI | −103 [−180, −26], q = 0.080 | −102 [−181, −23], q = 0.073 |
| CA2 | MCI − CN | −14 [−25, −3], q = 0.080 | −16 [−27, −4], q = 0.070 |
| Whole hippocampus | AD − CN | −243 [−534, 48], q = 0.450 | −285 [−591, 20], q = 0.300 |
| CA3 | AD − CN | −24 [−56, 8], q = 0.461 | −25 [−59, 9], q = 0.355 |

Bold = significant after FDR. All 18 comparisons per model are in the table file and in `results_summary.md`.

- **CA4 + DG** was the only region with an overall group difference after correction in model A (F-test q = 0.024). In model B the overall test sat just above the threshold (q = 0.054), but the AD − CN difference itself survived correction (q = 0.040). AD's volume was 22% below CN's, and the gap barely changed when the biomarkers were held equal (130 → 127 mm³).
- **CA2** showed MCI below CN in both models (16 mm³, about 18%), significant before correction (p = 0.008) but not after (q = 0.070).
- **Everywhere else** the groups did not differ significantly. AD's whole hippocampus sat about 240 to 290 mm³ below CN's, but with only 8 AD participants the interval crosses zero.
- **Across regions,** adding the biomarkers changed the group differences very little: 4 of the 18 differences shrank, by at most 3 mm³, and the other 14 grew slightly. If CSF levels explained the volume differences, the gaps would have narrowed noticeably.

### Volume-only group comparison (separate script, all participants who passed QC)

`code/09_group_volume_comparison.py` answers one question on its own: do volumes differ between CN, MCI and AD once age, sex and head size are controlled for? It does not use CSF, so it keeps every participant whose HippUnfold segmentation passed QC (code `PP`, no QC note), with or without CSF data, plus sub-105 by team decision. That gives 80 participants (CN 41, MCI 25, AD 14). Outputs are in `results/09_volume_comparison/`.

- **Model:** `volume ~ group + age + sex + head size`, one per region.
- **Corrections:** pairwise differences are FDR-corrected across all 18 comparisons, and the overall group test across the six regions. Only corrected q-values decide significance, in the figure and the summary; uncorrected p-values appear in the tables (columns ending `_uncorrected`) for transparency only.
- **Sensitivity checks:** heteroscedasticity-robust (HC3) q-values and residual checks (Shapiro–Wilk, Levene).
- **Result:** CA4 + DG was the only region that differed. AD was 141 mm³ (24%) smaller than CN (q < 0.001) and 118 mm³ (21%) smaller than MCI (q = 0.002), and the overall group test was q < 0.001. No other region reached q < 0.05. The closest was whole hippocampus AD − CN (−288 mm³, q = 0.062; robust q = 0.017).
- **Figure:** `results/09_volume_comparison/fig_group_volumes` (paper Figure 1) shows boxplots of covariate-adjusted volume with individual participants, the model's adjusted mean (white diamond) and brackets for FDR-significant differences.

---

## What the results mean

**1. This sample gives no reliable evidence that CSF Aβ42, t-tau or p-tau181 track hippocampal subfield volume within CN, MCI or AD.** After correcting for 54 tests nothing remains. Five uncorrected results out of 54 is not far above the 2.7 expected by chance, so they should be reported as exploratory, not as findings.

**2. The strongest CN results run in the "wrong" direction, and head size does not explain them.** In CN, higher t-tau and p-tau181 went with *larger* CA1 volumes (ρ ≈ 0.45), and the whole CN tau rows are blue in Figure 1. Neurodegeneration would predict the opposite. The values were the same with and without the head-size adjustment, so head size is ruled out. Chance remains the simplest explanation. A real relationship in cognitively normal older adults is also possible, and it would echo Liu et al. (2021), who found that *lower* tau went with faster presubiculum loss in converted MCI. This may be worth raising in the discussion.

**3. The AD correlations cannot be interpreted on their own.** With n = 8 and three covariates, each AD correlation rests on 3 degrees of freedom. A ρ of 0.92 (p-tau181 and CA3) looks very strong, yet its 95% interval still includes zero. Figure 5 shows how few points carry it. The neighbouring t-tau cells for CA2 (−0.89) and CA3 (+0.84) point in opposite directions in adjacent subfields, which is what instability looks like.

**4. On whether associations differ by stage, the evidence is weak and inconclusive.** The tau interactions lean one way: positive slopes in CN, near zero in MCI, negative in AD (Figure 2). That fits the idea that tau relates to volume differently across disease stages, but no interaction reached p < 0.05, and the AD slopes rest on 8 people. The honest conclusion is "not detected in this sample", not "no difference".

**5. AD-related atrophy is present, concentrated in CA4 + DG, and the CSF biomarkers do not account for it.** AD's CA4 + DG was about 22% smaller than CN's (Figure 3), and this was the one group difference to survive correction. Holding Aβ42 and p-tau181 equal changed the gap by only 3 mm³. So the segmentation does pick up disease-related atrophy here; the lack of biomarker associations is not because the volumes carry no disease signal. Within the AD group, though, CSF levels do not predict who has more atrophy. This fits the commonly reported view that CSF amyloid and tau mark whether AD is present more than how far its downstream damage has gone.

**How this fits the literature in the introduction.** The null within-group results are consistent with Adeyemi et al. (2025), who found no subfield associations with t-tau or p-tau181 in early AD, and with Liu et al. (2021), who found a single significant association across all groups. They do not replicate the subiculum findings of Lindberg et al. (2017) or Tardif et al. (2018), which had far larger or more homogeneous samples (Lindberg analysed 656 participants). Cao et al. (in the introduction) reported a smaller CA4 in MCI than in CN; here the CA4 + DG loss appears in AD but not in MCI. A cross-sectional group difference cannot show which subfield is affected first.

---

## Limitations

- **AD sample size (n = 8).** With 3 degrees of freedom only very strong associations (|ρ| above about 0.88) can reach p < 0.05, and none survive FDR at this size. The AD group lost 16 of its 24 participants to segmentation failure or missing CSF. A larger AD sample is the main next step.
- **Head size is an affine estimate.** It comes from HippUnfold's 12-parameter registration to the CITI168 template, not from a segmented intracranial mask. Affine-based eTIV agrees closely with manual intracranial volume (Buckner et al., 2004) and behaved as expected here, but registration errors in individual scans would add noise. It is a relative scale, not mm³.
- **Exclusion rate.** 46 of 112 participants (41%) were excluded, mostly for segmentation failure (HippUnfold on 1 mm T1-weighted scans) or missing CSF. If failures are more common in atrophied hippocampi, the remaining AD participants may be the milder cases, which would weaken every AD comparison.
- **sub-105** was kept despite an `MP` code. Rerunning without it (remove it from `FORCE_INCLUDE`) is a sensible sensitivity check.
- **Aβ42 values above 1,700 pg/mL.** 12 of the 66 participants have Aβ42 above 1,700 pg/mL, up to 4,779. If these came from the Roche Elecsys assay used in ADNI3, 1,700 pg/mL is the top of its validated measuring range, and higher values are extrapolated. Rank-based methods (Questions 1 and 2) are barely affected, since these values simply rank highest. The log scale in Question 3 limits their influence. The team should confirm the assay and how ADNI reported these values.
- **t-tau and p-tau181 are nearly the same measure here** (r = 0.98 on the log scale). Results for the two are therefore not independent, and the 54 correlations contain fewer separate questions than the count suggests.
- **Bilateral volumes** (mean of left and right) are analysed, so hemisphere-specific effects such as Lindberg's left posterior subiculum finding would be diluted.
- **CSF–MRI timing.** The spreadsheet does not give the gap between CSF sampling and MRI; a long gap weakens any association.
- **Cross-sectional design.** Correlations show association, not cause, and cannot show change over time.

---

## Does this analysis answer the research question?

| Part of the question | Analysis | Answers it? |
|---|---|---|
| "Do CSF Aβ42, t-tau and p-tau181 levels correlate with hippocampal subfield volumes…" | Partial Spearman ρ within each group, 3 biomarkers × 5 subfield measures (+ whole hippocampus), adjusted for age, sex and head size, FDR-corrected (Figures 1, 4–6) | Yes |
| "…and do these associations differ among CN, MCI and AD?" | Biomarker × group interaction F-test on ranks + pairwise Fisher z-tests (Figure 2) | Yes, directly. Comparing significant with non-significant correlations would not. |
| Group comparison while accounting for the biomarkers (team request) | Models A and B, adjusted means and FDR-corrected contrasts (Figure 3) | Yes |
| Comparison with whole hippocampus (contribution stated in the introduction) | Whole-hippocampus column in every analysis and figure | Yes |
| Covariates (age, sex, head size) | Partialled out in every correlation and model | Yes |

---

## References

1. D. G. Bonett and T. A. Wright, "Sample size requirements for estimating Pearson, Kendall and Spearman correlations," *Psychometrika*, vol. 65, no. 1, pp. 23–28, 2000.
2. Y. Benjamini and Y. Hochberg, "Controlling the false discovery rate: A practical and powerful approach to multiple testing," *J. R. Stat. Soc. B*, vol. 57, no. 1, pp. 289–300, 1995.
3. R. Vallat, "Pingouin: Statistics in Python," *J. Open Source Softw.*, vol. 3, no. 31, Art. no. 1026, 2018. (Used to verify the partial Spearman values.)
4. J. DeKraker et al., "Automated hippocampal unfolding for morphometry and subfield segmentation with HippUnfold," *eLife*, vol. 11, Art. no. e77945, 2022.
5. G. Liu, C. Liu, A. Qiu, and ADNI, "Spatial correlation maps of the hippocampus with cerebrospinal fluid biomarkers and cognition in Alzheimer's disease: A longitudinal study," *Hum. Brain Mapp.*, vol. 42, no. 9, pp. 2931–2940, 2021.
6. O. F. Adeyemi et al., "Hippocampal subfield volume in relation to cerebrospinal fluid amyloid-β in early Alzheimer's disease: Diagnostic utility of 7T MRI," *Eur. J. Neurol.*, vol. 32, no. 2, Art. no. e70076, 2025.
7. O. Lindberg et al., "Atrophy of the posterior subiculum is associated with memory impairment, tau- and Aβ pathology in non-demented individuals," *Front. Aging Neurosci.*, vol. 9, Art. no. 306, 2017.
8. C. L. Tardif et al., "Regionally specific changes in the hippocampal circuitry accompany progression of cerebrospinal fluid biomarkers in preclinical Alzheimer's disease," *Hum. Brain Mapp.*, vol. 39, no. 2, pp. 971–984, 2018.
9. R. L. Buckner et al., "A unified approach for morphometric and functional data analysis in young, old, and demented adults using automated atlas-based head size normalization: Reliability and validation against manual measurement of total intracranial volume," *NeuroImage*, vol. 23, no. 2, pp. 724–738, 2004, doi: 10.1016/j.neuroimage.2004.06.018.
10. M. Modat et al., "Global image registration using a symmetric block-matching approach," *J. Med. Imaging*, vol. 1, no. 2, Art. no. 024003, 2014. (NiftyReg reg_aladin, used by HippUnfold.)

## Version history

| Date | Change |
|---|---|
| 27 Nov 2026 | First release: exclusions, partial Spearman (Fisher and bootstrap CIs), FDR, interaction and pairwise tests, figures, documentation. |
| 27 Nov 2026 | Head size added as a third covariate: affine head scale from HippUnfold's CITI168 registration logs (`07_head_size_from_hippunfold.py`); all results rerun. |
| 29 Nov 2026 | Added `09_group_volume_comparison.py` (volume-only comparison, all participants who passed QC, n = 80, boxplot figure); head size extracted for the 14 extra participants. Overall group F-tests now FDR-corrected across regions in both scripts. |
| 27 Nov 2026 | Heatmap shows numbers only where p < 0.05. New: Question 3 (group volumes accounting for CSF biomarkers, models A and B); Figure 2 (group comparison of associations), Figure 3 (adjusted group volumes), Figures 4–6 (all associations, adjusted ranks), Figures S2–S4 (measured units). Explanations rewritten throughout, with a "How to read each figure" section. |

*AI statement: the scripts and this documentation were written with Claude (Anthropic, model claude-opus-5-5) at the team's request. All results were computed by the scripts from the team's spreadsheet and HippUnfold output; the partial correlations were checked against an independent library (pingouin). The team should review the interpretation before using it in the final paper.*
