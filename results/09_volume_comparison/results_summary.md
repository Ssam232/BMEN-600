# Group comparison of hippocampal volumes (generated automatically)

Adjusted for age, sex and head size. Every participant who passed HippUnfold QC is included, whether or not they have CSF data.

## Sample

* Analysed: 80 participants (CN 41, MCI 25, AD 14); 66 of them also have CSF data.
* Excluded: 32 (list with reasons in `data/derived/volume_comparison/excluded_participants.csv`, not shared).

|                              | CN            | MCI           | AD            |     p |
|:-----------------------------|:--------------|:--------------|:--------------|------:|
| n                            | 41            | 25            | 14            |       |
| of whom with CSF             | 34            | 24            | 8             |       |
| Age, years, mean (SD)        | 77.5 (6.2)    | 76.5 (7.4)    | 78.1 (5.8)    | 0.73  |
| Female, n (%)                | 18 (44%)      | 12 (48%)      | 5 (36%)       | 0.759 |
| Head scale (eTIV), mean (SD) | 1.094 (0.091) | 1.074 (0.097) | 1.064 (0.126) | 0.547 |

## Pairwise differences (adjusted for age, sex and head size)

Report the FDR-corrected q (corrected p-value). The uncorrected p is listed only for transparency.

| Region | Comparison | Difference, mm³ [95% CI] | % of reference | d | q (FDR-corrected) | robust q (FDR-corrected) | uncorrected p |
|---|---|---|---|---|---|---|---|
| Whole hippocampus | MCI − CN | -101 [-276, 75] | -4.1% | -0.29 | 0.413 | 0.408 | 0.2556 |
| Whole hippocampus | AD − CN | -288 [-505, -70] | -11.7% | -0.83 | 0.062 | 0.017 | 0.0103 |
| Whole hippocampus | AD − MCI | -187 [-419, 46] | -8.0% | -0.54 | 0.293 | 0.143 | 0.1141 |
| Subiculum | MCI − CN | -21 [-68, 25] | -2.9% | -0.23 | 0.413 | 0.459 | 0.3661 |
| Subiculum | AD − CN | -68 [-126, -10] | -9.4% | -0.74 | 0.088 | 0.061 | 0.0216 |
| Subiculum | AD − MCI | -47 [-108, 15] | -6.7% | -0.51 | 0.305 | 0.241 | 0.1355 |
| CA1 | MCI − CN | -34 [-108, 40] | -3.7% | -0.23 | 0.413 | 0.459 | 0.3671 |
| CA1 | AD − CN | -46 [-137, 46] | -5.0% | -0.31 | 0.413 | 0.408 | 0.3247 |
| CA1 | AD − MCI | -12 [-110, 86] | -1.4% | -0.08 | 0.809 | 0.758 | 0.8090 |
| CA2 | MCI − CN | -12 [-22, -2] | -14.0% | -0.59 | 0.088 | 0.083 | 0.0246 |
| CA2 | AD − CN | -9 [-21, 4] | -10.0% | -0.42 | 0.385 | 0.277 | 0.1924 |
| CA2 | AD − MCI | 3 [-10, 17] | 4.8% | 0.17 | 0.654 | 0.590 | 0.6174 |
| CA3 | MCI − CN | -11 [-30, 9] | -8.0% | -0.28 | 0.413 | 0.408 | 0.2790 |
| CA3 | AD − CN | -25 [-49, -0] | -18.4% | -0.64 | 0.142 | 0.063 | 0.0472 |
| CA3 | AD − MCI | -14 [-40, 12] | -11.5% | -0.36 | 0.413 | 0.283 | 0.2906 |
| CA4 + DG | MCI − CN | -23 [-68, 22] | -3.9% | -0.26 | 0.413 | 0.441 | 0.3036 |
| CA4 + DG | AD − CN | -141 [-197, -85] | -23.8% | -1.60 | < 0.001 ** | < 0.001 | 0.0000 |
| CA4 + DG | AD − MCI | -118 [-177, -58] | -20.8% | -1.34 | 0.002 ** | < 0.001 | 0.0002 |

## Overall group effect per region (F-test, FDR-corrected across the 6 regions)

| Region | F | q (FDR-corrected) | uncorrected p |
|---|---|---|---|
| Whole hippocampus | F(2, 74) = 3.53 | 0.103 | 0.0345 |
| Subiculum | F(2, 74) = 2.77 | 0.104 | 0.0690 |
| CA1 | F(2, 74) = 0.69 | 0.506 | 0.5056 |
| CA2 | F(2, 74) = 2.83 | 0.104 | 0.0655 |
| CA3 | F(2, 74) = 2.15 | 0.148 | 0.1235 |
| CA4 + DG | F(2, 74) = 12.94 | < 0.001 | 0.0000 |

** significant after FDR (q < 0.05). Negative difference = first group smaller.

## In plain words

* CA4 + DG: AD was 141 mm³ (24%) smaller than CN (q < 0.001).
* CA4 + DG: AD was 118 mm³ (21%) smaller than MCI (q = 0.002).

## Assumption checks

| region            |   n |    R2 |   shapiro_W |   shapiro_p |   levene_p |   head_size_coef_p |   age_coef_p |   sex_coef_p |
|:------------------|----:|------:|------------:|------------:|-----------:|-------------------:|-------------:|-------------:|
| Whole hippocampus |  80 | 0.274 |       0.972 |       0.078 |      0.25  |              0.006 |        0.171 |        0.914 |
| Subiculum         |  80 | 0.322 |       0.964 |       0.022 |      0.739 |              0.005 |        0.222 |        0.257 |
| CA1               |  80 | 0.132 |       0.977 |       0.159 |      0.059 |              0.022 |        0.922 |        0.787 |
| CA2               |  80 | 0.194 |       0.963 |       0.021 |      0.291 |              0.006 |        0.191 |        0.108 |
| CA3               |  80 | 0.275 |       0.979 |       0.204 |      0.029 |              0.001 |        0.015 |        0.103 |
| CA4 + DG          |  80 | 0.407 |       0.98  |       0.255 |      0.845 |              0.041 |        0.012 |        0.436 |

Shapiro p < 0.05 means the residuals are not perfectly normal; with these sample sizes the t-tests are fairly robust to this. Levene p < 0.05 means the groups differ in spread; the robust (HC3) q-values guard against this. Where both versions agree, the conclusion does not depend on these assumptions.