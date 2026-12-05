# Step 4 of 9: visual quality control of the HippUnfold segmentations

The inspection is done by hand. Record the result in `data/derived/qc.csv`, one row per individual:

```text
ID,HippUnfold,Notes
sub-001,PP,
sub-002,PF,Right F
```

Step 6b (`code/06b_build_master_key.py`) copies these into the `HippUnfold` and `Notes` columns (H and I)
of the `Master_Key` sheet in `data/raw/ADNI_Participants.xlsx`, which steps 8 and 9 read.

## What was checked

Each team member opened the HippUnfold output for their assigned participants (one T1-weighted scan
each, in `data/hippunfold/<Group>/<batch>/`) and inspected the subfield label map over the T1w image
in the sagittal and coronal planes, separately for the left and right hippocampus. A hemisphere
passed when the labels covered the hippocampus without obvious leakage into neighbouring tissue,
missing tissue or mislabelled subfields. Examples of segmentations that passed are shown in the
paper, Appendix 1 (Fig. A1).

## How it was recorded

| Column | Content |
|---|---|
| `HippUnfold` (column H) | One letter per hemisphere, left then right: `P` = passed, `M` = marginal/uncertain, `F` = failed. `PP` = both passed; a single `F` = both failed. |
| `Notes` (column I) | Free-text note from the reviewer (for example "Right F", "Second opinion"). |

## How it is used (applied in code, so the rule is reproducible)

* **Included:** code `PP` **and** no note in column I. Any note on a `PP` scan means the reviewer had
  a doubt, so the scan is excluded.
* **Excluded:** every other code (`F`, `PF`, `MP`, `PM`, `MM`, ...).
* **Team decision:** one AD participant with a partially flagged segmentation is kept; this is
  listed in `FORCE_INCLUDE` in `08_biomarker_subfield_analysis.py` and reported in every run's
  console output and `results_summary.md`.

Result: 80 of 112 participants passed (41 CN, 25 MCI, 14 AD). Every excluded participant and every
reason is written to `data/derived/exclusions/excluded_participants.csv` (participant-level, not
shared).

Next: step 5, `python code/05_extract_csf.py`.
