# HippUnfold outputs (not in git)

Drop the output folder of each HippUnfold run into its batch folder:

```
data/hippunfold/
  AD/1 ... AD/10    <- AD batches
  CN/1 ... CN/10    <- CN batches
  MCI/1             <- MCI (one batch)
```

Copy the **whole output folder** of each run (the one that contains `hippunfold/sub-XXX/anat/...`), not single
files. Exact nesting inside a batch folder does not matter: step 6 (`code/06_collect_volumes.py`) searches every folder
below `data/hippunfold/` for files named

`sub-XXX_hemi-L|R_space-cropT1w_..._desc-subfields_..._dseg.nii.gz`

and matches `sub-XXX` to the `ID` column of `ADNI_Participants.xlsx`. It reports participants that are
missing, found in more than one batch, or filed under the wrong group.

Batch counts are set in `code/config.py` (`HIPPUNFOLD_BATCHES`). To keep the outputs on another drive instead,
set `HIPPUNFOLD_DIRS` in `config.py` to that folder (same AD/CN/MCI layout).
