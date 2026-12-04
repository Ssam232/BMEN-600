# BMEN 600 Group 13: CSF Biomarkers and Hippocampal Subfield Volumes in ADNI

**Tau Much, Too Late? CSF Biomarkers and Hippocampal Subfield Volumes from Healthy Aging to Alzheimer's Disease**
Miaesha Khairul, Adithi Madireddy, Samad Ahmed, Moustafa Abbadi · Department of Biomedical Engineering, University of Calgary

**Research question:** Do CSF Aβ42, t-tau and p-tau181 correlate with hippocampal subfield volumes, and do these associations differ among cognitively normal (CN), mild cognitive impairment (MCI) and Alzheimer's disease (AD) groups?

## What is in this repository

| Folder | Contents |
|---|---|
| [**Final Project**](Final%20Project) | **The graded final submission.** All code, results, figures and documentation for the final paper. Its [README](Final%20Project/README.md) has the research question, dataset, data access, file map, step-by-step run instructions, software setup, expected outputs and the submitted commit. |
| [Midterm Project](Midterm%20Project) | The midterm submission (October 2026), unchanged. |

## Run the final analysis

```bash
git clone https://github.com/Ssam232/BMEN-600.git
cd "BMEN-600/Final Project"
pip install -r requirements.txt
# put ADNI_Participants.xlsx in data/raw/ and head_size_scaling.csv in data/derived/
python code/08_biomarker_subfield_analysis.py   # primary result, Table 1, Figure 2
python code/09_group_volume_comparison.py       # Figure 1, volume comparison
```

Full instructions, including how to rebuild everything from the ADNI downloads, are in [`Final Project/README.md`](Final%20Project/README.md#5-steps-to-run-the-analysis).

## Data

Data come from the Alzheimer's Disease Neuroimaging Initiative (ADNI3; <https://adni.loni.usc.edu>). The ADNI Data Use Agreement does not allow individual participant data to be shared, so **no ADNI data are in this repository**. The data are available to approved applicants through ADNI; see [How to access the data](Final%20Project/README.md#3-how-to-access-the-data).

## Submitted version

Commit [`af6c371`](https://github.com/Ssam232/BMEN-600/commit/af6c37157a11fd8b39656f4a82ec45c48ab0fca5) (full ID `af6c37157a11fd8b39656f4a82ec45c48ab0fca5`), the commit linked in the paper. This line was added in the next commit; the code, results and documentation are otherwise identical.
