# Reproducibility package — V14/V15 revision

**Manuscript:** Unequal reported opioid consumption relative to modelled cancer pain need, and a distinction between absent and zero statistical returns, across 175 countries: a cross-sectional ecological analysis

**Archived version:** Zenodo DOI `10.5281/zenodo.25051475` (concept DOI `10.5281/zenodo.25032540`). The original V10/V11 deposit remains available at DOI `10.5281/zenodo.25032541`.

This package contains the minimum necessary inputs, code and outputs required to reproduce every number reported in the V15 manuscript, including the revision-stage V14 additions. All source data are publicly available official statistics; no unpublished or patient-level data are included.

## 1. Contents

| Path | What it is |
|---|---|
| `*.py` (root) | Analysis scripts in execution order (v3 -> v7 -> v9 -> v10 -> v11, plus the V13/V14 figure scripts, `make_figure_v14.py`, and `analyze_v14_sensitivity.py`) and audit scripts. Scripts resolve `data/` and `results/` relative to their own location, so they must stay at the package root. |
| `data/` | Official source extracts at their original subpaths (`dome/`, `incb/`, `who/`, etc.) so the scripts run unchanged; three PDF reference documents are in `data/raw/` |
| `results/` | All intermediate and final result tables, including `v14_figure1_unit_audit.json`, `v14_weighted_regression.json` and `v14_pain_gradient.csv/json` |
| `manuscript/` | Final V15 English, Chinese and blinded manuscript sources |

## 2. Principal results reproduced here

- 175 countries; 138 with positive reported opioid consumption and 37 with apparent zero statistical returns.
- Total reported supply: 2,398,540,000 OME-SDDD/year (about 239.9 tonnes oral morphine equivalent).
- Very-high-HDI countries receive about 91.3% of reported supply; lowest-HDI group RSR about 0.0245.
- Within-region log-log HDI gradient: unweighted primary beta = 4.51; population-weighted sensitivity beta = 5.64 (cluster SE 1.40, cluster p = 5.8 x 10^-5).
- Figure 1 axis units were corrected during revision; `results/v14_figure1_unit_audit.json` records the unit check.

## 3. Reproduction

Use Python 3.13 (numpy, pandas, scipy, statsmodels, patsy, openpyxl, matplotlib). Run from this package root:

```bash
python estimate_pain.py
python extract_globocan_site_prev.py
python extract_incb_substances.py
python analyze_v3.py
python analyze_v4_robustness.py
python analyze_v7.py
python analyze_v7_r1.py
python analyze_v9.py
python analyze_v10.py
python analyze_v11.py
python make_figure_v10.py
python make_figure_v13.py
python make_figure_v14.py
python analyze_v14_sensitivity.py
```

Fixed seeds (20261209 for V10/V11; 20261206 for the earlier Monte Carlo) reproduce the bootstrap results. The two audit scripts (`audit_allcancer.py`, `audit_dome_claim.py`) document official-source checks.

## 4. Integrity

`MANIFEST.sha256` lists SHA-256 checksums for every file in this package. Verify with:

```bash
sha256sum -c MANIFEST.sha256
```

## 5. V14/V15 additions (included in this version)

- `make_figure_v14.py` redraws Figure 1 with corrected axis units and writes `results/v14_figure1_unit_audit.json`.
- `analyze_v14_sensitivity.py` adds a population-weighted WLS and two HDI-group pain-proportion bounding scenarios; outputs are `results/v14_weighted_regression.json` and `results/v14_pain_gradient.csv/json`.
- `manuscript/` contains the final V15 English, Chinese and blinded source files, with title, abstract attribution qualifier and revision-stage provenance statements corrected.
- These files are included in this Zenodo version and in the updated GitHub repository; they were absent from the original V11 deposit.

## 6. Licence and citation

Code and compiled outputs are released for verification of the associated manuscript. Source data remain subject to the original publishers' terms (IARC, INCB, WHO, DOME, ANZCA). Please cite the manuscript and, when using this package, Zenodo DOI `10.5281/zenodo.25051475`.
