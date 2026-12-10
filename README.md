# Reproducibility package — V11 manuscript

**Manuscript:** Zero-reported opioid consumption and unequal reported opioid consumption
relative to modelled cancer pain need across 175 countries: a cross-sectional ecological analysis

This package contains the *minimum necessary* inputs, code and outputs required for a reviewer
to reproduce every number reported in the V11 manuscript. All source data are publicly available
official statistics; no unpublished or patient-level data are included.

## 1. Contents

| Path | What it is |
|---|---|
| `*.py` (root) | Analysis scripts in execution order (v3 -> v7 -> v9 -> v10 -> v11) plus figure and audit scripts. Scripts resolve `data/` and `results/` relative to their own location, so they must stay at the package root. |
| `data/` | Official source extracts at their original subpaths (`dome/`, `incb/`, `who/`, etc.) so the scripts run unchanged; three PDF reference documents are in `data/raw/` |
| `results/` | All intermediate and final tables/figures; these are both the outputs of the scripts and the inputs to later scripts |
| `docs/` | Provenance records, analysis plan, and point-by-point reviewer responses |
| `manuscript/` | Markdown source of the English and Chinese manuscripts |

## 2. Software environment

- Python 3.13 (tested); packages: `numpy`, `pandas`, `scipy`, `statsmodels`, `patsy`, `openpyxl`, `matplotlib`
- No proprietary software, no login, no API key required: all raw extracts are already included.

## 3. Exact reproduction

Run from this package root (scripts use paths relative to their own location and write into `results/`):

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
```

The two audit scripts (`audit_allcancer.py`, `audit_dome_claim.py`) verify the all-cancer
denominator and the DOME unit-conversion claim respectively.

**Random seeds:** V10/V11 use `SEED = 20261209` with a fixed RNG per model fit; the earlier
Monte Carlo analysis uses `20261206`. Re-running with these seeds reproduces all bootstrap
p-values and uncertainty intervals exactly.

## 4. Source data provenance

| Source | File(s) | URL |
|---|---|---|
| IARC GLOBOCAN 2024 | `globocan2024_rate.json`, `globocan2024_populations.json` | https://gco.iarc.who.int/ |
| INCB 2024 consumption / 2025 statistical tables | `INCB_Data_tables_2025_rev.xlsb.xlsx`, `INCB_Consumption_in_S-DDD_2015-2024.xlsx` | https://incb.org/ |
| WHO GHO UHC index & medical doctors | `who_uhc_index.json`, `who_medical_doctors_per_10000.json` | https://ghoapi.azureedge.net/api/ |
| DOME conversion factors | `ome_factors.json`, `DOME_FFISP_conversion_factors.pdf` | doi:10.1016/S2214-109X(19)30125-1 |
| ANZCA 2025 dose-equivalence | `ANZCA_2025_opioid_dose_equivalence_appendix.pdf` | https://www.anzca.edu.au/ |
| Pain prevalence meta-analysis | `Snijders_2023_pain_prevalence_meta_analysis.pdf` | doi:10.3390/cancers15055916 |

Access date for all official downloads: 2026-12-06 to 2026-12-10. Detailed provenance is in `docs/`.

## 5. Key reported numbers (for spot-checking)

- 175 countries; 138 with positive reported consumption; 37 apparent zero reporters
- Main need denominator: 4.43 million model-based cancer pain patient-years
- Total reported supply: 2,398,540,152 OME-SDDD/year = 239.85 tonnes
- Very High HDI share of supply: 91.30%; Low HDI share ratio: 0.0245
- Within-region log(HDI) coefficient: beta = 4.51, wild-cluster bootstrap p = 0.019
- With WHO UHC service coverage index: beta = 1.65, p = 0.363

## 6. Integrity

`MANIFEST.sha256` lists SHA-256 checksums for every file. Verify with:

```bash
sha256sum -c MANIFEST.sha256
```

## 7. Licence and citation

Code and compiled outputs are released for verification of the associated manuscript.
Source data remain subject to the original publishers' terms (IARC, INCB, WHO, DOME, ANZCA).
Please cite the manuscript and, when using this package, the Zenodo DOI.
