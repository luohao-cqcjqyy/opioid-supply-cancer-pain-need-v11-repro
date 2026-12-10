# V9 provenance record

Analysis date: 2026-12-07. All source files were downloaded from official/public repositories in earlier project stages; SHA-256 checksums below verify the exact files used for V9 recomputation.

| File | Bytes | SHA-256 |
|---|---:|---|
| `gbd_globocan/data/globocan2024_rate.json` | 22858015 | `3cd42b849c1d58a5864e7e3eecfdffb7f6a6be3c3efeade1afab835f84ac12ae` |
| `gbd_globocan/data/globocan2024_populations.json` | 125031 | `db3fdbb7d60e17b8d14dfc008a9aed4737c2bb52e4b86e9df3e40d08114daab7` |
| `gbd_globocan/data/incb/Consumption_in_S-DDD_2015-2024.xlsx` | 580788 | `20bac9abc03f797b35406796143ae8e55877b4f836ffd1754825454e52b63b65` |
| `gbd_globocan/data/incb/Data_tables_2025_rev.xlsb.xlsx` | 8249910 | `4e6dbc558d9628266957a1d85a1085087322ea6f211981ae3a332872e1d6267b` |
| `gbd_globocan/data/dome/ome_factors.json` | 795 | `8b5fd59cb7f2b46c5c6340cae8d95d505636c03cec084d04971241279b4cbd9c` |
| `gbd_globocan/results/v3_table0_country_master.csv` | 41639 | `4c11465230b33c5670630b7e38df9e2b404a476a66793c8e869cd7f8e5cae4e2` |
| `gbd_globocan/results/incb_2024_substances.csv` | 72315 | `16a8076d7daab327c86e9695ac8b0b73e807f591ecc96b591e44ad6dd122a92d` |
| `gbd_globocan/analyze_v9.py` | 21750 | `033b8cb5a188ea592f195123e7c1587a278746b472f0631560fa3fb876a59d5e` |
| `gbd_globocan/make_figure_v9.py` | 4570 | `de7104b436c8aaad5b7a468f2567c7d37b4a7320e02f5211dd2eb95b399ee7e8` |

## Key recomputation rules

- Death denominator: GLOBOCAN 2024 `type=1`, `sex=0`, aggregate cancer codes 39/40 excluded, ISO3 country rows only; `need_death80 = 0.8 × deaths`.
- Zero status: INCB 2025 companion workbook `Year=2024`, `Type=STAT`; 23 countries with no rows, 14 with submitted zero values for all 12 substances; zero positive non-DOME values among the 14.
- Imputation bound: 23 non-submitting countries assigned the median per-case reported OME-SDDD among positive reporters in the same GLOBOCAN region.
- Regression: positive reporters only, `log(OME-SDDD per case) ~ log(HDI) + C(region)`, region-clustered inference, 5000-draw wild cluster bootstrap, 2000-draw pairs cluster bootstrap.
- OME unit: 1 OME-SDDD = 100 mg oral morphine equivalent; tonnes = OME-SDDD/year ÷ 10⁷.

## Official source URLs

- GLOBOCAN 2024 API: https://canapi.iarc.who.int/api/globocan/v3/2024/
- INCB 2025 technical report: https://www.incb.org/incb/en/narcotic-drugs/Technical_Reports/2025/narcotic-drugs-technical-report-2025.html
- UNDP HDR 2023/24: https://www.undp.org/publications/human-development-report-202324
- DOME data mirror: https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.57687/FK2/NKSJTS

No author-specific declarations, public code DOI, DOME%SHSNEED country file, ATLANTES 2025 country file, or official cross-national 2024 tramadol quantity was obtained; none is asserted in the manuscript.
