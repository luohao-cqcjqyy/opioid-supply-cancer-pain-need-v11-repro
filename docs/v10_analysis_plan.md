# V10 predefined analysis plan (SUB-03)

Status: predefined definitions, **not prospectively registered**. No OSF or other registry record was created before analysis. In the manuscript the term "pre-specified" is replaced by "predefined" and this file is cited as the time-stamped record.

Record creation: 2026-12-09 (calendar date of the V10 revision). Earlier definition locks are verifiable from the archived analysis scripts below.

## Definition lock provenance

| File | Filesystem modification time (local) | SHA-256 |
|---|---|---|
| `analyze_v7.py` | 2026-12-06T23:16:54 | `5569fa8a49667c97465d5a9ee516c863753ffdaf615412eb3e6a2f195ddc236b` |
| `analyze_v9.py` | 2026-12-07T00:33:04 | `033b8cb5a188ea592f195123e7c1587a278746b472f0631560fa3fb876a59d5e` |
| `analyze_v10.py` | 2026-12-09 | `84d4d875b44f5bddb36ed387cb2dcd12baad44f6d1d74e0b4beebb30cd18d385` |

These are local file timestamps and hashes, not independent third-party time stamps. They demonstrate that the definitions were fixed in code before the corresponding results were produced, but they are not equivalent to prospective registration.

## Definitions fixed before estimation

1. Sample: 175 countries with GLOBOCAN 2024 data, an HDI value and an INCB 2024 match.
2. Need (primary): GLOBOCAN 2024 all-cancer (code 39), sex 0, one-year prevalence × 30.6% moderate-to-severe pain proportion. Verified to equal the sum of site-specific rows excluding aggregate codes 39/40 (difference exactly zero in all 175 countries and in every HDI group). Unit renamed to "modelled cancer-pain patient-years" (DAT-03).
3. Need (co-primary): 0.8 × cancer deaths (code 39, sex 0) (DAT-03).
4. Supply: INCB 2024 S-DDD ×(mg per S-DDD/100 mg)× DOME factor for six substances; 1 OME-SDDD = 100 mg oral morphine equivalent.
5. Reporting status: "apparent reporting status" inferred only from presence/absence/values of `STAT` rows in the INCB 2025 companion table; `EST` rows are excluded from status inference (DAT-05).
6. Missing rows: bounded by zero (observed) and same-region median per-patient-year among positive reporters (imputed, not observed) (DAT-06).
7. Primary association model among positive reporters: `log(reported supply per patient-year) ~ log(HDI) + region fixed effects`, with region-clustered CR1 and CR2 standard errors, pairs-cluster CI, and wild cluster bootstrap (DAT/STA-01).
8. Two-part model: logit of positive reporting status with the same log-HDI term; average marginal effect defined as the mean over all 175 countries of the probability change for a 0.1 increase in log HDI (DAT-02).
9. Inference additions in V10: leave-one-region-out and leave-one-country-out refits; 9999-draw wild cluster bootstrap (STA-01).
