# Unequal reported opioid consumption relative to modelled cancer pain need, and a distinction between absent and zero statistical returns, across 175 countries: a cross-sectional ecological analysis


Hao Luo¹, Guangde Jiang¹, Wen He¹, Xinyan Lian¹, Juan He¹, Junyi Kuang¹, Yun Wang¹, Jie Wang¹, Ranxi Shu²

¹ The ChenJiaqiao Hospital of ShaPingba District of Chongqing (The Affiliated Hospital of Chongqing Medical and Pharmaceutical College)

² Shapingba Hospital affiliated to Chongqing University (Shapingba District People's Hospital of Chongqing)

Corresponding author: Ranxi Shu²; email: shuranxi@126.com

## Abstract

**Background** Cancer pain is common, yet opioid consumption is concentrated in richer countries; official reporting may also be absent.

**Methods** We linked GLOBOCAN 2024 all-cancer prevalence and mortality to International Narcotics Control Board (INCB) 2024 consumption in 175 countries. Consumption of six opioids was converted with published DOME factors into oral-morphine-equivalent S-DDD (OME-SDDD; 1 unit = 100 mg oral morphine). Need was modelled as cancer-pain patient-years; a death-based measure was co-primary. We compared reported consumption shares with need shares by Human Development Index (HDI) group, bounded missing returns from zero to the regional median, and used region-clustered inference with 9999-draw wild bootstrap. Sensitivity analyses added WHO health-system indicators, alternative published conversion guidelines and guideline-anchored factor uncertainty.

**Results** Very High HDI countries held 91.3% of reported consumption and 51.0% of need (share ratio 1.79); Low HDI countries held 0.07% and 2.9% (0.025; co-primary death-based denominator 0.013). Of 37 apparent zero reporters, 23 had no 2024 statistical return and 14 submitted zero; 22 had positive official consumption in 2015–2023. Within regions, log HDI was associated with consumption per patient-year among 138 reporters (β=4.51; wild p=0.019), but the association attenuated after adjustment for the WHO UHC service coverage index (β=1.65; wild p=0.363). Allocation inequality was unchanged under alternative conversion guidelines.

**Conclusions** Conditional on a common cancer-attribution fraction across HDI groups, reported opioid consumption was allocated unequally by development level; a group-specific fraction would rescale the ratios and is not identifiable from these data. The HDI gradient attenuated when a health-system coverage index was added as a covariate (not a mediation test), whereas the allocation inequality was unchanged. The distinction between absent and zero statistical returns is the clearest data-governance implication.

**Keywords** cancer pain; opioids; GLOBOCAN; INCB; DOME; health equity; ecological study

---

## 1 Introduction

Cancer pain is common and treatable, but opioid analgesics are unevenly distributed. Cancer-related serious health-related suffering was estimated at about 16.6 million people in 2021 [1,2].

Country-level comparisons of opioid need with consumption are long established. Seya et al. compared need and consumption in 188 countries; Duthey and Scholten updated the adequacy framework; Scholten et al. proposed the Adequacy of Opioid Consumption index; and DOME converted reported quantities into oral morphine equivalents for comparison with serious health-related suffering [3-6,23]. Gilson et al. showed that government and health-system variables explain availability beyond human development [24]. Clark et al. estimated morphine need for advanced cancer pain from 80% of cancer deaths and compared it with INCB requirements and consumption [7]. Ju et al. and Hadjiat et al. documented development-, mortality- and region-related patterns in consumption [8,9]. Conversion choices also matter: Nielsen et al. and Svendsen et al. showed that oral-morphine-equivalent tables and the measurement unit change comparisons [25,26]. Richards et al. analysed 214 countries and territories with 2015–2017 INCB quantities expressed as mg/person and found that 90% of the world's population consumed 11% of controlled opioids [30]; that measure was not linked to cancer-pain need and did not separate absent from zero statistical returns.

INCB tables record consumption, not whether a medicine was available to patients or whether it was used for cancer pain. We therefore use three distinct terms: **consumption** is the quantity recorded in INCB returns; **reported supply** is our DOME-converted measure of that recorded consumption; **availability** and **accessibility** (whether a drug is present and whether patients can obtain it) are not measured here. Cancer attribution cannot be estimated from these data and is not claimed.

Our three additions are the all-cancer need denominator, the auditable distinction between absent and zero statistical returns, and inference that propagates 19 regional clusters. A targeted novelty check was run in PubMed via E-utilities on 9 December 2026.

Four queries were used: ("opioid"[Title/Abstract]) AND ("INCB"[Title/Abstract]) AND ("zero"[Title/Abstract]) yielded one hit, a 2016 general drug-policy commentary that was excluded; ("opioid consumption"[Title/Abstract]) AND ("reporting status"[Title/Abstract]) AND ("cancer"[Title/Abstract]) yielded zero hits; ("opioid"[Title/Abstract]) AND ("GLOBOCAN"[Title/Abstract]) AND ("HDI"[Title/Abstract]) yielded zero hits; and a combined cancer-pain/GLOBOCAN/INCB/reporting query yielded zero hits. This focused check did not identify a study combining these elements; it was not a systematic review and cannot establish priority. We therefore describe these as additions to the literature rather than a first demonstration.

The analysis is cross-sectional and ecological. It describes the distribution of reported consumption recorded in INCB returns relative to modelled need; it does not measure treatment adequacy, individual access, cancer-specific use or causal effects.

---

## 2 Methods

Definitions were fixed before estimation and are documented in a time-stamped plan (`v10_analysis_plan.md`, SHA-256 `0beabb18264395175bee6347186c56ebf4de2421e1a8538dcd7a4b3a13dc59c8`). The term "predefined" is used rather than "pre-specified" because no prospective registry record was created; the plan and archived scripts (`analyze_v7.py`, SHA-256 `5569fa8a49667c97465d5a9ee516c863753ffdaf615412eb3e6a2f195ddc236b`; `analyze_v9.py`, SHA-256 `033b8cb5a188ea592f195123e7c1587a278746b472f0631560fa3fb876a59d5e`) provide local file timestamps and hashes, which are not independent third-party time stamps. Reporting follows STROBE and GATHER principles; checklists are in the reproducibility archive. Analyses introduced after the predefined plan—the population-weighted WLS, the pain-proportion bounding gradients and the Figure 1 axis-unit correction—were added during peer review and are identified below as revision-stage sensitivity analyses.

### 2.1 Study design and sample

This was a cross-sectional ecological analysis of aggregated public country data; no individual-level data were used. GLOBOCAN 2024 prevalence and mortality records came from the official IARC API v3 (`https://canapi.iarc.who.int/api/globocan/v3/2024/`). The primary denominator used the all-cancer record (code 39, both sexes); site-specific records excluding aggregate codes 39 and 40 were summed only as a cross-check. Country estimates were matched to INCB 2024 consumption and to HDI values in the GLOBOCAN country list, which reproduce UNDP Human Development Report 2023/24 values (HDI reference year 2022) [27].

Of 186 GLOBOCAN countries, 11 were excluded: 10 without an HDI value (French Guyana, French Polynesia, Guadeloupe, Guam, the Democratic People's Republic of Korea, Martinique, Curaçao, New Caledonia, Puerto Rico and Réunion) and Gaza Strip and West Bank without an INCB match. Thus 175 countries were analysed: 138 with positive DOME-basket consumption and 37 apparent zero reporters.

### 2.2 Need definitions

Primary need was GLOBOCAN 2024 all-cancer (code 39) one-year prevalence × 30.6%, the pooled moderate-to-severe pain proportion from Snijders et al. (95% CI 26.9% to 34.4%) [10]. The unit is **modelled cancer-pain patient-years**: the number of person-years lived with moderate-to-severe cancer pain in the one-year prevalence window, not a count of distinct individuals followed over time. The corresponding any-pain proportion was 44.5% (95% CI 41.1% to 47.9%).

The co-primary need measure followed Clark et al.: 0.8 × cancer deaths (all-cancer code 39, both sexes), also expressed as patient-years [7]. Other constructions were pain proportions of 20%, 40%, 50% and 60%, three- and five-year prevalence with 44.5%, broad cancer-group any-pain weights [11], and an illustrative dose–days quantity of cases × 60 mg/day × 90 days with low (30 mg × 30 days) and high (120 mg × 180 days) scenarios. The latter is a quantity comparison, not a clinical prescription estimate.

Monte Carlo simulation used 5000 draws (seed 20261206): pain proportion from a truncated normal distribution, prevalence from country-specific lognormal distributions based on summed site uncertainty intervals, and dose and duration from uniform ranges. In the updated analysis, conversion factors were drawn from substance-specific lognormal distributions whose dispersion was anchored to the observed range across DOME, ANZCA and University of Hong Kong oral factors (morphine and hydromorphone 1.0; oxycodone 1.33–1.50; codeine 0.13–0.417; the observed range treated as an approximate 95% interval), retaining the former ±10% assumption only for pethidine and fentanyl, for which no route-matched alternative factor was available [13,29].

### 2.3 Supply definitions

The INCB 2024 table reports consumption in S-DDD per million inhabitants per day for 12 controlled opioid analgesics, with population and the milligram amount defining each S-DDD [12]. Raw S-DDD values are not additive across substances. The predefined metric used the six substances with published DOME factors: pethidine, codeine, morphine, oxycodone, hydromorphone and fentanyl [6].

For substance s:

`OME-SDDDpmpd_s = S-DDDpmpd_s × (mg per S-DDD_s / 100 mg morphine S-DDD) × DOME factor_s`.

The factors were pethidine 0.25, codeine 0.417, morphine 1, oxycodone 1.33, hydromorphone 5 and fentanyl 83.33. One OME-SDDD is defined as 100 mg oral morphine equivalent. Annual reported consumption was OME-SDDDpmpd × population in millions × 365; tonnes were OME-SDDD/year ÷ 10⁷. Albania's 24.7259 morphine S-DDDpmpd gives 24.7259 × (100/100) × 1.0 = 24.7259 OME-SDDDpmpd; the global total was 2,398,540,152 OME-SDDD/year (239.9 tonnes).

A dimensional audit was recorded. DOME Table 1 defines factors as oral morphine-equivalent milligrams per milligram of substance and applies them to substance mass. The mass term in our formula is therefore required; removing it would multiply fentanyl by 83.33 and divide codeine by 0.417. The product factor × mg per S-DDD / 100 was 1.0000 (pethidine), 1.0008 (codeine), 1.0000 (morphine), 0.9975 (oxycodone), 1.0000 (hydromorphone) and 0.5000 (fentanyl), reflecting the equianalgesic calibration of S-DDD. Direct application of DOME Equation 1 to quantities gave 261.5 tonnes; 21.6 tonnes arose from six INCB rows whose quantity and S-DDD fields differed more than 1000-fold (for example Bahrain codeine 133.145 kg versus 0.007 kg implied by S-DDD). Excluding them gave 239.874 tonnes, within 0.008% of our value. Codeine and pethidine together contributed 13.9% of reported consumption in Low and Medium HDI countries.

DOME originally applied conversion factors to clinically appropriate opioids procured; here the factors are applied to recorded INCB consumption without an indication filter. In Low and Medium HDI countries, morphine contributed 56.0% and fentanyl 26.7% of consumption. Seven product baskets were analysed: B0 (all six), B1 (morphine, oxycodone, hydromorphone, fentanyl), B2 (B0 without fentanyl), B3 (without pethidine), B4 (without codeine), B5 (without oxycodone) and B6 (morphine, oxycodone, hydromorphone). Methadone is absent from the 12-substance analgesic consumption table used for the primary metric, but it is present in the INCB companion table: 67,740.8 kg under STAT rows for 2024 (108 rows; 68,616.95 kg under EST rows). It was not added to the primary basket because no route-matched DOME factor is published and the official guidelines either exclude it or give oral factors on a different basis. An illustrative non-data-derived tramadol scenario setting Low/Medium HDI tramadol at 0–100% of DOME-6 consumption reduced the Very High HDI share from 91.3% to 90.7% and raised the Low HDI ratio from 0.025 to 0.049 without reversing the ordering; tramadol appears in no INCB workbook sheet, so only its direction, not its magnitude, is bounded.

### 2.4 Apparent reporting status

Apparent reporting status was inferred from the INCB 2025 companion table [14]. `STAT` rows are country-submitted statistics for a given year and substance; `EST` rows are INCB estimates of requirements and do not show that a country reported. Apparent status is a classification from STAT rows, not a legal determination of submission. Countries with no 2024 STAT row were classed as "no statistical return"; countries with STAT rows but zero consumption for all INCB substances as "STAT zero". All 14 in the latter class also had zero values for the six non-DOME substances.

Three checks support this classification. First, 22 of the 37 apparent zero countries had positive STAT consumption in at least one year from 2015 to 2023. Second, Viet Nam had six 2024 STAT rows with zero consumption but positive imports (codeine 6025.201 kg, morphine 106.536 kg, fentanyl 0.732782 kg, pethidine 34.545 kg), whereas Pakistan had no 2024 STAT row and eight EST rows, with small positive STAT consumption in 2020–2023. Third, misclassification sensitivity used a zero-to-regional-median interval: each country without a STAT row was assigned between zero and the median consumption per patient-year among positive reporters in the same GLOBOCAN region. The upper endpoint is an assumption, not observed consumption.

### 2.5 Statistical analysis

For HDI group g, the reported consumption share ratio was

`RSR_g = (group reported consumption / global reported consumption) / (group need / global need)`.

RSR = 1 means a group's consumption share equals its need share, equivalent to global-average consumption per patient-year; it is not a treatment target. With a common pain proportion that parameter cancels from need shares, which is why the ratios were unchanged across the 20–60% scenarios. Under attribution fraction f, the effective ratio would be f × RSR; because f is unidentifiable, no single attribution was assumed for the primary comparison. This comparison treats both f and the pooled 30.6% pain proportion as common across HDI groups. If either differed systematically by group, the group-specific ratio would be rescaled by f_g/f or p_g/p; neither quantity is identifiable here, so the reported ratios are conditional on that homogeneity assumption. To bound the pain-proportion part of this assumption with published values, the 95% CI endpoints from Snijders et al. (26.9% and 34.4%) were assigned to the four HDI groups in two opposite monotonic gradients; these scenarios are not empirical HDI-specific prevalence estimates. The global illustrative quantity ratio (consumption divided by 60 mg × 90 days × patient-years) was 10.0; RSR × 10 therefore expresses consumption as a percentage of that baseline need quantity (for example 0.025 corresponds to 24.5%, not 2.5% of need met).

The predefined model among positive reporters was

`log(reported OME-SDDD per patient-year) = β0 + β1 log(HDI) + region fixed effects + ε`,

with CR1 and CR2 cluster-robust standard errors by GLOBOCAN region, a pairs cluster bootstrap percentile interval (2500 resamples), and a wild cluster bootstrap with Rademacher weights and 9999 draws. The analysis used one unweighted observation per country because the country is the inferential unit; population weighting was reserved for a sensitivity, since China and India alone carry about 37% of the summed population weight. A population-weighted WLS with the same region fixed effects is reported in section 3.4. The wild procedure used a null-imposed, re-centred distribution; its 95% null reference range is reported alongside the pairs-cluster percentile interval rather than being labelled a confidence interval for β. Secondary models added log pain prevalence and log population, an offset-equivalent specification, and an unconstrained log-consumption model. Cook's distance and DFBETA identified influential observations; models excluding Chad and the five largest |DFBETA| observations and a no-fixed-effects comparator were reported. Leave-one-region-out (19 refits) and leave-one-country-out (138 refits) assessed cluster sensitivity. Because region effects absorb between-region differences, β1 is a within-region association among reporters.

The two-part model combined a logit model of positive reporting status with the positive-part model. Its log-HDI coefficient is reported with its SE and p value. The average marginal effect (AME) is the mean over all 175 countries of the change in predicted probability for a 0.1 increase in log HDI (a 10.5% higher HDI), computed as mean_i[logit^-1(eta_i + beta x 0.1) - logit^-1(eta_i)] with other covariates at observed values; a raw-scale AME for a 0.1 higher HDI is also given. The coefficient is on the log-odds scale and is not itself a probability change. Predicted probabilities are mean predictions across all 175 countries with HDI fixed at 0.4, 0.6 or 0.8 and other covariates at observed values. These three quantities are related but distinct: the coefficient is in log-odds, the AME is an average probability difference, and the predictions are sample-average probabilities.

Health-system sensitivity used two indicators from the WHO Global Health Observatory OData API: the UHC service coverage index (SDG 3.8.1; `UHC_INDEX_REPORTED`) and medical doctors per 10 000 population (`HWF_0001`). For each ISO3 code we selected the latest numeric value in 2000–2024, so no post-exposure year entered the analysis; both indicators covered all 138 reporters, with a median data year of 2023 [28]. They were added to the primary region-fixed-effects model one at a time and jointly. Because they are strongly correlated with log HDI (r=0.92 and 0.89), the coefficients are conditional associations and are reported as such.

A multi-guideline conversion sensitivity replaced the oral factors for morphine, oxycodone, hydromorphone and codeine with the published values in ANZCA PM01 Appendix 2 (June 2021) and the University of Hong Kong pain centre conversion table [13,29]. Pethidine and fentanyl kept their DOME factors because those tables provide only parenteral or transdermal factors, which are not on the same basis as the mg-per-S-DDD conversion; the HKU table does not list hydromorphone, so its DOME value was held fixed in that scenario.

Spearman and partial rank correlations used 5000 bootstrap resamples; HDI shares used 2500 country resamples. A 2021 cancer-related serious health-related suffering check came from the IAHPC repository mirror [15]. GDP per capita was exploratory. ATLANTES 2025 country indicators were not publicly retrievable at the analysis date and were not modelled.

---

## 3 Results

Results are organised around the matched sample, denominator checks, HDI allocation, regression checks and Figure 1.

### 3.1 Sample and apparent reporting status

Among 175 countries, 138 had positive DOME-basket consumption and 37 had apparent zero reports, representing 149,411 modelled cancer-pain patient-years (3.37% of sample need). Of these, 23 had no 2024 STAT return (60,118 patient-years) and 14 had STAT returns with zero consumption (89,293); none of the 14 had positive non-DOME values. Low HDI countries accounted for 17 of the 37 apparent zeros (10 no-return, 7 STAT-zero). In 22 of the 37, STAT consumption had been positive in at least one year during 2015–2023.

**Table 1. Matched sample and apparent reporting status**

| Category | Countries | Modelled patient-years | Share of sample need | Prior positive STAT, 2015–2023 |
|---|---:|---:|---:|---:|
| Complete matched sample | 175 | 4,433,300 | 100.0% | Not applicable |
| Positive DOME-basket consumption | 138 | 4,283,889 | 96.6% | Not applicable |
| Apparent zero reports | 37 | 149,411 | 3.37% | 22 of 37 |
| No 2024 STAT return | 23 | 60,118 | 1.36% | 11 of 23 |
| STAT return, zero consumption | 14 | 89,293 | 2.01% | 11 of 14 |

Totals are rounded; shares use unrounded values.

**Table 2. Row-level evidence for the two example countries**

| Country | 2024 STAT rows | 2024 STAT consumption | Other 2024 entries | Earlier STAT evidence |
|---|---:|---|---|---|
| Viet Nam | 6 substances | Zero for all six | Positive 2024 imports (codeine 6025.201 kg, morphine 106.536 kg, fentanyl 0.732782 kg, pethidine 34.545 kg); 44 EST rows | Positive STAT consumption in 2020–2022 (morphine 65.212, 100.986 and 22.065 kg) |
| Pakistan | None | Not reported | Eight 2024 EST rows | Positive STAT consumption in 2020–2022 (morphine 0.374 and 0.002 kg, pethidine 3.498 kg, fentanyl 0.008–0.019 kg) |

EST rows are INCB estimates and are not country reports; the two countries illustrate different apparent statuses. Values are taken directly from the INCB companion workbook.

### 3.2 Need, supply and denominator checks

Primary need was 4,433,300 modelled cancer-pain patient-years (Monte Carlo 95% UI 3,857,726 to 5,035,726 under guideline-anchored factor dispersion; the former ±10% assumption gave 3,892,776 to 4,983,162). The all-cancer row (code 39, both sexes) summed to 14,487,907 one-year prevalence patient-years, exactly equal to the sum of site-specific rows in all 175 countries and within every HDI group; the primary denominator therefore required no site-sum correction. The 20–60% pain-proportion scenarios produced 2,897,581 to 8,692,744 patient-years and left the share ratios unchanged.

The co-primary death-based denominator was 0.8 × 9,689,003 cancer deaths = 7,751,202 patient-years. Its need shares were 5.57% (Low), 14.53% (Medium), 42.45% (High) and 37.45% (Very High); corresponding share ratios were 0.013, 0.041, 0.189 and 2.438. Rank correlations with the primary denominator were 0.98 for need shares and 0.99 for consumption per patient-year.

DOME-compatible consumption was 2,398,540,152 OME-SDDD/year. The illustrative 60 mg × 90 day need quantity was 239,398,175 OME-SDDD/year, giving a global quantity ratio of 10.0 (low and high scenarios 60.1 and 2.5). This ratio compares aggregate quantities: the numerator includes consumption for all indications, and the denominator is a modelled pain quantity. The 12-substance raw S-DDD sum was 5,427,896,691 S-DDD/year (2.26 times the DOME total in nominal units), reported only descriptively because S-DDD is not additive across substances.

**Table 3. Total reported opioid consumption under alternative DOME product baskets**

| Basket | Included substances | Annual OME-SDDD | Very High share | Very High RSR | Low RSR | Rank ρ vs B0 |
|---|---|---:|---:|---:|---:|---:|
| B0 primary | Six DOME substances | 2,398,540,152 | 91.30% | 1.789 | 0.0245 | 1.00 |
| B1 cancer-related proxy | Morphine, oxycodone, hydromorphone, fentanyl | 2,353,109,053 | 92.59% | 1.814 | 0.0211 | 0.99 |
| B2 exclude fentanyl | Five substances | 1,472,592,574 | 90.48% | 1.773 | 0.0253 | 0.93 |
| B3 exclude pethidine | Five substances | 2,391,812,587 | 91.43% | 1.792 | 0.0228 | 1.00 |
| B4 exclude codeine | Five substances | 2,359,836,618 | 92.45% | 1.811 | 0.0229 | 0.99 |
| B5 exclude oxycodone | Five substances | 1,495,910,993 | 90.37% | 1.771 | 0.0393 | 0.99 |
| B6 three-substance core | Morphine, oxycodone, hydromorphone | 1,427,161,475 | 92.57% | 1.814 | 0.0197 | 0.92 |

In B0, Very High HDI consumption was 39.2% fentanyl, 38.3% oxycodone, 13.3% morphine, 8.7% hydromorphone, 0.38% codeine and 0.14% pethidine. Excluding individual substances kept the ordering (Very High RSR 1.77–1.81; Low RSR 0.020–0.025).

### 3.3 HDI allocation, bounds and attribution

**Table 4. Need share, reported consumption share and share ratio by HDI group**

| HDI group | Countries | Primary need share | Co-primary death need share | Consumption share (zero–median bound) | RSR primary (95% CI; bound) | RSR co-primary | RSR × 10 (% of baseline need quantity) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Low | 33 | 2.9% | 5.57% | 0.07% (0.07–0.26%) | 0.025 (0.007–0.067; 0.089) | 0.013 | 24.5% |
| Medium | 38 | 9.6% | 14.53% | 0.60% (0.60–0.62%) | 0.062 (0.036–0.186; 0.065) | 0.041 | 62.2% |
| High | 42 | 36.5% | 42.45% | 8.03% (8.03–8.22%) | 0.220 (0.092–0.585; 0.225) | 0.189 | 220% |
| Very High | 62 | 51.0% | 37.45% | 91.30% (90.90–91.30%) | 1.789 (1.226–3.031; 1.781) | 2.438 | 1789% |

In two revision-stage bounding pain-gradient scenarios (added during peer review, not in the predefined plan), the Low HDI RSR was 0.020–0.030 and the Very High HDI RSR 1.71–1.90, compared with 0.025 and 1.789 under the common 30.6% assumption; the ordering and the unequal-allocation conclusion were unchanged. Bootstrap intervals used 2500 country resamples. Bounds assign missing STAT returns between zero and the same-region median consumption per patient-year among reporters; they are scenario endpoints, not observed values. RSR × 10 rescales the share ratio to the illustrative need quantity: 0.025 is 24.5% of that baseline quantity, not 2.5% treatment coverage (interpreted once in section 4.4).

Apparent zero reporters had lower median HDI (0.568 versus 0.773) and smaller median need (1152 versus 4279 patient-years) than positive reporters; 17 of 37 were Low HDI versus 16 of 138 positive reporters. Assigning the 22 countries with earlier positive STAT consumption their regional median gave a Very High HDI share of 90.97% and Low HDI RSR of 0.078; assigning all 37 missing returns the regional median gave 90.90% and 0.089. The ordering was unchanged in both scenarios.

No feasible attribution fraction brings the Low, Medium or High HDI ratios to share equality: f would need to be 40.8, 16.1 and 4.5 respectively. Under f = 1, all reported consumption being attributed to cancer, the ratios were still 0.025, 0.062, 0.220 and 1.789 across the four groups, so the allocation was unequal under the most generous attribution assumption.

### 3.4 Regression, cluster checks and two-part model

Among 138 positive reporters, the predefined region-fixed-effects model gave β = 4.51 for log HDI (CR1 SE 1.24; CR2 SE 1.37; cluster p < 0.001; 9999-draw wild p = 0.019; pairs-cluster percentile 95% CI 1.70 to 7.29; wild null-distribution 95% reference range −3.94 to 3.88; R² = 0.606). The model used one observation per country and was not population weighted; both intervals indicate limited precision with 19 clusters and should not be read as interchangeable. Excluding Chad gave β = 5.44, excluding the five largest |DFBETA| observations gave 5.27, and the no-fixed-effects comparator gave 5.68. Leave-one-region-out refits spanned β = 4.04 to 5.45 (minimum when Western Africa was excluded); leave-one-country-out refits spanned 4.21 to 5.44. In a revision-stage population-weighted WLS added during peer review, the same region fixed-effects model gave β = 5.64 (CR1 cluster SE 1.40; p < 0.001; 95% CI 2.89 to 8.39), so the within-region gradient did not depend on equal country weights.

Region composition: 19 regions among reporters, with 2 to 16 countries per region; Australia/New Zealand, Melanesia and Northern America had two each, and no region was a singleton. Polynesia was the only singleton region in the full sample and had no positive reporter. Four regions had within-region HDI SD below 0.03 and the median SD was 0.071. Log pain prevalence was not independently associated (β = 0.11; p = 0.79). The unconstrained model gave log HDI 5.03 and log need 0.78 with variance inflation factors of 12.23 and 11.27; exploratory GDP per capita added little (ΔR² = 0.013; p = 0.21).

**Table 5. Models among positive reporters**

| Model | Key term | Estimate | Inference | Interpretation |
|---|---|---:|---|---|
| Primary region-FE log-log | log HDI | 4.51 | CR2 SE 1.37; wild p = 0.019 | Unweighted, within-region association |
| Primary region-FE log-log | log pain prevalence | 0.11 | Cluster p = 0.79 | Mechanical need term |
| Offset-equivalent | log HDI | 4.51 | Cluster p below 0.001 | Algebraically identical to primary |
| Exclude Chad | log HDI | 5.44 | Cluster p below 0.001 | Influential point removed |
| Exclude five largest DFBETA | log HDI | 5.27 | Cluster p below 0.001 | Influential points removed |
| No region fixed effects | log HDI | 5.68 | Cluster p below 0.001 | Between- and within-region comparator |
| Unconstrained | log HDI; log need | 5.03; 0.78 | p = 0.006; p = 0.026 | Exploratory; collinear |
| Two-part reporting model | log HDI (logit) | 5.43 | p = 0.009 | Reporting-status part only |
| Plus WHO UHC coverage index | log HDI | 1.65 | CR2 SE 2.11; wild p = 0.363 | Attenuated on adding UHC; not a mediation test |
| Plus WHO doctors per 10 000 | log HDI | 4.62 | CR2 SE 1.64; wild p = 0.030 | Not materially changed |
| Plus both WHO indicators | log HDI | 1.78 | CR2 SE 2.18; wild p = 0.353 | Attenuated on adding UHC; not a mediation test |
| Population-weighted WLS | log HDI | 5.64 | CR1 cluster SE 1.40; p < 0.001; 95% CI 2.89–8.39 | Sensitivity; about 37% of population weight in China and India |

Both WHO indicators were available for all 138 reporters. Adding UHC service coverage reduced the log HDI coefficient by 63.5% and removed wild-bootstrap significance; its own coefficient was 0.048 per index point (p = 0.017). Adding doctor density left the HDI coefficient at 4.62 (wild p = 0.030) and density itself was not significant (p = 0.80). With both indicators the coefficient was 1.78 (wild p = 0.353). The indicators are highly correlated with log HDI (r = 0.92 and 0.89), so these fits quantify conditional association, not independent effects; the allocation inequality itself was unchanged by covariate adjustment because share ratios do not depend on the regression.

In the two-part model the log-HDI odds coefficient was 5.43 (p = 0.009). The average marginal effect (AME) was 0.052 on the probability scale: the mean, across all 175 countries, of the change in predicted probability when log HDI increases by 0.1 (a 10.5% higher HDI). This is reproduced as mean_i[logit^-1(eta_i + 5.43 x 0.1) - logit^-1(eta_i)] over the fitted linear predictors; it is not the marginal effect at any single HDI value (at HDI 0.8 the point effect is about 0.04, because the logit link is nonlinear and countries are distributed across the HDI range). The HDI distribution among the 175 countries was median 0.734 (IQR 0.592–0.848; range 0.380–0.967), and among the 138 reporters median 0.772 (IQR 0.663–0.879). On the raw HDI scale the AME was 0.079 per 0.1 higher HDI. Mean predicted probabilities of a positive report were 0.51, 0.77 and 0.91 at HDI 0.4, 0.6 and 0.8, obtained by setting log HDI to log(0.4), log(0.6) and log(0.8) with other covariates observed. These are sample-average predictions with other covariates at observed values, so they are consistent with the log-odds coefficient but are not obtained by applying that coefficient to a single reference country. The external SHS check gave ρ = 0.96 with modelled need (p < 0.001), as a ranking check only [15].

**Table 6. Published guideline factor sensitivity (oral comparable substances)**

| Guideline set | Annual OME-SDDD | Tonnes | Very High share | Low RSR | β log HDI | Wild p |
|---|---:|---:|---:|---:|---:|---:|
| DOME primary | 2,398,540,152 | 239.9 | 91.30% | 0.0245 | 4.51 | 0.019 |
| ANZCA | 2,487,276,119 | 248.7 | 92.12% | 0.0223 | 4.68 | 0.018 |
| University of Hong Kong | 2,489,132,404 | 248.9 | 92.07% | 0.0224 | 4.66 | 0.018 |

Using published oral factors from ANZCA and the University of Hong Kong raised the total from 239.9 to 248.7 and 248.9 tonnes, raised the Very High HDI share from 91.30% to 92.12% and 92.07%, and left Low HDI ratios at 0.0223–0.0224. The within-region coefficient was 4.68 and 4.66 with wild p 0.018, so neither the allocation inequality nor its direction changed. The guideline-anchored Monte Carlo interval for the supply-to-need quantity ratio was 2.99 to 31.89 (median 7.73), compared with 3.03 to 30.33 (median 7.84) under the former assumption.

### 3.5 Figure 1

Figure 1 shows modelled cancer-pain patient-years per 100 000 population against annual OME-SDDD per person among reporters (panel A), HDI against OME-SDDD per patient-year (panel B) and apparent reporting status by HDI group (panel C). During revision, panel A was recomputed as need_primary/(population_millions × 10) and ome_sdddpmpd × 365/10⁶, following the INCB definition of S-DDD per million inhabitants per day and the GLOBOCAN population; global means are about 58 patient-years per 100 000 and 0.31 OME-SDDD per person-year. Panel B retains the annual-consumption-per-patient-year metric; its observed maximum is 3,196 OME-SDDD (320 g oral morphine equivalent at 100 mg per OME-SDDD), and the power-of-ten ticks are axis labels rather than observed values. Apparent zero reporters are not assigned a supply value and do not appear in panels A or B. Panels A and B use log10-scaled y axes. LOWESS used a fraction-of-points span of 0.65 with 400 bootstrap draws for the 95% bands; curves are descriptive. Panel C labels each status class and uses hatching for grayscale readability.

**Figure 1.** Reported opioid consumption and apparent reporting status across 175 countries. A and B show the 138 positive reporters; C shows the 37 apparent zero reporters: 23 with no 2024 STAT return and 14 with STAT returns reporting zero consumption. Panel A uses population-standardised units; panel B is per modelled cancer-pain patient-year, not per person.

![Figure 1](C:/Users/63509/WorkBuddy/2026-11-29-20-37-57/gbd_globocan/results/figure1_v14_corrected_units.png)

---

## 4 Discussion

The interpretation below separates the observed allocation pattern from what the data can support about attribution and policy.

### 4.1 Principal findings

Very High HDI countries held 91.3% of reported opioid consumption (90.90–91.30% across the missing-return bounds) and 51.0% of modelled need, while Low HDI countries held 0.07% (up to 0.26%) and 2.9%. The co-primary death-based denominator gave a Very High HDI ratio of 2.44 and a Low HDI ratio of 0.013. Within regions and among reporters, log HDI was associated with consumption per patient-year (β = 4.51; wild p = 0.019), with all leave-one-out refits positive. This gradient was conditional on model specification: adding WHO UHC service coverage as a covariate reduced β to 1.65 (wild p = 0.363), whereas doctor density left it at 4.62 (wild p = 0.030). These are conditional associations among highly collinear covariates and are not evidence of mediation. The allocation inequality was stable across these adjustments and across three published conversion factor sets [13,29].

The distribution was unequal even under f = 1, when all recorded consumption is attributed to cancer. Because INCB data contain no indication field, the cancer share cannot be estimated; the result should be read as an unequal allocation of reported consumption relative to modelled need. Apparent zero reports were concentrated in lower-HDI settings, and most followed years with positive submitted returns.

### 4.2 Relation to prior work

This study extends the need–consumption literature without replacing it. Seya, Duthey and Scholten used general pain need or high-HDI consumption benchmarks, and the AOC index sets high-HDI consumption to 100 [3-5,23]. DOME introduced oral morphine equivalents with a multi-symptom denominator [6], and Gilson et al. identified health-system and government correlates beyond HDI [24]. Richards et al. analysed 214 countries and territories using 2015–2017 INCB quantities in mg/person and reported the same broad inequality; their measure was not linked to cancer-pain need and did not distinguish STAT submission status, so it is consistent but not directly comparable [30]. Clark et al. used a mortality-based advanced-cancer need estimate [7], whereas our primary denominator covers patient-years with cancer pain in a one-year window; the two answer different questions and produced the same geographic ordering. Ju et al. and Hadjiat et al. documented development and regional patterns [8,9], and Nielsen et al. and Svendsen et al. showed that conversion choices change comparisons [25,26]. The all-cancer row check, the STAT/EST distinction and cluster-robust inference with 19 regions are the specific additions.

### 4.3 Reporting status and policy implications

An absent statistical return and a submitted zero are different observations. Twenty-two of the 37 apparent zero countries had earlier positive STAT consumption, and Viet Nam's 2024 STAT returns recorded zero consumption alongside positive imports; these observations argue against reading an apparent zero as confirmed absence of use. The companion table does not provide a legal submission-status list, and the bounds should be treated as scenarios.

Two actions follow. First, data custodians should record a country-level status field distinguishing no return, submitted zero and positive low consumption; this uses existing data and reduces the risk that absent returns are treated as zero use. Second, in low-consumption settings, ministries and donors should pilot reporting capacity together with basic opioid availability, with success judged by an interpretable reporting signal and by measured availability. Rosa et al. frame the policy aim as expanding access while preventing excess [16], which a reporting-status field would support without claiming treatment adequacy. Global palliative-care rankings and the WHO actionable indicator set provide system-level context but do not classify INCB submission status [19,20]. Country studies in China and Pakistan show why aggregate consumption cannot stand in for pain control: one examined opioid policy alignment in hospice and palliative care [21], and the other examined adequacy of pain control in advanced cancer [22]. Cost estimates are not provided because comparable official country-level costs were unavailable; evaluation should precede scale-up.

### 4.4 Interpretation of the share ratio

RSR = 1 is a global-average share reference, not a clinical sufficiency threshold. The global illustrative quantity ratio was 10.0, so an RSR of 0.025 equals 24.5% of the baseline need quantity rather than 2.5% treatment coverage; the numerator also contains non-cancer consumption. Invariance to a common pain proportion follows from the ratio's construction and is not an empirical robustness finding. The substantive checks were the co-primary death denominator, alternative baskets and the missing-return bounds. The finding supports a distributional interpretation conditional on a common attribution fraction: even with complete cancer attribution, the lower-HDI groups remain far below share equality; a group-specific fraction would rescale the ratios and cannot be estimated here.

### 4.5 Limitations

Cancer pain need is modelled, and the 30.6% pooled proportion may not transport across countries, stages or systems; the 4.43 million figure is a modelled patient-year quantity. INCB consumption has known validity limits, including fentanyl over-representation and codeine under-reporting [17,18], and it records no indication or formulation. Tramadol is absent from every INCB workbook sheet and its scenario bounds direction but not magnitude; methadone is recorded in the companion table but lacks a route-matched DOME factor, so neither was added to the primary basket. Conversion factors differ across guidelines; the ANZCA and Hong Kong sensitivity covered four oral substances, with pethidine and fentanyl held at DOME values because the alternatives use different routes. Apparent status is a STAT-row proxy, and imputed values are not observed consumption. The share-ratio comparison assumes that the pooled pain proportion and any cancer-attribution fraction are common across HDI groups; group-specific differences would rescale the ratios. The bounding gradients in section 3.3 quantify that rescaling within the published CI endpoints, but no HDI-specific pooled estimate exists. Only 19 regions were available for clustering; the regression was unweighted at country level because the country is the inferential unit, and the population-weighted sensitivity gave a larger coefficient. CR2 with wild-bootstrap inference leaves limited region-level precision. The primary regression is a within-region association among reporters, and the binary reporting part does not distinguish non-submission from true zero use. HDI, cancer burden and population are structurally correlated; adding WHO indicators did not eliminate this, and UHC coverage conditioned the HDI gradient [24,28]. Monte Carlo intervals depend on distributional assumptions; factor dispersion is now anchored to observed guideline ranges except for pethidine and fentanyl. No choropleth map was included because an authoritative, rights-cleared boundary source acceptable under applicable mapping rules was unavailable offline. Finally, the ecological design cannot support individual causal or treatment-adequacy claims.

---

## 5 Conclusion

Across 175 countries, reported opioid consumption is allocated very unequally relative to modelled cancer-pain patient-years, with apparent zero reports concentrated in low-HDI settings. The within-region HDI association among reporters survived cluster-robust, influence and leave-one-out checks, but attenuated when a health-system service-coverage index was added as a covariate; this conditional association is not a mediation test and is not a causal gradient. Inequality persisted under the co-primary death denominator, alternative conversion guidelines and even when all reported consumption was attributed to cancer. The clearest implication is to distinguish an absent statistical return from a submitted zero and to pilot reporting capacity alongside basic opioid availability, evaluating policy rather than inferring it from cross-sectional rankings.

---

## Declarations

**Ethics approval** Not required; the study used only aggregated, public, de-identified country data.

**Patient and public involvement** No patients or members of the public were involved in the design, conduct, reporting or dissemination of this study.

**Contributors** Hao Luo led the study conception and design, acquisition and curation of the public data, statistical analysis, interpretation of results, drafting and critical revision of the manuscript, and approved the final version. Guangde Jiang, Wen He, Xinyan Lian, Juan He, Junyi Kuang, Yun Wang, Jie Wang and Ranxi Shu assisted with data acquisition and curation, statistical analysis, drafting and critical revision of the manuscript. All authors approved the final version.

**Funding** This study received no external funding.

**Competing interests** The authors declare that they have no competing interests.

**Guarantor** Ranxi Shu is the guarantor of this work and accepts full responsibility for its conduct and content.

**Data availability** GLOBOCAN 2024 data came from the IARC API v3; INCB 2024 substance and companion-table data from official INCB files; pain proportions from cited publications; alternative factors from ANZCA 2025; SHS data from the cited IAHPC mirror. Source URLs, access dates and SHA-256 checksums are in `gbd_globocan/results/v9_provenance.md`. The V10 and V11 scripts, tables, JSON outputs, analysis plan, figure, checklists and provenance are deposited in a version-controlled package at GitHub (https://github.com/luohao-cqcjqyy/opioid-supply-cancer-pain-need-v11-repro) and originally archived at Zenodo (V11 DOI: 10.5281/zenodo.25032541). During peer review, the Figure 1 axis units were corrected and two sensitivity analyses were added; these revision-stage files (`make_figure_v14.py`, `analyze_v14_sensitivity.py`, `v14_figure1_unit_audit.json`, `v14_weighted_regression.json`, `v14_pain_gradient.csv/json`) and the final V15 manuscript source are included in updated versions of the same deposits (GitHub repository; Zenodo DOI: 10.5281/zenodo.25051475; https://doi.org/10.5281/zenodo.25051475; concept DOI: 10.5281/zenodo.25032540). Both deposits include MANIFEST.sha256 and a README specifying the execution order. Re-running the listed scripts under fixed random seeds reproduces the V10/V11 and V14 results.

---

## References

[1] Sung H, Filho AM, Laversanne M, et al. Global cancer statistics 2024: GLOBOCAN estimates of incidence and mortality worldwide for 34 cancers in 186 countries. CA Cancer J Clin. 2026;76(4):e70090. PMID: 42417444. DOI: 10.3322/caac.70090.

[2] Knaul FM, Arreola-Ornelas H, Kwete XJ, et al. The evolution of serious health-related suffering from 1990 to 2021: an update to The Lancet Commission on global access to palliative care and pain relief. Lancet Glob Health. 2025;13:e422-e436. PMID: 40021301. DOI: 10.1016/S2214-109X(24)00476-5.

[3] Seya MJ, Gelders SF, Achara OU, Milani B, Scholten WK. A first comparison between the consumption of and the need for opioid analgesics at country, regional, and global levels. J Pain Palliat Care Pharmacother. 2011;25(1):6-18. PMID: 21426212. DOI: 10.3109/15360288.2010.536307.

[4] Duthey B, Scholten W. Adequacy of opioid analgesic consumption at country, global, and regional levels in 2010, its relationship with development level, and changes compared with 2006. J Pain Symptom Manage. 2014;47(2):283-297. PMID: 23870413. DOI: 10.1016/j.jpainsymman.2013.03.015.

[5] Scholten W, Christensen AE, Olesen AE, Drewes AM. Analyzing and benchmarking global consumption statistics for opioid analgesics 2015: inequality continues to increase. J Pain Palliat Care Pharmacother. 2020;34(1):1-12. PMID: 31755794. DOI: 10.1080/15360288.2019.1686098.

[6] Knaul FM, Arreola-Ornelas H, Kwete XJ, et al. Distributed opioids in morphine equivalent: a global measure of availability for palliative care. J Pain Symptom Manage. 2025;69(2):204-215. PMID: 39490604. DOI: 10.1016/j.jpainsymman.2024.10.026.

[7] Clark J, Crowther L, Johnson MJ, Ramsenthaler C, Currow DC. Calculating worldwide needs for morphine for pain in advanced cancer and proportions feasibly met by country estimates of requirements and consumption. Retrospective, time-series analysis (1997-2017). PLOS Glob Public Health. 2022;2(7):e0000533. PMID: 36962467. DOI: 10.1371/journal.pgph.0000533.

[8] Ju C, Wei L, Man KKC, et al. Global, regional, and national trends in opioid analgesic consumption from 2015 to 2019: a longitudinal study. Lancet Public Health. 2022;7(4):e335-e346. PMID: 35366408. DOI: 10.1016/S2468-2667(22)00013-5.

[9] Hadjiat Y, Toufiq J, Ntizimira C, et al. Analysis of opioid analgesics consumption in Africa: a longitudinal study from a 20-year continental perspective. Lancet Glob Health. 2024;12(7):e1120-e1128. PMID: 38876759. DOI: 10.1016/S2214-109X(24)00146-3.

[10] Snijders RAH, Brom L, Theunissen M, van den Beuken-van Everdingen MHJ. Update on prevalence of pain in patients with cancer 2022: a systematic literature review and meta-analysis. Cancers (Basel). 2023;15(3):591. PMID: 36765547. DOI: 10.3390/cancers15030591.

[11] van den Beuken-van Everdingen MHJ, de Rijke JM, Kessels AGH, Schouten HC, van Kleef M, Patijn J. Prevalence of pain in patients with cancer: a systematic review of the past 40 years. Ann Oncol. 2007;18(9):1437-1449. PMID: 17355955. DOI: 10.1093/annonc/mdm056.

[12] International Narcotics Control Board. Narcotic drugs: estimated world requirements for 2026; statistics for 2024. Vienna: United Nations; 2025. Consumption_in_S-DDD_2015-2024.xlsx. https://www.incb.org/incb/en/narcotic-drugs/Technical_Reports/2025/narcotic-drugs-technical-report-2025.html

[13] Faculty of Pain Medicine, Australian and New Zealand College of Anaesthetists. PS01(PM) Appendix 2: Opioid dose equivalence calculation table, 2025 update. https://www.anzca.edu.au/resources/professional-documents/standards-(1)/pm01-appendix-2-opioid-dose-equivalence.pdf

[14] International Narcotics Control Board. Data tables 2025, revised companion workbook. Vienna: United Nations; 2025. Data_tables_2025_rev.xlsb.xlsx. https://www.incb.org/incb/en/narcotic-drugs/Technical_Reports/2025/narcotic-drugs-technical-report-2025.html

[15] DOME/IAHPC Serious Health-related Suffering 1990–2021 dataset, Harvard Dataverse mirror, DOI 10.57687/FK2/NKSJTS. https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.57687/FK2/NKSJTS

[16] Rosa WE, Knaul FM, Touchton M, et al. Towards opioid access without excess. Lancet Public Health. 2025;10(5):e422-e427. PMID: 40023173. DOI: 10.1016/S2468-2667(25)00035-0.

[17] Bäckryd E, Heilig M, Hoffmann M. Opioid availability statistics from the International Narcotics Control Board do not reflect the medical use of opioids: comparison with sales data from Scandinavia. Scand J Pain. 2021;21(4):696-706. PMID: 34315195. DOI: 10.1515/sjpain-2021-0023.

[18] Treish IM, Hammoudeh SS, Salmany SS, et al. Should INCB consumption data be utilized to guide opioids policy? J Pain Symptom Manage. 2022;63(5):e481-e487. PMID: 35017016. DOI: 10.1016/j.jpainsymman.2022.01.001.

[19] Tripodoro VA, López Fidalgo JF, Pons JJ, et al. First-ever global ranking of palliative care: 2025 World Map under the new WHO framework. J Pain Symptom Manage. 2025;70(5):447-458. PMID: 40782892. DOI: 10.1016/j.jpainsymman.2025.07.026.

[20] World Health Organization. Assessing the development of palliative care worldwide: a set of actionable indicators. Geneva: WHO; 2021. ISBN 9789240033351.

[21] Fan Y, Ye Z, Jiang M, et al. Opioid consumption, availability, and policy alignment in primary hospice and palliative care in China: a multicomponent comparative analysis. Support Care Cancer. 2026;34(3):10484. PMID: 41776106. DOI: 10.1007/s00520-026-10484-6.

[22] Majeed MH, Nadeem R, Khokhar MA, Qaisar MN. Adequacy of pain control in patients with advanced cancer in Pakistan. J Palliat Care. 2019;34(2):126-131. PMID: 30209983. DOI: 10.1177/0825859718800490.

[23] Scholten WK, Christensen AE, Olesen AE, Drewes AM. Quantifying the Adequacy of Opioid Analgesic Consumption Globally: An Updated Method and Early Findings. Am J Public Health. 2019;109(1):52-57. PMID: 30496006. DOI: 10.2105/AJPH.2018.304753.

[24] Gilson AM, Maurer MA, LeBaron VT, Ryan KM, Cleary JF. Multivariate analysis of countries' government and health-care system influences on opioid availability for cancer pain relief and palliative care: more than a function of human development. Palliat Med. 2013;27(2):105-114. PMID: 23104512. DOI: 10.1177/0269216312461973.

[25] Nielsen S, Degenhardt L, Hoban B, Gisev N. A synthesis of oral morphine equivalents (OME) for opioid utilisation studies. Pharmacoepidemiol Drug Saf. 2016;25(6):733-737. PMID: 26693665. DOI: 10.1002/pds.3945.

[26] Svendsen K, Borchgrevink P, Fredheim O, Hamunen K, Mellbye A, Dale O. Choosing the unit of measurement counts: the use of oral morphine equivalents in studies of opioid consumption is a useful addition to defined daily doses. Palliat Med. 2011;25(7):725-732. PMID: 21378066. DOI: 10.1177/0269216311398300.

[27] United Nations Development Programme. Human Development Report 2023/24: Breaking the Gridlock – Reimagining cooperation in a polarized world. New York: UNDP; 2024. HDI reference year 2022. https://www.undp.org/publications/human-development-report-202324

[28] World Health Organization. Global Health Observatory OData API. UHC Service Coverage Index (SDG 3.8.1, `UHC_INDEX_REPORTED`) and medical doctors per 10 000 population (`HWF_0001`). Geneva: WHO. https://ghoapi.azureedge.net/api/ and https://www.who.int/data/gho/info/gho-odata-api (accessed 10 December 2026).

[29] Pain Centre, University of Hong Kong. Opioid Equianalgesic Dose Conversion Table. https://pcpc.hku.hk/wp-content/uploads/2021/05/Opioid-Conversion-Table.pdf

[30] Richards GC, Aronson JK, Mahtani KR, Heneghan C. Global, regional, and national consumption of controlled opioids: a cross-sectional study of 214 countries and non-metropolitan territories. Br J Pain. 2022;16(1):34–40. PMID: 35111312. DOI: 10.1177/20494637211013052.

---

## Data and code availability

See the Data availability statement in Declarations above. Source URLs, access dates and SHA-256 checksums are in `gbd_globocan/results/v9_provenance.md`; WHO API provenance is in `v11_who_sources.json`. The GitHub repository and the Zenodo record hold the V10/V11 package (`analyze_v10.py`, `analyze_v11.py`, the `v10_*` and `v11_*` outputs, `v10_analysis_plan.md`, the V10 figure, checklists and provenance) together with the revision-stage V14 figure and sensitivity files, as stated in the Data availability statement.
