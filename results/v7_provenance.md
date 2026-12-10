# V7 数据来源、复核与重算记录（BMJ Global Health 审稿反馈）

生成日期：2026-12-06。原则：所有进入正文的数值均由官方公开文件或可复核脚本重算；无法从官方渠道获得的数据不填数字、不编造。

## 1. 新增/重新核验的官方数据

| 数据 | 官方来源 | 本地文件 | SHA-256 | 用途 |
|---|---|---|---|---|
| INCB 2024 逐国逐物质 S-DDD 消费表 | `https://www.incb.org/incb/uploads/documents/Narcotic-Drugs/Technical-Publications/2025/2_Consumption_in_S-DDD_2015-2024.xlsx` | `data/incb/Consumption_in_S-DDD_2015-2024.xlsx` | `20bac9abc03f797b35406796143ae8e55877b4f836ffd1754825454e52b63b65` | B0–B3 篮子、OME 换算、零报告识别 |
| INCB 2025 配套统计/估计数据表 | `https://www.incb.org/incb/uploads/documents/Narcotic-Drugs/Technical-Publications/2025/Data_tables_2025_rev.xlsb.xlsx` | `data/incb/Data_tables_2025_rev.xlsb.xlsx` | `4e6dbc558d9628266957a1d85a1085087322ea6f211981ae3a332872e1d6267b` | 用 `Type=STAT/EST` 区分“提交统计但零值”与“未提交、由 INCB 估计填补”；这是 V7 新增的零报告核验依据 |
| INCB 2025 年度报告 | `https://www.incb.org/incb/uploads/documents/Publications/AnnualReports/AR2025/Annual_Report/E_INCB_2025_1_eng.pdf` | `data/incb/E_INCB_2025_1_eng.pdf` | `e77f1eb0f041abedcdd04cd37f443e8310f63785a98fa99829d64724411e5eb4` | 2024 年 164 州提交、50 未提交的汇总背景；未给逐国名单 |
| GLOBOCAN 2024 API v3 | `https://canapi.iarc.who.int/api/globocan/v3/2024/` | `data/globocan2024_rate.json` | `3cd42b849c1d58a5864e7e3eecfdffb7f6a6be3c3efeade1afab835f84ac12ae` | 1/3/5 年患病、死亡数与 UI；分癌种求和排除 code 39/40 |
| DOME/IAHPC SHS 2021 表 | Harvard Dataverse IAHPC 镜像，DOI `10.57687/FK2/NKSJTS` | `data/dome/SHS_1990-2021_FINAL_full.tab` | `9b29e72ecfb64aa729865601828051962d6a15c1d31f5c575d3a75916fc5c41e` | 癌症 SHS（条件 4+5）排序/量级核验；GDP per capita 探索性协变量 |
| Snijders 2023 | DOI `10.3390/cancers15030591`；PMID `36765547` | `data/pain_prevalence/Snijders_2023_Cancers_15_591.pdf` | `d235cec8e614fa35347b16b9c3fa26d08d947c81bd068bc7589083bfeb2caf96` | 30.6%（95%CI 26.9–34.4）；44.5%（95%CI 41.1–47.9） |
| DOME Table 1 | DOI `10.1016/j.jpainsymman.2024.10.026`；PMID `39490604` | `data/dome/dome_pmc_fulltext.xml` | `7a21804020c632bfe4351d5682ab1ba94aaaf07a9967aca12c378a8ae3e0ecc3` | 六物质 OME 因子 |

## 2. 文献复核（PubMed E-utilities，2026-12-06）

| 文献 | 官方记录 | 核实要点 |
|---|---|---|
| Clark J, et al. PLOS Glob Public Health 2022 | PMID `36962467`；DOI `10.1371/journal.pgph.0000533`；volume 2, issue 7, e0000533 | 摘要原文确认：80% 癌症死亡者 × 67.5 mg/天 × 90 天（6.075 g）；1997–2017；与 INCB 需求估计和消费比较；消费在所有时点低于计算需要。审稿报告写作 2(6) 有误，应为 2(7)。 |
| Ju C, et al. Lancet Public Health 2022 | PMID `35366408`；DOI `10.1016/S2468-2667(22)00013-5`；7(4):e335–e346 | 摘要原文确认：66 国 IQVIA-MIDAS，HDI p=0.040、癌症死亡率 p=0.0072、地区 p<0.0001 均与消费相关。 |
| Hadjiat Y, et al. Lancet Glob Health 2024 | PMID `38876759`；DOI `10.1016/S2214-109X(24)00146-3`；12(7):e1120–e1128 | 摘要确认非洲 2001–03 至 2019–21 消费低平、收入相关、法语区更低。审稿报告未给 DOI，已补正。 |
| Tripodoro VA, et al. J Pain Symptom Manage 2025 | PMID `40782892`；DOI `10.1016/j.jpainsymman.2025.07.026`；70(5):447–458 | ATLANTES 2025 World Map，14 项 WHO 指标、201 国；未找到公开逐国指标文件，因此未纳入统计模型。 |

## 3. 争议数字逐项复核

| 项目 | V6/审稿表述 | V7 复核结果 | 处理 |
|---|---|---|---|
| 12 物质 raw S-DDD / DOME 总量 | V6 写 “1.26 times” | `5,427,896,691 / 2,398,540,152 = 2.263`，即 2.26 倍或高 126% | 正文改为 “2.26 times (126% higher)” |
| VH SNR | 1.789 | `91.30% / 51.04% = 1.789` | 保留，但明确为 normalized share ratio，不作充分性判断 |
| 零报告需要份额 | 149,411；3.37% | 重算一致 | 保留；新增分类矩阵 |
| 低 HDI 零报告 | 17/33；48.82% 需要 | 重算一致 | 保留；拆成 10 未提交 + 7 提交零值 |
| 聚类数量 | 审稿称约 6 个 | 正报告样本实际使用 19 个 GLOBOCAN 区域 | 正文纠正；仍执行 wild cluster bootstrap |
| HDI 回归 | β=4.291，cluster p=0.035 | 旧模型重算一致；新 offset 等价模型 β=4.509，cluster p=0.00028，wild cluster p=0.0162，cluster pairs CI 1.80–7.25 | 摘要不再单独报旧 p；报告方向稳定但精度有限 |
| ANZCA 因子 | ρ=0.9956，9/10 top 国家重合 | 修正年度化后 ρ=0.9978，9/10 重合；总供给 +3.7% | 正文用修正值 |
| ATLANTES 指标 | 审稿要求入模 | 逐国指标文件未公开取得；仅取得 WHO 2021 框架文件 | 不统计推断，列为局限；用 GDP 做探索性协变量 ΔR²=0.013 |
| DOME%SHSNEED | 审稿要求外部验证 | 主仓储 HTTP 500；Harvard 镜像无 DOME 字段 | 不编造；改用 SHS 2021 癌症 SHS 排序核验，ρ=0.962 |

## 4. V7 重算脚本与输出

主脚本：`analyze_v7.py`（所有随机过程固定 seed=20261206）。

主要输出：
- `v7_zero_classification.csv`：37 国按 INCB `STAT/EST` 记录分类。
- `v7_supply_baskets.csv`、`v7_supply_baskets_by_hdi.csv`：B0–B3 篮子。
- `v7_pain_proportion_sensitivity.csv`：20/30.6/40/50/60% 五档。
- `v7_death_denominator.json`：死亡分母（80% 癌症死亡）敏感性。
- `v7_ome_need_model.json`：病例 × 剂量 × 天数 OME 需要模型。
- `v7_monte_carlo.json`：5000 次不确定性传播。
- `v7_regression_models.csv`、`v7_wild_cluster_bootstrap.json`、`v7_hurdle_model.json`、`v7_vif_correlation.json`。
- `v7_attribution_matrix.csv`：癌症归因份额矩阵。
- `v7_group_share_snr_bootstrap_ci.csv`：头条份额/SNR 的 bootstrap CI。
- `v7_external_validation.json`：SHS 癌症排序核验。
- `v7_anzca_ranking.json`、`v7_policy_covariate_exploratory.json`。

## 5. 未获得的数据（不填数值）

- INCB 官方逐国“提交/未提交”名单仍不可得；V7 用官方配套数据表中 2024 年是否存在 `Type=STAT` 行作为可复核的代理分类，不作法律意义上的提交状态断言。
- ATLANTES 2025 逐国 14 指标文件未公开取得；未入模。
- DOME%SHSNEED 183 国文件未取得；未做收敛效度验证。
- 跨国可比的 2024 曲马多消费数据未取得；仅作方向性偏倚讨论。
