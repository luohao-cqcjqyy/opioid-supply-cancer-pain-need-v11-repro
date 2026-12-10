# V4 数据来源、重算与补充复核清单

本清单对应 `Data_silence_as_policy_signal_V4.docx`。V4 保留 V3 的全部原始数据与复算结果，并新增三项基于真实数据与原文的加固：区域固定效应回归的 bootstrap/leave-one-out 稳健性、替代阿片当量转换因子敏感性，以及若干正文/表格数值纠错。所有新数值均由脚本输出，未手工估算。

## 1. 新增权威来源

- Faculty of Pain Medicine, Australian and New Zealand College of Anaesthetists. **PS01(PM) Appendix 2: Opioid dose equivalence calculation table, 2025 update**.
  - 官方落地页：`https://www.anzca.edu.au/resources/professional-documents/standards-(1)/pm01-appendix-2-opioid-dose-equivalence.pdf`
  - 实际 PDF 直链：`https://www.anzca.edu.au/getContentAsset/fbd6254a-05be-48eb-a50f-a6e85d89d4db/80feb437-d24d-46b8-a858-4a2a28b9b970/PS01-(PM)-Appendix-2_-Opioid-Dose-Equivalence-Calculation.pdf?language=en&download=1`
  - 本地文件：`data/conversion/ANZCA_PS01PM_Appendix2_Opioid_Dose_Equivalence_2025.pdf`
  - SHA-256：`68edaeeb14a3e68870eac47e2a7a79a7cff2d36190cfe4fe090d6dcc869e75db`
  - 访问日期：2026-12-06
  - 原文核实要点（oral/swallowed preparations）：morphine 1、oxycodone 1.5、hydromorphone 5、codeine 0.13；fentanyl 仅以 transdermal mcg/hr 给出因子 3，pethidine 仅以 parenteral mg/day 给出因子 0.4。因此本研究只替换 oxycodone 与 codeine，不构造不可比的 fentanyl/pethidine 替代值。

## 2. 回归稳健性重算

- 脚本：`analyze_v4_robustness.py`
- 输入：`results/v3_table0_country_master.csv`（175 国主表），仅使用 138 个阳性报告且协变量完整的国家。
- 模型：`log_percase ~ log_hdi + log_need_prev + log_pop + C(region)`，region-clustered robust SE。
- **V4 重算修正**：V3 表 4 的 log_hdi 系数 4.3254 系旧中间结果；按当前主表全精度重算为 **4.2910**（SE 2.0371，p=0.0352，95%CI 0.2983–8.2836）。V4 正文、表 2 与复现结果统一采用 4.291。
- 同模型 log pain prevalence：**0.1149**（SE 0.4317，p=0.7902）；log population：**0.0172**（SE 0.0699，p=0.8052）；R²=0.6061。
- 无区域固定效应模型：log_hdi **3.8020**（SE 1.2425，p=0.0022）；log pain prevalence **0.4939**（SE 0.2574，p=0.0550）；R²=0.5326。
- Bootstrap：1000 次按国家重抽样，seed=20261206；成功 1000 次。HDI 系数中位数 4.7601，95% bootstrap CI 1.1467–8.8569；正系数比例 99.6%，p<0.05 比例 58.1%。
- Leave-one-out：138 次；系数范围 3.7489–6.2695，p<0.05 比例 96.4%。删去 United States（4.2939，p=0.0353）、Germany（4.2890，p=0.0354）、China（4.2921，p=0.0354）或 India（4.2685，p=0.0365）影响极小；最大单国影响为 Chad（6.2695，p<0.001）。
- 输出：`v4_table_regression_full.csv`、`v4_table_regression_bootstrap.csv`、`v4_table_regression_bootstrap_summary.csv`、`v4_table_regression_leave_one_out.csv`、`v4_table_regression_loo_summary.csv`、`v4_robustness_summary.json`。

## 3. 替代转换因子敏感性

- 因子设置：DOME 原值 pethidine 0.25、codeine 0.417、morphine 1、oxycodone 1.33、hydromorphone 5、fentanyl 83.33。
- ANZCA 部分替换：oxycodone 1.33→1.5，codeine 0.417→0.13；morphine 与 hydromorphone 相同；fentanyl 与 pethidine 保持 DOME 值并在正文说明不可比原因。
- 总供给：DOME 2,398,540,152 → ANZCA 部分替换 2,487,276,119 OME-SDDD/year，增加 **3.70%**。
- HDI 组 SNR 排序不变：Very High 1.805（DOME 1.789）> High 0.199（0.220）> Medium 0.059（0.062）> Low 0.022（0.025）。
- 阳性报告国 per-case supply 的 Spearman ρ（DOME vs 部分替换）= **0.9956**；top 10 国家重叠 9/10；need vs supply ρ=0.8373（DOME 0.8390）。
- 输出：`v4_table_alternative_factors_snr.csv`、`v4_table_alternative_factors_summary.csv`。

## 4. 正文数值纠错

- 表 2 两行偏相关的 Markdown 结构已修复：每行现为单一分析名称，不再把“控制变量”误作独立单元格；HDI vs per-case supply 的点估计为 **0.7604**（非 1.7604），total need vs total supply 为 **0.8390**（小数点，非逗号）。
- 3.3 节原写“37 国合计 63,759 例”，实为 Low HDI 组值。四组相加为 **149,411 例**，占 175 国主需求 4,433,300 的 **3.37%**；Low HDI 组 63,759 例，占全部零报告主需求的 42.7%。表 3 已加 Total 行。
- 表 4 已补全全部 14 个 set A 国家与 4 个 set B 国家；Pakistan 行 Status 列为 “Zero reported”。
- 摘要与结果统一使用 “estimated cases”，并在方法 2.2 明确一年患病人数的计数逻辑。
- 参考文献 [20] 为 ANZCA 官方换算表；数据可及性声明已注明 V4 稳健性脚本与结果。

## 5. 复算命令

```bash
python analyze_v4_robustness.py
```

输出均写入 `gbd_globocan/results/v4_*`。随机种子与 V3 一致：20261206。V3 原始来源、哈希与未获得数据说明仍见 `v3_provenance.md`；未获得数据（DOME%SHSNEED 国别数据、INCB 逐国提交状态、官方曲马多跨国 2024 数据、合规国界底图）的情形未改变，正文未填推测值。
