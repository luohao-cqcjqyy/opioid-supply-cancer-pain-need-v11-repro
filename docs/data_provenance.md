# 数据来源与复核清单

> 本文所有表格均由本地脚本从下列原始文件实测生成。下载日期：2026-12-06（北京时间）。
> 文件 SHA-256 于 2026-12-06 在本机计算，用于确认复核时使用的是同一版本文件。

## 1. GLOBOCAN 2024（需求端分母与 HDI）

- API 版本：URL 路径中的 `v3`；官方 API 站点 `https://canapi.iarc.who.int/`
- 抓取端点：
  - `https://canapi.iarc.who.int/api/globocan/v3/2024/data/rate/0_1_2/0_1_2/all/all/?group_CRC=1&include_nmsc=1&include_nmsc_other=1`
  - `https://canapi.iarc.who.int/api/globocan/v3/2024/meta/populations/all/`
  - `https://canapi.iarc.who.int/api/globocan/v3/2024/meta/cancers/all/`
- 本地文件：`data/globocan2024_rate.json`
- SHA-256：`3cd42b849c1d58a5864e7e3eecfdffb7f6a6be3c3efeade1afab835f84ac12ae`
- 变量口径：全癌种 `cancer_code=39`；两性合计 `sex=0`；患病 `type=2`；`prev_time=1/3/5`；HDI 连续值、分组、收入组、区域来自 populations 元数据。
- 派生文件：`results/table1_country_estimates.csv`（由 `estimate_pain.py` 生成）。

## 2. INCB 2025 年度报告（叙述性事实与报告完整性）

- 报告：INCB. *Report of the International Narcotics Control Board for 2025* (E/INCB/2025/1). Vienna: United Nations; 2026.
- URL：`https://www.incb.org/incb/uploads/documents/Publications/AnnualReports/AR2025/Annual_Report/E_INCB_2025_1_eng.pdf`
- 本地文件：`data/incb/E_INCB_2025_1_eng.pdf`
- SHA-256：`e77f1eb0f041abedcdd04cd37f443e8310f63785a98fa99829d64724411e5eb4`
- 关键段落：第 68 段、表 3（报告完整性）；第 109–114 段（区域消费、吗啡分配、原料供应与可及性）。
- 已核实事实：截至 2025-11-01，收到 164 个国家/地区 2024 年麻醉品年度统计报告（约 77%），50 个未提交任何年度报告（约 23%）；报告质量“参差不齐”。
- 表 3 仅给出汇总：97 国按期、67 国逾期、50 国未提交（合计 214）；未在所获取材料中公开逐国名单。技术报告配套工作簿 `Data_tables_2025_rev.xlsb.xlsx` 的三张工作表均无逐国提交状态字段。

## 3. INCB 2025 技术报告配套消费表（供给端核心数据）

- 页面：`https://www.incb.org/incb/en/narcotic-drugs/Technical_Reports/2025/narcotic-drugs-technical-report-2025.html`
- Excel 直链：`https://www.incb.org/incb/uploads/documents/Narcotic-Drugs/Technical-Publications/2025/2_Consumption_in_S-DDD_2015-2024.xlsx`
- 本地文件：`data/incb/Consumption_in_S-DDD_2015-2024.xlsx`
- SHA-256：`20bac9abc03f797b35406796143ae8e55877b4f836ffd1754825454e52b63b65`
- 派生 CSV：`data/incb/incb_sddd_2024.csv`（214 国/地区，2024 年，12 种阿片类镇痛药 S-DDDpmpd 之和）。
- 重要口径：`total_sdddpmpd` 是本研究对 12 种物质的求和，不是 INCB 文件中的原始 total 字段；S-DDD 为统计单位，不是推荐处方剂量。零值不能区分“实际零使用”与“未报告可识别消费”。

## 4. Lancet Global Health SHS 2.0（外部量级参照）

- Knaul FM, Arreola-Ornelas H, Kwete XJ, et al. *Lancet Glob Health*. 2025;13:e422-e436. PMID: 40021301. DOI: 10.1016/S2214-109X(24)00476-5.
- PDF：`https://www.pure.ed.ac.uk/ws/files/495043606/The_evolution_of_serious_KNAUL_VOR_CC-BY-NC-ND.pdf`
- 本地文件：`data/shs/knaul2025_shs.pdf`
- SHA-256：`855602c32378f980155cced02e3dc18236b5c84c39902375a8b3fe6075ad82d0`
- 数值：2021 年全球 SHS 约 73.5 百万；癌症（不含白血病）约 16.6 百万，占 23%。

## 5. WHO 2021 姑息治疗指标框架（政策结构）

- WHO. *Assessing the development of palliative care worldwide: a set of actionable indicators*. Geneva: WHO; 2021. ISBN 9789240033351.
- 页面：`https://www.who.int/publications/i/item/9789240033351`
- PDF：`https://iris.who.int/server/api/core/bitstreams/f05157f5-38f4-4069-aec4-fd8cd17a9596/content`
- 本地文件：`data/who_2021_palliative_indicators.pdf`
- SHA-256：`bd17f06cfb3e6920007e31bc686c711a99c8dbaaa96ea1ef772f92b4f1629303`
- 已核实：专家对 35 项候选指标达成共识 18 项，其中 10 项 core、9 项 strategic（子集有交叉）。本研究引用指标 6、7、8。
- 与 ATLANTES 2025 World Map 的 14 项操作指标区分：后者是基于 WHO 框架的操作化版本，不等同于 WHO 原始 18 项菜单。

## 6. 政策与国别解释性文献（仅作讨论对照，不作因果证据）

- [15] Rosa WE, Knaul FM, Touchton M, et al. Towards opioid access without excess. *Lancet Public Health*. 2025;10(5):e422-e427. PMID 40023173. DOI 10.1016/S2468-2667(25)00035-0. 全文在 PMC12145491；已核实原句：“excessive opioid use in some high-income countries (HICs) does not justify denying clinically appropriate access elsewhere, including in low-income and middle-income countries (LMICs).” 注意期刊为 *Lancet Public Health*，不是 *Lancet Global Health*。
- [16] Fan Y, Ye Z, Jiang M, et al. Opioid consumption, availability, and policy alignment in primary hospice and palliative care in China: a multicomponent comparative analysis. *Support Care Cancer*. 2026;34(3). PMID 41776106. DOI 10.1007/s00520-026-10484-6.
- [17] Su Y, Wang C, Weng L, et al. A survey on physician knowledge and attitudes towards clinical use of morphine for cancer pain treatment in China. *Support Care Cancer*. 2010;18(11):1455-1460. PMID 19902274. DOI 10.1007/s00520-009-0768-2.
- [18] Krakauer EL, Nguyen TP, Husain SA, et al. Toward safe accessibility of opioid pain medicines in Vietnam and other developing countries: a balanced policy method. *J Pain Symptom Manage*. 2015;49(5):916-922. PMID 25523889. DOI 10.1016/j.jpainsymman.2014.10.012.
- [19] Nguyen T, Dam A, Bui L, et al. I Wait for Leftover Morphine: A Qualitative Study of Barriers to Safe Opioid Access for Cancer Pain Relief in Vietnam. *JCO Glob Oncol*. 2025;11:e2500026. PMID 40466013. DOI 10.1200/GO-25-00026.
- [20] Majeed MH, Nadeem R, Khokhar MA, Qaisar MN. Adequacy of Pain Control in Patients With Advanced Cancer in Pakistan. *J Palliat Care*. 2019;34(2):126-131. PMID 30209983. DOI 10.1177/0825859718800490.

## 7. 癌痛患病率参数

- Snijders RAH, Brom L, de Mast Q, et al. *Cancers*. 2023;15(3):591. PMID: 36765547. DOI: 10.3390/cancers15030591.
- 参数：总体癌痛 44.5%（95%CI 41.1–47.9）；中重度 30.6%（95%CI 26.9–34.4）。
- 其他参数与出处见原稿 `国别癌痛人数推算_HDI比较_研究论文.md` 与 `results/table3_sensitivity.csv`。

## 8. 复算命令

```bash
python estimate_pain.py
python analyze_mismatch.py
python analyze_mismatch_extended.py
python make_figure.py
```

输出：`results/table1`–`table14`、`results/mismatch_summary.json`、`results/mismatch_extended_summary.json`、`results/figure1_mismatch.png`。
