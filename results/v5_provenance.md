# V5 来源与复算说明

V5 不引入新的外部数据库。所有数据仍来自 V3/V4 已记录的官方或同行评议来源；本轮仅按反馈重做表格结构、补充解释边界，并将已有结果表述为 BMJ Global Health 风格。

## 1. 继承的数据来源

- GLOBOCAN 2024 API v3：国别、分癌种、1/3/5 年患病人数。URL、访问日期与 SHA-256 见 `v3_provenance.md`。
- INCB Narcotic Drugs 2025 技术表 `2_Consumption_in_S-DDD_2015-2024.xlsx`：2024 年 12 种阿片物质逐国 S-DDDpmpd、人口、mg per S-DDD。URL、访问日期与 SHA-256 见 `v3_provenance.md`。
- Snijders 2023 疼痛患病率 meta 分析：30.6% 中重度、44.5% any-pain。文件与 SHA-256 见 `v3_provenance.md`。
- Knaul 2025 DOME 方法论文：六物质吗啡当量换算系数；正式卷期 2025;69(2):204–215，在线首发 2024。审计文件见 `repro_v3/data/dome/`。
- ANZCA 2025 `PS01(PM) Appendix 2`：口服 oxycodone 1.5、codeine 0.13；PDF、URL 与 SHA-256 见 `v4_provenance.md`。

## 2. 本轮新增或明确的计算

### 2.1 零报告国剩余需求

来源：`results/v3_table8_zero_reporters.csv` 与正文表 3。

- 零报告国主需求合计：149,411 例。
- Low HDI：63,759 例。
- 其余：Medium 9,463 + High 56,297 + Very High 19,892 = 85,652 例。
- 149,411 − 63,759 = 85,652，核对一致。

### 2.2 回归系数 95% CI

来源：`results/v3_table0_country_master.csv`；模型与 `analyze_v4_robustness.py` 一致（138 个阳性报告国，区域固定效应，按区域聚类稳健 SE）。

- log HDI：β=4.2910，SE=2.0371，p=0.0352，95% CI 0.2983–8.2836。
- log cancer-pain prevalence：β=0.1149，SE=0.4317，p=0.7902，95% CI −0.7313–0.9611。

### 2.3 Chad 影响点的性质核验

来源：`results/v3_table0_country_master.csv`。

- Chad：HDI=0.394，Low HDI，reported_zero=0，percase_supply=217.9248 OME-SDDD/case/year。
- leave-one-out 移除 Chad 后 log HDI β=6.2695，见 `results/v4_robustness_summary.json`。
- 因此正文不采用“Chad 为零报告/供给塌陷驱动因素”的表述，而写为低 HDI 端相对高 per-case supply 的阳性报告国削弱了 HDI 梯度。

## 3. V5 的编辑与结构变更

- 摘要改为 BMJ Global Health 常用的 Objective/Design/Data sources/Methods/Results/Conclusions 结构。
- “What this study adds” 改为 Summary box：What is already known / What this study adds / How this study might affect research, practice or policy。
- 原表 2 拆为表 2a（相关分析）和表 2b（回归与重抽样），消除 ρ、β、CI、SE、p 混排。
- 表 1 场景标签缩短并加表注；所有表格字号 9pt、内边距 2.5pt，并设置避免行跨页样式。
- 方法 2.3 预定义 data silence 三级框架；讨论 4.2 明确 SNR=1 是份额相等参照，不是普遍消费目标。
- 参考文献 [1]–[20] 与数据可及性声明在 V5 Word 中已逐项核验。

## 4. 未改变的事实边界

- DOME%SHSNEED 国别数据未取得（`datahub.tec.mx` HTTP 500；Harvard IAHPC 镜像无 DOME 字段），未做收敛效度。
- INCB 50 个未提交年报国家的逐国名单未取得，Tier 1 与 Tier 2 仍合并。
- 官方跨国 2024 曲马多消费数据未取得，未构造数值情景。
- 未获得权威合规国界底图，未生成 choropleth。
- 未创建公开 GitHub/Zenodo 仓库或 DOI，正文未声称存在。
