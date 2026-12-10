# V6 来源与复算说明

V6 不引入新的外部数据。数据来源、访问日期、URL 与 SHA-256 继续沿用 `v3_provenance.md`、`v4_provenance.md` 和 `v5_provenance.md`。本轮仅补充推断方法说明、政策映射与理论解释，并再次核验 V5 实体文件。

## 1. 实体文件复核

对以下三份 V5 文档逐一解析 `word/document.xml`：

- `D:/HuaweiMoveData/Users/63509/Desktop/Data_silence_as_policy_signal_V5 副本.docx`
- `output/d44a5446-3a0d-4be4-a5e0-aec0145ac91c/stage3/Data_silence_as_policy_signal_V5.docx`
- `gbd_globocan/Data_silence_as_policy_signal_V5.docx`

三份文件正文字符数均为 44,068；表格结构均为 5×5、8×4、3×6、6×7、19×8、5×6；表 2a 关键行为 `0.7604`、`0.8730`、`0.8390`，表 4 含全部 14 个 set A 与 4 个 set B 国家，参考文献 [1]–[20] 连续。桌面副本与 stage3 的 SHA-256 差异来自元数据或编辑器保存痕迹，正文一致。

## 2. 本轮新增方法说明的依据

- Bootstrap 实现见 `analyze_v4_robustness.py`：系数 95% CI 由 `boot["coef"].quantile([0.025,0.975])` 计算，即百分位区间；每次重抽样 p 值来自 refit 后的区域聚类稳健模型。
- 结果数值来自 `results/v4_robustness_summary.json`：bootstrap 中位数 4.760，95% 百分位 CI 1.147–8.857，99.6% 为正，58.1% p<0.05；LOO 范围 3.749–6.270。
- 回归表 2b 的 cluster-robust 95% CI 由 `v3_table0_country_master.csv` 重算：log HDI 0.298–8.284；log pain prevalence −0.731–0.961。

## 3. 编辑性新增内容

- 表 2b 表头明确为 cluster-robust 95% CI。
- 方法 2.5 与表 2b 表注解释百分位 CI 与重抽样 p 值比例的差异。
- 讨论 4.5 建立三级 data silence 与政策工具的映射。
- 讨论 4.2 增加癌痛分母的保守性与政策相关性双向限定。
- 结论增加生态学不可识别性的认知贡献表述。
- Summary box 同步加入三级政策映射。

## 4. 未改变的事实边界

- 未取得 DOME%SHSNEED 国别数据、INCB 逐国提交状态、官方跨国曲马多 2024 消费数据、权威合规国界底图。
- 未创建公开 GitHub/Zenodo 仓库或 DOI。
- 未根据核查中未复现的 `1.7604`、`2.8390` 等描述改动任何数值。
