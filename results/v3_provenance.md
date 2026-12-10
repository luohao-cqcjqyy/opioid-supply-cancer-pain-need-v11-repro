# V3 数据来源与复核清单

本清单对应 `国别癌痛需求供给错配_政策诊断研究论文_V3.docx` 的全部数值来源。所有数值均由脚本从下列原始文件重算；未获得官方或文献原文支持的项目不在正文填入数字。

## 1. 需求端

- GLOBOCAN 2024 API v3：`https://canapi.iarc.who.int/api/globocan/v3/2024/`
  - 本地原始文件：`data/globocan2024_rate.json`
  - SHA-256：`3cd42b849c1d58a5864e7e3eecfdffb7f6a6be3c3efeade1afab835f84ac12ae`
  - 提取日期：2026-12-06
  - 派生脚本：`extract_globocan_site_prev.py`
  - 注意：code 39（All cancers）与 code 40（All cancers excl NMSC）为聚合行，分癌种求和时均排除。

- Snijders 等 2023 癌痛患病率 meta 分析：
  - DOI：`10.3390/cancers15030591`；PMID：`36765547`
  - PDF：`https://mdpi-res.com/d_attachment/cancers/cancers-15-00591/article_deploy/cancers-15-00591.pdf`
  - 本地文件：`data/pain_prevalence/Snijders_2023_Cancers_15_591.pdf`
  - SHA-256：`d235cec8e614fa35347b16b9c3fa26d08d947c81bd068bc7589083bfeb2caf96`
  - 使用参数：任何疼痛 44.5%（95%CI 41.1–47.9）；中重度 30.6%（95%CI 26.9–34.4）。

- van den Beuken 等 2007 系统综述：
  - DOI：`10.1093/annonc/mdm056`；PMID：`17355955`
  - 使用参数：头颈 70%、消化道 59%、肺 55%、乳腺 54%、泌尿生殖 52%、妇科 60%（宽组 any-pain 合并值）。
  - 仅用于分癌种宽组加权敏感性，且明确标为建模假设，不是位点特异发表值。

## 2. 供给端

- INCB 2025 年度报告：
  - URL：`https://www.incb.org/incb/uploads/documents/Publications/AnnualReports/AR2025/Annual_Report/E_INCB_2025_1_eng.pdf`
  - 本地文件：`data/incb/E_INCB_2025_1_eng.pdf`
  - SHA-256：`e77f1eb0f041abedcdd04cd37f443e8310f63785a98fa99829d64724411e5eb4`
  - 使用事实：164 国提交 2024 年统计报告，50 国未提交；报告质量参差不齐；未提供逐国提交状态名单。

- INCB Narcotic Drugs 2025 配套消费表：
  - 技术报告页：`https://www.incb.org/incb/en/narcotic-drugs/Technical_Reports/2025/narcotic-drugs-technical-report-2025.html`
  - 直链：`https://www.incb.org/incb/uploads/documents/Narcotic-Drugs/Technical-Publications/2025/2_Consumption_in_S-DDD_2015-2024.xlsx`
  - 本地文件：`data/incb/Consumption_in_S-DDD_2015-2024.xlsx`
  - SHA-256：`20bac9abc03f797b35406796143ae8e55877b4f836ffd1754825454e52b63b65`
  - 派生脚本：`extract_incb_substances.py` 输出 `results/incb_2024_substances.csv`。

- DOME 换算系数：
  - Knaul 等 2025，J Pain Symptom Manage 69(2):204-215；DOI `10.1016/j.jpainsymman.2024.10.026`；PMID `39490604`。
  - PMC 全文：`https://pmc.ncbi.nlm.nih.gov/articles/PMC11778810/`
  - 本地 XML：`data/dome/dome_pmc_fulltext.xml`
  - SHA-256：`7a21804020c632bfe4351d5682ab1ba94aaaf07a9967aca12c378a8ae3e0ecc3`
  - 使用 Table 1 六项系数：pethidine 0.25、codeine 0.417、morphine 1、oxycodone 1.33、hydromorphone 5、fentanyl 83.33。
  - 配置文件：`data/dome/ome_factors.json`。
  - 系数原文一致性复核：DOME 论文 Table 1 的 fentanyl 系数为 **83.33**，但 Equation 1 正文写作 **83.3**。本稿采用 Table 1 的 83.33；以 83.3 对 175 国样本复算，年度 OME-SDDD 由 2,398,540,152 变为 2,398,206,797，差 333,354（0.0139%），所有结果与解释不变。该差异已在正文方法段说明。
  - S-DDD 的 mg 定义取自 INCB 技术表，而非 DOME 方法论文；DOME 论文与 2017 年 Lancet Commission 数据附录均未逐物质给出 S-DDD 的 mg 数值，因此未从方法论文估算该列。
  - DOME 方法论文明确声明 “No country data is provided as this is a methods paper...”，全文仅表 3 给出 19 个西欧国家基准值。2017 年 Lancet Commission 附录的早期公式为 `1×morphine + 83.3×fentanyl + 5×hydromorphone + 1.33×oxycodone + 0.25×pethidine + 4×methadone`（含 methadone、不含 codeine），与本稿采用的 2025 年六物质 DOME 规格不同，未混用。

### 补充审计文件（DOME/adequacy 文献核验）

| 文件 | SHA-256 | 说明 |
|---|---|---|
| `data/dome/pubmed_all.xml` | `d8fdaad1237c34c9a3035acb1c1944ae28dfa511fff3ff995c1d9e05abe68021` | 6 篇核心文献 PubMed XML 原始记录 |
| `data/dome/dome_ffisp.pdf` | `9b5d5d9d0ef4b90f4bb537e41b8235a46cb6f7a5991a142c1e20c87d460a22eb` | DOME 方法论文独立 PDF |
| `data/dome/lancet_commission_appendix_2017.pdf` | `3f3b659ffc92e713ae5f44f2275a8bc22fdd1e391a04d97951e6be5b4a65d1f7` | 2017 委员会数据附录，核实早期 OME 公式 |
| `data/dome/lancet2025_fulltext.xml` | `7cb3472db102a5d283fcb6cee6b1df372cb24e06028bc8f9368d93ba96f636c7` | SHS 2.0 论文全文，核查 Data sharing 声明 |
| `data/dome/datacite.json` | `e40fc9f8994ff90a38d646746c3ba3f5669a4c845cfc4ccfd2320ef6bafe16ed` | DataCite DOI `10.57687/FK2/NKSJTS` 元数据 |
| `data/dome/dc_10.57687_FK2_NKSJTS_4RMEO8.json` | `22b9a3532c8006edc99fec4e87dd9be7b94c0893b25fe2d235d2e74b86324423` | 数据文件 `SHS_1990-2021 FINAL.tab` 的 DOI 元数据 |
| `data/dome/dc_10.57687_FK2_NKSJTS_I3S8VF.json` | `b35e978f6ae7eb5137a48502265eac1599c0ff0eae2884d5bae07688cb94b144` | Codebook 文件 DOI 元数据 |
| `data/dome/harvard_iahpc.json` | `304fa4554c9310bc9641477c3f0c644ebb03002bfe9e8c0899873f0feb2283e7` | Harvard Dataverse IAHPC 库目录响应 |
| `data/dome/SHS_1990-2021_FINAL_full.tab` | `9b29e72ecfb64aa729865601828051962d6a15c1d31f5c575d3a75916fc5c41e` | Harvard 镜像完整 SHS 表，已核实无 DOME 字段 |
| `data/dome/IAHPC_codebook_10950733.xlsx` | `a09a07d8d2e997814befa6136e59aaa2d083ec3a9a7a10b6b868528a136bab7f` | Harvard 镜像 codebook |
| `data/dome/IAHPC_codebook_10950901.xlsx` | `b852f593775e2feebe0e47b205ef44f8996d78f4004febcf2084ef972e93ef74` | Harvard 镜像 codebook |

## 3. 外部参照与报告规范

- SHS 2.0：Knaul 等 2025，Lancet Global Health；DOI `10.1016/S2214-109X(24)00476-5`；PMID `40021301`。
  - 本地 PDF：`data/shs/knaul2025_shs.pdf`
  - SHA-256：`855602c32378f980155cced02e3dc18236b5c84c39902375a8b3fe6075ad82d0`
  - 仅作量级参照。

- WHO 2021 姑息治疗指标：
  - URL：`https://www.who.int/publications/i/item/9789240033351`
  - 本地 PDF：`data/who_2021_palliative_indicators.pdf`
  - SHA-256：`bd17f06cfb3e6920007e31bc686c711a99c8dbaaa96ea1ef772f92b4f1629303`

- GATHER 报告规范：WHO GATHER statement（2023-02-21）。
  - 本地 PDF：`data/policy/GATHER_checklist_WHO_2023-02-21.pdf`
  - SHA-256：`2c27e55794215235261b7ab7c5180ea89ff67120c99dab40caf2d174009ed680`

- STROBE 横断面/观察性研究清单：
  - 本地 PDF：`data/policy/STROBE_checklist_cross-sectional.pdf`
  - SHA-256：`2690172164104eef0f6fa2cf35e47553bd507c75da6d11372bcd201cf991096a`

## 4. 未获得的数据（未填入正文数字）

- DOME%SHSNEED 183 国数据：DataCite DOI `10.57687/FK2/NKSJTS` 已识别（发布者 Tecnológico de Monterrey，发布日期 2025-02-24；描述明确含 1990–2022 年 183 国 DOME）。其两个文件 DOI 分别为 `10.57687/FK2/NKSJTS/4RMEO8`（`SHS_1990-2021 FINAL.tab`）与 `10.57687/FK2/NKSJTS/I3S8VF`（Codebook）。`datahub.tec.mx` 网页与 API 在 2026-12-06 的 19:11、19:13、19:16、19:38 四次尝试均返回 HTTP 500，错误原文为 `java.sql.SQLException: Error in allocating a connection. Cause: Connection to localhost:5432 refused`；Wayback Machine 查询亦被网络阻断。SHS 2.0 论文 Data sharing 指向的 Harvard Dataverse IAHPC 库已核查：目录仅 2 个数据集，完整下载 `SHS_1990-2021 FINAL.tab`（12,185,356 字节）及两份 codebook，表头无任何 DOME / DOME%SHSNEED / SHSNEED / morphine 字段。Zenodo、GitHub、期刊补充材料与 2017 附录亦未获得 183 国 DOME 文件。因此未下载国家级数据，未做收敛效度分析；DOME 方法论文表 3 的 19 个西欧基准国不能替代 183 国数据。
- INCB 未提交年度报告的逐国名单：INCB 年报仅给出 50 国未提交的汇总，公开技术表无逐国提交状态字段。
- 跨国可比的 2024 年曲马多消费数据：未找到官方公开数据；正文仅声明遗漏方向与偏倚，不构造数值情景。
- 合规边界数据：适用规则下未获得可直接用于论文的权威世界国界底图，故未生成 choropleth；图 1 仅采用散点、LOWESS 和 rug。

## 5. 复算命令

```bash
python extract_globocan_site_prev.py
python extract_incb_substances.py
python analyze_v3.py
python make_figure_v3.py
```

随机种子：20261206。所有输出位于 `results/v3_*.csv`、`results/v3_summary.json` 与 `results/figure1_v3_mismatch.png`。
