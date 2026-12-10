# 175个国家报告阿片类药物消费相对于模型化癌痛需求的不平等，以及无统计报表与报表为零的区分：一项横断面生态学研究


Hao Luo¹, Guangde Jiang¹, Wen He¹, Xinyan Lian¹, Juan He¹, Junyi Kuang¹, Yun Wang¹, Jie Wang¹, Ranxi Shu²

¹ The ChenJiaqiao Hospital of ShaPingba District of Chongqing (The Affiliated Hospital of Chongqing Medical and Pharmaceutical College)

² Shapingba Hospital affiliated to Chongqing University (Shapingba District People's Hospital of Chongqing)

Corresponding author: Ranxi Shu²; email: shuranxi@126.com

## 摘要

**背景** 癌痛常见，但阿片类药物消费集中于较富裕国家；官方报告也可能缺失。

**方法** 我们将GLOBOCAN 2024全癌种患病率和死亡率与国际麻醉品管制局（INCB）2024年消费数据相关联，纳入175个国家。采用已发表的DOME因子将六种阿片类药物的消费量换算为口服吗啡当量S-DDD（OME-SDDD；1单位=100 mg口服吗啡）。需求建模为癌痛病人年；基于死亡的指标为共同主要指标。我们按人类发展指数（HDI）组比较报告消费份额与需求份额，对缺失报表设定从零到地区中位数的边界，并采用地区聚类的9999次wild bootstrap推断。敏感性分析加入WHO卫生系统指标、其他已发表换算指南及以指南为依据的因子不确定性。

**结果** 极高HDI国家持有91.3%的报告消费和51.0%的需求（份额比1.79）；低HDI国家持有0.07%和2.9%（0.025；共同主要死亡分母下为0.013）。37个表观零报告国家中，23个无2024年统计报表，14个提交了零值；其中22个在2015—2023年间曾有阳性官方消费。在报告国内部，地区内log HDI与每病人年消费相关（138国；β=4.51；wild p=0.019），但校正WHO全民健康覆盖服务覆盖指数后关联减弱（β=1.65；wild p=0.363）。更换换算指南不改变分配不平等。

**结论** 在癌症归因比例于HDI组间同质的条件下，报告阿片类药物消费按发展水平分配不平等；组间特异归因比例会重新缩放比值，且无法由本数据识别。加入卫生系统覆盖指标作为协变量后HDI梯度减弱（非中介检验），而分配不平等不变。"报表缺失"与"报表为零"的区分是最明确的数据治理含义。

**关键词** 癌痛；阿片类药物；GLOBOCAN；INCB；DOME；健康公平；生态学研究

---

## 要点框

**本主题已知的信息**

- 国家层面的阿片类药物需求—消费比较已有长期历史，消费与发展水平和癌症死亡率相关。Clark等从癌症死亡估算吗啡需求；DOME提出口服吗啡当量可及性指标[6,7,8]。

**本研究新增的信息**

- 三项可核验的增量：（1）以GLOBOCAN 2024全癌种一年期患病率作为主要需求分母，并与分部位行之和核对；（2）依据INCB配套表区分无统计（STAT）报表与STAT报表为零的国家，仅将估计（EST）行作为背景；（3）与DOME兼容的换算，配以地区聚类的CR2推断、留一地区/留一国检验和9999次wild bootstrap。2026年12月9日的定向PubMed核查（见方法）未识别到结合这些要素的研究；此为定向核查，不能证明首创性。
- 全癌种行与分部位行之和完全相等（14,487,907病人年；总体及每个HDI组差额均为零）。不平等在不同供给篮子和两种需求定义下均持续存在。
- 在共同主要死亡分母下，极高HDI份额比为2.44，低HDI为0.013；排序未变。

**本研究可能对研究、实践或政策产生的影响**

- 统计系统应记录是否提交了报表，以免将报表缺失读作零使用。
- 在低消费地区，实际优先事项是报告能力与基础阿片类药物可及性；两者都应先经试点评估再推广。

---

## 1 引言

癌痛常见且可治疗，但阿片类镇痛药分布不均。2021年癌症相关严重健康相关痛苦估计约为1660万人[1,2]。

国家层面的阿片类药物需求—消费比较由来已久。Seya等比较了188个国家的需求与消费；Duthey和Scholten更新了充足性框架；Scholten等提出阿片类药物消费充足性（AOC）指数；DOME将报告数量换算为口服吗啡当量，以与严重健康相关痛苦比较[3-6,23]。Gilson等表明政府和卫生系统变量对可及性的解释超出人类发展水平[24]。Clark等从80%的癌症死亡估算晚期癌痛吗啡需求，并与INCB需求量和消费量比较[7]。Ju等和Hadjiat等记录了消费与发展、癌症死亡率和地区相关的格局[8,9]。换算选择亦有影响：Nielsen等和Svendsen等表明口服吗啡当量换算表与计量单位会改变比较结果[25,26]。Richards等使用2015—2017年INCB数量（mg/人）分析214个国家和地区，发现全球90%人口仅消费11%的受控阿片类药物[30]；该指标未与癌痛需求关联，也未区分报表缺失与零报表。

INCB表记录的是消费量，而非药物是否可供患者使用，亦非是否用于癌痛。因此我们使用三个不同术语：**消费**指INCB报表中记录的数量；**报告供给**指我们对所记录消费量进行DOME换算后的指标；**可及性**与**可获得性**（药物是否存在、患者能否获取）在本文中未测量。癌症归因比例无法由这些数据估计，本文不作此主张。

我们的三项增量为：全癌种需求分母、可审计的"报表缺失"与"报表为零"区分，以及显式传播19个地区聚类的推断。2026年12月9日通过E-utilities进行的定向PubMed新颖性核查使用以下检索式：("opioid"[Title/Abstract]) AND ("INCB"[Title/Abstract]) AND ("zero"[Title/Abstract])（1条结果，为2016年一般药物政策评论，已排除）、("opioid consumption"[Title/Abstract]) AND ("reporting status"[Title/Abstract]) AND ("cancer"[Title/Abstract])（0条）、("opioid"[Title/Abstract]) AND ("GLOBOCAN"[Title/Abstract]) AND ("HDI"[Title/Abstract])（0条），以及癌痛/GLOBOCAN/INCB/报告的联合检索式（0条）。此定向核查未识别到结合这些要素的研究，但非系统综述，不能证明首创性；故本文将这些工作描述为增量而非首次证明。

本分析为横断面生态学研究。它描述INCB报表记录的报告消费相对于模型化需求的分配；不测量治疗充足性、个体可及性、癌症特异性使用或因果效应。

---

## 2 方法

定义在估计前已固定，并记录于带时间戳的计划文件（`v10_analysis_plan.md`，SHA-256 `0beabb18264395175bee6347186c56ebf4de2421e1a8538dcd7a4b3a13dc59c8`）。本文使用"预先定义"而非"预先设定"，因为未创建前瞻性注册记录；该计划及归档脚本（`analyze_v7.py`，SHA-256 `5569fa8a49667c97465d5a9ee516c863753ffdaf615412eb3e6a2f195ddc236b`；`analyze_v9.py`，SHA-256 `033b8cb5a188ea592f195123e7c1587a278746b472f0631560fa3fb876a59d5e`）提供本地文件时间戳和哈希，但它们不等同于独立第三方时间戳。报告遵循STROBE和GATHER原则；核查清单收录于复现归档。预先定义计划之后新增的分析——人口加权WLS、疼痛比例边界梯度及图1坐标轴单位校正——均为同行评审期间补做，下文标注为修订期敏感性分析。

### 2.1 研究设计与样本

本研究为基于汇总公开国家数据的横断面生态学分析；未使用个体层面数据。GLOBOCAN 2024患病率和死亡率记录取自官方IARC API v3（`https://canapi.iarc.who.int/api/globocan/v3/2024/`）。主要分母采用全癌种记录（编码39，两性合计）；在排除聚合编码39和40后对分部位记录求和，仅用作交叉核对。国家估计与INCB 2024消费量及GLOBOCAN国家列表中的HDI值相匹配，后者复现联合国开发计划署《人类发展报告2023/24》数值（HDI参考年份2022）[27]。

186个GLOBOCAN国家中排除11个：10个无HDI值（法属圭亚那、法属波利尼西亚、瓜德罗普、关岛、朝鲜民主主义人民共和国、马提尼克、库拉索、新喀里多尼亚、波多黎各和留尼汪），以及加沙地带和约旦河西岸（无INCB匹配）。最终纳入175国：138国有阳性DOME篮子消费，37国为表观零报告。

### 2.2 需求定义

主要需求为GLOBOCAN 2024全癌种（编码39）一年期患病率×30.6%，即Snijders等报告的中重度疼痛合并比例（95% CI 26.9%至34.4%）[10]。单位为**模型化癌痛病人年**：在一年患病率窗口内处于中重度癌痛状态的人年数，而非随访期内不同个体的计数。相应的"任何疼痛"比例为44.5%（95% CI 41.1%至47.9%）。

共同主要需求指标遵循Clark等：0.8×癌症死亡（全癌种编码39，两性合计），同样以病人年表示[7]。其他构建方式包括20%、40%、50%和60%的疼痛比例，采用44.5%的三年期和五年期患病率，癌症大类的任何疼痛权重[11]，以及病例数×60 mg/天×90天的示例剂量—天数数量（低：30 mg×30天；高：120 mg×180天）。后者为数量比较，并非临床处方估计。

蒙特卡洛模拟采用5000次抽样（种子20261206）：疼痛比例取自截断正态分布，各国患病率取自基于分部位不确定区间求和的各国对数正态分布，剂量和疗程取自均匀区间。更新后的分析中，换算因子取自物质特异对数正态分布，其离散度以DOME、ANZCA和香港大学口服因子的实测范围确定（吗啡与氢吗啡酮为1.0；羟考酮1.33–1.50；可待因0.13–0.417；实测范围视为近似95%区间），仅对无同给药途径替代因子的哌替啶和芬太尼保留原±10%假设[13,29]。

### 2.3 供给定义

INCB 2024表以每百万居民每日S-DDD报告12种管制阿片类镇痛药的消费量，并附人口数及定义每种S-DDD的毫克量[12]。原始S-DDD值跨物质不可加。预先设定的指标采用具有已发表DOME因子的六种物质：哌替啶、可待因、吗啡、羟考酮、氢吗啡酮和芬太尼[6]。

对物质s：

`OME-SDDDpmpd_s = S-DDDpmpd_s ×（每S-DDD的mg数_s / 100 mg吗啡S-DDD）× DOME因子_s`。

因子为哌替啶0.25、可待因0.417、吗啡1、羟考酮1.33、氢吗啡酮5、芬太尼83.33。1个OME-SDDD定义为100 mg口服吗啡当量。年度报告消费量为OME-SDDDpmpd×人口（百万）×365；吨数为OME-SDDD/年÷10⁷。阿尔巴尼亚的吗啡24.7259 S-DDDpmpd给出24.7259×（100/100）×1.0=24.7259 OME-SDDDpmpd；全球总量为2,398,540,152 OME-SDDD/年（239.9吨）。

已记录量纲核查。DOME表1将因子定义为每毫克物质的口服吗啡当量毫克数，并作用于物质质量。上式中的质量项因此必需；删除它会使芬太尼放大83.33倍、可待因缩小至0.417倍。乘积"因子×每S-DDD的mg数/100"分别为：哌替啶1.0000、可待因1.0008、吗啡1.0000、羟考酮0.9975、氢吗啡酮1.0000、芬太尼0.5000，反映S-DDD的等效镇痛标定。按DOME公式1直接对数量计算得261.5吨；其中21.6吨来自6行INCB数据中数量与S-DDD字段相差1000倍以上的记录（例如巴林可待因133.145 kg对S-DDD反推0.007 kg）。剔除后为239.874吨，与本文数值相差0.008%。低+中HDI国家中，可待因与哌替啶合计仅占报告消费的13.9%。

DOME最初将换算因子应用于所采购的临床适宜阿片类药物；此处将因子应用于INCB记录的消费量，不施加适应证筛选。低+中HDI国家中，吗啡占56.0%，芬太尼占26.7%。分析了七种篮子：B0（全部六种）、B1（吗啡、羟考酮、氢吗啡酮、芬太尼）、B2（B0去芬太尼）、B3（去哌替啶）、B4（去可待因）、B5（去羟考酮）、B6（吗啡、羟考酮、氢吗啡酮）。美沙酮不在主要指标所用的12种物质镇痛药消费表中，但存在于INCB配套表：2024年STAT行108条、消费量67,740.8 kg（EST行155条、68,616.95 kg）。因无同给药途径的已发表DOME因子，且各指南或排除美沙酮、或采用不同基础的口服因子，未将其加入主要篮子。示例性非数据推导情景将低/中HDI曲马多设为DOME-6消费的0–100%时，极高HDI份额从91.3%降至90.7%，低HDI比值从0.025升至0.049，排序未逆转；曲马多未出现在INCB工作簿的任何工作表中，因此该情景只能限定方向，不能限定量级。

### 2.4 表观报告状态

表观报告状态由INCB 2025配套表推断[14]。`STAT`行为国家就某年某物质提交的统计报表；`EST`行为INCB对需求量的估计，不表明国家已报告。表观状态是基于STAT行的分类，并非对提交状态的法律认定。无2024年STAT行的国家归为"无统计报表"；有STAT行但所有INCB物质消费为零的国家归为"STAT零"。后一类14国中，六种非DOME物质也均为零。

三项核查支持该分类。第一，37个表观零报告国中，22个在2015—2023年间至少有一年STAT消费为阳性。第二，越南有6行2024年STAT记录，消费全为零但进口为正（可待因6025.201 kg、吗啡106.536 kg、芬太尼0.732782 kg、哌替啶34.545 kg），而巴基斯坦无2024年STAT行、有8行EST记录，2020—2023年STAT消费有少量正值。第三，误分类敏感性采用零至地区中位数区间：每个无STAT行的国家被赋予零与其所在GLOBOCAN地区报告国每病人年消费中位数之间的值。上界为情景假设，非观测消费。

### 2.5 统计分析

对HDI组g，报告消费份额比为：

`RSR_g =（该组报告消费 / 全球报告消费）/（该组需求 / 全球需求）`。

RSR=1表示某组消费份额等于需求份额，相当于全球平均的每病人年消费量；它不是治疗目标。在统一疼痛比例下，该参数从需求份额中抵消，这正是20–60%情景下比值不变的原因。在归因比例f下，有效比值为f×RSR；由于f无法识别，主要比较不假设任何单一归因。该比较将f与合并疼痛比例30.6%视为在HDI组间同质；若二者存在组间系统差异，组比值将分别按f_g/f或p_g/p重新缩放，而这两者均无法由现有数据识别，故本文比值以此同质性假设为条件。为用已发表数值界定疼痛比例部分的假设，将Snijders等的95% CI端点（26.9%和34.4%）按两个相反单调梯度分配给四个HDI组；这些情景并非实测的HDI特异患病率。全球示例数量比（消费除以60 mg×90天×病人年）为10.0，因此RSR×10将消费表示为该基准需求量的百分比（例如0.025对应24.5%，而非2.5%的需求满足率）。

预先定义的阳性报告国模型为：

`log（每病人年报告OME-SDDD）= β0 + β1 log(HDI) + 地区固定效应 + ε`，

按GLOBOCAN地区计算CR1和CR2聚类稳健标准误，采用配对聚类bootstrap百分位区间（2500次重抽样），以及带Rademacher权重的wild cluster bootstrap（9999次）。主要模型以国家为推断单位而等权；人口加权仅作敏感性，因为中国与印度合计约占人口权重37%。同地区固定效应的人口加权WLS见3.4节。次要模型加入log疼痛患病率和log人口，使用offset等价设定，以及无约束log消费模型。Cook距离和DFBETA用于识别影响点；报告排除乍得和五个最大|DFBETA|观测的模型及无固定效应对照。留一地区（19次重拟合）和留一国（138次重拟合）评估聚类敏感性。由于地区效应吸收了地区间差异，β1是报告国内的地区内关联。

两部分模型将阳性报告状态的logit模型与阳性部分模型结合。其log HDI系数以SE和p值报告。平均边际效应（AME）为175国中log HDI升高0.1（HDI升高10.5%）时预测概率变化的均值，按各国[logit^-1(eta_i + β×0.1) − logit^-1(eta_i)]求平均，其他协变量取观测值；同时给出原始HDI尺度上HDI升高0.1的AME。系数在log优势比尺度上，本身不是概率变化。预测概率为HDI固定为0.4、0.6或0.8、其他协变量取观测值时175国的平均预测。这三个量相关但不同：系数以log优势比计，AME为平均概率差，预测为样本平均概率。

卫生系统敏感性采用WHO全球卫生观察站OData API的两个指标：全民健康覆盖服务覆盖指数（SDG 3.8.1；`UHC_INDEX_REPORTED`）和每万人医师数（`HWF_0001`）。对每个ISO3代码选取2000—2024年间最新数值，因此未使用暴露期之后的年份；两个指标均覆盖全部138个报告国，数据年份中位数为2023年[28]。将其分别及同时加入主要地区固定效应模型。因两者与log HDI高度相关（r=0.92和0.89），所报系数为条件关联而非独立效应。

多指南换算敏感性将吗啡、羟考酮、氢吗啡酮和可待因的口服因子替换为ANZCA PM01附录2（2021年6月）及香港大学疼痛中心换算表中的已发表数值[13,29]。哌替啶和芬太尼保留DOME因子，因为上述指南仅提供注射或透皮因子，与每S-DDD毫克数换算不同基准；港大表未列氢吗啡酮，该情景中保持其DOME值不变。

Spearman和偏秩相关采用5000次bootstrap重抽样；HDI份额采用2500次国家重抽样。2021年癌症相关严重健康相关痛苦核查来自IAHPC资料库镜像[15]。人均GDP仅作探索。分析日期ATLANTES 2025国家层面指标无法公开获取，未纳入模型。

---

## 3 结果

结果围绕匹配样本、分母核查、HDI分配、回归核查和图1展开。

### 3.1 样本与表观报告状态

175国中，138国有阳性DOME篮子消费，37国为表观零报告，对应149,411模型化癌痛病人年（占样本需求的3.37%）。其中23国无2024年STAT报表（60,118病人年），14国有STAT报表但消费为零（89,293）；后者中无一有阳性非DOME值。低HDI国家占37个表观零报告中的17个（10个无报表、7个STAT零）。37国中有22国在2015—2023年间至少有一年STAT消费为阳性。

**表1. 匹配样本与表观报告状态**

| 类别 | 国家数 | 模型化病人年 | 占样本需求份额 | 2015—2023年曾阳性STAT |
|---|---:|---:|---:|---:|
| 完整匹配样本 | 175 | 4,433,300 | 100.0% | 不适用 |
| DOME篮子阳性消费 | 138 | 4,283,889 | 96.6% | 不适用 |
| 表观零报告 | 37 | 149,411 | 3.37% | 37中22 |
| 无2024年STAT报表 | 23 | 60,118 | 1.36% | 23中11 |
| STAT报表、消费为零 | 14 | 89,293 | 2.01% | 14中11 |

合计经四舍五入；份额使用未舍入值。

**表2. 两个示例国家的行级证据**

| 国家 | 2024年STAT行数 | 2024年STAT消费 | 其他2024年记录 | 既往STAT证据 |
|---|---:|---|---|---|
| 越南 | 6种物质 | 六种均为零 | 2024年进口为正（可待因6025.201 kg、吗啡106.536 kg、芬太尼0.732782 kg、哌替啶34.545 kg）；44行EST | 2020—2022年STAT消费阳性（吗啡65.212、100.986和22.065 kg） |
| 巴基斯坦 | 无 | 未报告 | 8行2024年EST | 2020—2022年STAT消费阳性（吗啡0.374和0.002 kg、哌替啶3.498 kg、芬太尼0.008–0.019 kg） |

EST行为INCB估计值，非国家报告；两国说明不同的表观状态。数值直接取自INCB配套工作簿。

### 3.2 需求、供给与分母核查

主要需求为4,433,300模型化癌痛病人年（以指南实测离散度确定因子时，蒙特卡洛95% UI为3,857,726至5,035,726；原±10%假设下为3,892,776至4,983,162）。全癌种行（编码39，两性合计）一年期患病率合计14,487,907病人年，与175国中每个国家及每个HDI组的分部位行之和完全相等；因此主要分母无需分部位求和校正。20–60%疼痛比例情景产生2,897,581至8,692,744病人年，份额比不变。

共同主要死亡分母为0.8×9,689,003例癌症死亡=7,751,202病人年。其需求份额为5.57%（低）、14.53%（中）、42.45%（高）和37.45%（极高）；相应份额比为0.013、0.041、0.189和2.438。与主要分母相比，需求份额秩相关为0.98，每病人年消费秩相关为0.99。

与DOME兼容的消费为2,398,540,152 OME-SDDD/年。示例60 mg×90天需求量为239,398,175 OME-SDDD/年，全球数量比为10.0（低、高情景为60.1和2.5）。该比率比较总量：分子含所有适应证的消费，分母为模型化疼痛数量。12种物质原始S-DDD总和为5,427,896,691 S-DDD/年（以标称单位计为DOME总量的2.26倍），因S-DDD跨物质不可加，仅作描述性报告。

**表3. 不同DOME产品篮子下的报告阿片类药物总消费**

| 篮子 | 纳入物质 | 年度OME-SDDD | 极高份额 | 极高RSR | 低RSR | 与B0的排序ρ |
|---|---|---:|---:|---:|---:|---:|
| B0 主要 | 六种DOME物质 | 2,398,540,152 | 91.30% | 1.789 | 0.0245 | 1.00 |
| B1 癌症相关代理 | 吗啡、羟考酮、氢吗啡酮、芬太尼 | 2,353,109,053 | 92.59% | 1.814 | 0.0211 | 0.99 |
| B2 去芬太尼 | 五种物质 | 1,472,592,574 | 90.48% | 1.773 | 0.0253 | 0.93 |
| B3 去哌替啶 | 五种物质 | 2,391,812,587 | 91.43% | 1.792 | 0.0228 | 1.00 |
| B4 去可待因 | 五种物质 | 2,359,836,618 | 92.45% | 1.811 | 0.0229 | 0.99 |
| B5 去羟考酮 | 五种物质 | 1,495,910,993 | 90.37% | 1.771 | 0.0393 | 0.99 |
| B6 三物质核心 | 吗啡、羟考酮、氢吗啡酮 | 1,427,161,475 | 92.57% | 1.814 | 0.0197 | 0.92 |

B0中，极高HDI消费构成为芬太尼39.2%、羟考酮38.3%、吗啡13.3%、氢吗啡酮8.7%、可待因0.38%、哌替啶0.14%。去除单个物质后排序不变（极高RSR 1.77–1.81；低RSR 0.020–0.025）。

### 3.3 HDI分配、边界与归因

**表4. 按HDI分组的需求份额、报告消费份额与份额比**

| HDI组 | 国家数 | 主要需求份额 | 共同主要死亡需求份额 | 消费份额（零–中位边界） | RSR主要（95% CI；边界） | RSR共同主要 | RSR×10（占基准需求量%） |
|---|---:|---:|---:|---:|---:|---:|---:|
| 低 | 33 | 2.9% | 5.57% | 0.07%（0.07–0.26%） | 0.025（0.007–0.067；0.089） | 0.013 | 24.5% |
| 中 | 38 | 9.6% | 14.53% | 0.60%（0.60–0.62%） | 0.062（0.036–0.186；0.065） | 0.041 | 62.2% |
| 高 | 42 | 36.5% | 42.45% | 8.03%（8.03–8.22%） | 0.220（0.092–0.585；0.225） | 0.189 | 220% |
| 极高 | 62 | 51.0% | 37.45% | 91.30%（90.90–91.30%） | 1.789（1.226–3.031；1.781） | 2.438 | 1789% |

在修订期新增的两个边界性疼痛比例梯度情景中（同行评审期间补做，不在预先定义计划内），低HDI组RSR为0.020–0.030，极高HDI组为1.71–1.90；统一30.6%假设下分别为0.025和1.789，排序与分配不平等结论未变。Bootstrap区间采用2500次国家重抽样。边界将缺失STAT报表赋予零与其所在地区报告国每病人年消费中位数之间；它们是情景端点，非观测值。RSR×10将份额比换算为示例需求量百分比：0.025为该基准数量的24.5%，而非2.5%的治疗覆盖率（释义见4.4节）。

表观零报告国的HDI中位数低于阳性报告国（0.568对0.773），需求中位数也较小（1152对4279病人年）；37国中17个为低HDI，而138个阳性报告国中为16个。将22个既往STAT阳性的国家赋予地区中位数后，极高HDI份额为90.97%，低HDI RSR为0.078；将全部37个缺失报表赋予地区中位数后为90.90%和0.089。两种情景下排序均未变。

没有任何可行的归因比例能使低、中、高HDI组的比值达到份额相等：f需分别为40.8、16.1和4.5。在f=1（将全部报告消费归因于癌症）时，四组比值仍为0.025、0.062、0.220和1.789，因此在最宽松的归因假设下分配仍不平等。

### 3.4 回归、聚类核查与两部分模型

在138个阳性报告国中，预先定义的地区固定效应模型给出log HDI的β=4.51（CR1 SE 1.24；CR2 SE 1.37；聚类p低于0.001；9999次wild p=0.019；配对聚类95% CI 1.70至7.29；R²=0.606）。模型以国家为观测单位且未做人口加权。wild bootstrap采用零假设下的重中心分布，其95%零参考范围为−3.94至3.88，与配对聚类百分位置信区间构造不同，均提示19个聚类下精度有限。排除乍得得β=5.44，排除五个最大|DFBETA|观测得5.27，无固定效应对照为5.68。留一地区重拟合β范围为4.04至5.45（排除西非时最小）；留一国重拟合为4.21至5.44。修订期补做的人口加权WLS采用相同地区固定效应，给出β=5.64（CR1聚类SE 1.40；p<0.001；95% CI 2.89至8.39），说明地区内梯度不依赖国家等权。

地区构成：报告国覆盖19个地区，每地区2至16国；澳大利亚/新西兰、美拉尼西亚和北美各2国，无单国地区。完整样本中唯一的单国地区为大洋洲，该地区无阳性报告国。四个地区的地区内HDI标准差低于0.03，中位数为0.071。log疼痛患病率无独立关联（β=0.11；p=0.79）。无约束模型给出log HDI 5.03和log需求0.78，方差膨胀因子为12.23和11.27；探索性人均GDP补充很小（ΔR²=0.013；p=0.21）。

**表5. 阳性报告国中的模型**

| 模型 | 关键项 | 估计值 | 推断 | 解读 |
|---|---|---:|---|---|
| 主要地区FE log-log | log HDI | 4.51 | CR2 SE 1.37；wild p=0.019 | 地区内关联 |
| 主要地区FE log-log | log疼痛患病率 | 0.11 | 聚类p=0.79 | 机械需求项 |
| offset等价 | log HDI | 4.51 | 聚类p低于0.001 | 与主要模型代数等价 |
| 排除乍得 | log HDI | 5.44 | 聚类p低于0.001 | 去除影响点 |
| 排除五个最大DFBETA | log HDI | 5.27 | 聚类p低于0.001 | 去除影响点 |
| 无地区固定效应 | log HDI | 5.68 | 聚类p低于0.001 | 地区间与地区内对照 |
| 无约束 | log HDI；log需求 | 5.03；0.78 | p=0.006；p=0.026 | 探索性；共线性 |
| 两部分报告模型 | log HDI（logit） | 5.43 | p=0.009 | 仅为报告状态部分 |
| 加入WHO全民健康覆盖指数 | log HDI | 1.65 | CR2 SE 2.11；wild p=0.363 | 加入UHC后减弱；非中介检验 |
| 加入WHO每万人医师数 | log HDI | 4.62 | CR2 SE 1.64；wild p=0.030 | 无实质变化 |
| 同时加入两个WHO指标 | log HDI | 1.78 | CR2 SE 2.18；wild p=0.353 | 加入UHC后减弱；非中介检验 |
| 人口加权WLS | log HDI | 5.64 | CR1聚类SE 1.40；p<0.001；95% CI 2.89–8.39 | 敏感性；中国与印度约占人口权重37% |

两个WHO指标均覆盖全部138个报告国。加入全民健康覆盖服务覆盖指数使log HDI系数下降63.5%，wild bootstrap显著性消失；该指标自身系数为每指数点0.048（p=0.017）。加入每万人医师数后HDI系数为4.62（wild p=0.030），医师数本身不显著（p=0.80）。同时加入两者时系数为1.78（wild p=0.353）。这些指标与log HDI高度相关（r=0.92和0.89），因此所报为条件关联而非独立效应；份额比不依赖回归，故协变量校正不改变分配不平等本身。

两部分模型中，log HDI的优势比系数为5.43（p=0.009）。平均边际效应（AME）为0.052（概率尺度）：即175国中log HDI每升高0.1（HDI升高10.5%）时预测概率变化的均值，可复算为各国[logit^-1(eta_i + 5.43×0.1) − logit^-1(eta_i)]的平均；它不是任一HDI水平处的点效应（HDI=0.8处点效应约为0.04，因logit联系非线性且国家分布并非集中于该值）。175国HDI中位数为0.734（四分位距0.592–0.848；范围0.380–0.967），138个报告国中位数为0.772（四分位距0.663–0.879），这解释了两者为何可同时成立。在原始HDI尺度上，HDI每升高0.1的AME为0.079。将log HDI固定为log(0.4)、log(0.6)、log(0.8)、其他协变量取观测值时，HDI为0.4、0.6和0.8的平均预测概率分别为0.51、0.77和0.91。这些是其他协变量取观测值时的样本平均预测，与该log优势比系数一致，但不能由该系数直接作用于单一参照国得到。外部SHS核查与模型化需求秩相关ρ=0.96（p< 0.001），仅作排序核查[15]。

**表6. 已发表指南因子敏感性（口服可比物质）**

| 指南 | 年度OME-SDDD | 吨 | 极高份额 | 低RSR | β log HDI | wild p |
|---|---:|---:|---:|---:|---:|---:|
| DOME主要 | 2,398,540,152 | 239.9 | 91.30% | 0.0245 | 4.51 | 0.019 |
| ANZCA | 2,487,276,119 | 248.7 | 92.12% | 0.0223 | 4.68 | 0.018 |
| 香港大学 | 2,489,132,404 | 248.9 | 92.07% | 0.0224 | 4.66 | 0.018 |

采用ANZCA与香港大学的已发表口服因子后，总量由239.9吨升至248.7和248.9吨，极高HDI份额由91.30%升至92.12%和92.07%，低HDI比值仍为0.0223–0.0224。地区内系数分别为4.68和4.66，wild p为0.018，分配不平等及其方向均未改变。以指南实测离散度为基础的蒙特卡洛供给／需求数量比区间为2.99至31.89（中位数7.73），原假设下为3.03至30.33（中位数7.84）。

### 3.5 图1

图1展示阳性报告国中每10万人口模型化癌痛病人年对每人年度OME-SDDD（面板A）、HDI对每病人年OME-SDDD（面板B），以及按HDI分组的表观报告状态（面板C）。修订期间，面板A按need_primary/(人口百万数×10)及ome_sdddpmpd×365/10⁶重算，遵循INCB对每百万居民每日S-DDD的定义与GLOBOCAN人口；全球均值约为每10万人58病人年和每人每年0.31 OME-SDDD。面板B保留每病人年指标；实测最大值为3,196 OME-SDDD（按每OME-SDDD 100 mg计为320 g口服吗啡当量），对数轴刻度是轴标签而非观测值。表观零报告国不被赋予供给值，也不出现在面板A和B。面板A和B的y轴使用log10尺度。LOWESS跨度为0.65，95%带基于400次bootstrap，曲线仅作描述。面板C标注各状态类别的国家数，并用灰度纹理保证可读性。

**图1.** 175个国家的报告阿片类药物消费与表观报告状态。A和B显示138个阳性报告国；C显示37个表观零报告国：23个无2024年STAT报表，14个有STAT报表但消费为零。面板A采用人口标准化单位；面板B为每模型化癌痛病人年，而非每人。

![图1](C:/Users/63509/WorkBuddy/2026-11-29-20-37-57/gbd_globocan/results/figure1_v14_corrected_units.png)

---

## 4 讨论

以下解读将观测到的分配格局与数据对归因和政策所能支持的范围区分开来。

### 4.1 主要发现

极高HDI国家持有91.3%的报告阿片类药物消费（缺失报表边界下90.90–91.30%）和51.0%的模型化需求，而低HDI国家持有0.07%（最高0.26%）和2.9%。共同主要死亡分母下极高HDI份额比为2.44，低HDI为0.013。在地区内及报告国中，log HDI与每病人年消费相关（β=4.51；wild p=0.019），所有留一重拟合均为正值。该梯度依赖模型设定：将WHO全民健康覆盖服务覆盖指数作为协变量加入后β降至1.65（wild p=0.363），而每万人医师数使其保持在4.62（wild p=0.030）。这些是高度共线协变量下的条件关联，不构成中介证据。分配不平等在这些校正及三套已发表换算因子下均稳定[13,29]。

即使在f=1（将所有记录消费归因于癌症）时分配仍不平等。由于INCB数据不含适应证字段，癌症份额无法估计；结果应解读为报告消费相对于模型化需求的不平等分配。表观零报告集中于较低HDI地区，且多数此前数年有阳性提交记录。

### 4.2 与既往研究的关系

本研究扩展而非取代需求—消费文献。Seya、Duthey和Scholten使用一般疼痛需求或高HDI消费基准，AOC指数将高HDI消费设为100[3-5,23]。DOME引入口服吗啡当量及多症状分母[6]，Gilson等识别了超出HDI的卫生系统和政府相关因素[24]。Richards等使用2015—2017年INCB mg/人数据分析214个国家和地区，报告了同样的总体不平等[30]；其指标未与癌痛需求关联，也未区分STAT提交状态，故一致但不可直接比较。Clark等使用基于死亡的晚期癌症需求估计[7]，而我们的主要分母覆盖一年窗口内带癌生存的病人年；两者回答不同问题但产生相同的地理排序。Ju等和Hadjiat等记录了发展与地区格局[8,9]，Nielsen等和Svendsen等表明换算选择会改变比较[25,26]。全癌种行核查、STAT/EST区分和19个地区的聚类稳健推断是具体增量。

### 4.3 报告状态与政策含义

报表缺失与提交零值是不同的观测。37个表观零报告国中有22个此前STAT消费为阳性；越南2024年STAT报表记录消费为零但进口为正。这些观测反对将表观零解读为已确认的无使用。配套表未提供法律上的提交状态清单，边界应视为情景。

由此得出两项行动。第一，数据保管方应发布国家层面状态字段，区分无报表、提交零值和阳性低消费；这利用现有数据，可降低报表缺失被当作零使用的风险。第二，在低消费地区，卫生部和资助方应试点报告能力与基础阿片类药物可及性，成效应以可解读的报告信号和实测可及性来判断。Rosa等将政策目标界定为在扩大可及性的同时避免过度使用[16]，报告状态字段可支持这一目标，但不等于治疗充足性。全球姑息治疗排名与WHO可操作指标集提供系统层面背景，但不划分INCB提交状态[19,20]。中国与巴基斯坦的国家层面研究说明总量消费不能代替疼痛控制：一项考察临终关怀与姑息治疗中的阿片政策一致性[21]，另一项考察晚期癌症疼痛控制充分性[22]。由于缺乏可比较的官方国家层面成本数据，本文不提供成本估计；推广前应先评估。

### 4.4 份额比的解读

RSR=1是全球平均份额参照，而非临床充足性阈值。全球示例数量比为10.0，因此RSR 0.025相当于基准需求量的24.5%，而非2.5%的治疗覆盖；分子还包含非癌症消费。对共同疼痛比例的不变性源于该比值的构造，并非经验稳健性发现。实质性核查是共同主要死亡分母、替代篮子和缺失报表边界。结果支持以共同归因比例为条件的分配性解读：即使完全归因于癌症，较低HDI组仍远低于份额相等；组间特异归因比例会重新缩放比值，且无法由本数据估计。

### 4.5 局限性

癌痛需求为模型化，30.6%合并比例可能无法推广至不同国家、分期或卫生系统；443万为模型化病人年数量。INCB消费统计存在已知效度局限，包括芬太尼高估和可待因低报[17,18]，且不记录适应证或剂型。曲马多未出现在INCB工作簿任何工作表中，其情景仅界定方向；美沙酮存在于配套表但无同给药途径的DOME因子，二者均未加入主要篮子。不同指南的换算因子不唯一；ANZCA与港大敏感性覆盖四种口服物质，哌替啶和芬太尼因指南采用不同给药途径而保持DOME值。表观状态为STAT行代理，插补值非观测消费。仅19个地区可用于聚类；采用CR2和wild bootstrap推断，但地区层面精度仍有限。主要回归为报告国内的地区内关联，二元报告部分不区分未提交与真实零使用。份额比比较假定合并疼痛比例与癌症归因比例在HDI组间同质；组间差异会重新缩放比值。3.3节的边界梯度在已发表CI端点内量化了这种缩放，但不存在实测的HDI特异汇总比例。HDI、癌症负担和人口在结构上相关；加入WHO指标未消除这一点。主要回归以国家为推断单位而等权，人口加权敏感性给出更大系数；仅19个地区聚类，精度有限[24,28]。蒙特卡洛区间依赖分布假设，但因子离散度现已依据实测指南范围确定（哌替啶与芬太尼除外）。未纳入分级统计地图，因为离线资料中缺少符合适用制图规则、权威且已获授权的边界数据。最后，生态学设计不支持个体因果或治疗充足性主张。

---

## 5 结论

在175个国家中，报告的阿片类药物消费相对于模型化癌痛病人年分配极不平等，表观零报告集中于低HDI地区。报告国内的地区内HDI关联经聚类稳健、影响点和留一检验后仍存在，但在加入卫生系统服务覆盖指数作为协变量后减弱；此为条件关联，既非中介检验，也非因果梯度。在共同主要死亡分母、替代换算因子下，以及即使将全部报告消费归因于癌症时，不平等仍持续。最明确的含义是区分"报表缺失"与"提交零值"，并试点报告能力与基础阿片类药物可及性；政策应经评估，而非从横断面排序中推定。

---

## 声明

**伦理批准** 不需要；本研究仅使用汇总的、公开的、去标识化国家数据。

**患者与公众参与** 本研究的设计、实施、报告或传播过程中没有患者或公众成员参与。

**作者贡献** 罗豪主要负责研究构思与设计、公开数据获取与整理、统计分析、结果解释、初稿撰写与关键修订，并批准最终版本。其余署名作者主要协助完成数据获取与整理、统计分析、初稿撰写与关键修订。所有作者均批准最终版本。

**资助** 本研究未接受外部资助。

**利益冲突** 作者声明无利益冲突。

**保证人** Ranxi Shu为本研究的保证人，对研究实施与内容承担全部责任。

**数据可得性** GLOBOCAN 2024数据取自IARC API v3；INCB 2024物质及配套表数据取自官方INCB文件；疼痛比例来自所引出版物；替代因子来自ANZCA 2025；SHS数据来自所引IAHPC镜像。来源URL、访问日期和SHA-256校验和见`gbd_globocan/results/v9_provenance.md`。V10与V11的脚本、表格、JSON输出、分析计划、图、核查清单及provenance已存入GitHub版本化仓库（https://github.com/luohao-cqcjqyy/opioid-supply-cancer-pain-need-v11-repro），并在Zenodo首次归档（V11 DOI: 10.5281/zenodo.25032541）。同行评审期间校正了图1坐标轴单位并新增两项敏感性分析；这些修订期文件（`make_figure_v14.py`、`analyze_v14_sensitivity.py`、`v14_figure1_unit_audit.json`、`v14_weighted_regression.json`、`v14_pain_gradient.csv/json`）及最终V15稿件源文件已纳入两处存档的更新版本（GitHub仓库；Zenodo DOI: 10.5281/zenodo.25050328；https://doi.org/10.5281/zenodo.25050328；概念DOI: 10.5281/zenodo.25032540）。两处存档均附MANIFEST.sha256及说明执行顺序的README。在固定随机种子下重跑所列脚本可复现V10/V11及V14结果。

---

## 参考文献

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

## 数据与代码可得性

见上文声明中的数据可得性说明。来源URL、访问日期和SHA-256校验和见`gbd_globocan/results/v9_provenance.md`；WHO API的provenance见`v11_who_sources.json`。GitHub仓库与Zenodo记录保存V10/V11数据包（`analyze_v10.py`、`analyze_v11.py`、全部`v10_*`与`v11_*`输出、`v10_analysis_plan.md`、V10图、核查清单及provenance），并包含修订期V14图与敏感性文件，详见声明中的数据可得性段落。
