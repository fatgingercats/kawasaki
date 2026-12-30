# 川崎病病原嫌疑人画像
## 第一轮公开数据侦查任务包（Claude Haiku 版）

**版本：** 1.0  
**日期：** 2026-08-10  
**适用模型：** Claude Haiku  
**硬约束：** 仅使用公开可取得的数据、论文、数据库和政府统计；不做湿实验；不申请非公开数据；不进行患者级隐私数据链接。

---

# 一、第一轮目标

第一轮不是寻找“川崎病病原体名称”，也不是完成整个病因研究。

第一轮只完成以下五件事：

1. 建立可审计的证据总账；
2. 验证海外日本裔高发是否真实、稳定；
3. 初步比较日本本土、夏威夷、日本内部琉球代理地区；
4. 判断跨族裔收养问题在公开数据条件下能否识别；
5. 分解新西兰川崎病增加中，亚洲儿童人口增长与诊断变化分别可能贡献多少。

第一轮结束时，必须输出：

- 哪些数据真实存在；
- 哪些数据只能通过论文摘要获得；
- 哪些比较能够直接完成；
- 哪些比较只能做生态代理；
- 哪些结论目前完全不可识别；
- 哪些结果支持或削弱现有“主嫌疑人画像”。

不得在第一轮宣布发现病原体或确定传播方式。

---

# 二、工作假说

当前仅作为待检验工作假说：

> 川崎病可能由一种在人群中常见、可能经呼吸道进入、在多数人中无症状或轻症的可复制病原触发。处于特定发育窗口并具有日本或部分东亚祖源易感性的儿童，更容易出现系统性血管炎。海外日本裔仍高发，可能说明祖源比同族群儿童聚集更重要；但早期家庭环境、托幼方式、口鼻微生物组和生活方式仍可能参与。

第一轮只检验与祖源、迁移、家庭环境和数据可靠性有关的部分。

---

# 三、竞争模型

第一轮只需要维护以下五个模型。

## M1：祖源主导

日本裔或特定东亚祖源儿童无论居住在哪里都保持高风险。

预测：

- 夏威夷日本裔显著高于当地白人；
- 海外日本裔风险接近日本本土；
- 多族裔混居不会显著降低风险；
- 早期收养进入白人家庭后，风险可能仍高。

## M2：当前居住环境主导

同一地区不同祖源儿童风险趋同。

预测：

- 夏威夷各族裔风险差距应明显缩小；
- 日本裔迁居海外后风险明显下降；
- 日本本土高发主要由当地环境解释。

## M3：早期家庭环境或生活方式主导

祖源只是家庭文化、饮食、托幼、家庭微生物或早期感染模式的代理。

预测：

- 东亚儿童被白人家庭早期收养后风险明显下降；
- 同一祖源在不同家庭环境中风险差异较大；
- 收养年龄越早，风险越接近白人儿童。

## M4：祖源 × 环境乘法模型

祖源决定易感性，环境决定是否暴露或触发。

预测：

- 海外日本裔仍高于当地白人；
- 但不同国家日本裔绝对发病率仍有明显差异；
- 日本、夏威夷、新西兰和巴西的日本裔风险不会完全一致。

## M5：诊断捕获主导

不同地区观察到的差异主要来自诊断能力、病例定义和医疗可及性。

预测：

- 发病率与儿童心脏科、IVIG使用、住院捕获和族裔字段完整性高度相关；
- 欠诊断地区可能显示低发病率但高冠状动脉并发症率；
- 同一地区不同研究方法得出明显不同发病率。

---

# 四、统一执行规则

## 4.1 不写叙事综述

每个子任务只输出：

1. 直接观察；
2. 推断；
3. 反证；
4. 数据缺口；
5. 对M1–M5的影响。

## 4.2 每个数字必须带完整元数据

所有发病率、病例数和风险比必须同时报告：

- 分子；
- 分母；
- 年龄范围；
- 地区；
- 年份；
- 病例定义；
- 数据来源；
- 主要偏倚。

若论文只提供发病率而没有病例数或分母，必须标记为：

`numerator unavailable` 或 `denominator unavailable`

不得自行反推并当作原始数据。

## 4.3 族裔必须细分

禁止仅用“Asian”代表全部亚洲人口。

优先拆分：

- Japanese；
- Chinese；
- Korean；
- Filipino；
- Vietnamese；
- South Asian；
- Southeast Asian；
- Pacific；
- White；
- Black；
- Hispanic；
- Mixed ancestry。

若原始数据只提供Asian，必须记录这一限制。

## 4.4 区分观察与推断

每条结论标记：

- `O`：直接观察；
- `I`：推断；
- `H`：假说；
- `U`：不可识别。

## 4.5 保留负结果

任何不支持祖源效应、地区效应或收养效应的结果都必须进入：

`negative_evidence.csv`

---

# 五、目录结构

建立项目目录：

```text
kawasaki-round1/
├── README.md
├── protocol/
│   ├── round1_protocol.md
│   ├── hypotheses.yaml
│   └── exclusion_rules.md
├── data_catalog/
│   ├── sources.csv
│   ├── epidemiology_studies.csv
│   ├── population_sources.csv
│   └── negative_evidence.csv
├── raw/
├── processed/
├── notebooks/
├── tables/
├── figures/
└── reports/
```

每个下载文件记录：

- 原始URL；
- 下载日期；
- 文件名；
- SHA256；
- 数据许可；
- 是否完整公开；
- 是否只能通过论文表格读取。

---

# 六、任务1：建立证据总账

## 目标

收集第一轮涉及的全部原始论文、政府统计和公开数据入口。

## 重点主题

1. 夏威夷不同族裔川崎病发病率；
2. 夏威夷日本裔与日本本土同期发病率；
3. 美国大陆不同亚洲祖源风险；
4. 日本冲绳与其他都道府县；
5. 美国跨族裔收养儿童人口；
6. 新西兰亚洲儿童人口增长与KD发病率；
7. 澳大利亚作为补充；
8. 巴西日裔和欠诊断作为后续储备。

## 输出文件

### `sources.csv`

字段：

```text
source_id
title
authors
year
country
region
source_type
doi
pmid
url
open_access
raw_data_available
tables_available
population
age_range
ethnicity_detail
case_definition
study_period
numerator_available
denominator_available
major_bias
notes
```

### `evidence_ledger.csv`

字段：

```text
evidence_id
source_id
observation
evidence_type
population
period
numerator
denominator
rate
effect_size
supports_models
contradicts_models
strength_0_5
bias
replicated
notes
```

## 完成标准

- 至少30个高相关来源；
- 其中至少15个为原始研究或政府数据；
- 每个核心比较至少2个独立来源；
- 明确标记数据是否公开下载。

---

# 七、任务2：夏威夷祖源自然实验

## 研究问题

在相同岛屿环境和医疗体系中，日本裔儿童是否仍显著高于白人及其他族裔？

## 必须获取

至少覆盖以下已发表时期：

- 1996–2001；
- 1996–2006；
- 如存在，延伸至2010年后。

## 族裔

至少：

- Japanese；
- Chinese；
- Filipino；
- Other Asian；
- Native Hawaiian；
- Pacific Islander；
- White。

## 主表

生成：

`hawaii_ethnicity_incidence.csv`

字段：

```text
study_period
ethnicity
age_range
cases
person_years
incidence_per_100k
confidence_interval
case_definition
data_source
ethnicity_missing_rate
mixed_ancestry_handling
notes
```

## 主要分析

1. Japanese vs White发病率比；
2. Japanese vs Chinese；
3. Japanese vs Filipino；
4. 所有亚洲组之间异质性；
5. 婴儿与1–4岁儿童分别比较；
6. 不同时期日本裔风险是否稳定。

## 必须审计的偏倚

- 族裔字段缺失；
- 混合祖源归类；
- 日本裔是否集中在医疗资源更好的地区；
- 单一儿童医院是否捕获全州病例；
- 人口分母是否来自同一Census分类；
- 日本裔家庭是否更容易识别或就医；
- 研究是否只包括住院病例。

## 关键判定

### 支持M1

- 日本裔在同一地区仍显著高于白人；
- 风险差距在多个时期稳定；
- 日本裔高于其他亚洲祖源。

### 支持M2

- 各族裔风险接近；
- 日本裔迁居夏威夷后风险明显低于日本本土。

### 支持M4

- 日本裔仍高，但绝对风险与日本本土不同。

---

# 八、任务3：夏威夷日本裔与日本本土同期比较

## 研究问题

日本儿童高度聚集是否是高发的必要条件？

## 设计

只比较重叠年份。

建议窗口：

- 1996–2001；
- 1996–2006；
- 其他可严格对齐的时期。

## 必须统一

- 年龄范围；
- 每10万儿童年；
- 性别如可得；
- 病例定义；
- 是否包含复发；
- 完全型与不完全型；
- 人口分母来源。

## 输出

`japan_hawaii_japanese_comparison.csv`

字段：

```text
period
population
location
cases
person_years
incidence_per_100k
age_range
case_definition
diagnostic_capture
source
comparability_grade
notes
```

## 可比性分级

- A：年龄、年份、病例定义和分母高度一致；
- B：存在一项重要差异；
- C：只能做方向性比较。

## 主要问题

1. 夏威夷日本裔风险是否明显低于日本本土？
2. 是否接近日本本土？
3. 是否在某些时期高于日本本土？
4. 差异能否由病例捕获或分母解释？

## 解释规则

- 接近或高于日本本土：日本儿童内部聚集不是必要条件；
- 明显低于日本本土：日本环境或高同族群接触可能重要；
- 两地同步波动：可能存在共同大尺度触发；
- 两地完全不同步：地区环境更重要。

不得据此直接宣布人传人或非人传人。

---

# 九、任务4：日本内部本土人群与琉球代理比较

## 研究问题

冲绳地区KD发病率和时间模式是否长期偏离本土日本？

## 数据

优先寻找：

- 日本全国川崎病调查的都道府县数据；
- 冲绳县年度或月度病例数；
- 0–4岁儿童人口；
- 年龄和性别；
- 鹿儿岛、宫崎、熊本、长崎作为匹配对照；
- 公开气候和医疗资源变量。

## 重要限制

冲绳县不等于个体琉球祖源。

必须将研究表述为：

> 使用冲绳县作为琉球祖源比例较高地区的生态代理。

禁止写成：

> 琉球人的发病率为……

## 输出

`okinawa_kyushu_kd.csv`

字段：

```text
year
month
prefecture
cases
population_0_4
incidence_per_100k
age_group
sex
survey_response
hospital_coverage
temperature
humidity
rainfall
urbanization
notes
```

## 分析

1. 冲绳 vs 九州简单比较；
2. 冲绳 vs 合成控制；
3. 年龄分层；
4. 月度季节性；
5. 全国暴发年份中冲绳是否同步；
6. 长期平均差异；
7. COVID前后分开。

## 合成控制候选

- 鹿儿岛；
- 宫崎；
- 熊本；
- 长崎；
- 必要时加入高知、爱媛等气候相近地区。

## 判定

- 冲绳长期稳定偏低：支持祖源差异或环境差异；
- 冲绳与全国同步但基线不同：共同触发＋不同易感基线；
- 冲绳时间模式完全独立：地区环境作用增强；
- 差异由医疗捕获解释：不能归因祖源。

---

# 十、任务5：跨族裔收养数据可识别性

## 目标

不强行分析发病率，先严格判断公开数据能否回答：

> 东亚儿童被白人家庭早期收养后，川崎病风险是否下降？

## 公开数据源

至少核查：

- US Census ACS PUMS；
- AFCARS；
- 美国国务院跨国收养统计；
- HCUP/HCUPnet；
- KID；
- NIS；
- 州级公开住院数据；
- CDC KD监测资料；
- 其他国家公开收养统计。

## 对每个数据源记录

```text
dataset
years
public_access
individual_level
adoption_status
child_race
child_ancestry
child_birth_country
parent_race
parent_birth_country
age_at_adoption
residence
kawasaki_diagnosis
hospitalization
linkable_identifier
geographic_resolution
main_limitation
```

## 必须回答

1. 哪个公开数据源能识别东亚儿童由白人父母收养？
2. 哪个数据源有KD诊断？
3. 是否有任何公开数据同时拥有收养身份与医疗结局？
4. 是否可以合法、可靠地生态拼接？
5. 生态拼接能回答什么，不能回答什么？
6. 真正个体级研究需要申请哪些非公开数据？

## 允许的输出

- 各州东亚跨族裔收养儿童估计数量；
- 出生国、年龄、父母族裔和地区分布；
- 收养暴露指数；
- 数据可识别性地图；
- 所需样本量粗估。

## 禁止结论

不得把州级收养比例和州级KD率的相关性写成：

> 被白人收养降低或提高KD风险。

必须标记为生态代理。

## 输出

- `adoption_dataset_matrix.csv`
- `asian_transracial_adoption_counts.csv`
- `adoption_identifiability_report.md`

---

# 十一、任务6：新西兰人口结构分解

## 研究问题

2000年后新西兰川崎病总诊断增加，有多少可能由东北亚儿童人口增加解释？

## 数据源

优先：

- Stats NZ Census；
- Stats NZ公开API；
- 新西兰公开KD研究；
- Auckland地区研究；
- 公开住院、IVIG或卫生统计，如可取得。

## 人口分类

必须尽量拆分：

- Japanese；
- Chinese；
- Korean；
- Filipino；
- Indian；
- Other Southeast Asian；
- Pacific；
- Māori；
- European。

若Census年份分类口径变化，建立映射表，不可直接拼接。

## 时间点

至少：

- 2001；
- 2006；
- 2013；
- 2018；
- 2023。

## 分解方法

总体发病率：

\[
R_t=\sum_g p_{g,t}r_{g,t}
\]

变化分为：

\[
\Delta R=
\sum_g \Delta p_g \bar r_g
+
\sum_g \bar p_g \Delta r_g
\]

其中：

- 第一项：人口结构变化；
- 第二项：族群内部发病率或诊断捕获变化。

## 情景分析

由于不同年份族群特异KD率不完整，至少做三种情景：

### 情景A：族群发病率固定

使用最早可靠研究中的族群率，观察人口结构变化单独能解释多少。

### 情景B：亚洲族群率缓慢上升

允许Asian内部率每年上升固定百分比。

### 情景C：诊断捕获改善

假设所有族群诊断捕获同步提高。

## 输出

- `nz_child_population_by_ethnicity.csv`
- `nz_kd_incidence_sources.csv`
- `nz_decomposition_results.csv`
- `nz_population_decomposition.md`

## 关键限制

- 新西兰医疗对小众病可能漏诊；
- 全国研究与奥克兰研究不能直接拼成同一时间序列；
- Asian分类随Census和论文变化；
- Auckland不能代表全国；
- 不能用印度裔人口增长解释日本裔风险。

---

# 十二、任务7：美国大陆补充验证

## 目标

确认夏威夷结果是否能在美国大陆复现。

## 优先地区

- California；
- San Diego；
- Washington；
- New York；
- Minnesota；
- 其他公开族裔分层研究。

## 主问题

1. Asian vs White差异是否稳定？
2. Japanese是否高于Chinese、Korean或Filipino？
3. 美国大陆绝对风险是否低于夏威夷？
4. 不同地区差异是否大到提示环境调制？
5. 族裔字段缺失是否影响结论？

## 输出

`us_ethnicity_incidence.csv`

---

# 十三、第一轮不做的内容

以下暂时不进入第一轮：

- 病原家族排名；
- RNA-seq原始reads重分析；
- HYSPLIT气团反演；
- 日本—韩国月度领先滞后；
- 三年周期正式统计；
- 辰戌丑未前瞻检验；
- 家庭传播时间线完整重建；
- 巴西DATASUS正式模型；
- 新病原序列搜索；
- 最终贝叶斯模型判案。

这些进入第二轮。

---

# 十四、统一质量评分

每个研究或数据源按以下维度0–2分：

| 维度 | 0分 | 1分 | 2分 |
|---|---|---|---|
| 病例捕获 | 单中心/不清楚 | 地区较完整 | 全国或明确全覆盖 |
| 病例定义 | 不清楚 | ICD或临床标准 | 病历验证/IVIG等严格定义 |
| 分母 | 无 | 估计 | 官方年龄族裔分母 |
| 族裔细分 | 仅Asian | 部分细分 | Japanese/Chinese等详细 |
| 时间一致性 | 单点 | 多年但口径变化 | 连续多年同一口径 |
| 数据公开性 | 只有结论 | 表格可读 | 原始数据可下载 |
| 欠诊断风险 | 高 | 中 | 低 |
| 可比性 | 差 | 中 | 高 |

总分：

- 13–16：A级；
- 9–12：B级；
- 5–8：C级；
- 0–4：只作线索。

---

# 十五、M1–M5评分规则

第一轮结束后，每个模型给出0–5分。

## 加分规则示例

### M1祖源主导

加分：

- 夏威夷日本裔显著高于白人；
- 海外日本裔接近日本本土；
- 日本裔高于其他亚洲祖源。

扣分：

- 同一地区族裔差异消失；
- 海外日本裔风险接近白人。

### M2当前环境主导

加分：

- 相同地区各族裔风险趋同；
- 同祖源跨地区差异极大。

### M3家庭环境主导

加分：

- 收养儿童风险可观察并随收养年龄变化；
- 同祖源不同家庭环境差异明显。

第一轮很可能只能给M3“不可识别”。

### M4祖源×环境

加分：

- 日本裔在所有地区都高；
- 但绝对风险在不同地区明显不同。

### M5诊断捕获

加分：

- 低发地区严重并发症比例高；
- 同一地区不同捕获方法给出巨大差异；
- 发病率与医疗可及性强相关。

---

# 十六、第一轮最终报告模板

输出：

`round1_final_report.md`

结构固定：

```markdown
# Round 1 Final Report

## 1. Executive finding
不超过300字。

## 2. Data successfully obtained

## 3. Data not publicly obtainable

## 4. Hawaii ancestry experiment

## 5. Hawaii Japanese vs Japan mainland

## 6. Okinawa ecological comparison

## 7. Adoption identifiability

## 8. New Zealand population decomposition

## 9. US mainland replication

## 10. Negative and contradictory evidence

## 11. Bias and data-quality ranking

## 12. M1–M5 score update

## 13. What remains unidentifiable

## 14. Recommended Round 2 tasks
```

每一节必须区分：

- Observation；
- Inference；
- Contradiction；
- Unresolved。

---

# 十七、给Haiku的总提示词

将本文件与下列提示一起提交：

```text
You are executing Round 1 of a public-data investigation into the cause of Kawasaki disease.

Your job is not to write a narrative review and not to identify a pathogen.

Complete the work packages exactly as specified. Use public data only. Preserve all denominators, case definitions, age ranges, locations and study years. Separate direct observations from inference. Record negative and contradictory evidence. Do not treat “Asian” as a single ancestry when detailed groups are available. Do not infer individual adoption effects from ecological data. Do not treat Okinawa as equivalent to individual Ryukyuan ancestry.

Before each analysis:
1. state the prediction,
2. state the inclusion rules,
3. state the exclusion rules,
4. state the primary outcome,
5. state what result would contradict the hypothesis.

Save structured CSV outputs before writing conclusions.

For every numerical claim, report:
- numerator,
- denominator,
- age range,
- location,
- study years,
- case definition,
- source,
- major bias.

If a comparison is not identifiable from public data, stop and state exactly why. Do not fill gaps with assumptions.

At the end, update only models M1–M5 and recommend the highest-information Round 2 task.
```

---

# 十八、第一轮最小执行顺序

为节省额度，按以下顺序逐个任务运行，不要一次提交全部：

1. 任务1：证据总账；
2. 任务2：夏威夷祖源自然实验；
3. 任务3：夏威夷日本裔 vs 日本本土；
4. 任务4：冲绳生态比较；
5. 任务5：收养数据可识别性；
6. 任务6：新西兰人口结构分解；
7. 任务7：美国大陆补充验证；
8. 汇总M1–M5。

每个任务完成后生成不超过1500字的：

`handoff_<task>.md`

格式：

```markdown
# Task
## Data obtained
## Data unavailable
## Direct observations
## Contradictory evidence
## Biases
## Effect on M1–M5
## Files produced
## Next highest-information step
```

---

# 十九、第一轮成功标准

第一轮成功不等于支持主假说。

满足以下条件即为成功：

1. 建立可复用的标准数据表；
2. 识别至少三个高质量自然实验；
3. 明确收养问题是否可由公开数据直接回答；
4. 完成新西兰人口结构分解的可行性判断；
5. 找出至少五条重要反证或限制；
6. 给M1–M5一个透明的初始评分；
7. 为第二轮确定一个信息增益最高的问题。

第一轮最重要的输出可能不是“发现了什么”，而是：

> 哪些看起来重要的问题，实际上长期没有被公共卫生系统以可识别的方式记录。
