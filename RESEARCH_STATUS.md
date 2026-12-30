# 川崎病研究进展与复算指南

> 2026-12-29 · [第十八轮｜两轮日本全国调查与卡疤、皮疹分层](outputs/host18/README.md)

> 2026-12-29 · [M9 第十七轮｜卡介苗接种处反应、发热对照与冠脉](outputs/host17/README.md)

> 2026-12-29 · [疫苗史、芬兰政策复算与三类数据补查](outputs/host16/README.md)

> 2026-12-29 · [最后一轮｜冠脉分级、初诊时间与跨队列复核](outputs/age_final/README.md)

> 2026-12-29 · [阶段学术意见与 Gemini 接续任务（截至 host15）](PROJECT_REVIEW_AND_HANDOFF_20261229.md)

> 2026-12-29 · [日本 JECS 全基因组与46地区复核](outputs/host07/README.md) · [Gemini 后续调查清单](GEMINI_FOLLOWUP.md)

> 2026-12-29 · [日本祖源与22年地区对照、Gemini M6/M7及预印本图表复核](outputs/host06/README.md)

> 2026-12-29 · [第五轮复核｜初诊阴性后的冠脉风险、年龄差反例与联合界限](outputs/host05/README.md)

> 2026-12-29 · [第四轮复核：婴儿冠脉与瓣膜风险、诊断偏差界限及表达队列去重](outputs/host04/README.md)

更新于 2026-12-28 · 覆盖接手后的三轮复核。原项目各阶段报告保留历史判断，以下解释反映三轮复核后的证据。新增分析均为事后探索，未纳入原始预注册。

**当前可支持的结论**是日本和韩国在 2020 年均出现年龄构成变化，婴儿病例数降幅小于 1–4 岁儿童。冠脉组织存在明显免疫球蛋白信号，遗传数据支持宿主易感性参与。现有资料无法确定具体触发因素、抗原数量或固定易感年龄上限。

## 研究记录与证据索引

| 研究问题 | 复核结果与解释 | 可核查结果 |
|---|---|---|
| 冠脉 IGH 是否富集 | GSE64486 的 8 例 KD 和 7 例非炎症对照中，721 行去掉 17 条不确定记录，样本内合并后共 685 种病例序列。每例中位数 77.5 对 2，样本内 AUC 1.000，按严格过滤后读数 RPM 为 0.964。不能推算临床诊断性能。 | [逐例](outputs/audit01/within.csv) · [精确检验](outputs/audit01/contrast.csv) |
| 零共享能否排除共同抗原 | 不能。跨患儿完全匹配和等长差一个氨基酸均为零。同文库拆分能找回重复序列，但深测序参照中删除跨样本相同核苷酸后，KD 降采样零共享率从 0% 到 77.6%。两种处理都不能代表真实假阴性率。 | [模拟](outputs/audit01/scenario.csv) · [降采样](outputs/audit02/benchmark.csv) · [核苷酸敏感性](outputs/audit02/nt_sensitivity.csv) · [拆分](outputs/audit03/split.csv) |
| 患者内部是否有抗原选择 | 单氨基酸距离配对 30 对，置换均值 24.71。要求两端各有至少两读数后剩 3 对，置换均值也是 3。无法区分技术误差、突变和抗原选择。 | [配对与置换](outputs/audit02/near_pairs.csv) |
| IL-1 是否特异 | 两个病毒对照的 AUC 为 0.492 和 0.506。新增 GSE68004 对腺病毒及链球菌分别为 0.400 和 0.423。未见普遍特异性升高，不能排除通路参与。 | [四队列](outputs/audit02/IL1.csv) · [新增队列](outputs/audit03/external.csv) |
| 遗传与表达是否一致 | 原始 GCST90013537 中 FCGR2A、ITPKC 的 P 值分别为 1.08×10⁻⁸、5.99×10⁻⁹。已知位点回查可能与既往研究共享样本。Fcγ 通路差异依赖对照与调整方案。12 项 IVW 校正后均不显著，不能据此排除遗传作用。 | [原始位点](outputs/audit03/genetics.csv) · [表达](outputs/audit03/fcg.csv) · [MR](outputs/audit02/MR.csv) |
| 年龄效应能否跨国重复 | 2020 对 2019 婴儿与 1–4 岁病例数，日本分别下降 28.3%、37.5%，韩国下降 20.7%、50.4%。三年及六年基线方向一致。病例数受人口和就医变化影响，韩国资料未覆盖反弹期。 | [日韩病例构成](outputs/audit03/international.csv) · [日本年度数据](outputs/audit03/annual.csv) |

## 对早期结论的修订

- 日本六组反弹比的秩相关为 1，精确双侧排列 P = 2/720，原矩阵中的 P = 0 不应引用。年龄组可交换性有限。[第一轮计算记录](outputs/audit01/run.log)
- 2020 起始年龄对角线按 2019 单年基线估计抵消 19.5%，换成 2013–2019 均值后为 70.9%。这两个比例均指晚期超额与早期缺口之比。年度年龄组混合不同出生年份，不能当作同一批儿童的累计发病风险。[基线敏感性](outputs/audit03/diagonals.csv) · [趋势敏感性](outputs/audit02/age_sensitivity.csv) · [出生年近似](outputs/audit03/birth_proxy.csv)
- 2023 和 2024 年互相验证时，四种基线下最佳模型分别为连续年龄趋势、连续年龄趋势、四岁分界、三岁分界。无法确立固定三岁窗口。[模型误差](outputs/audit03/model.csv)

## 尚未解决的问题

| 需要检验的解释 | 继续推进需要的数据 |
|---|---|
| 单一共同抗原、多种触发因素或一般炎症浸润 | 有抗原识别证据的同技术阳性队列，以及非 KD 炎症冠脉对照。现有拆分仅为技术检查。 |
| 低龄风险是否完全推迟 | 按出生月和发病月交叉的首发病例及对应人时。2020 出生年完整覆盖至 4 岁需 2025 年数据。 |
| 疫情后年龄梯度能否跨国复现 | 日本以外覆盖 2023–2024 年及疫情前基线的分龄病例和人口分母。 |
| 遗传易感能否解释通路变化 | 祖源匹配的 LD 参考、独立遗传队列及发病阶段与细胞组成可比的表达资料。 |

## 数据来源及执行记录

[第一轮报告](outputs/audit01/README.md)记录组库过滤、统计口径与锁文件历史。[第二轮报告](outputs/audit02/README.md)记录 GEO 标签恢复、病例内置换及降采样。[第三轮报告](outputs/audit03/README.md)列出全国调查、遗传资料、原始论文和竞争假说。日本报告路径与哈希见[来源登记](outputs/tables/m1_jichi_survey_files.csv)。韩国病例数来自[原研究表 1](https://doi.org/10.3389/fped.2024.1307931)，录入 src/audit03.py。

在项目根目录运行下列命令。需要本地 data、outputs/tables 和既有 .venv。脚本从 TRUST4 报告、已计算的通路评分和调查表复算，不从 FASTQ 重建。重跑会覆盖同名分析结果。测试使用现有结果，不能替代全部计算。

```sh
set -e
for script in audit01 audit02 audit02_pairs audit02_age audit03 audit03_control audit03_models
do
  .venv/bin/python "src/${script}.py"
done
.venv/bin/python -m pytest -q
```

新增检查见 [test_audit03.py](tests/test_audit03.py)。M0 测试使用临时文件写锁并验证正式锁，M1 测试对单独立项的 M5 目录作例外。原始协议和本轮探索性结果应分开引用。

## 2026-12-29 宿主遗传追加分析

[跨祖源风险情景、冠脉表达和年龄交互](outputs/host01/README.md)

[第二轮：配对病程、冠脉结局及全转录组敏感性](outputs/host02/README.md)

[第三轮：双队列遗传复核、冠脉多细胞标志及血液纵向结果](outputs/host03/README.md)

- [第八轮：北海道22年报告率与三组地理对照](outputs/host08/README.md)

- [第九轮：进化遗传、全基因组共享与家系证据](outputs/host09/README.md)

- [第十轮：1999–2024家族聚集与母系偏向复核](outputs/host10/README.md)

- [第十一轮：家族史、复发和冠脉损伤](outputs/host11/README.md)

- [第十二轮：复发免疫、治疗反应及冠脉瘤](outputs/host12/README.md)

[第十三轮｜共同抗原与免疫记忆的证据复核](outputs/host13/README.md)

[第十四轮｜病日、疾病特异性和复发记忆](outputs/host14/README.md)
