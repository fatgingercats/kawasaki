# 无偏见因果发现矩阵

> **2026-12-28 更新** · [三轮复核、结论修订与复算指南](../RESEARCH_STATUS.md)。下文保留早期研究记录。

本文件只记录已完成分析中的观察、零效应、不可识别项和矛盾结果。年度面板、组学通路对比和年龄反弹比都不是自动升格为因果结论的依据。

证据等级：`[C]` 因果推断，`[O]` 直接观察，`[U]` 当前公开数据不可识别。

本轮预注册附录：`protocol/analysis_addendum_m2b_m3_m4.yaml`。Milestone 0 锁定哈希未改。

## 1. 跨模块仍然成立的观察

- `[O]` 日本全国川崎病病例 2019 年 17347，2020 年 11173，2024 年 14809。来源：`m4_japan_annual_kd_series.csv`。
- `[O]` 全国年发病率分段回归的 2020 水平变化为 -149.4，p=1.209e-17。这是单序列中断描述，不是分县交错设计。
- `[O]` 2023–2024 相对 2021–2022 的发病率反弹比随年龄组上升。Spearman rho=1，p=0。这个比值的分母是 2021–2022 低谷。
  - 0歳: 反弹比 1.189（2021–2022 均值 289.6，2023–2024 均值 344.4）。
  - 1歳: 反弹比 1.231（2021–2022 均值 380，2023–2024 均值 467.7）。
  - 2歳: 反弹比 1.287（2021–2022 均值 262.5，2023–2024 均值 338）。
  - 3歳: 反弹比 1.734（2021–2022 均值 152.7，2023–2024 均值 264.8）。
  - 4歳: 反弹比 2.033（2021–2022 均值 88.75，2023–2024 均值 180.4）。
  - 5-9歳: 反弹比 2.287（2021–2022 均值 21.8，2023–2024 均值 49.85）。

## 2. 遗传 MR 与共定位

设计类别：两样本孟德尔随机化。前提包括工具变量相关、独立性和排他性。LD 参考面板缺失，聚类使用 1 Mb 距离。CRP 与 LDL 文件混合欧洲和东亚样本。

| 暴露 | IVW beta | IVW p | FDR q | 工具变量数 | 标签 |
|---|---:|---:|---:|---:|---|
| C-reactive protein | -0.1616 | 0.4907 | 0.736 | 119 | [O] |
| LDL cholesterol | 0.04096 | 0.8478 | 0.8877 | 89 | [O] |
| vitamin D | 0.03482 | 0.8877 | 0.8877 | 57 | [O] |
| vitamin D levels | -0.2168 | 0.4532 | 0.736 | 56 | [O] |
| lymphocyte count | -0.3849 | 0.02134 | 0.128 | 361 | [O] |
| neutrophil count | -0.1748 | 0.3554 | 0.736 | 299 | [O] |

- `[O]` 主结局 IVW 在 FDR 0.05 后显著的暴露数：0 / 6。
- `[O]` 共定位 PP.H4 > 0.8 的位点数：0 / 42。最大 PP.H4 = 0.1796。
- `[U]` 东亚川崎病全基因组汇总统计不可得，东亚 MR 未估计。
- 阴性对照：LDL、维生素 D、中性粒细胞计数对骨密度的 IVW 原始 p < 0.05。骨折对照工具变量稀疏。近视汇总统计不可得。
- 反向 KD→CRP 的 IVW 原始 p=0.008，FDR q=0.049，但只有 2 个工具变量，Steiger 方向不支持，Egger 不可识别。该结果不满足多方法稳健标准。
- 若要升级任何遗传线索，下一步需要东亚 KD 汇总统计、祖先匹配 LD 面板，以及能通过阴性对照的重复分析。

## 3. 日本分县年度病原面板

设计类别：47 县 × 2019–2024 双向固定效应，县聚类标准误。结局为 0–4 岁发病率。暴露为 IDWR 周报告数的年度合计，`-` 记为 0。这不是预注册的周度滞后 0–8 周检验。

| 病原 | beta / 1000 报告 | SE | p | FDR q | n | 标签 |
|---|---:|---:|---:|---:|---:|---|
| COVID-19 | 0.7865 | 2.072 | 0.7043 | 0.9596 | 94 | [O] |
| インフルエンザ | 0.09146 | 0.1375 | 0.506 | 0.9596 | 282 | [O] |
| クラミジア肺炎 | -695.9 | 1162 | 0.5492 | 0.9596 | 282 | [O] |
| ヘルパンギーナ | 0.4938 | 1.831 | 0.7875 | 0.9596 | 282 | [O] |
| マイコプラズマ肺炎 | 12.13 | 17.74 | 0.4941 | 0.9596 | 282 | [O] |
| 伝染性紅斑 | -0.1113 | 2.906 | 0.9694 | 0.9914 | 282 | [O] |
| 咽頭結膜熱 | 0.7868 | 1.739 | 0.651 | 0.9596 | 282 | [O] |
| 急性出血性結膜炎 | 92.04 | 228.4 | 0.687 | 0.9596 | 282 | [O] |
| 感染性胃腸炎 | -0.107 | 0.593 | 0.8568 | 0.9596 | 282 | [O] |
| 感染性胃腸炎（ロタウイルス） | 42.43 | 46.02 | 0.3566 | 0.9596 | 282 | [O] |
| 手足口病 | 0.309 | 0.3929 | 0.4315 | 0.9596 | 282 | [O] |
| 水痘 | -1.022 | 5.735 | 0.8586 | 0.9596 | 282 | [O] |
| 流行性耳下腺炎 | -52.51 | 40.49 | 0.1947 | 0.9596 | 282 | [O] |
| 流行性角結膜炎 | -4.438 | 14.48 | 0.7592 | 0.9596 | 282 | [O] |
| 無菌性髄膜炎 | 116 | 492 | 0.8136 | 0.9596 | 282 | [O] |
| 突発性発しん | -11.17 | 12.03 | 0.3535 | 0.9596 | 282 | [O] |
| 細菌性髄膜炎 | 8.355 | 773.4 | 0.9914 | 0.9914 | 282 | [O] |
| Ａ群溶血性レンサ球菌咽頭炎 | 0.443 | 0.7147 | 0.5354 | 0.9596 | 282 | [O] |
| ＲＳウイルス感染症 | 0.2604 | 1.182 | 0.8256 | 0.9596 | 282 | [O] |

- `[O]` 主模型 FDR 显著系数：0 / 19。
- COVID-19 定点行从 2023 年第 19 周开始。2019–2022 分县 COVID 序列在本面板中不可识别。2023 年是部分年。
- `[U]` 周度与月度川崎病滞后扫描仍然不可识别。
- `[U]` 非感染性儿科阴性对照不可得，就诊量偏倚未检验。
- 分县病例合计与全国年表在 2019、2022、2023 分别相差 -5、-1、-2，未回填。

### 跨县一阶差分

下降定义为 2020 相对 2019。反弹定义为 2023–2024 均值相对 2022。统计量为 47 县 Spearman 相关。

| 对比 | 病原 | rho | p | FDR q | n | 标签 |
|---|---|---:|---:|---:|---:|---|
| 2020下降 | COVID-19 | NA | NA | NA | 0 | [U] |
| 2020下降 | インフルエンザ | 0.1648 | 0.2684 | 0.5842 | 47 | [O] |
| 2020下降 | クラミジア肺炎 | -0.3144 | 0.1102 | 0.2833 | 27 | [O] |
| 2020下降 | ヘルパンギーナ | 0.3469 | 0.0169 | 0.1014 | 47 | [O] |
| 2020下降 | マイコプラズマ肺炎 | 0.3107 | 0.03353 | 0.1509 | 47 | [O] |
| 2020下降 | 伝染性紅斑 | 0.2478 | 0.09307 | 0.2792 | 47 | [O] |
| 2020下降 | 咽頭結膜熱 | 0.04452 | 0.7664 | 0.8114 | 47 | [O] |
| 2020下降 | 急性出血性結膜炎 | -0.1279 | 0.4441 | 0.5842 | 38 | [O] |
| 2020下降 | 感染性胃腸炎 | 0.08395 | 0.5748 | 0.6466 | 47 | [O] |
| 2020下降 | 感染性胃腸炎（ロタウイルス） | 0.02495 | 0.8678 | 0.8678 | 47 | [O] |
| 2020下降 | 手足口病 | 0.3479 | 0.01655 | 0.1014 | 47 | [O] |
| 2020下降 | 水痘 | 0.4355 | 0.002218 | 0.03992 | 47 | [O] |
| 2020下降 | 流行性耳下腺炎 | 0.1127 | 0.4505 | 0.5842 | 47 | [O] |
| 2020下降 | 流行性角結膜炎 | -0.1471 | 0.3238 | 0.5842 | 47 | [O] |
| 2020下降 | 無菌性髄膜炎 | -0.2574 | 0.0807 | 0.2792 | 47 | [O] |
| 2020下降 | 突発性発しん | 0.104 | 0.4868 | 0.5842 | 47 | [O] |
| 2020下降 | 細菌性髄膜炎 | -0.11 | 0.4719 | 0.5842 | 45 | [O] |
| 2020下降 | Ａ群溶血性レンサ球菌咽頭炎 | 0.1428 | 0.3383 | 0.5842 | 47 | [O] |
| 2020下降 | ＲＳウイルス感染症 | -0.127 | 0.3951 | 0.5842 | 47 | [O] |
| 2023-2024反弹 | COVID-19 | NA | NA | NA | 0 | [U] |
| 2023-2024反弹 | インフルエンザ | -0.06371 | 0.6705 | 0.8046 | 47 | [O] |
| 2023-2024反弹 | クラミジア肺炎 | 0.5714 | 0.1802 | 0.6487 | 7 | [O] |
| 2023-2024反弹 | ヘルパンギーナ | -0.09366 | 0.5312 | 0.7654 | 47 | [O] |
| 2023-2024反弹 | マイコプラズマ肺炎 | -0.4287 | 0.004131 | 0.07436 | 43 | [O] |
| 2023-2024反弹 | 伝染性紅斑 | 0.1088 | 0.4666 | 0.7654 | 47 | [O] |
| 2023-2024反弹 | 咽頭結膜熱 | 0.1279 | 0.3916 | 0.7654 | 47 | [O] |
| 2023-2024反弹 | 急性出血性結膜炎 | 0.0367 | 0.8529 | 0.895 | 28 | [O] |
| 2023-2024反弹 | 感染性胃腸炎 | -0.1087 | 0.4671 | 0.7654 | 47 | [O] |
| 2023-2024反弹 | 感染性胃腸炎（ロタウイルス） | -0.2625 | 0.1277 | 0.5746 | 35 | [O] |
| 2023-2024反弹 | 手足口病 | 0.07771 | 0.6036 | 0.7761 | 47 | [O] |
| 2023-2024反弹 | 水痘 | -0.08881 | 0.5528 | 0.7654 | 47 | [O] |
| 2023-2024反弹 | 流行性耳下腺炎 | -0.01977 | 0.895 | 0.895 | 47 | [O] |
| 2023-2024反弹 | 流行性角結膜炎 | -0.09563 | 0.5226 | 0.7654 | 47 | [O] |
| 2023-2024反弹 | 無菌性髄膜炎 | -0.03993 | 0.7945 | 0.8938 | 45 | [O] |
| 2023-2024反弹 | 突発性発しん | 0.1811 | 0.2232 | 0.6695 | 47 | [O] |
| 2023-2024反弹 | 細菌性髄膜炎 | 0.1315 | 0.3836 | 0.7654 | 46 | [O] |
| 2023-2024反弹 | Ａ群溶血性レンサ球菌咽頭炎 | 0.3411 | 0.01895 | 0.1706 | 47 | [O] |
| 2023-2024反弹 | ＲＳウイルス感染症 | 0.2788 | 0.05774 | 0.3464 | 47 | [O] |

一阶差分是生态相关。它不识别某一病原对川崎病的领先或因果效应。

## 4. 组学元数据与宿主通路

- `[O]` 审计表 132 行。进入表达分析并完成样本对齐的队列：24 / 46。
- 芯片、血浆游离 RNA 和单细胞或细胞 RNA 分队列计分，没有合并成一张表达矩阵。
- 通路得分在队列内对基因做 z 分数后取均值，计分时不使用疾病标签。
- `[U]` III 型干扰素轴：锁定的 Reactome 名称在本次下载的人类 GMT 中没有匹配。
- `[U]` 外源序列与 HERV/TE 扫描未做。polyA、芯片或急性期后外周血的阴性结果不能写成无病毒。
- GSE178491 的 SOFT 记录同时包含 polyA capture 与 ribosomal/globin depletion。10 个 MIS-C 样本全部是 polyA capture；150 个已对齐 KD 样本中 135 个是 ribosomal/globin depletion。该队列的 KD 与 MIS-C 通路差异不能与文库方法分开。无监督亚型 2 与 polyA 样本完全重合。
- GSE255555 是血浆游离 RNA。该队列 KD 对 MIS-C 的 I/II 型干扰素、RIG-I/MDA5、cGAS-STING、IL-1、中性粒细胞和内皮钙轴在队列内 FDR 后不显著。
- GSE167028 的 KD 对 MIS-C 在全部可估计轴上均未达到队列内 FDR 显著。

可估计对比 126 个，队列内 FDR 显著 62 个。下表只列出 FDR 显著行，全量结果在 `m3_kd_vs_misc_comparison.csv`。

| 队列 | 对比 | 轴 | n左 | n右 | 左中位数 | 右中位数 | p | FDR q |
|---|---|---|---:|---:|---:|---:|---:|---:|
| GSE178491 | KD_vs_MIS-C | ifn_type_i | 150 | 10 | -0.2646 | 1.563 | 1.988e-06 | 1.228e-05 |
| GSE178491 | KD_vs_MIS-C | ifn_type_ii | 150 | 10 | -0.2556 | 1.624 | 3.225e-06 | 1.228e-05 |
| GSE178491 | KD_vs_MIS-C | neutrophil | 150 | 10 | -0.2322 | 1.324 | 4.094e-06 | 1.228e-05 |
| GSE178491 | KD_vs_MIS-C | fcg_receptor | 150 | 10 | -0.2452 | 1.434 | 5.731e-06 | 1.289e-05 |
| GSE178491 | KD_vs_MIS-C | rig_mda5 | 150 | 10 | -0.2293 | 1.189 | 1.97e-05 | 2.38e-05 |
| GSE178491 | KD_vs_MIS-C | cgas_sting | 150 | 10 | -0.2799 | 1.22 | 2.38e-05 | 2.38e-05 |
| GSE178491 | KD_vs_MIS-C | complement | 150 | 10 | -0.1737 | 0.7211 | 2.38e-05 | 2.38e-05 |
| GSE178491 | KD_vs_MIS-C | il1 | 150 | 10 | -0.2874 | 1.358 | 1.344e-05 | 2.38e-05 |
| GSE178491 | KD_vs_MIS-C | endothelial_calcium | 150 | 10 | -0.2609 | 0.9182 | 2.38e-05 | 2.38e-05 |
| GSE255555 | KD_vs_MIS-C | fcg_receptor | 100 | 98 | 0.1036 | -0.129 | 1.44e-07 | 4.775e-07 |
| GSE255555 | KD_vs_MIS-C | complement | 100 | 98 | 0.07279 | -0.02149 | 0.006984 | 0.01726 |
| GSE255555 | KD_vs_bacterial | complement | 100 | 41 | 0.07279 | -0.04867 | 0.01108 | 0.02586 |
| GSE255555 | KD_vs_bacterial | neutrophil | 100 | 41 | 0.05479 | 0.2122 | 0.01277 | 0.02873 |
| GSE255555 | KD_vs_bacterial | il1 | 100 | 41 | 0.1378 | 0.2617 | 0.01747 | 0.03795 |
| GSE255555 | KD_vs_bacterial | fcg_receptor | 100 | 41 | 0.1036 | -0.01361 | 0.02307 | 0.04845 |
| GSE255555 | KD_vs_healthy | ifn_type_i | 100 | 17 | 0.04699 | -0.917 | 1.998e-10 | 2.783e-09 |
| GSE255555 | KD_vs_healthy | complement | 100 | 17 | 0.07279 | -0.5321 | 1.475e-10 | 2.783e-09 |
| GSE255555 | KD_vs_healthy | il1 | 100 | 17 | 0.1378 | -1.069 | 2.209e-10 | 2.783e-09 |
| GSE255555 | KD_vs_healthy | neutrophil | 100 | 17 | 0.05479 | -0.7947 | 1.333e-10 | 2.783e-09 |
| GSE255555 | KD_vs_healthy | ifn_type_ii | 100 | 17 | 0.07512 | -0.7368 | 4.438e-10 | 4.409e-09 |
| GSE255555 | KD_vs_healthy | fcg_receptor | 100 | 17 | 0.1036 | -0.6175 | 4.899e-10 | 4.409e-09 |
| GSE255555 | KD_vs_healthy | rig_mda5 | 100 | 17 | 0.108 | -0.7389 | 8.398e-10 | 5.564e-09 |
| GSE255555 | KD_vs_healthy | endothelial_calcium | 100 | 17 | 0.2088 | -0.83 | 9.715e-10 | 5.564e-09 |
| GSE255555 | KD_vs_healthy | cgas_sting | 100 | 17 | 0.1199 | -0.9367 | 1.068e-08 | 4.806e-08 |
| GSE255555 | KD_vs_viral | ifn_type_i | 100 | 105 | 0.04699 | 0.2601 | 0.0009004 | 0.002579 |
| GSE255555 | KD_vs_viral | neutrophil | 100 | 105 | 0.05479 | -0.02567 | 0.002662 | 0.006988 |
| GSE255555 | KD_vs_viral | cgas_sting | 100 | 105 | 0.1199 | 0.2352 | 0.007123 | 0.01726 |
| GSE255555 | MIS-C_vs_healthy | neutrophil | 98 | 17 | 0.1231 | -0.7947 | 1.879e-10 | 2.783e-09 |
| GSE255555 | MIS-C_vs_healthy | complement | 98 | 17 | -0.02149 | -0.5321 | 7.733e-10 | 5.564e-09 |
| GSE255555 | MIS-C_vs_healthy | il1 | 98 | 17 | 0.1502 | -1.069 | 8.974e-10 | 5.564e-09 |
| GSE255555 | MIS-C_vs_healthy | ifn_type_i | 98 | 17 | -0.03748 | -0.917 | 1.873e-09 | 9.832e-09 |
| GSE255555 | MIS-C_vs_healthy | ifn_type_ii | 98 | 17 | 0.02242 | -0.7368 | 9.437e-09 | 4.573e-08 |
| GSE255555 | MIS-C_vs_healthy | rig_mda5 | 98 | 17 | 0.07928 | -0.7389 | 1.367e-08 | 5.74e-08 |
| GSE255555 | MIS-C_vs_healthy | fcg_receptor | 98 | 17 | -0.129 | -0.6175 | 6.897e-08 | 2.716e-07 |
| GSE255555 | MIS-C_vs_healthy | endothelial_calcium | 98 | 17 | 0.07056 | -0.83 | 7.865e-08 | 2.915e-07 |
| GSE255555 | MIS-C_vs_healthy | cgas_sting | 98 | 17 | 0.1148 | -0.9367 | 1.381e-07 | 4.775e-07 |
| GSE255555 | MIS-C_vs_viral | neutrophil | 98 | 105 | 0.1231 | -0.02567 | 8.262e-05 | 0.0002602 |
| GSE255555 | MIS-C_vs_viral | fcg_receptor | 98 | 105 | -0.129 | 0.03271 | 0.0003462 | 0.001039 |
| GSE255555 | MIS-C_vs_viral | ifn_type_i | 98 | 105 | -0.03748 | 0.2601 | 0.001593 | 0.004363 |
| GSE68004 | KD_vs_healthy | fcg_receptor | 89 | 37 | 0.166 | -0.378 | 2.046e-15 | 1.841e-14 |
| GSE68004 | KD_vs_healthy | neutrophil | 89 | 37 | 0.1632 | -0.4958 | 5.968e-15 | 2.685e-14 |
| GSE68004 | KD_vs_healthy | complement | 89 | 37 | 0.04422 | -0.1694 | 1.189e-11 | 3.568e-11 |
| GSE68004 | KD_vs_healthy | ifn_type_i | 89 | 37 | 0.005695 | -0.2844 | 1.519e-09 | 3.419e-09 |
| GSE68004 | KD_vs_healthy | ifn_type_ii | 89 | 37 | 0.06634 | -0.2725 | 3.442e-08 | 6.195e-08 |
| GSE68004 | KD_vs_healthy | rig_mda5 | 89 | 37 | 0.05036 | -0.2972 | 3.885e-06 | 5.828e-06 |
| GSE68004 | KD_vs_healthy | endothelial_calcium | 89 | 37 | 0.02294 | -0.3206 | 0.0001227 | 0.0001577 |
| GSE68004 | KD_vs_healthy | il1 | 89 | 37 | 0.07213 | -0.426 | 0.001127 | 0.001267 |
| GSE68004 | KD_vs_healthy | cgas_sting | 89 | 37 | 0.05946 | -0.313 | 0.0418 | 0.0418 |
| GSE73461 | KD_vs_bacterial | neutrophil | 77 | 52 | 0.1529 | 0.53 | 6.281e-05 | 0.000424 |
| GSE73461 | KD_vs_bacterial | il1 | 77 | 52 | 0.07946 | 0.4974 | 0.000208 | 0.0008022 |
| GSE73461 | KD_vs_bacterial | rig_mda5 | 77 | 52 | 0.05396 | 0.2983 | 0.002352 | 0.006351 |
| GSE73461 | KD_vs_bacterial | endothelial_calcium | 77 | 52 | -0.01525 | 0.2276 | 0.003936 | 0.00966 |
| GSE73461 | KD_vs_healthy | neutrophil | 77 | 55 | 0.1529 | -0.2686 | 5.207e-10 | 1.406e-08 |
| GSE73461 | KD_vs_healthy | complement | 77 | 55 | 0.08103 | -0.1151 | 3.181e-09 | 4.295e-08 |
| GSE73461 | KD_vs_healthy | fcg_receptor | 77 | 55 | 0.2801 | -0.1459 | 1.79e-08 | 1.611e-07 |
| GSE73461 | KD_vs_healthy | ifn_type_i | 77 | 55 | -0.03536 | -0.2206 | 0.0001118 | 0.000604 |
| GSE73461 | KD_vs_healthy | ifn_type_ii | 77 | 55 | 0.03456 | -0.09505 | 0.001894 | 0.005682 |
| GSE73461 | KD_vs_healthy | il1 | 77 | 55 | 0.07946 | -0.1417 | 0.02488 | 0.04799 |
| GSE73461 | KD_vs_viral | ifn_type_i | 77 | 94 | -0.03536 | 0.2723 | 0.0001711 | 0.0007701 |
| GSE73461 | KD_vs_viral | fcg_receptor | 77 | 94 | 0.2801 | -0.003798 | 0.000671 | 0.002264 |
| GSE73461 | KD_vs_viral | neutrophil | 77 | 94 | 0.1529 | -0.08264 | 0.004566 | 0.01027 |
| GSE73461 | KD_vs_viral | cgas_sting | 77 | 94 | -0.06845 | 0.1294 | 0.02133 | 0.0443 |

全量对比，包括未达到 FDR 的行，保存在 `m3_kd_vs_misc_comparison.csv`。
这些差异是队列内分布观察。不同检测物、治疗时点和批次没有被跨队列校正成同一个因果估计。
同一通路若只在一个队列、一种检测物中出现，不记为跨队列复现。
GSE178491 的 KD 对 MIS-C 差异与文库方法重合，不作为独立复现。
下一步若要升级，需要同一检测物、发病日和 IVIG 前采样均完整的 KD、MIS-C 与发热对照，并预先固定批次处理。

## 5. 检验 A：2019 分年龄基线与超调比

第 26 回表 3 的数字经偏移映射还原。独立锚点与表内合计全部通过后才提取。合并岁组发病率由病例数和回收分母计算。4 岁发病率直接取公布值。
2020 年分年龄发病率沿用 2019 年人口。2021–2024 岁组发病率来自后一次调查表，人口年份可能不同。

| 年龄组 | 2019 发病率 | 2023–2024 均值 | 相对 2019 超调比 | 相对 2021–2022 反弹比 | 2020 降幅 | 2021 降幅 | 2022 降幅 | 判定 | 标签 |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| 0歳 | 384.1 | 344.4 | 0.8966 | 1.189 | 0.2826 | 0.2205 | 0.2712 | at_or_below_2019 | [O] |
| 1歳 | 481.4 | 467.7 | 0.9716 | 1.231 | 0.3636 | 0.1374 | 0.2837 | at_or_below_2019 | [O] |
| 2歳 | 367.4 | 338 | 0.92 | 1.287 | 0.4072 | 0.2286 | 0.3421 | at_or_below_2019 | [O] |
| 3歳 | 235.5 | 264.8 | 1.124 | 1.734 | 0.3624 | 0.3401 | 0.3631 | exceeds_2019 | [O] |
| 4歳 | 165.4 | 180.4 | 1.091 | 2.033 | 0.3543 | 0.4595 | 0.4674 | exceeds_2019 | [O] |
| 5-9歳 | 39.36 | 49.85 | 1.266 | 2.287 | 0.3662 | 0.4919 | 0.4005 | exceeds_2019 | [O] |
| 0-5か月 | 214.6 | NA | NA | NA | 0.1212 | 0.07926 | 0.1577 | unidentifiable | [U] |
| 6-11か月 | 553.6 | NA | NA | NA | 0.3451 | 0.2751 | 0.3535 | unidentifiable | [U] |

判定规则预先固定：2023–2024 均值高于 2019 记为 exceeds_2019，否则记为 at_or_below_2019。该比较是发病率观察，不是免疫债机制检验。
0–5 个月和 6–11 个月的 2023–2024 发病率不可识别，因为当年调查只公布了两年合计病例数。

## 6. 检验 B：FcγR、补体与年龄、IVIG、发病日

| 队列 | 字段 | 观察字段 | 完整样本 | 总样本 | 状态 |
|---|---|---|---:|---:|---|
| GSE255555 | age | 无 | 0 | 370 | absent |
| GSE255555 | sex | 无 | 0 | 370 | absent |
| GSE255555 | ivig_status | 无 | 0 | 370 | absent |
| GSE255555 | day_of_illness | 无 | 0 | 370 | absent |
| GSE73461 | age | 无 | 0 | 459 | absent |
| GSE73461 | sex | gender | 459 | 459 | complete |
| GSE73461 | ivig_status | 无 | 0 | 459 | absent |
| GSE73461 | day_of_illness | 无 | 0 | 459 | absent |
| GSE68004 | age | age (mos.) | 162 | 162 | complete |
| GSE68004 | sex | gender | 162 | 162 | complete |
| GSE68004 | ivig_status | 无 | 0 | 162 | absent |
| GSE68004 | day_of_illness | 无 | 0 | 162 | absent |
| GSE167028 | age | age group | 32 | 32 | complete |
| GSE167028 | sex | 无 | 0 | 32 | absent |
| GSE167028 | ivig_status | 无 | 0 | 32 | absent |
| GSE167028 | day_of_illness | 无 | 0 | 32 | absent |
| GSE345987 | age | 无 | 0 | 10 | absent |
| GSE345987 | sex | 无 | 0 | 10 | absent |
| GSE345987 | ivig_status | treatment | 10 | 10 | complete |
| GSE345987 | day_of_illness | 无 | 0 | 10 | absent |
| GSE73463 | age | 无 | 0 | 233 | absent |
| GSE73463 | sex | gender | 233 | 233 | complete |
| GSE73463 | ivig_status | 无 | 0 | 233 | absent |
| GSE73463 | day_of_illness | 无 | 0 | 233 | absent |

四个主队列都没有样本级 pre-IVIG 和发病日字段。年龄校正只在有数值年龄的对比上估计。

下表列出可估计的 FcγR 与补体行。全部 9 条轴，包括未显著行，保存在 `m3_confounder_ivig_age_audit.csv`。

| 队列 | 对比 | 轴 | 限定 | n左 | n右 | 中位数差 | 年龄校正系数 | 校正前后系数差 | p | FDR q |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| GSE255555 | KD_vs_MIS-C | fcg_receptor | unadjusted | 100 | 98 | 0.2327 | NA | NA | 1.44e-07 | 3.889e-06 |
| GSE255555 | KD_vs_MIS-C | complement | unadjusted | 100 | 98 | 0.09428 | NA | NA | 0.006984 | 0.03847 |
| GSE255555 | KD_vs_viral | fcg_receptor | unadjusted | 100 | 105 | 0.07093 | NA | NA | 0.1715 | 0.2501 |
| GSE255555 | KD_vs_viral | complement | unadjusted | 100 | 105 | 0.05181 | NA | NA | 0.1621 | 0.2501 |
| GSE255555 | KD_vs_bacterial | fcg_receptor | unadjusted | 100 | 41 | 0.1172 | NA | NA | 0.02307 | 0.06921 |
| GSE255555 | KD_vs_bacterial | complement | unadjusted | 100 | 41 | 0.1215 | NA | NA | 0.01108 | 0.04925 |
| GSE73461 | KD_vs_viral | fcg_receptor | unadjusted | 77 | 94 | 0.2839 | NA | NA | 0.000671 | 0.003019 |
| GSE73461 | KD_vs_viral | complement | unadjusted | 77 | 94 | 0.05748 | NA | NA | 0.1255 | 0.1882 |
| GSE73461 | KD_vs_bacterial | fcg_receptor | unadjusted | 77 | 52 | -0.06213 | NA | NA | 0.8798 | 0.9026 |
| GSE73461 | KD_vs_bacterial | complement | unadjusted | 77 | 52 | -0.06134 | NA | NA | 0.09427 | 0.1543 |
| GSE68004 | KD_vs_viral | fcg_receptor | sensitivity_token_map | 89 | 19 | 0.2751 | NA | NA | 0.002169 | 0.006506 |
| GSE68004 | KD_vs_viral | fcg_receptor | sensitivity_token_map_age_adjusted | 89 | 19 | NA | 0.2334 | 0.006047 | 0.001566 | 0.006042 |
| GSE68004 | KD_vs_viral | complement | sensitivity_token_map | 89 | 19 | -0.009045 | NA | NA | 0.9807 | 0.9807 |
| GSE68004 | KD_vs_viral | complement | sensitivity_token_map_age_adjusted | 89 | 19 | NA | -0.003108 | 0.0001422 | 0.9362 | 0.9362 |
| GSE68004 | KD_vs_bacterial | fcg_receptor | sensitivity_token_map | 89 | 14 | 0.2373 | NA | NA | 0.06535 | 0.1316 |
| GSE68004 | KD_vs_bacterial | fcg_receptor | sensitivity_token_map_age_adjusted | 89 | 14 | NA | 0.1649 | 0.005572 | 0.06165 | 0.1189 |
| GSE68004 | KD_vs_bacterial | complement | sensitivity_token_map | 89 | 14 | 0.06782 | NA | NA | 0.1371 | 0.2313 |
| GSE68004 | KD_vs_bacterial | complement | sensitivity_token_map_age_adjusted | 89 | 14 | NA | 0.06066 | -0.004518 | 0.1657 | 0.2485 |
| GSE68004 | KD_vs_healthy | fcg_receptor | sensitivity_token_map | 89 | 37 | 0.544 | NA | NA | 2.046e-15 | 5.523e-14 |
| GSE68004 | KD_vs_healthy | fcg_receptor | sensitivity_token_map_age_adjusted | 89 | 37 | NA | 0.544 | 0.01134 | 9.433e-17 | 1.273e-15 |
| GSE68004 | KD_vs_healthy | complement | sensitivity_token_map | 89 | 37 | 0.2136 | NA | NA | 1.189e-11 | 1.07e-10 |
| GSE68004 | KD_vs_healthy | complement | sensitivity_token_map_age_adjusted | 89 | 37 | NA | 0.2255 | 0.00565 | 2.74e-11 | 2.466e-10 |
| GSE167028 | KD_vs_MIS-C | fcg_receptor | unadjusted | 9 | 16 | 0.1523 | NA | NA | 0.4447 | 0.9166 |
| GSE167028 | KD_vs_MIS-C | complement | unadjusted | 9 | 16 | 0.01779 | NA | NA | 0.6304 | 0.9166 |
| GSE167028 | KD_vs_MIS-C | fcg_receptor | pediatric_only | 9 | 16 | 0.1523 | NA | NA | 0.4447 | 0.9166 |
| GSE167028 | KD_vs_MIS-C | complement | pediatric_only | 9 | 16 | 0.01779 | NA | NA | 0.6304 | 0.9166 |

| 队列 | 对比 | 轴 | 配对数 | 配对差中位数 | 方向 | p | FDR q | 标签 |
|---|---|---|---:|---:|---|---:|---:|---|
| GSE345987 | post_ivig_vs_pre_ivig | ifn_type_i | 5 | -0.05189 | decrease | 0.625 | 0.8036 | [O] |
| GSE345987 | post_ivig_vs_pre_ivig | ifn_type_ii | 5 | 0.1406 | increase | 0.8125 | 0.8125 | [O] |
| GSE345987 | post_ivig_vs_pre_ivig | ifn_type_iii | NA | NA | NA | NA | NA | [U] |
| GSE345987 | post_ivig_vs_pre_ivig | rig_mda5 | 5 | 0.3091 | increase | 0.125 | 0.7031 | [O] |
| GSE345987 | post_ivig_vs_pre_ivig | cgas_sting | 5 | 0.4198 | increase | 0.3125 | 0.7031 | [O] |
| GSE345987 | post_ivig_vs_pre_ivig | fcg_receptor | 5 | -0.7601 | decrease | 0.625 | 0.8036 | [O] |
| GSE345987 | post_ivig_vs_pre_ivig | complement | 5 | -0.2021 | decrease | 0.3125 | 0.7031 | [O] |
| GSE345987 | post_ivig_vs_pre_ivig | il1 | 5 | 0.5032 | increase | 0.1875 | 0.7031 | [O] |
| GSE345987 | post_ivig_vs_pre_ivig | neutrophil | 5 | -0.1762 | decrease | 0.8125 | 0.8125 | [O] |
| GSE345987 | post_ivig_vs_pre_ivig | endothelial_calcium | 5 | 0.1425 | increase | 0.625 | 0.8036 | [O] |
| GSE73463 | convalescent_vs_acute | ifn_type_i | 73 | -0.2519 | decrease | 1.135e-05 | 1.702e-05 | [O] |
| GSE73463 | convalescent_vs_acute | ifn_type_ii | 73 | -0.2081 | decrease | 4.251e-06 | 7.652e-06 | [O] |
| GSE73463 | convalescent_vs_acute | ifn_type_iii | NA | NA | NA | NA | NA | [U] |
| GSE73463 | convalescent_vs_acute | rig_mda5 | 73 | -0.08889 | decrease | 6.65e-05 | 8.55e-05 | [O] |
| GSE73463 | convalescent_vs_acute | cgas_sting | 73 | 0.0595 | increase | 0.0848 | 0.0954 | [O] |
| GSE73463 | convalescent_vs_acute | fcg_receptor | 73 | -0.3499 | decrease | 8.973e-08 | 2.019e-07 | [O] |
| GSE73463 | convalescent_vs_acute | complement | 73 | -0.288 | decrease | 1.108e-10 | 3.325e-10 | [O] |
| GSE73463 | convalescent_vs_acute | il1 | 73 | -0.2357 | decrease | 2.102e-11 | 9.458e-11 | [O] |
| GSE73463 | convalescent_vs_acute | neutrophil | 73 | -0.58 | decrease | 4.926e-12 | 4.434e-11 | [O] |
| GSE73463 | convalescent_vs_acute | endothelial_calcium | 73 | -0.03446 | decrease | 0.5731 | 0.5731 | [O] |

GSE345987 是 5 对伴冠脉瘤急性 KD 中性粒细胞的 IVIG 前后样本。GSE73463 是急性对恢复期，元数据没有 IVIG 时点。
GSE68004 的 viral/bacterial 行是事后敏感性映射：HAdV 记为 viral，GAS 记为 bacterial。锁定标签规则下这两项仍不可识别。

## 7. 仍然不可识别的项目

- `[U]` 周度病原领先川崎病 0–8 周。
- `[U]` 月度病原滞后 0–3 月。
- `[U]` 完整年龄-时期-队列分解。
- `[U]` 出生胎次、母亲年龄、疫苗引入的 ITS/DiD。e-Stat app ID 仍缺。
- `[U]` 原始 FASTQ 外源与内源元件取证。
- `[U]` 东亚 KD 遗传 MR。
- `[U]` 非感染性儿科阴性对照。
- `[U]` 2023–2024 年 0–5 个月和 6–11 个月发病率。
- `[U]` GSE255555、GSE73461、GSE68004、GSE167028 的样本级 pre-IVIG 限定和发病日校正。
- `[U]` GSE73463 的 IVIG 前后配对。该队列只有急性与恢复期标签。
- `[U]` GSE68004 在锁定标签规则下的 KD 对病毒基因对比。
- `[U]` 四个主队列的样本级 pre-IVIG 与发病日，因此基因对比不能限定在 IVIG 前。

## 8. 当前没有升格为 `[C]` 的线索

本轮没有一条线索同时满足预注册的多方法因果标准、阴性对照干净、并且在独立设计中复现。矩阵保留观察值和零效应，不提出病因故事。

## 9. FcγR 基因拆解

预先固定基因：激活型 `FCGR1A/FCGR2A/FCGR3A/FCGR3B`，抑制型 `FCGR2B`，下游 `SYK/PLCG2`，钙相关 `ITPKC/ORAI1/STIM1`。比值定义为激活型基因 log2 均值减去 `FCGR2B` 的 log2。线性强度和计数使用 log2(x+1)；GSE73463 已经是 log2 尺度，不再二次变换。x<=-1 的芯片值记为缺失。组成敏感性把各基因残差化到 `CSF3R/S100A8/S100A9/CD14` 的队列内标记分数。`FCGR3B` 不进入该标记分数。
GSE255555 的 `ENSG00000197943.10` 同时对应 `LOC105369213` 和 `PLCG2`，本轮保留 `PLCG2`。

| 队列 | 对比 | 层次 | n左 | n右 | 中位数差 | p | FDR q | 标签 |
|---|---|---|---:|---:|---:|---:|---:|---|
| GSE255555 | KD_vs_MIS-C | raw_ratio | 100 | 98 | 0.9407 | 0.0001738 | 0.0001738 | [O] |
| GSE255555 | KD_vs_MIS-C | composition_residual | 100 | 98 | 0.4033 | 0.1874 | 0.1874 | [O] |
| GSE255555 | KD_vs_viral | raw_ratio | 100 | 105 | 0.6022 | 0.003479 | 0.003479 | [O] |
| GSE255555 | KD_vs_viral | composition_residual | 100 | 105 | 0.09225 | 0.9878 | 0.9878 | [O] |
| GSE73461 | KD_vs_viral | raw_ratio | 77 | 94 | 0.5559 | 6.492e-05 | 6.492e-05 | [O] |
| GSE73461 | KD_vs_viral | composition_residual | 77 | 94 | 0.1234 | 0.1896 | 0.4171 | [O] |
| GSE68004 | KD_vs_viral_locked | raw_ratio | 89 | 0 | NA | NA | NA | [U] |
| GSE68004 | KD_vs_viral_locked | composition_residual | 89 | 0 | NA | NA | NA | [U] |
| GSE68004 | KD_vs_HAdV_sensitivity | raw_ratio | 89 | 19 | 0.5642 | 0.005242 | 0.005242 | [O] |
| GSE68004 | KD_vs_HAdV_sensitivity | composition_residual | 89 | 19 | -0.01573 | 0.4482 | 0.6086 | [O] |
| GSE73463 | acute_vs_convalescent | raw_ratio | 146 | 87 | 1.404 | 9.81e-24 | 9.81e-24 | [O] |
| GSE73463 | acute_vs_convalescent | composition_residual | 146 | 87 | 0.3679 | 0.001837 | 0.0101 | [O] |
| GSE73463 | acute_vs_convalescent_paired | paired_ratio | 73 | 73 | 1.308 | 1.928e-12 | 1.928e-12 | [O] |

原始比值在可估计对比中升高。组成残差后，比值对比只在 GSE73463 急性对恢复期仍然 FDR 显著。`FCGR2B` 在主要原始对比中没有 FDR 显著变化。
共表达是队列内 Spearman 相关，不是 ITPKC 位点的遗传检验。GSE68004 锁定标签下的 KD 对病毒对比保持不可识别。GSE68004 的 HAdV 对比是事后敏感性。
全量基因行保存在 `m3_fcgr_gene_contrasts.csv`。

## 10. FcγR–SYK–钙基因、细胞组成与临床结局

本轮基因面板为激活型 `FCGR1A/FCGR2A/FCGR3A/FCGR3B`、抑制型 `FCGR2B`，以及 `SYK/PLCG2/ITPKC/NFATC1/NFATC2`。激活分数是现存激活型基因在队列尺度上的均值。比值是该分数减去变换后的 `FCGR2B`。GSE73463 已是 log2，标记为 `already_log2`。组成模型为 `y ~ KD` 对比加入 `CSF3R/CXCR2/S100A8/S100A9` 与 `CD14/VCAN/CSF1R` 标记分数。衰减定义为 `1 - beta_adjusted/beta_unadjusted`。
GSE255555 是血浆游离 RNA，标记分数不是循环细胞比例。GSE345987 是分选中性粒细胞，不能检验全血比例混杂。ITPKC 表达不是遗传检验。

| 队列 | 对比 | 层次 | 原始或未校正效应 | 校正后效应 | 衰减 | p 或校正后 p | 标签 |
|---|---|---|---:|---:|---:|---:|---|
| GSE255555 | KD_vs_MIS-C | Mann-Whitney 中位数差 | 0.9407 | NA | NA | 0.0001738 | [O] |
| GSE255555 | KD_vs_MIS-C | OLS KD 系数 | 0.7553 | 0.1434 | 0.8102 | 0.4668 | [O] |
| GSE255555 | KD_vs_viral | Mann-Whitney 中位数差 | 0.6022 | NA | NA | 0.003479 | [O] |
| GSE255555 | KD_vs_viral | OLS KD 系数 | 0.5388 | -0.1583 | 1.294 | 0.3783 | [O] |
| GSE255555 | KD_vs_bacterial | Mann-Whitney 中位数差 | 0.1981 | NA | NA | 0.8399 | [O] |
| GSE255555 | KD_vs_bacterial | OLS KD 系数 | 0.07797 | 0.007954 | 0.898 | 0.9722 | [O] |
| GSE73461 | KD_vs_viral | Mann-Whitney 中位数差 | 0.5559 | NA | NA | 6.492e-05 | [O] |
| GSE73461 | KD_vs_viral | OLS KD 系数 | 0.526 | -0.007842 | 1.015 | 0.948 | [O] |
| GSE73461 | KD_vs_bacterial | Mann-Whitney 中位数差 | 0.3742 | NA | NA | 0.00479 | [O] |
| GSE73461 | KD_vs_bacterial | OLS KD 系数 | 0.4316 | 0.1723 | 0.6008 | 0.1209 | [O] |
| GSE68004 | KD_vs_viral_locked | Mann-Whitney 中位数差 | NA | NA | NA | NA | [U] |
| GSE68004 | KD_vs_bacterial_locked | Mann-Whitney 中位数差 | NA | NA | NA | NA | [U] |
| GSE73463 | convalescent_vs_acute | Mann-Whitney 中位数差 | -1.404 | NA | NA | 9.81e-24 | [O] |
| GSE345987 | post_IVIG_vs_pre_IVIG | Mann-Whitney 中位数差 | -0.8388 | NA | NA | 0.1508 | [O] |

疾病对比的比值在标记校正后都没有保持 FDR 显著。校正后系数变号时，衰减大于 1。
GSE68004 锁定标签下的病毒和细菌对比保持不可识别。GSE345987 的 5 对 IVIG 前后配对 Wilcoxon 没有 FDR 显著行。
全量基因与组成行在 `m3_fcgr_gene_and_cellcomp_audit.csv`。

临床结局只在标签可识别的队列估计。GSE18606 为急性期耐药 8 对敏感 12。GSE48498 为治疗前耐药 8 对敏感 6。

| 队列 | 特征 | n左 | n右 | 中位数差 | p | FDR q | 标签 |
|---|---|---:|---:|---:|---:|---:|---|
| GSE18606 | ifn_type_i | 8 | 12 | 0.1912 | 0.8506 | 0.8954 | [O] |
| GSE18606 | ifn_type_ii | 8 | 12 | 0.0005456 | 1 | 1 | [O] |
| GSE18606 | rig_mda5 | 8 | 12 | 0.1422 | 0.1569 | 0.4482 | [O] |
| GSE18606 | cgas_sting | 8 | 12 | -0.2449 | 0.0124 | 0.124 | [O] |
| GSE18606 | fcg_receptor | 8 | 12 | -0.2771 | 0.0691 | 0.3455 | [O] |
| GSE18606 | complement | 8 | 12 | -0.1563 | 0.2703 | 0.4914 | [O] |
| GSE18606 | il1 | 8 | 12 | 0.3533 | 0.001524 | 0.03048 | [O] |
| GSE18606 | neutrophil | 8 | 12 | 0.2515 | 0.1349 | 0.4482 | [O] |
| GSE18606 | endothelial_calcium | 8 | 12 | -0.07217 | 0.4727 | 0.7272 | [O] |
| GSE18606 | FCGR2A | 8 | 12 | 0.3159 | 0.09788 | 0.3915 | [O] |
| GSE18606 | FCGR3A | 8 | 12 | -0.01157 | 0.3837 | 0.6396 | [O] |
| GSE18606 | FCGR3B | 8 | 12 | 0.1554 | 0.7921 | 0.8954 | [O] |
| GSE18606 | FCGR2B | 8 | 12 | -0.08414 | 0.8506 | 0.8954 | [O] |
| GSE18606 | SYK | 8 | 12 | 0.1705 | 0.2703 | 0.4914 | [O] |
| GSE18606 | PLCG2 | 8 | 12 | 0.0903 | 0.5208 | 0.744 | [O] |
| GSE18606 | ITPKC | 8 | 12 | 0.4924 | 0.1813 | 0.4534 | [O] |
| GSE18606 | NFATC1 | 8 | 12 | -0.268 | 0.0691 | 0.3455 | [O] |
| GSE18606 | NFATC2 | 8 | 12 | -0.08521 | 0.238 | 0.4914 | [O] |
| GSE18606 | activating_fcgr_score | 8 | 12 | 0.031 | 0.7345 | 0.8954 | [O] |
| GSE18606 | activating_minus_inhibitory_fcgr | 8 | 12 | 0.1834 | 0.8506 | 0.8954 | [O] |
| GSE48498 | ifn_type_i | 8 | 6 | -0.2746 | 0.2284 | 0.5711 | [O] |
| GSE48498 | ifn_type_ii | 8 | 6 | -0.2989 | 0.1079 | 0.4316 | [O] |
| GSE48498 | rig_mda5 | 8 | 6 | 0.008795 | 0.5728 | 0.8275 | [O] |
| GSE48498 | cgas_sting | 8 | 6 | -0.004315 | 0.662 | 0.8275 | [O] |
| GSE48498 | fcg_receptor | 8 | 6 | 0.5362 | 0.0293 | 0.3952 | [O] |
| GSE48498 | complement | 8 | 6 | 0.1832 | 0.662 | 0.8275 | [O] |
| GSE48498 | il1 | 8 | 6 | -0.1337 | 1 | 1 | [O] |
| GSE48498 | neutrophil | 8 | 6 | 0.1378 | 0.5728 | 0.8275 | [O] |
| GSE48498 | endothelial_calcium | 8 | 6 | 0.1023 | 0.2284 | 0.5711 | [O] |
| GSE48498 | FCGR1A | 8 | 6 | -0.5927 | 0.04262 | 0.3952 | [O] |
| GSE48498 | FCGR2A | 8 | 6 | -0.6623 | 0.1419 | 0.4729 | [O] |
| GSE48498 | FCGR3B | 8 | 6 | 0.06192 | 0.8518 | 0.8966 | [O] |
| GSE48498 | FCGR2B | 8 | 6 | 0.2693 | 0.7546 | 0.8384 | [O] |
| GSE48498 | SYK | 8 | 6 | -0.2092 | 0.4136 | 0.752 | [O] |
| GSE48498 | PLCG2 | 8 | 6 | -0.03296 | 0.7546 | 0.8384 | [O] |
| GSE48498 | ITPKC | 8 | 6 | -0.4439 | 0.08125 | 0.4063 | [O] |
| GSE48498 | NFATC1 | 8 | 6 | 0.08919 | 0.662 | 0.8275 | [O] |
| GSE48498 | NFATC2 | 8 | 6 | 0.2065 | 0.345 | 0.69 | [O] |
| GSE48498 | activating_fcgr_score | 8 | 6 | -0.6193 | 0.05927 | 0.3952 | [O] |
| GSE48498 | activating_minus_inhibitory_fcgr | 8 | 6 | -0.4361 | 0.345 | 0.69 | [O] |

`[U]` GSE63881 的 OFI 标签未解码，结局检验未做。GSE237851 本地矩阵没有 nCAL 列，未下载第二份处理文件。GSE73463 没有 IVIG 耐药或冠脉病变标签。GSE18606 无 FCGR1A。GSE48498 的 204006_s_at 注释为 FCGR3B///FCGR3A，锁定合并规则保留 FCGR3B，因此 FCGR3A 不能单独识别。
全量临床行在 `m3_clinical_outcome_ivig_cal.csv`。

## 11. 病原、抗原与受体序列的元数据可行性

本节只使用本地 SOFT 和 live GEO/SRA/ENA 元数据。没有下载 FASTQ，也没有做序列病原判定。

- `[O]` GSE178491 本地文库拆分：Febrile control|ribosomal_or_globin_depletion|sra=True:30; Kawasaki Disease|polya|sra=False:15; Kawasaki Disease|ribosomal_or_globin_depletion|sra=True:136; MIS-C|polya|sra=True:10。同一去核糖体/球蛋白制备中有发热对照 30 例。15 个 polyA 川崎病样本没有 SRA 链接。
- `[O]` GSE178491 的 ENA 记录显示 176 条 run 有 FASTQ 路径。序列层面的病原与试剂污染仍未区分，因为本次没有分析序列。
- `[O]` live 检索 sra:bcr_repertoire 返回 22 条。
- `[O]` live 检索 gds:bcr_repertoire 返回 0 条。
- `[O]` live 检索 sra:iga 返回 0 条。
- `[O]` live 检索 gds:iga 返回 0 条。
- `[O]` live 检索 sra:metagenome 返回 923 条。
- `[O]` live 检索 gds:metagenome 返回 1 条。
- `[O]` live 检索 sra:16s 返回 224 条。
- `[O]` live 检索 gds:16s 返回 1 条。
- `[O]` live 检索 gds:tissue_sites 返回 1 条。
- `[O]` live 检索 sra:tissue_sites 返回 639 条。
- `[O]` 限定短语的 IgA 检索在 SRA 和 GEO 都是 0。BCR 的 GEO 检索是 0。SRA BCR 22 条属于 SRP594059，样本名为 KD、NC 和 KDCAL；NC 未解码为健康或发热对照。

| 研究 | 检索 | n | 文库 | 对照标记 | FASTQ 路径 | FASTQ bytes |
|---|---|---:|---|---|---|---:|
| SRP594059 | bcr_repertoire | 22 | RNA-Seq;RANDOM;GENOMIC | nc_token_undecoded=9;unclassified=13 | True | 3.763e+10 |
| ERP208106 | tissue_sites | 83 | AMPLICON;PCR;METAGENOMIC | control_token_undecoded=48;unclassified=35 | True | 2.455e+09 |
| ERP189738 | tissue_sites | 219 | WGS;RANDOM;METAGENOMIC | unclassified=219 | True | 1.644e+12 |
| SRP653886 | tissue_sites | 70 | WGS;RANDOM;METAGENOMIC | kd=26;unclassified=44 | True | 5.954e+11 |
| SRP564508 | tissue_sites | 34 | AMPLICON;PCR;METAGENOMIC | unclassified=34 | True | 6.391e+08 |
| SRP555507 | tissue_sites | 114 | OTHER;other;GENOMIC | kd=59;nc_token_undecoded=55 | True | 8.364e+09 |
| DRP010675 | metagenome | 83 | AMPLICON;PCR;METAGENOMIC | unclassified=83 | True | 4.213e+08 |
| DRP010470 | metagenome | 33 | AMPLICON;RANDOM PCR;METAGENOMIC | kd=11;unclassified=22 | True | 2.326e+09 |
| DRP010467 | metagenome | 57 | AMPLICON;RANDOM PCR;METAGENOMIC | unclassified=57 | True | 6.41e+09 |
| SRP419178 | metagenome | 19 | AMPLICON;PCR;METAGENOMIC | healthy_control=9;unclassified=10 | True | 6.077e+07 |
| DRP006594 | metagenome | 36 | WGS;size fractionation;METAGENOMIC | afebrile_control=7;healthy_control=5;kd=24 | True | 4.07e+09 |
| SRP229553 | metagenome | 14 | RNA-Seq;WGS;unspecified;METAGENOMIC;METATRANSCRIPTOMIC | unclassified=14 | True | 6.303e+09 |
| DRP004680 | tissue_sites | 53 | WGA;RANDOM PCR;METAGENOMIC | kd=7;unclassified=46 | True | 1.215e+11 |
| DRP000446 | tissue_sites | 80 | WGS;RANDOM;METAGENOMIC | unclassified=80 | True | 9.073e+10 |
| GSE285935 | metagenome | 114 | Other | kd=59;nc_token_undecoded=55 | False | NA |
| SRP752511 | tissue_sites | 48 | AMPLICON;PCR;GENOMIC | unclassified=48 | True | 4.384e+08 |

`[U]` 没有序列分析时，病原信号与试剂污染不能分开。若干研究的公开样本名没有明确的发热或健康对照词。afebrile 和 NC 没有被改写成发热对照。
`[U]` GSE255555、GSE168732、GSE225220、GSE225221、GSE225222、GSE225223 的 live ENA 与 SRA BioProject 查询没有返回 run。GSE345987 有 10 条公开 run，但 ENA 没有 FASTQ 路径。
小鼠模型 SRP563067 已排除在人类可行性之外。全量元数据行在 `m3_antigen_pathogen_feasibility.csv`。

## 12. Pilot A 病原扫描第一批结果

本节使用锁定附录 `protocol/analysis_addendum_m5_pilot_ab.yaml`。主 FDR 仍是 0.05。统计命中只是观察，不升格为因果病原。

- `[O]` DRP006594 DNA 对比纳入 12 个 KD 和 12 个对照。对照是 afebrile 加 healthy，afebrile 没有改写成 febrile。
- `[O]` DNA 报告了 2367 个属或种。其中 2306 个被 kitome 或背景规则挡住。
| 层级 | 名称 | KD 检出 | 对照检出 | KD 中位 RPM | Mann-Whitney q | Fisher q | 标签 |
|---|---|---:|---:|---:|---:|---:|---|
| genus | Lentivirus | 11/12 | 0/12 | 171.9 | 0.0271 | 0.006932 | [O] |
| species | Lentivirus equinfane | 11/12 | 0/12 | 171.9 | 0.06186 | 0.01583 | [O] |

这些行是锁定对比里的统计观察。它们还要经过序列复杂度和覆盖均一性随访，不能写成病原结论。
- `[U]` DRP006594 RNA 没有同分子对照，RNA 组间检验不可识别。
- `[O]` Lentivirus equinfane 的 DNA 随访：KD 中 11/12 个样本有分配 read pair。这些样本的 unique sequence fraction 中位数为 1，碱基熵中位数为 1.879。
- `[U]` 本地没有对应微生物参考基因组，覆盖均一性不可识别。没有为此额外下载基因组。
- `[O]` 同一队列 RNA KD 样本中，该分类分配到的 pair 数中位数为 4426。RNA 没有对照，所以这只是描述。
- `[U]` SRP229553 描述性扫描尚未完成。该队列没有明确对照词。
- `[U]` GSE178491 锁定抽样仍是 seed=42 的 15 对 15。本轮先放下，年龄和性别匹配仍不可识别。
- `[U]` SRP594059 的 BCR 分析本轮放下。NC 没有解码为健康或发热对照。
- `[U]` HERV 没有预声明检测方法，本轮没有做 HERV 扫描。
全量扫描行在 `m5_pilot_pathogen_scan.csv`，随访行在 `m5_pilot_followup.csv`。


## 13. M5 原始序列取证完整结果（血液 × 3 队列 + 冠脉病变组织 × 1 队列 + 外周血与冠脉 BCR/TCR）

本节汇总 5 个独立公开测序队列的完整原始 FASTQ 去宿主、已知病原扫描（Kraken2 PlusPF-8）、从头拼接未知/远缘病毒蛋白库搜索（MEGAHIT + DIAMOND blastx `--very-sensitive`）及免疫受体组库（TRUST4）取证结果。所有零结果与污染伪影按原样记录。

| 队列 | 样本与分子类型 | 已知病原 FDR 显著 | 未知/远缘病毒 RdRp 富集 | BCR/TCR 核心发现 | 关键取证与伪影排除 | 标签 |
|---|---|---:|---:|---|---|---|
| `DRP006594` | 血清宏基因组：12 KD DNA + 12 KD RNA vs 12 对照 DNA（36/36） | 0（原始命中 `EIAV` 已证伪） | 未单独拼接 | — | 唯一统计命中 `Lentivirus equinfane`（11/12 KD DNA vs 0/12 对照）经参考基因组 `NC_001450.1` 比对，100% 读段以 100.0% 一致性严格落于 `2294–3959 bp` 重组 `pol` 逆转录酶编码区，`gag/env/LTR` 为 0 → **建库逆转录酶质粒污染证伪** | `[O]` |
| `SRP229553` | 血浆病毒组：7 KD RNA + 7 KD DNA（无明确对照，14/14） | 无对照（描述性） | — | — | 7/7 RNA 无复现已知病毒、0 例 EIAV；7/7 DNA 检出 `Human mastadenovirus C`（中位 3.16 RPM），但比对至 `NC_001405.1` 显示读段全部局限在 `10.6–18.6 kb` 局部片段且 `DRP006594` 为 0/12 → 高度疑似局部片段/载体伪影 | `[O]` |
| `SRP594059` | 外周血 BCR 组库：9 KD + 4 KDCAL vs 9 NC（22/22，等深 200k 抽样） | — | — | **0 / 8** 公共克隆置换检验显著（`p = 0.33–0.78`）；**0 / 225** 多样性/同种型/IGHV 对比显著 | 163/164 个表面高共享克隆在 7/9–8/9 NC 中同样存在（扩增子跨样本 index-hopping）；过滤至丰度 ≥0.1% 且 KD 独有克隆后，≥3 例 KD 共享的公共克隆数为 **0** | `[O]` |
| `GSE178491` | 急性期全血深度非 polyA RNA-seq：14 KD vs 14 同批发热对照（锁定 30 例完成 28 例，2 例 `SRR14863896`/`SRR14864005` AWS 失败未替换） | **0 / 150** 物种（`min q = 0.4013`）；KD 已知病毒 **0 / 14** | **0 / 19** contig（`q = 0.6603–1.0000`），**0 条 RdRp** | — | **阳性对照通过**：同期发热对照中清晰检出 EBV（974 reads，26.2 RPM）与 HHV-6B（241 reads，4.2 RPM），证实流程灵敏度；19 条 DIAMOND 命中均为 `phiX174`、`M-MLV RT`、`bla` 质粒、细菌转座酶及人类 HLA-I/HSP70 同源区 | `[O]` |
| `GSE64486` | 冠状动脉病变 FFPE 非 polyA RNA-seq：8 KD（4 未治 + 4 已治）vs 7 对照（15/15，0 失败） | **0 / 277** 物种、**0 / 350** 属（`min q = 0.9983`） | **0 / 4678** contig（`min q = 0.9900`） | **冠脉壁 B/浆细胞浸润暴增 42–88 倍**（`IGH` 克隆中位数 83.5 vs 2.0，`p = 0.00145`，AUROC = 1.000；IgG `p = 0.0031`，IgA `p = 0.0405`，IgM `p = 0.0034`，TRB `p = 0.0139`）；但 8 例 KD 冠脉共 721 条功能性 `IGH` 克隆中，**精确共享公共克隆 = 0，错配-1 共享克隆 = 0**，最大单克隆占比仅 2.3%–8.3%（广泛多克隆浸润） | `Parvovirus NIH-CQV`（7/8 KD vs 5/7 对照）为已知硅胶柱试剂水污染；4 条较长无脊椎动物/真菌 RNA 病毒 contig（`k119_30030`、`k119_26442`、`k119_18901`、`k119_350`）经逐样本溯源，90%–99% 集中于单块非人读段高达 33.7% 的污染石蜡块 `KD2` 及对照 `C6`，非泛 KD 信号 | `[O]` |

### M5 综合边界与剩余未识别项
- `[O]` 跨 3 个独立血液/血清队列（共 33 例急性期 KD RNA，含 14 例 ~90M 读段深度非 polyA 全血）+ 1 个冠脉病变组织队列（8 例 KD 冠脉非 polyA RNA），均未发现任何跨个体复现的已知或未知/远缘 RNA 病毒（RdRp）。
- `[O]` 跨外周血（`SRP594059`）与冠脉病变组织（`GSE64486`），均未发现收敛性公共 IGH 克隆型（`0` 条共享）；冠脉壁呈现高度显著（`p = 0.00145`，AUROC = 1.000）但**高度多克隆**的类别转换浆细胞（IgG > IgA/IgM）与 T 细胞浸润。
- `[U]` 急性起病第 1–3 天、IVIG 治疗前的**上呼吸道/鼻咽黏膜**深度非 polyA 宏转录组 + 配对黏膜 IgA BCR 组库在当前公开数据中缺失，是检验“黏膜闪击（hit-and-run）单病原 vs 多病原触发”的唯一剩余可证伪窗口。
- 全量表见：`m5_pilot_pathogen_scan.csv`、`m5_bcr_public_clonotypes.csv`、`m5_coronary_pathogen_scan.csv`、`m5_coronary_novel_virus.csv`、`m5_coronary_bcr_tcr_summary.csv`、`m5_coronary_public_clones.csv`。


## 14. 三大死角深度扫荡完整结果（全基因组 27,750 HERV + 急性期咽拭子/淋巴结/病毒富集鼻咽抽吸液 + PalmDB 暗物质 RdRp + 超抗原 + Rowley 表位）

本节记录针对此前全部未排查死角（原发呼吸道黏膜现场、人内源性逆转录病毒 HERV、超远缘暗物质 RNA 病毒 RdRp、细菌超抗原毒素、Rowley 趋同抗体表位反向追踪）的完整实证结果：

| 死角与队列 | 样本与方法 | 关键统计结果 | 判定与解释 | 标签 |
|---|---|---|---|---|
| **死角一 A：日本急性期咽拭子 + 淋巴结** (`DRP000446`, 14/14) | 8 例发病第 2–6 天 KD 咽拭子 + KD 淋巴结 RNA/DNA vs 4 例对照咽拭子；Kraken2 + 150 个超抗原毒素基因 | 已知病毒无复现（仅 1/8 KD 检出 WU 多瘤病毒、2/8 微量 HAdV-C，淋巴结 RNA 为 0）；物种对比 **0 / 245** FDR 显著（`min q = 0.457`）；超抗原毒素 **KD 0/8、淋巴结 0/2**（对照 `C3` 检出 10 条链球菌外毒素证灵敏度） | 急性期咽部 DNA 宏基因组与淋巴结 RNA 无单一复现病原或细菌超抗原 | `[O]` |
| **死角一 B：日本病毒富集鼻咽抽吸液** (`DRP004680`, 6/6 + 全血 cDNA 2/2) | 11 KD vs 11 呼吸道感染 vs 11 腹泻对照的核酸酶病毒富集鼻咽抽吸液池；Kraken2 + **MEGAHIT 拼接（7,342 contig）+ DIAMOND（RefSeq 病毒 + PalmDB 全球暗物质 RdRp + 超抗原）+ Rowley 表位** | **阳性对照通过**（呼吸道对照清晰检出 RSV 与甲流）；KD 病毒富集鼻咽池 **PalmDB 暗物质 RdRp = 0**，仅见微量普通鼻病毒 B（0.01–0.36 RPM）及无害共栖细环病毒 TTV（48 RPM）；超抗原毒素 **0**；Rowley 表位 **0** | 经过核酸酶专门富集病毒颗粒的 11 例日本 KD 鼻咽抽吸液中，无已知或远缘暗物质新病毒 | `[O]` |
| **死角一 C：帝国理工咽拭子宏基因组** (`ERP189738`, 16/16) | 8 例非 `-Fb` 病例 vs 8 例 `-Fb` 发热对照；Kraken2 + **MEGAHIT（29,292 contig）+ DIAMOND（RefSeq + PalmDB RdRp + 超抗原）+ Rowley 表位** | **阳性对照通过**（对照 6/8 与病例 2/8 高丰度检出 HAdV-B，最高 41,201 读段）；Kraken2 **0 / 208** 物种通过 FDR（`min q = 0.175`）；**PalmDB 暗物质 RdRp = 0**；非噬菌体病毒片段 **0 / 2,582** 通过 FDR（`min q = 0.625`）；金葡菌超抗原仅 2/8 病例高载量且两组均有 6/8 检出（非泛 KD 信号）；6 条 Rowley 6-mer 均为细菌长染色体随机匹配（半数含终止密码子） | 独立欧洲急性期咽拭子队列中同样未发现单一已知/暗物质新病毒或泛 KD 超抗原 | `[O]` |
| **死角二：全基因组 27,750 个 HERV/LINE-1 位点精确扫描** (`GSE178491` 10v10 + `GSE64486` 8v7) | S3 等深流式提取 100 万读段/例，直接比对 GRCh38 全部 27,750 个 Telescope HERV/L1 位点 + 多态性 `HERV-K113`/`K115` | 急性血 vs 同批发热对照：**0 / 68** 家族（`min q = 0.962`）、**0 / 1,670** 位点（`min q = 0.501`）；冠脉壁 vs 对照：**0 / 66** 家族（`min q = 0.271`）、**0 / 2,102** 位点（`min q = 0.900`）。**直接证伪 2025 论文 `PMC12403589` 的 `HERV-K18` 特异性**：`HML2_1q23.3`（`HERV-K18`）在 KD vs 发热对照中 17.0 vs 16.5（`p = 0.52`），冠脉壁中 0.0 vs 1.0（`p = 1.00`）；唯一双队列名义交集 `MER34B_1q23.3a` 实为 `FCGR2A` 内含子顺带读取 | 排除“急性期血液或冠脉壁存在 KD 特异的 HERV 觉醒”；`chr1:160.78Mb` (`rs563781`, `p = 6.68e-6`, JPT 89.4% vs EUR 65.1%) 提示该免疫基因簇遗传梯度仍值得在东亚 GWAS 中跟进，但不表现为 `HERV-K18` 转录激活 | `[O]` |
| **死角三：Rowley 表位与 `IGHV3-74` 反向追踪** | 拿 `KPAVIPDREALYQDIDEMEEC` 6 框扫描全部 27,750 人类 HERV + 冠脉 5,400 + 鼻咽 7,342 + 咽拭子 29,292 拼接片段；并在 `SRP594059` / `GSE64486` 检验 `IGHV3-74` | 全部 69,000+ 条 HERV 与多组织拼接片段中 **0 条完整蛋白表位匹配**；独立血组库 `SRP594059` 整体 KD `IGHV3-74` 未升高（`p = 0.59`） | 当前公开血液、冠脉及咽部宏基因组中均未检出携带 Rowley 表位的微生物或 HERV 源蛋白 | `[O]` |

- 全量输出表见：`blindspot_herv_locus_gse178491.csv`、`blindspot_herv_locus_gse64486.csv`、`blindspot_herv_family_summary.csv`、`blindspot_drp000446_throat_scan.csv`、`blindspot_mucosal_viruses.csv`、`blindspot_erp189738_kraken_scan.csv`、`blindspot_erp189738_darkmatter_viral.csv`。


## 15. M6 人类 `<1` 岁冠脉 vs 心内膜/瓣膜发育易损窗口多图谱供体级取证与跨模态锚定

本节回应日本全国调查中 `<1` 岁婴儿冠脉瘤风险暴增 `2.08×–3.24×` 而同心脏瓣膜反受保护（`RR = 0.80`，`host04`/`host05`）的解剖悖论，整合 **5 套 CELLxGENE 公开人类心脏单细胞/空间图谱**（39 例独立人类供体 + 12,744 个正常成人右冠脉空间点），全部采用**严格供体级（donor-level）log2-CPM pseudobulk**，并对 `Hill 2022` 先心病/心肌病混杂、细胞数 dropout 及 `GSE64486` 冠脉壁年龄/白细胞浸润混杂执行反确认偏倚审计。

### 15.1 纳入的 5 套人类心脏单细胞/空间图谱
1. `hill2022_infant_heart.h5ad`：157,293 细胞，13 例儿科供体（**4 例 `<1` 岁婴儿 [2/3/7/8 月龄]** vs **9 例 `3–17` 岁儿童**；含动脉内皮亚群、VSMC、心内膜细胞；先心病/心肌病供体，必须经正常心脏复现与去心肌病/同病种敏感性检验）。
2. `integrated_fetal_adult_heart.h5ad`：60,668 细胞，13 例 **100% 正常健康供体**（7 例发育期 vs 6 例成人；显式标注 `endothelial cell of artery`、`smooth muscle cell`、`endocardial cell`）。
3. `sim2021_maturation_heart.h5ad`：51,176 细胞，9 例 **100% 正常健康供体**（3 例胎儿 19–20w、3 例儿童 4–14 岁、3 例成人 35–42 岁）。
4. `valve_oft_heart.h5ad`：30,125 细胞，7 例 **100% 正常健康供体**（发育流出道 + 正常成人主动脉瓣 `AV1–3`）。
5. `spatial_rca.h5ad`：12,744 个空间点（正常成人右冠状动脉 VSMC / 动脉内皮空间基线）。

### 15.2 经多重混杂审计后幸存的跨图谱复现发现（`[O]`）

在供体配对交互对比 `VSMC − Endocardial`（33 个双图谱同向 `p < 0.01` 基因，全基因组复现 Spearman `r = +0.063, p = 1.96e-12`，Fisher 同向 UP `p = 1.86e-5`）与 `ArtEC − Endocardial`（13 个双图谱同向 `p < 0.01` 基因）中，经**剔除心肌病仅比 CHD（`p_chdOnly < 0.05`）+ 校正细胞数比（`p_ncAdj < 0.05`）+ HLHS 同病种同向 + 剔除零表达伪影**严格过滤后，分别幸存 **23 个**（`VSMC − Endo`）与 **12 个**（`ArtEC − Endo`）基因，呈现两条生物学高度聚焦的发育轴：

| 发育轴 / 核心基因 | `Hill 2022` (`<1y` vs `3–17y`) | `Hill` 混杂校正 (`CHD-only` / `n_cells`) | 100% 正常心脏 (`fetal_adult_normal`) | 100% 正常发育时序 (`Sim 2021` 胎→4–14y→成人) | 成人正常右冠脉 vs 瓣膜内皮 | `GSE64486` KD 冠脉壁 (`raw` / `leukAdj`) | 标签 |
|---|---|---|---|---|---|---|---|
| **轴 1：弹性纤维/内弹力层装配程序**（Reactome 无偏富集） | `VSMC−Endo` 同向 UP 103 基因富集：`ECM organization (q=0.0028)`、`Degradation of ECM (q=0.0034)`、`Elastic fibres (q=0.0075)`、`Elastic fibre formation (q=0.0104)` | — | 同向复现 | — | — | — | `[O]` |
| `ELN`（弹性蛋白，冠脉内弹力层骨架） | `<1y` VSMC **11.39** vs `3–17y` **8.06**（同心脏心内膜持平 `6.89 vs 7.36`）；配对 `VSMC−Endo +3.44, AUC=1.000, q=0.0495` | `p_chdOnly = 0.00062`，`p_ncAdj = 0.00023`；**HLHS 同病种内** `2mo 10.47 (+3.63)` vs `3y 5.46 (+0.40)`、`4y 7.58 (+1.78)` | `VSMC−Endo +3.01, AUC=1.000, q=0.0035`（VSMC `11.18 → 7.38`，Endo `7.92 → 7.12`） | VSMC **`11.78 → 6.73 → 7.32`**（`4` 岁已降至成人基线，`<1` 岁仍处胎儿峰值！） | RCA VSMC **8.07** vs 瓣膜内皮 4.70 | `+1.15 (p=0.26)` / `leukB +1.99` | `[O]` |
| `FBLN5`（弹性蛋白装配必需支架） | `<1y` VSMC **3.41** vs `3–17y` **0.76**（CHD-only `0.10`）；Endo 持平 `4.15 vs 4.86` | `p_chdOnly = 0.033`，`p_ncAdj = 0.0235` | `VSMC−Endo +5.60, AUC=0.976, q=0.0136`（VSMC `8.76 → 3.72`） | VSMC **`5.55 → 4.75 → 1.90`** | RCA VSMC **8.20** vs 瓣膜内皮 3.29 | `-0.37 (p=0.56)` | `[O]` |
| `SKIL`（SnoN，TGF-β/SMAD 抑制子） | `<1y` VSMC **7.09** vs `3–17y` **5.38**（0 重叠，`AUC=1.000, q=0.0251`） | `p_chdOnly = 0.00033`，`p_ncAdj = 0.00006` | `VSMC−Endo +0.85, q=0.0367` | VSMC `5.94 → 5.52 → 5.79` | RCA VSMC 5.17 vs 瓣膜内皮 8.26 | **`+0.78 (p=0.030)`** / `leukB +0.75` | `[O]` |
| `NOX4`（动脉内皮氧化应激/重塑氧化酶） | `ArtEC−Endo +4.05, p=0.00053`（`<1y` ArtEC `4.24` vs `3–17y` `3.00`） | `p_chdOnly = 0.00071`，`p_ncAdj = 0.00226` | `ArtEC−Endo +2.79, p=0.00096, q=0.0516` | EC **`6.68 → 4.36 → 2.83`** | RCA ArtEC 4.81 vs 瓣膜内皮 3.29 | **`+1.74 (p=0.00091)`** / **`leukB +2.53`** | `[O]` |
| **轴 2：心内膜特异高保护 / 婴儿 VSMC 缺失屏障** (`PROCR` / `NT5E`) | `PROCR` `VSMC−Endo -3.83, AUC=0.000, q=0.0251`（婴儿 Endo **4.56** 高表达而 VSMC **0.00**）；`NT5E`（CD73）同向（Endo **5.05** vs VSMC **0.00**） | `PROCR`: `p_chdOnly = 0.00197`, `p_ncAdj = 0.00008`；HLHS 同病种内 `-4.83 vs -1.00/-0.79` | `PROCR` `VSMC−Endo -4.25, AUC=0.000, q=0.0004`（VSMC `2.85 → 5.47` 成熟后上升，Endo `8.44 → 6.81`）；`NT5E` `q=0.0070` | `PROCR` VSMC **`3.87 → 5.08 → 6.07`** 单调成熟 | 成人 RCA VSMC **4.77** / `NT5E` **5.00** | `PROCR -0.10 (p=0.83)`；`NT5E +1.49 (p=0.011)` | `[O]` |

### 15.3 明确证伪的预设假说与反确认偏倚捕获的陷阱（`[O]` / `[C]` / `[U]`）
1. **`[O]` 母源 IgG / FcRn (`FCGRT`) 冠脉开关假说被证伪**：`FCGRT` 在 `<1y` vs `3–17y` VSMC（`1.87 vs 2.16`）与心内膜（`5.24 vs 4.62`）完全平坦（`p = 0.57`），且在 `GSE64486` KD 冠脉壁无差异（`p = 0.46`）。
2. **`[O]` 已知 KD 易感 GWAS 基因与 `<1y` 冠脉发育窗口正交**：`ITPKC, CASP3, FCGR2A, BLK, CD40, ORAI1, STIM1, NFATC1–4, CD48, FAM167A, NMNAT2` 均无跨图谱复现的 `<1y` 冠脉 vs 心内膜发育切换（`Hill 2022 p = 0.15–0.99`）。`HLA-DPA1` 表面显著经逐供体拆解证实为婴儿 VSMC 与 Endo **双零减双零（`0.00 − 0.00 = 0`）伪影**。
3. **`[O]` `IL1R1/IL1RAP` 与 `CXCL12` 仅限于胎儿期，未延续至 `<1` 岁出生后**：在 `fetal_adult_normal` 中显著偏高（`q = 0.0038–0.0095`），但在 `Hill 2022` `<1y` vs `3–17y` 出生后无差异（`p = 0.29–0.83`）。
4. **`[O]` 外周血 `GSE63881` Age × CAL 浆细胞模块与冠脉发育窗口非同一基因集**：跨基因组 Spearman 呈微弱负相关（`r = -0.030 ~ -0.065`），提示血液免疫发育成熟与冠脉弹力层发育成熟是两条独立宿主轴。
5. **`[C]` / `[U]` `GSE64486` 跨模态相关性存在不可排除的年龄混杂与泛损伤重编程**：虽然发育期 `VSMC−Endo` 与 `GSE64486` KD 冠脉壁存在全基因组正相关（`r_raw = +0.1419, p = 2.1e-56`；`r_leukAdj = +0.0772, p = 1.0e-17`），但 **`GSE64486` 公开 SOFT 元数据完全缺失样本年龄字段**（且已知 KD 尸检病例以婴儿为主、对照偏大龄），同时任何急性血管损伤均可诱发泛化的“胎儿期合成型 VSMC 重编程”。因此，**公开数据无法证明该 `<1y` 冠脉弹力层发育窗口具有川崎病特异性因果效应**（仍无法区分“KD 特异机制”与“婴儿冠脉对任意重症动脉炎的通用结构脆性”）。
- 全量输出表见：`outputs/m6_heart/m6_all_donor_pseudobulk_tests.csv.gz`、`outputs/m6_heart/m6_spotlight_confounder_audit.csv`、`outputs/m6_heart/m6_developmental_timeline.csv`、`outputs/m6_heart/m6_strict_audit_VSMC_minus_Endo.csv`、`outputs/m6_heart/m6_strict_audit_ArtEC_minus_Endo.csv`、`outputs/m6_heart/m6_vs_gse64486_enrichment.csv`。


## 16. M7 “Hit-and-Run 幽灵追踪”补充取证（单细胞纯化浆母/CD8 免疫组库 + 2026 VDJdb + 日本粪便 RNA+DNA 暗物质病毒组 + 中国个体粪便 WGS）

为检验“单一病原体发病前闪击撤退（Hit-and-Run），导致住院抽血/冠脉组织已测不到病毒，但仍在**急性期纯化浆母细胞/活化 CD8 T 细胞免疫记忆**或**粪便 2–6 周长尾排毒**中留下证据”的假说，本轮在本地计算工作站完成了此前未触及的 3 个全新公开队列扫荡：

| 追踪维度与队列 | 样本与分析方法 | 核心统计与取证结果 | 判定与边界 | 标签 |
|---|---|---|---|---|
| **免疫印记：急性期单细胞 scRNA + 配对 scBCR + scTCR + 2026 VDJdb** (`GSE168732`, 15/15) | 6 例 IVIG 前急性期 KD + 6 例同人治疗后配对 + 3 例健康对照；从 10x 表达矩阵剥离纯化 **8,356 个浆母细胞**（`MZB1+JCHAIN+CD38+`，含 `P4/P5/P6` 治疗后 15%–37% 爆发、91%–97% 克隆扩增！）和**活化 `CD8+` T 细胞**；去等位基因后缀后做精确+模糊趋同（≤2 错配/≥80% 一致）、全部 39 个 `TRBV` 超抗原检验、GLIPH 4-mer 模体及 **2026 版 VDJdb（19,531 条验证人类 TRB，51 种病原）** 比对 | 1. **纯化浆母细胞 BCR 趋同**：8,356 个浆母细胞跨 ≥2 例 KD **精确共享克隆 = `0`**；扩增浆母细胞模糊共享（≥80% 同 V 同长）= **`0`**；Rowley **`IGHV3-74`** 治疗前 `3.09%`、治疗后 `3.81%`、对照 `2.58%`（`p = 0.71–1.00, q = 1.00`）且 CDR3 零共享。<br>2. **超抗原 `TRBV` 偏移**：**`0 / 39`** 过 FDR（`min q = 0.37`）；MIS-C `TRBV11-2`（`2.83% vs 2.97% vs 3.13%`）及金葡/链球菌超抗原 `TRBV` 全部平坦（`p = 0.55–0.90`）。<br>3. **GLIPH 4-mer 模体**：全 T 细胞 **`0 / 2,999`** 过 FDR（`min q = 0.954`）；活化 CD8 唯一显著 `GSYN` 经核对 100% 为 `TRBJ2-1` 胚系尾部 `...GSYNEQFF`。<br>4. **VDJdb-2026 已知病毒 TCR**：匹配 402 对克隆-病原（覆盖 EBV/CMV/流感/新冠/HBV/HCV 等 15 种），**`0 / 15` 富集（`min q = 0.992`）** | 即使剔除 99% 背景初始细胞、直击 91%–97% 克隆扩增的急性期/治疗后浆母细胞与活化 CD8 T 细胞，仍未发现针对单一已知病毒或细菌超抗原的趋同序列印记 | `[O]` |
| **粪便长尾排毒（RNA+DNA 总核酸）：日本 11 KD vs 11 腹泻对照粪便池** (`PRJDB7117` / `DRP004680`, `DRR140159` & `DRR140160`) | 27.3M 质控读段（KD 粪便）vs 16.0M（腹泻对照）；去 GRCh38 宿主 + Kraken2 PlusPF-8 + **MEGAHIT 从头拼接（44,809 条 contig ≥300 bp）** + DIAMOND `--very-sensitive`（RefSeq 病毒 + PalmDB 暗物质 RdRp + 超抗原）+ Rowley 6 框扫描 + 跨池回贴 | **阳性对照完美通过**：腹泻对照粪便清晰检出**轮状病毒 A（101 reads）**、**诺如病毒（22 reads）**及**呼吸道合胞病毒 RSV（11 reads）**；11 例日本 KD 粪便**已知人类 RNA/DNA 病毒 = `0`**；44,809 条拼接片段中**真人类/脊椎动物病毒 = `0`**（高相似 KD 富集片段全为肠道噬菌体如 `Totsukavirus`/`Lederbergvirus`/`Klebsiella phage`；唯一低分 RdRp 命中 `k141_11937` 为 25.5% 相似度 `Hubei virga-like virus 18` 且对照亦有 27 reads）；**真细菌超抗原外毒素 = `0 / 33`**；**完整 Rowley 表位 = `0`** | 日本急性期川崎病儿童粪便总核酸（同步覆盖 RNA 与 DNA 病毒）中，未检出长尾排毒的已知或暗物质新病毒及超抗原 | `[O]` |
| **粪便个体级 WGS 宏基因组：中国西北儿童粪便 DNA 病毒与超抗原** (`PRJNA1370643`, 等深流式 24 例完成 5 KD vs 7 对照，12 例因 ENA HTTPS 中断跳过未替换) | 个体级全基因组鸟枪法（非 16S）；Kraken2 PlusPF-8 + 300k R1/例 DIAMOND 超抗原直接扫描 | **人类 DNA 病毒 = `0`**（仅见 3 种肠道 crAss 类噬菌体，`0 / 3` FDR，`min q = 0.407`）；**细菌超抗原读段**：KD 中位数 `12.0` vs 对照 `17.0`（`p = 0.639`，完全无差异）；次要观察到典型住院/抗生素/肠道炎症菌群失调（人源 DNA 脱落升高 24 倍 `p = 0.0025`、丁酸菌 `Faecalibacterium`/`Roseburia`/`Coprococcus` 耗竭 `p = 0.004–0.018`，非特异病原） | 个体级儿童粪便 WGS 同样无特异 DNA 病毒或细菌超抗原毒素信号（注：WGS 不覆盖纯 RNA 病毒，且 12/24 例流式拉取受 ENA 断流影响仅保留完整 5 vs 7） | `[O]` |

- 全量输出表见：`outputs/m7_hitandrun/gse168732/gse168732_sample_summary.csv`、`clean_pb_ighv_usage.csv`、`clean_all_trbv_usage.csv`、`clean_vdjdb_species_enrichment.csv`、`outputs/m7_hitandrun/stool/prjdb7117_feces_kraken_viruses.csv`、`prjdb7117_feces_euk_viral_contigs.csv`、`prjna1370643_viral_nonphage.csv`、`prjna1370643_all_microbes.csv`。
- **纯公开数据 Hit-and-Run 最终边界（`[U]`）**：截至当前，全球公开数据库内涵盖**全血、血清、冠脉病变壁、急性咽拭子、病毒富集鼻咽抽吸液、淋巴结、粪便（RNA+DNA 及个体 WGS）、外周血及单细胞纯化浆母/CD8 免疫组库、27,750 HERV 位点**的 **11 个独立测序队列**已全部清查完毕，均为干净阴性。若要真正抓住“发病第 1–3 天闪击撤退”的未知单病原，**必须依赖新临床采样**：（1）发病第 3 天 vs 第 30 天配对 **`IgA` VirScan/PhIP-Seq 血清阳转**（绕开 IVIG 的 IgG 干扰），（2）同住无症状/初发家属鼻咽拭子，或（3）大型出生队列（如日本 JECS）发病前 1–4 周冻存冷库样本。
