# 第四轮独立综合审计与 M8 深部生态位复核（`audit04_20261229`）

日期：2026-12-29 · 响应 [PROJECT_REVIEW_AND_HANDOFF_20261229.md](../../PROJECT_REVIEW_AND_HANDOFF_20261229.md) 第五节全部五项任务，并整合最新完成的 **M8A（气道解剖×儿童肺发育×婴儿心脏图谱）** 与 **M8B（三套未动过的川崎病深部/胞内队列病毒扫描）**。所有分析均保留既有结果与原预印本 [manuscript_medrxiv.md](../../preprint_medrxiv/manuscript_medrxiv.md) 不动，全部新增产出严格落盘于本目录。

---

## 一、首页直答：哪项判断改变？哪项不变？哪项已到公开数据界限？

| 维度 | 明确判定 | 核心证据与出处 |
|---|---|---|
| **1. 哪项判断发生改变（收窄或修正）** | ① **“只有两种可能（二选一）”改为“至少三种竞争模型并列保留”**（单主导/hit-and-run 病原体、多触发汇聚共同宿主反应、非感染性环境或宿主主导过程，及混合机制）；② **“单病原体优先”在三轮删减复核后不再具有独立优先级**（移除 Rowley 系列后，零条证据单独支持单病原优于多触发；同时移除 Rowley 与疫情生态观察后，三模型完全不可区分）；③ **“瓣膜豁免（valves were spared）”收窄为“急性瓣膜病变无低龄超额（1.22%，随年龄单调上升至 ≥10 岁 2.30%）”**，且第 28 回暴露出 **≥10 岁大龄巨瘤反例（巨瘤 1.40% vs 0 岁 0.20%）**；④ **“三轮年龄差逐年增强（1.378→1.959→2.408）”证伪**：第 26–27 回仅公布 `<2 vs ≥2岁`，第 28 回公布 `0 / 1–2 / 3–4 / 5–9 / ≥10岁`，无法统一切点；将第 28 回合并为 `0–2岁 vs ≥3岁` 后比值立刻回落至 **1.581**（与前两轮一致），证明所谓“增强”实为 0 岁尖峰（`CAL/瓣膜 = 9.84x`）被 1–2 岁稀释所致；⑤ **心脏图谱 `NOX4`、`NGF`、`NTF3`、`NTRK2` 未通过健康 `VSMC_only` 单细胞类型内年龄复核**，降级/剔除；⑥ **全基因组无偏交集证伪“支气管纤毛与婴儿冠脉共享唯一特异表面受体”朴素假说**（交集 = `0` 基因）。 | [evidence_matrix.csv](evidence_matrix.csv) · [ablation_summary.csv](ablation_summary.csv) · [coronary_survey_audit.csv](coronary_survey_audit.csv) · [wave28_5age_bin_profile.csv](wave28_5age_bin_profile.csv) · [heart_atlas_sensitivity.csv](heart_atlas_sensitivity.csv) · [claim_audit.md](claim_audit.md) |
| **2. 哪项判断保持不变（且被新数据加固）** | ① **“谁患川崎病”与“患病后谁发冠脉瘤”的解剖/年龄分离**稳固：第 28 回 `<1岁 vs ≥1岁全部大龄` 小瘤/瓣膜比仍高达 **2.450（95% CI 1.830–3.280）**，且 0 岁就诊最早（≤4 病日 73.6%）却冠脉瘤最高；② **单细胞类型内（`VSMC_only`）早期心脏血管平滑肌转录信号稳固**：`ELN`（Hill `+3.33, p=0.0075`；健康胎儿/成人 `+3.81, p=0.0004`）、`SKIL`（`+1.70, p=0.0002`；健康 `+1.21, p=0.0047`）以及 **M8A 新发现的 `NGFR`（p75NTR，狂犬病逆行轴突受体：Hill `+2.24, p=0.0163`；健康 `+1.41, p=0.0095`；Sim 2021 单调 `4.20→3.32→1.64`）**在 0% 先心病图谱中完全复现；③ **健康 3 岁儿童 vs 31 岁成人肺图谱（LungMAP，零先心病、零胎儿混杂、高细胞数无截断）发现 MHC-I 总开关 `NLRC5`（纤毛 `p=0.0193`，巨噬细胞 `p=0.0098`）与 MHC-II 总开关 `CIITA`（纤毛 `p=0.0438`，血管内皮 `p=0.0170`）同步偏低**，且日本 JECS 61,862 人 GWAS 在 MHC-I（`rs7383537, P=3.07e-6`，欧洲复现 `P=0.0128`）与 MHC-II/III（`rs9270894, P=3.0e-6`）均存在提示峰；④ **外周血/胞内病毒扫描再扩三套队列仍全阴性**：M8B 36 个完成测序样本（日本 5'-cap CAGE 17/17、2025 白细胞配对 RNA 14/20、`<24h` 治疗前单细胞 5/6）零人类病毒、零 PalmDB 暗物质 RdRp、零超抗原、零 Rowley 基序（累计 13 套公开测序项目全阴性）；⑤ **共同表位 Fréchet 精确可识别区间**（不插补任何阴性分母）：2020 `KDpep1` 逐人随机单抗阳性率 `[2.56%, 27.27%]`，2025 `KDpep3` `[51.79%, 93.01%]`，2026 活体肽 `[70.59%, 100.0%]`。 | [heart_atlas_donor_audit.csv](heart_atlas_donor_audit.csv) · [shared_epitope_bounds.csv](shared_epitope_bounds.csv) · [../m8_niche/m8a_audit_lungmap_pediatric_spotlight.csv](../m8_niche/m8a_audit_lungmap_pediatric_spotlight.csv) · [../m8_niche/m8b_out/](../m8_niche/m8b_out/) |
| **3. 哪项已到达现有公开数据的硬界限** | ① **排除全部先心病供体后的 `<1岁` 出生后健康婴儿心脏/冠脉转录验证**：五套公开心脏图谱共 43 名独立供体（0 共用 ID），**健康出生后 `<1岁` 供体数 = 0**，严格**不可估计**；且缺同供体冠脉 vs 主动脉/肺动脉及蛋白免疫组化；② **病因模型最终判别（M1 vs M2 vs M3）**：公开数据缺发病第 1–3 天治疗前深部气道/淋巴结样本、缺发前出生队列生物样本库（如 JECS 冻存拭子）、缺同患儿第 3 天 vs 第 30 天配对 IgA VirScan 血清转阳；③ **Rowley 共同表位的独立外部验证与逐人阴性分母**：无外部实验室同病日发热对照盲法复现；PMC 附件（2020 S1–S6、2023 zip、2025 supp docx）受 PoW 门禁限制且 EuropePMC 不可得，2026 年仅摘要无四格拆解；④ **第 28 回冠脉初诊至首月转移个案表**：汇总边际无法排除典型+早诊子集的反例，需按月龄×病型×病日分层的个体纵向 Z 分数记录。 | [heart_atlas_donor_audit.csv](heart_atlas_donor_audit.csv) · [shared_epitope_bounds.csv](shared_epitope_bounds.csv) · [evidence_matrix.csv](evidence_matrix.csv) |

---

## 二、无法取得的资料及其实际影响

1. **Rowley 2020/2023/2025 补充附件（PMC PoW 门禁）与 2026 全文**：无法获取逐人阴性测试抗体数、发热对照逐人病日、GST 排除人数与 2026 新增 5 例四格拆解 → 影响：只能给出无插补的 Fréchet 精确可识别区间，无法做重叠病日精确比较或精确单抗抽样均值。
2. **健康 `<1岁` 出生后人类心外膜冠脉及同供体大动脉单细胞/蛋白图谱**：公开图谱中 0 例健康 `<1岁` 供体 → 影响：无法分离先心病混杂与出生后婴儿发育效应，也无法区分“冠脉特异”还是“全身动脉普遍发育”。
3. **日本全国调查第 26–28 回个案级纵向超声 Z 值表**：第 26–27 回仅公布 `<2 vs ≥2岁`，第 28 回合并 `1–2岁` → 影响：三轮年龄切点无法统一；第 28 回双重限制下界跌破 1。
4. **M8B ENA 远端传输中断样本**：`PRJNA1338940` 6/20 例及 `PRJNA826467` 1/6 例因 ENA HTTPS 传输截断未纳入拼接，已如实记录于 `*_runs.csv`。

---

## 三、交付物索引与复算命令

- 病因证据矩阵与三轮删减复核：[evidence_matrix.csv](evidence_matrix.csv) · [ablation_summary.csv](ablation_summary.csv)
- 共同表位复用与无插补可识别区间：[cohort_overlap.csv](cohort_overlap.csv) · [shared_epitope_bounds.csv](shared_epitope_bounds.csv)
- 冠脉调查五年龄段剖面与切点敏感性：[wave28_5age_bin_profile.csv](wave28_5age_bin_profile.csv) · [coronary_survey_audit.csv](coronary_survey_audit.csv)
- 五心脏图谱 43 供体逐人核查与单细胞类型内/去先心病复核：[heart_atlas_donor_audit.csv](heart_atlas_donor_audit.csv) · [heart_atlas_sensitivity.csv](heart_atlas_sensitivity.csv)
- 稿件逐句主张审计与建议修改稿（原稿未改）：[claim_audit.md](claim_audit.md) · [manuscript_medrxiv_revised_suggested.md](manuscript_medrxiv_revised_suggested.md)
- 复算代码与日志：[src/audit04_compute.py](../../src/audit04_compute.py) · [src/audit04_evidence_matrix.py](../../src/audit04_evidence_matrix.py) · [audit04_compute.log](audit04_compute.log)

```sh
# 本地一键复算（不覆盖旧目录与原稿）
.venv/bin/python src/audit04_compute.py
.venv/bin/python src/audit04_evidence_matrix.py
```
