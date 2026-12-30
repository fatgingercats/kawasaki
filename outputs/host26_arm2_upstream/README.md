# 第二十六轮（路线 A）｜无偏上游分子开关反推：彻底拆清川崎病“第一臂（冠脉壁）”与“第二臂（外周血特异内核）”的两套总闸

日期：2026-12-29 · 基于 `host20` 跨 4 种细菌/病毒发热校正后的全基因组特异基因（Top 60 上调 / Top 60 下调）与 `GSE64486` 白细胞校正冠脉壁 Top 100 上调基因，接入 Enrichr（11 个扰动/通路库）与 ChEA3 综合转录因子预测完成无偏上游反推（[Enrichr全表](host26_enrichr_upstream_regulators.csv) · [ChEA3转录因子表](host26_chea3_tfs_arm2_up.csv)）。

---

## 一、冠脉壁（`GSE64486` 白细胞校正 Top 100）：第一配体 = `IFNG`，第一细菌扰动 = 结核分枝杆菌！
- **LINCS L1000 全人类配体库前 4 名全部是 `IFNG`（干扰素-γ）**：`OR = 24.8–28.9`，`FDR = 8.8×10⁻¹⁵`（命中 `IFI44L, RSAD2, MX1, MX2, IFIT1, IFIT2, OAS1, OAS2, HLA-DRA/DPA1/DPB1/DQB1, CD74, HERC6, XAF1`）；
- **GEO 微生物扰动库前列精准命中 `Mycobacterium tuberculosis`（BCG 同属！）**：鼠肺 `GDS4967`（`OR = 8.52, FDR = 1.8×10⁻⁹`）与人 THP-1 巨噬细胞 `GDS4781`（`OR = 10.00, FDR = 4.5×10⁻⁹`），命中 `ZBP1, GBP5, RSAD2, IFIT1/2, OAS1/2, CXCR3, SLAMF7, TLR7, HERC6, CCR2`。

---

## 二、第二臂（跨 4 种细菌/病毒发热全胜的川崎病外周血特异 Top 60 UP）：核心竟是“动脉内皮-心脏成纤维重塑 + 巨核细胞/血小板主控转录因子”！
- **细胞来源富集（`Tabula Sapiens`）**：第一名 **`Blood-platelet`**（`OR = 14.76, FDR = 0.0062`）；
- **通路富集（KEGG + MSigDB Hallmark）**：**Wnt / Hippo / TGF-β / EMT 血管重塑轴**（`LEF1, AXIN2, BMP6, TGFBR2, BAMBI, DAB2, SERPINE2, FBLN2, MYLK`, `OR = 7.2–17.3, FDR = 0.014–0.045`）；
- **ChEA3 综合转录因子排名前 10（全员精准指向“动脉内皮/血管重塑 + 巨核细胞/血小板”）**：
  - **#1 `MEOX1`**（Score 33.0）：著名心脏成纤维/TGF-β 血管纤维化主控开关；
  - **#2 `PRRX1`**（Score 35.3）：血管平滑肌/动脉间质转化主控开关；
  - **#3 `SOX17`**（Score 53.3，直控 **`BAMBI, ESAM, SERPINE2, EGF, LEF1, BMP6, PTK2, TGFBR2`**）：**动脉内皮主控转录因子（已知动脉瘤易感基因！）**；
  - **#6 `MEIS1` + #9 `PBX3`（强制异源二聚体搭档！）**：合计命中 60 个基因里的近半壁江山，直控 **`CETP, BEX3, BAMBI, HIST1H3H, PTCRA, ACRBP, TSC22D1, ESAM, F2RL3, TGFBR2, MYLK`**——正是人类**巨核细胞/血小板生成与心肌再生总开关**；
  - **#10 `ERG`**：血管内皮与巨核细胞完整性主控因子（直控 `BAMBI, ESAM, LEF1, BMP6, TGFBR2`）。

---

## 三、川崎病外周血特异下调 Top 60 DOWN（比所有细菌/病毒发热都低）：增殖期免疫细胞从外周血集体消失！
- **Enrichr 全库第一富集**：**`E2F4`（`OR = 7.64, FDR = 1.2×10⁻⁵`）、`G2-M Checkpoint`（`OR = 11.31, FDR = 0.00037`）、`E2F Targets`（`OR = 11.31, FDR = 0.00037`）**，命中 `MCM2, MCM4, TPX2, HJURP, NCAPG, TTK, DLGAP5, NDC80, PKMYT1, TIPIN` + **`CXCR3`**。
- **生物学含义**：细菌与病毒发烧时，外周血里塞满正在快速分裂的免疫细胞（`E2F4 / G2-M` 高）；而急性期川崎病恰好把**正在增殖的 `E2F4+` + `CXCR3+` 免疫细胞从外周血抽空**，与冠脉壁/淋巴结/卡疤的局部滞留完全互为镜像！
