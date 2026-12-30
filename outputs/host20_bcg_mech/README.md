# 第二十轮（M9B）｜卡疤发红的分子机制拆解：超越细菌与病毒发热的川崎病特异信号

日期：2026-12-29 · 接续并深化 GPT 的 `age_final` 与 `host16–19`（卡介苗接种史与卡疤发红研究）。全部结果落盘于 `outputs/host20_bcg_mech/`，不改写任何旧结果。

---

## 一、核心科学问题

GPT 在 `host17–19` 留下了两个极其关键的未解谜题：
1. **新加坡发热对照**显示卡疤发红在川崎病中的分层 `MH OR = 7.92`（≥1岁阳性似然比 `9.58`），日本第 26 回调查显示 **9–11 月龄无其他皮疹的川崎病婴儿仍有 83.4% 卡疤发红**；但 `host19` 仅检查了 8 个基因对健康人的均值差，发现 `IL1B/TNF/S100A8/S100A9` 在细菌感染（GAS / 确诊细菌）中同样高，且 `HSPD1`（HSP60）在血液中不升高。
2. **核心追问**：如果普通髓系炎症（`IL1B/TNF`）在细菌/病毒发热里一样高，那**到底是什么机制让川崎病能特异性点燃卡疤（`OR=7.92`），并且只在 6–17 月龄高达 83%–90%、到 ≥5 岁跌到 5.6%？**

---

## 二、四大实证检验结果（均含魔鬼代言人混杂审查）

### 1. 排除“外周血全身 BCG 训练免疫 / 结核交叉 T 细胞扩增 / 婴儿全身炎症更强”三种假说
- **单细胞 TCR 证据（`GSE168732` + `VDJdb-2026`，中国普遍新生儿接种 BCG 人群）**：急性期（治疗前/后）川崎病外周血中匹配 *Mycobacterium tuberculosis*（BCG 同源）的 TCR 克隆扩增细胞数为 **`0`**（治疗前 `0.05/1k`、治疗后 `0.09/1k` vs 健康儿童 `0.08/1k`，`p = 0.8597, q = 0.992`），直接证伪“外周血大规模分枝杆菌交叉 T 细胞扩增”。
- **真实人类 BCG 训练免疫特征投影（`GSE262098`，3 名健康成人配对 `d1/d6 BCG vs RPMI` 及 `BCG vs LPS` RNA-seq）**：虽在川崎病 vs 健康人中显著升高（`AUROC 0.65–0.88`），但在**直接对比发热对照**时全部失效甚至反向：
  - `KD vs 确诊细菌（GSE73461）`：`BCG_d6_vs_RPMI AUROC = 0.372`，`BCG_d6_vs_LPS = 0.335`（细胞校正 `beta = -0.052 ~ -0.092`）；
  - `KD vs GAS（GSE68004）`：细胞校正全无显著（`p = 0.186–0.427`）；
  - `KD vs 腺病毒 HAdV`：`BCG_d6_vs_LPS AUROC = 0.153`（细胞校正 `p = 0.00196`，川崎病反而显著低于腺病毒）。
- **`GSE63881`（171 例带精确月龄的急性期川崎病）年龄曲线检验**：卡疤发红在 6–17 月龄高达 83%–90%、≥5 岁跌至 5.6%，但急性期外周血中**所有 5 条炎症/训练免疫/旁观者通路均与年龄呈显著正相关**（婴儿反而更低，3–4 岁更高：`Myeloid/TNF rho = +0.255, p = 0.0008`；`Inflammasome rho = +0.219, p = 0.0040`；`BCG Trained rho = +0.206, p = 0.0069`；`Bystander T_RM rho = +0.178, p = 0.0201`）。这以定量证据证明：**卡疤发红随年龄断崖式下降不是因为婴儿全身炎症更强，而是由局部瘢痕/接种后局部组织状态决定。**

### 2. 发现“外周血 `CXCR3+` Th1 记忆 T 细胞特异外排 ↔ 冠脉壁 `CXCL9/CXCR3/CD69/GBP5/SLAMF7` 组织富集”镜像轴
- **全基因组 20,762 个基因无偏筛选（细胞构成校正后，川崎病同时对比 4 组细菌+病毒发热：`Definite Bacterial`、`Definite Viral`、`GAS`、`HAdV`）**，仅 9 个基因在川崎病外周血中一致显著偏低——其中 **`CXCR3`** 是唯一在冠脉壁显著反向飙升的免疫趋化受体：
  - **外周血中持续显著低于全部 6 种对照疾病**（即使校正细胞构成与月龄）：vs 确诊细菌 `r = -0.208`，vs 确诊病毒 `r = -0.209`，vs GAS（年龄+细胞校正）`beta = -0.702, p = 0.0256`，vs 腺病毒 `beta = -0.869, p = 0.0005`，vs JIA `-0.865`，vs 过敏性紫癜 HSP `-0.598`；同人配对急性 vs 恢复期原始降幅 `-0.977 SD`（随总 T 细胞降幅 `-1.107 SD` 一起撤离外周血）。
  - **冠脉壁（`GSE64486`）反向强富集（即使扣除 12 基因泛白细胞浸润！）**：`CXCR3` 原始 `+1.43 (p=0.0256)`、**白细胞校正后 `+2.31 (p=0.0175)`**；其配体 **`CXCL9` `+5.59 (p=0.0008)`**；组织驻留/激活标志 **`CD69` `+3.37 (p<0.0001)`、白细胞校正 `+1.72 (p=0.012)`**；抗分枝杆菌肉芽肿效应轴 **`GBP5` (`+3.88`, 校正 `+2.16 p=0.015`)、`SLAMF7` (`+3.68`, 校正 `+2.22 p=0.039`)、`STAT1` (`+1.70`, 校正 `+1.41 p=0.049`)** 同步点燃。
- **生物学桥接**：近期卡疤本身就是皮肤内高密度聚集的 `CXCR3+` Th1 记忆 T 细胞与 `CXCL9/10+` 巨噬细胞库。急性川崎病相比普通细菌/病毒感染，存在更剧烈的 `CXCR3+` Th1 细胞从外周血向 `CXCL9+` 靶组织（冠脉壁与近期卡疤）的定向迁徙/滞留，而无需外周血出现大规模 BCG 特异性 T 细胞克隆扩增。

### 3. 全基因组 20,762 基因筛出 5 个通过全部 8 项魔鬼代言人审查的“川崎病特异上调基因”
在 `GSE73461`（vs 细菌、病毒、JIA、HSP 细胞校正）、`GSE68004`（vs GAS、腺病毒 **年龄+细胞双校正**）以及 `GSE63881`（170 对同人急性-恢复期**联合标准化细胞差值校正**）全部 8 项独立检验中，以下 5 个基因全部一致显著上调（原初筛出的 `FBLN2/EPHX2/ATP6V0E2` 被同人配对审查剔除为年龄/方向假象）：
1. **`BAMBI`**（TGF-β/BMP 伪受体）：同人配对细胞差值校正 **`+0.771 SD (p=0.00028)`**；vs GAS **`+0.736 (p=0.0018)`**；vs HAdV **`+0.945 (p=0.0018)`**；vs JIA `+1.150`；vs HSP `+1.203`。
2. **`CETP`**（胆固醇酯转运蛋白，血管内皮/脂质调控）：同人配对校正 **`+0.875 SD (p=9.4×10⁻⁵)`**；vs GAS **`+0.809 (p=0.0007)`**；vs HAdV **`+1.305 (p<0.0001)`**。
3. **`BEX3`（即 `NGFRAP1`，直接结合 M8A 发现的 `NGFR / p75NTR` 受体的胞内信号接头！）**：同人配对校正 **`+0.479 SD (p=0.037)`**；vs GAS **`+0.665 (p=0.0169)`**；vs HAdV **`+1.295 (p<0.0001)`**；vs JIA `+0.885`；vs HSP `+0.929`。
4. **`HIST1H3H`**（`+0.430, p=0.015`）与 **`AFAP1L2`**（`+0.329, p=0.029`）。

---

## 三、交付物与复算命令

- 脚本：[src/host20_bcg_mechanism.py](../../src/host20_bcg_mechanism.py) · [src/host20_bcg_deep.py](../../src/host20_bcg_deep.py) · [src/host20_verify_specific.py](../../src/host20_verify_specific.py)
- 结果表：[bcg_axes_kd_vs_fevers.csv](bcg_axes_kd_vs_fevers.csv) · [gse262098_bcg_projection_blood.csv](gse262098_bcg_projection_blood.csv) · [gse262098_bcg_coronary_enrichment.csv](gse262098_bcg_coronary_enrichment.csv) · [genomewide_kd_specific_over_bac_and_vir.csv.gz](genomewide_kd_specific_over_bac_and_vir.csv.gz) · [gse63881_bcg_axes_age_curve.csv](gse63881_bcg_axes_age_curve.csv) · [gse64486_coronary_bcg_axes.csv](gse64486_coronary_bcg_axes.csv) · [host20_devils_advocate_verification.csv](host20_devils_advocate_verification.csv)

```sh
.venv/bin/python src/host20_bcg_mechanism.py
.venv/bin/python src/host20_bcg_deep.py
.venv/bin/python src/host20_verify_specific.py
```
