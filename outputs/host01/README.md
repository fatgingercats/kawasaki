# 宿主遗传与组织复核 01 · 2026-12-29

事后探索。项目根目录用 .venv/bin/python 分别执行 src/host_ratio.py、src/host01.py 和 src/host_expression.py。输入沿用本地 GWAS、GEO 文件。

- ratio.csv 将 HapMap 对照频率代入每等位基因 OR 1.32，假设 Hardy–Weinberg 平衡、稀有病、效应跨群体相同，平均相对风险近似 (1+0.32p)²。JPT、CHB、CEU 仅为代理，未匹配夏威夷病例。ITPKC 极限列假设两组风险等位基因频率分别为 1 和 0、独立乘性 OR 1.52，非群体实际估计。来源 [频率](https://mhlw-grants.niph.go.jp/system/files/2009/093161/200936001B/200936001B0023.pdf) · [KD效应](https://pubmed.ncbi.nlm.nih.gov/22081228/) · [参照发病率](https://pmc.ncbi.nlm.nih.gov/articles/PMC3118023/)。
- lookup.csv 从两个欧洲GWAS文件查六个位点，13537 命中五个，14243 无匹配，缺失不可解释为阴性。尚无东亚全量数据支持联合归因。
- artery.csv 用 GSE64486 SOFT 文件名解码8例及7对照，原表达矩阵同符号取均值。6基因双侧秩检验分组BH。调整模型以 PTPRC 代理白细胞信号，两组重叠很少，存在外推。batch.csv 用列名前缀作潜在批次代理，未确认实际批次，普通线性回归未校正p及逐一样本剔除系数范围。ITPKC 方向稳定，不能区分炎症后变化和先天易感。缺其他动脉对照。
- age.csv 使用 GSE68004 原强度同基因探针中位数，89 KD 对 36 感染对照。性别调整、年龄以月取 log2，HC3，6基因分别对组内斜率和交互做BH。无显著交互。未检验基因型与年龄交互。
