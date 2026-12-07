# 阶段 7 项目整合与数据冻结（Stage 7 Integration）

- 日期：2026-12-06
- 状态：**Stage 0–6 已完成并分别通过独立审查**；本文件汇总可写/不可写结论与冻结清单
- 关联：`05_docs/stage2_results.md`、`stage3_results.md`、`stage4_results.md`、`stage5_results.md`、`stage6_results.md`；审查记录 `review_stage*.md`

## 1. 数据集清单

| 数据集 | 用途 | 规模 | 统计单位 |
|---|---|---|---|
| GSE218081 | 小鼠 DC–PDT/MTX 共培养 bulk | 40,834 基因 × 12 样本（3 组 × 4 小鼠） | 小鼠（4/组） |
| GSE197543 | 人 GBM 单细胞（center/periphery/PBMC） | 45,466 细胞 / 14 样本 / 5 患者 | 患者（n=5；配对 n=4/5） |
| 成人 GBM 图谱（Zaman 2026） | DC/髓系探索 | 638,930 细胞；DC 237/13 供体（LODO 后 95/12） | 供体 |
| GSE131928（Neftel 2019） | 恶性状态分层 | 24,131 细胞（S2 7,930；10X 16,201） | 细胞（标签）+ 样本（检验） |
| GSE237183 | Visium 空间 | 13 张 IDH-wt 切片 / 5 患者 / 25,488 spots | 患者（切片嵌套） |
| TCGA-GBM/LGG | 临床关联/生存 | 172+530 样本（166+516 患者） | 患者 |
| CGGA 693/325 | 临床关联/生存 | 693 / 325 患者 | 患者 |

## 2. 各阶段核心数字（冻结值）

| 阶段 | 核心结果 | 数字 |
|---|---|---|
| Stage 2 | GSE218081 差异分析 | 27,217 基因检验；PS vs MTX q<0.05 **12,107**（4,344↑/7,763↓） |
| Stage 2 | 模块 | **M_shared 69**、**M_rel 240**（|log2FC|>1）；剔除 DC3/DC3_PS 重叠 0.884/0.800；KEGG：M_shared ECM/整合素，M_rel 趋化因子 |
| Stage 3 | 同源映射 | M_shared 56/69（54 一对一）；M_rel 188/240（174 人类基因，矩阵内 146） |
| Stage 3 | 评分一致性 | M_rel：ssGSEA vs rank 0.986、vs GSVA 0.921（稳健）；M_shared 不稳健（仅背景） |
| Stage 4 | GSE197543 髓系 | center vs periphery Δz **−0.851**（1+/3−，n=4，p=0.625）；tumor vs PBMC **−0.006**（2+/3−，n=5，p=1.0） |
| Stage 4 | GSE131928 状态 | S2 6,863 hierarchy（NPC 2,102/AC 1,931/MES 1,619/OPC 1,211）；10X 16,201 TPM-derived；全 24,131 比例 MES 36.9%/AC 25.0%/NPC 21.0%/OPC 12.7%；配对/Friedman 与 AUCell 敏感性均无跨平台一致差异；287 个仅 state |
| Stage 4 | 成人图谱 DC | pooled DC 0.0505 vs 其他髓系 0.0707（Δ**−0.0203**）；LODO Δ**−0.00003**；excess 方向 3/5、4/4 |
| Stage 5 | GSE237183 空间 | Moran's I **0.204–0.818**（中位 0.566）；切片级 13/13 p=0.001、患者 **5/5** 同向；HH 富集 5/5 患者同向 |
| Stage 5 | 髓系共定位 | 随机基因集对照后 excess **0/13** 为正（raw）；高四分位差值 raw 11/13 正（−0.094~+0.271）、count-adjusted **11/13 正**（−0.105~+0.076）→ 未观察到特异共定位 |
| Stage 6 | 临床关联 | IDH-mut 更低（Cliff −0.49/−0.64/−0.64）；高 grade 更高（Spearman 0.331/0.401） |
| Stage 6 | 生存 | 单因素 HR：TCGA 1.42、LGG 1.74、GBM 1.07（ns）、CGGA-693 1.52、325 1.57；校正后 693 **1.08（ns）**、325 1.22（p=0.013） |

## 3. 可写 / 不可写结论（论文边界）

**可写（关联性、探索性）**
1. PDT-DC 共培养存在可重复的转录程序（M_shared 69 / M_rel 240），可映射到人源同源基因并稳定评分；
2. 人源髓系中 M_rel 未显示稳定的区域（center vs periphery）或肿瘤-血液差异；
3. 成人图谱 DC 中未观察到 M_rel 富集（LODO 后差异消失）；
4. GSE131928 恶性四状态间未观察到跨平台一致的 M_rel 差异；
5. GSE237183 中 M_rel 呈稳健空间正自相关（患者 5/5 同向），但与髓系 marker 的空间共定位在随机基因集对照后不特异；
6. TCGA/CGGA 中 M_rel 与较差 OS 的单因素关联明确，但校正 IDH/grade 后明显衰减。

**不可写（超出证据）**
- ❌ “PDT-DC 程序在肿瘤 DC/中心富集”；
- ❌ “M_rel 是 DC 特异/恶性状态特异程序”；
- ❌ “M_rel 是独立预后因子/临床生物标志物”；
- ❌ 任何因果、疗效、细胞通讯、治疗反应预测的表述；
- ❌ 把 10X TPM-derived 标签、hierarchy 象限标签称为“Neftel 原版 per-cell states”。

## 4. 跨阶段限制（论文必须披露）

- 小鼠 n=4/组；人 GSE197543 n=5（配对 4/5）；图谱 DC 稀有（LODO 后 95）；TCGA/CGGA 观察性；
- 评分口径：Stage 4–6 主评分=样本内平均秩（预注册 v1.4 记录偏离）；rank 与 AUCell 并不高度一致（S2 ρ=0.43、10X ρ=−0.12），AUCell/ssGSEA/GSVA 已作敏感性（GSE131928、Stage 3、GSE197543 伪批量）；
- **M_AP/M_costim 阳性对照未评分**：缺人源同源映射/表达数据，列为限制；
- M_rel 与表达深度/总 counts 相关（Stage 5：+0.52~+0.92）；
- 空间 spot 多细胞；切片嵌套于患者；区域比较描述性；
- 临床：TCGA 无 IDH/MGMT（IDH 来自 cBioPortal，NA 多）；CGGA 未校正原发/复发；平台差异；
- 多重比较：各阶段已做 BH/置换，但多模型/多敏感性仍增加假阳性风险。

## 5. 冻结清单

- [x] consistency_sweep 问题全部修复（`05_docs/consistency_sweep.md`）
- [x] Results 草稿数字与表/日志一致（`05_docs/manuscript_results_draft.md`）
- [x] 图 1–6 面板齐全、图注含 n/单位（`05_docs/figure_plan.md`）
- [x] 所有 Stage 报告结论统一为“未观察到……证据”
- [x] git clean；tag `frozen_v1`
