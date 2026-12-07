# 论文图规划（Figure Plan，v1）

- 日期：2026-12-06
- 对应 `stage7_integration.md`；图 2–6 使用已有 PNG；图 1 为设计示意图（已生成 `stage7_fig1_design.png`）

## Figure 1 — Study design & data flow（已生成）

- 文件：`04_results/figures/stage7_fig1_design.png`（已生成）；面板 a：小鼠 GSE218081 → 模块；
- 面板 b：人源验证链（GSE197543、成人图谱、GSE131928、GSE237183、TCGA/CGGA）。
- 工具：DrawIO/Illustrator；标注 n 与统计单位。

## Figure 2 — Mouse PDT-DC program（GSE218081）

| 面板 | 内容 | 现有文件 |
|---|---|---|
| a | PCA/QC（12 样本，PC1 86.9%） | `gse218081_qc_pca.png` |
| b | PS vs MTX 火山图（27,217 基因；q<0.05 12,107） | `gse218081_volcano_PS_vs_MTX.png` |
| c | 模块代表基因热图（12 样本） | `stage2_module_heatmap.png` |
| d | KEGG ORA（M_shared/M_rel top 通路） | `stage2_kegg_bar.png` |

图注：n=4 只独立小鼠/组；DESeq2 Wald q（BH）；火山图阈值 q<0.05。

## Figure 3 — Human myeloid localization（GSE197543 + adult atlas）

| 面板 | 内容 | 现有文件 |
|---|---|---|
| a | GSE197543 center vs periphery 配对（n=4 患者） | `stage4_gse197543_region_pairs.png`（左） |
| b | GSE197543 tumor vs PBMC 配对（n=5） | 同上（右） |
| c | 成人图谱 DC vs 髓系供体级 Δ（n=8 供体；LODO 95 DC） | `stage4_atlas_dc_delta.png` |

图注：统计单位=患者/供体；箱线=中位/IQR；配对连线为同一患者。

## Figure 4 — Malignant state specificity（GSE131928）

| 面板 | 内容 | 现有文件 |
|---|---|---|
| a | S2 样本级 M_rel 状态评分（n=28 样本） | `stage4_gse131928_state_scores.png`（左） |
| b | 10X 样本级（n=10） | 同上（右） |

图注：S2 6,863 hierarchy 细胞（287 个仅 state）；10X 16,201 TPM-derived；配对 Wilcoxon/Friedman；点=样本×状态均值。

## Figure 5 — Spatial structure（GSE237183）

| 面板 | 内容 | 现有文件 |
|---|---|---|
| a | 代表性切片 M_rel 空间图（3 张） | `stage5_spatial_maps.png` |
| b | Moran's I 按切片（13 切片/5 患者） | `stage5_moran_by_slice.png` |
| c | HH 邻域富集 z（raw/count-adjusted） | `stage5_neighborhood.png` |
| d | 髓系共定位 excess（raw vs count-adjusted） | `stage5_myeloid_coloc.png` |

图注：25,488 spots；13 张 IDH-wt 切片；999 次置换；患者 5/5 同向；髓系共定位随机对照后不特异。

## Figure 6 — Clinical associations（TCGA/CGGA）

| 面板 | 内容 | 现有文件 |
|---|---|---|
| a | Cox 森林图（uni/multi，5 队列） | `stage6_forest_survival.png` |
| b | IDH/Grade 箱线（患者级 z） | `stage6_idh_grade.png` |
| c | KM 中位 OS 三分位（log-rank） | `stage6_km_median.png` |

图注：每队列分开、患者级；HR per SD；校正变量见图；观察性关联，非因果。

## 状态

- [x] Figure 1 设计示意图（`stage7_fig1_design.png`）
- [x] Figure 2c/2d（模块热图 + KEGG 条形）
- [x] Figure 5d（髓系共定位 excess）
- [ ] 统一字号/配色/导出 300 dpi（投稿前）
- [x] 图注与 Results 数字一致性（T7d 复审前）
