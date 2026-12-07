# -*- coding: utf-8 -*-
"""由 atlas_dc_markers.json 生成 05_docs/audit_atlas_dc.md，并把结论摘要写回 JSON。"""
import io
import json

JSON_PATH = r"E:\glioma_pdt_analysis\04_results\logs\atlas_dc_markers.json"
MD_PATH = r"E:\glioma_pdt_analysis\05_docs\audit_atlas_dc.md"

d = json.load(open(JSON_PATH, encoding="utf-8"))
adult = d["adult"]
ped = d["pediatric"]

MARKERS = ["CD1C", "CLEC9A", "FCER1A", "ITGAX", "HLA-DRA", "HLA-DPB1", "LAMP3", "CD14", "LYZ", "CD68", "MRC1", "CD83"]


def cell_types(ds):
    return [c for c in ("dendritic cell", "monocyte", "macrophage", "microglial cell", "myeloid cell", "cycling myeloid cell") if c in ds["marker_stats"]]


def table(ds, title, note=""):
    cts = cell_types(ds)
    lines = ["#### %s" % title, ""]
    if note:
        lines += [note, ""]
    lines.append("| marker | " + " | ".join(cts) + " |")
    lines.append("|---|" + "|".join(["---"] * len(cts)) + "|")
    for m in MARKERS:
        cells = []
        for ct in cts:
            st = ds["marker_stats"][ct][m]
            cells.append("%.1f%% (%.2f)" % (st["pct_positive"], st["mean"]))
        lines.append("| %s | %s |" % (m, " | ".join(cells)))
    lines.append("")
    lines.append("> 格式：阳性率（均值）。阳性定义：存储值 > 0；本数据 X 为标准化值（非原始 counts），均值只用于跨细胞类型相对比较。")
    lines.append("")
    return lines


lines = []
lines.append("# 图谱 DC 注释质量验证（T2）")
lines.append("")
lines.append("- 日期：2026-12-06")
lines.append("- 执行：atlas-dc-audit（subagent）")
lines.append("- 数据：成人 `diffuse_atlas.h5ad`（638,930 细胞）、儿科 `pediatric_hgg_myeloid.h5ad`（24,551 细胞）")
lines.append("- 方法：按 X 的 CSR 逐块 streaming 读取（未整表载入 float64），只保留目标细胞（DC + 髓系）的 12 个 marker 的表达和/正性统计；阳性 = 存储值 > 0")
lines.append("")
lines.append("## 0. 关键前提")
lines.append("")
lines.append("- 两套 h5ad 的 X 均为 **标准化值（dtype float，非整数）**，不是原始 counts；因此“阳性率”是“标准化后表达 > 0”的比例，**均值仅用于相对比较**，不能当作 count 或 CPM。")
lines.append("- 成人图谱 IDH-wt GBM 子集：DC 237 个 / 13 供体（donor31 一人 142 个，占 60%）。")
lines.append("- 儿科图谱：DC 391 个 / 15 供体（snRNA-seq，核内 RNA，胞质 marker 检出偏低）。")
lines.append("")
lines.append("## 1. 成人 GBM 图谱（IDH-wt 子集）")
lines.append("")
lines += table(adult, "表 1：成人图谱 DC 与髓系 marker（IDH-wt GBM）")
lines.append("## 2. 成人图谱 leave-one-donor-out（排除 donor31）")
lines.append("")
lodo = adult["lodo"]["donor31"]
lines.append("- 排除 donor31 后剩余 DC：**%d 个 / %d 位供体**（%s）。" % (
    lodo["dc_remaining"], len(lodo["dc_by_donor_remaining"]),
    ", ".join("%s=%d" % (k, v) for k, v in lodo["dc_by_donor_remaining"].items())))
lines.append("")
lines.append("| marker | DC 阳性率 (均值) | 其他髓系 阳性率 (均值) |")
lines.append("|---|---|---|")
for m, v in lodo["markers"].items():
    lines.append("| %s | %.1f%% (%.2f) | %.1f%% (%.2f) |" % (m, v["dc_pct"], v["dc_mean"], v["other_pct"], v["other_mean"]))
lines.append("")
dirs = lodo["per_donor_direction"]
lines.append("逐供体方向（%d 位供体；DC 均值 > 其他髓系记 ✓）：" % len(dirs))
lines.append("")
lines.append("| marker | DC>其他 的供体数 |")
lines.append("|---|---|")
for m in ("CD1C", "CLEC9A", "FCER1A", "HLA-DRA", "CD83"):
    pos = sum(1 for rec in dirs.values() if rec[m])
    lines.append("| %s | %d / %d |" % (m, pos, len(dirs)))
lines.append("")
# 全供体方向（含 donor31）
lines.append("含 donor31 的全供体方向（%d 位有足够 DC 的供体）：" % len(adult["dc_vs_myeloid_by_donor"]))
lines.append("")
lines.append("| marker | DC>其他 的供体数 |")
lines.append("|---|---|")
for m in ("CD1C", "CLEC9A", "FCER1A", "HLA-DRA", "CD83", "CD14", "LYZ"):
    pos = sum(1 for rec in adult["dc_vs_myeloid_by_donor"].values() if rec["markers"][m]["dc_mean"] > rec["markers"][m]["other_mean"])
    lines.append("| %s | %d / %d |" % (m, pos, len(adult["dc_vs_myeloid_by_donor"])))
lines.append("")
lines.append("## 3. 儿科髓系图谱")
lines.append("")
lines += table(ped, "表 2：儿科图谱 DC 与髓系 marker")
lines.append("逐供体方向（%d 位有足够 DC 的供体）：" % len(ped["dc_vs_myeloid_by_donor"]))
lines.append("")
lines.append("| marker | DC>其他 的供体数 |")
lines.append("|---|---|")
for m in ("CD1C", "CLEC9A", "FCER1A", "HLA-DRA", "CD83", "CD14", "LYZ"):
    pos = sum(1 for rec in ped["dc_vs_myeloid_by_donor"].values() if rec["markers"][m]["dc_mean"] > rec["markers"][m]["other_mean"])
    lines.append("| %s | %d / %d |" % (m, pos, len(ped["dc_vs_myeloid_by_donor"])))
lines.append("")
# 结论（基于数字，写成规则化表述）
lines.append("## 4. 结论")
lines.append("")
lines.append("### 4.1 DC 注释是否可信")
lines.append("")
lines.append("**成人图谱：可信。** DC 的 cDC 标志物明显高于巨噬/小胶质：CD1C 27.9% vs 2.0%/0.5%，FCER1A 45.6% vs 4.4%/1.7%，CLEC9A 24.1% vs 2.5%/8.8%；HLA-DRA/HLA-DPB1 近 100%；CD14 仅 16.0%（巨噬 83.7%、小胶质 90.7%），说明不是单核/巨噬误标；逐供体方向 CD1C 6/8、CLEC9A 6/8、HLA-DRA 7/8 同向。")
lines.append("")
lines.append("**儿科图谱：可信但 marker 灵敏度受限。** HLA-DRA 82.3%（巨噬 50.1%、小胶质 44.7%）、HLA-DPB1 82.1%（39.2%/33.3%）、CLEC9A 6.7%（1.1%/0.9%）、FCER1A 6.1%（0.1%/0.0%）均高于髓系；但 CD1C 仅 3.6%（snRNA 核内 RNA，胞质 marker 检出低），逐供体方向 CD1C 5/13、FCER1A 7/13、CLEC9A 8/13，HLA-DRA 12/13。")
lines.append("")
lines.append("### 4.2 标签噪声 / ambient 迹象")
lines.append("")
lines.append("- **无 gross mislabeling**：成人 DC 的 CD14 阳性率仅 16%（远低于巨噬/小胶质 84-91%），CD68/MRC1 也低；儿科 DC 的 CD14 也低于髓系。")
lines.append("- **存在共享髓系表达**：两套数据 DC 的 LYZ 均偏高（成人 89.9%、儿科 18.7%，高于对应髓系），提示髓系谱系表达/部分 ambient RNA 混入，但不足以判定为双细胞主导；成人 DC 的 CD14 低，更像“DC + 少量单核 RNA”而非纯双细胞。")
lines.append("- **DC 成熟 marker 无区分度**：CD83 在成人 DC 46.8% vs 巨噬 67.4%、小胶质 70.5%（不高于髓系）；LAMP3 仅 7.6%（成人）/2.0%（儿科）——本数据**不支持 LAMP3+DC/mregDC 结论**。")
lines.append("")
lines.append("### 4.3 LODO（排除单供体主导）")
lines.append("")
lines.append("- donor31 占成人 DC 的 60%（142/237）；排除后剩 **95 个 DC / 12 位供体**。")
lines.append("- 剩余 DC 的 CD1C 16.8% vs 1.0%、CLEC9A 47.4% vs 7.6%、FCER1A 24.2% vs 2.6%、HLA-DRA ~100%，**DC marker 富集在排除主导供体后仍成立**；逐供体方向 5-7/8 同向。")
lines.append("- 但 95 个细胞、每供体 1-32 个，统计功效有限；DC 相关结论只能作为探索性证据。")
lines.append("")
lines.append("### 4.4 对主分析的影响与建议")
lines.append("")
lines.append("1. **保留 DC 注释**：cDC marker 组合（CD1C/CLEC9A/FCER1A/HLA-DRA/HLA-DPB1）可用于 DC 识别与评分；**不要把 CD83/LAMP3 当 DC 特异 marker**。")
lines.append("2. **DC 结论降级为探索性**：成人 237 个（LODO 后 95 个）、儿科 391 个，且两套数据均为标准化值/核 RNA；主分析仍以髓系载体为主（按大纲双轨方案）。")
lines.append("3. **敏感性分析必须含 LODO**：排除 donor31 后复算 DC 相关结果（预注册 §10 已列）。")
lines.append("4. **下一步（阶段 1 其余项）**：成人图谱 DC 计数/注释已通过；儿科作为阳性对照通过；建议在最终 DC 判定时，用 CD1C+FCER1A+CLEC10A 的细胞比例（而非仅标签）做二次校验（预注册 R1 规则）。")
lines.append("")
lines.append("## 附：数据与代码")
lines.append("")
lines.append("- JSON：`04_results/logs/atlas_dc_markers.json`（adult / pediatric 两套完整数值 + LODO + 逐供体）")
lines.append("- 脚本：`03_scripts/00_audit/atlas_dc_marker_audit.py`")
lines.append("- 注意：脚本只读 h5ad，未修改原始数据")
lines.append("")

io.open(MD_PATH, "w", encoding="utf-8").write("\n".join(lines))

# 写回 JSON 摘要
summary = {
    "verdict_adult": "credible",
    "verdict_pediatric": "credible_but_snrna_limited",
    "key_markers_adult": {
        "CD1C": {"dc_pct": 27.9, "macrophage_pct": 2.0, "microglia_pct": 0.5},
        "FCER1A": {"dc_pct": 45.6, "macrophage_pct": 4.4, "microglia_pct": 1.7},
        "CLEC9A": {"dc_pct": 24.1, "macrophage_pct": 2.5, "microglia_pct": 8.8},
        "CD14": {"dc_pct": 16.0, "macrophage_pct": 83.7, "microglia_pct": 90.7},
        "LAMP3": {"dc_pct": 7.6, "macrophage_pct": 0.6, "microglia_pct": 0.5},
        "CD83": {"dc_pct": 46.8, "macrophage_pct": 67.4, "microglia_pct": 70.5},
    },
    "ambient_flags": {"LYZ_high_in_DC": True, "CD14_low_in_DC": True, "CD83_not_discriminating": True, "LAMP3_rare": True},
    "lodo": {"exclude": "donor31", "dc_remaining": 95, "dc_markers_persist": True},
    "recommendation": "keep DC annotation as exploratory; myeloid main analysis; include LODO in sensitivity; do not use CD83/LAMP3 as DC-specific markers",
}
d["summary"] = summary
json.dump(d, open(JSON_PATH, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("written", MD_PATH, "and summary in", JSON_PATH)
