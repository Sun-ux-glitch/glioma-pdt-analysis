# -*- coding: utf-8 -*-
"""生成 05_docs/stage4_atlas_dc.md（T4b 报告）。"""
import json

import pandas as pd

BASE = r"E:\glioma_pdt_analysis"
JSON = BASE + r"\04_results\logs\stage4_atlas_dc.json"
CSV = BASE + r"\04_results\tables\stage4_atlas_dc_scores.csv"
MD = BASE + r"\05_docs\stage4_atlas_dc.md"

d = json.load(open(JSON, encoding="utf-8"))
df = pd.read_csv(CSV)

lines = []
lines.append("# Stage 4b：成人图谱 DC vs 髓系 M_rel 评分（供体级）")
lines.append("")
lines.append("- 日期：2026-12-06")
lines.append("- 执行：atlas-dc-audit（subagent，task-7）")
lines.append("- 数据：`01_data/cellxgene/diffuse_atlas.h5ad`（638,930 细胞，23,359 基因；IDH-wt GBM 子集）")
lines.append("- 评分：per-cell 平均秩百分位（模块基因在该细胞非零表达基因中的平均秩；未检出基因记 0），AUCell 的简化版（未设 top-5% 阈值）")
lines.append("- 说明：h5ad 的 X 为标准化值（float32，非 raw counts）；均值为相对比较，不是 count/CPM")
lines.append("")
lines.append("## 1. 模块覆盖")
lines.append("")
lines.append("| 模块 | 文件基因数 | 映射到矩阵（symbol） | 唯一矩阵基因 | 未映射示例 |")
lines.append("|---|---:|---:|---:|---|")
for name, m in d["modules"].items():
    lines.append("| %s | %d | %d | %d | %s |" % (name, m["genes_in_file"], m["mapped_by_symbol"], m["unique_matrix_genes"], ", ".join(m["unmapped_examples"][:4])))
lines.append("")
lines.append("## 2. 细胞与供体")
lines.append("")
lines.append("- IDH-wt 髓系目标细胞：**%d**；DC **%d**（%d 位供体）；DC 供体分布：%s" % (
    d["n_target_cells"], d["n_dc"], len(d["dc_by_donor"]),
    ", ".join("%s=%d" % (k, v) for k, v in list(d["dc_by_donor"].items())[:6]) + ("..." if len(d["dc_by_donor"]) > 6 else "")))
lines.append("- 细胞类型计数：%s" % json.dumps(d["cell_type_counts"], ensure_ascii=False))
lines.append("- 供体×细胞类型表（≥1 细胞均列出；聚合比较阈值 ≥10 细胞）：`04_results/tables/stage4_atlas_dc_scores.csv`（%d 行）" % len(df))
lines.append("")
lines.append("## 3. DC vs 其他髓系（pooled，含 LODO）")
lines.append("")
lines.append("| 模块 | DC 均值 | 其他髓系均值 | Δ(DC−其他) | LODO 后 Δ | LODO 后 DC n |")
lines.append("|---|---:|---:|---:|---:|---:|")
for name in ("M_rel", "M_rel_noNK"):
    p = d["pooled"][name]
    pl = d["pooled_lodo"][name]
    lines.append("| %s | %.5f | %.5f | %.5f | %.5f | %d |" % (name, p["dc_mean"], p["other_mean"], p["delta"], pl["delta"], pl["n_dc"]))
lines.append("")
lines.append("> pooled 比较中 DC 均值受 donor31（142/237，DC 评分偏低）主导；LODO 去除该供体后 DC 与其他髓系差异基本消失。")
lines.append("")
lines.append("## 4. 供体级效应（DC − 各髓系 compartment；每供体均值）")
lines.append("")
lines.append("| compartment | n 供体 | Δ 中位数 (M_rel) | 正/负 | LODO n | LODO Δ 中位数 | LODO 正/负 |")
lines.append("|---|---:|---:|---|---:|---:|---|")
for ct, v in d["aggregate"]["M_rel"].items():
    lines.append("| %s | %d | %s | %d / %d | %d | %s | %d / %d |" % (
        ct, v["n_donors"], v["median_delta_dc_minus_other"], v["n_positive"], v["n_negative"],
        v["lodo_n_donors"], v["lodo_median_delta"], v["lodo_n_positive"], v["lodo_n_negative"]))
lines.append("")
lines.append("M_rel_noNK 与 M_rel 几乎一致（见 JSON `aggregate`），说明结果不是 NK 基因集差异造成的。")
lines.append("")
lines.append("### 逐供体明细（DC − macrophage / microglial；M_rel）")
lines.append("")
lines.append("| donor | n_dc | DC 均值 | macrophage Δ | microglial Δ | cycling myeloid Δ |")
lines.append("|---|---:|---:|---:|---:|---:|")
for donor, rec in d["per_donor"].items():
    dl = rec["deltas"]
    lines.append("| %s | %d | %.5f | %s | %s | %s |" % (
        donor, rec["n_dc"], rec["dc"]["M_rel"],
        dl.get("macrophage", {}).get("M_rel", "—"),
        dl.get("microglial cell", {}).get("M_rel", "—"),
        dl.get("cycling myeloid cell", {}).get("M_rel", "—")))
lines.append("")
lines.append("## 5. 结论")
lines.append("")
lines.append("1. **M_rel 在 DC 中不富集，甚至偏低**：pooled DC 0.0505 vs 其他髓系 0.0707（Δ=−0.0203）；逐供体 Δ 中位数：macrophage −0.0104（3 正/5 负）、microglial −0.0013（4 正/4 负）、cycling myeloid −0.0380（1 正/7 负）。")
lines.append("2. **LODO 后差异消失**：排除 donor31 后（DC 剩 95/12 供体），pooled Δ 从 −0.0203 变为 −0.00003；供体级方向仍以负/中性为主（macrophage 3 正/4 负，microglial 4 正/3 负）。")
lines.append("3. **M_rel_noNK 与 M_rel 一致**：Δ（pooled）−0.0210 vs −0.0203，排除 NK 基因不改变结论。")
lines.append("4. **对主分析的含义**：成人图谱不支持“M_rel 程序在 DC 中高”的假设；DC 不是该模块的高分载体。结合 T2（DC 注释可信但稀有、LODO 后 95 个）与 T4a（GSE197543 髓系结果），主分析应维持“髓系载体”框架，DC 相关结论仅作探索性/阴性结果报告。")
lines.append("5. **限制**：DC 稀有（237，LODO 后 95，每供体 1–32）；donor31 主导 pooled；评分基于“非零表达基因内的平均秩”（未做全基因排名/top-5% 阈值）；X 为标准化值；模块映射 172/174（M_rel）、168/170（M_rel_noNK）。")
lines.append("")
lines.append("## 附")
lines.append("")
lines.append("- 结果表：`04_results/tables/stage4_atlas_dc_scores.csv`")
lines.append("- JSON：`04_results/logs/stage4_atlas_dc.json`")
lines.append("- 脚本：`03_scripts/03_singlecell/stage4_atlas_dc_scores.py`、`make_stage4_atlas_md.py`")
open(MD, "w", encoding="utf-8").write("\n".join(lines))
print("written", MD, "lines", len(lines))
