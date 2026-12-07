# -*- coding: utf-8 -*-
"""由 manifest.json 生成 01_data/README.md（数据清单与校验值）。"""
import json

MAN = r"E:\glioma_pdt_analysis\01_data\manifest.json"
OUT = r"E:\glioma_pdt_analysis\01_data\README.md"

rows = json.load(open(MAN, encoding="utf-8"))
lines = [
    "# 数据清单与校验（01_data）",
    "",
    "> 数据本体：`E:\\glioma_pdt_public_data`（只读）与本目录 `cellxgene/`（大文件，git 忽略）。",
    "> 以下 SHA256 由 `03_scripts/00_audit/hash_data.py` 计算，用于冻结数据版本。",
    "",
    "| 数据集 | 文件 | 大小 | SHA256 |",
    "|---|---|---:|---|",
]
for r in rows:
    if not r.get("exists"):
        lines.append("| %s | %s | — | **缺失** |" % (r["label"], r["path"]))
        continue
    size = r["size_bytes"]
    size_s = "%.1f GB" % (size / 1e9) if size > 1e9 else ("%.1f MB" % (size / 1e6) if size > 1e6 else "%d B" % size)
    lines.append("| %s | `%s` | %s | `%s` |" % (r["label"], r["path"], size_s, r["sha256"]))
lines += [
    "",
    "## 数据下载与完整性记录",
    "",
    "- GSE 文件：gzip/tar 完整性校验通过（见 `下载完成报告_2026-12-05.md`）",
    "- CELLxGENE h5ad：HDF5 魔数（89484446…）与文件长度校验通过",
    "- 待补数据（Stage 1）：GSE131928 TPM + Neftel 状态标签、GSE84465、TCGA/CGGA",
    "",
    "## 版本冻结",
    "",
    "分析期间不覆盖上述文件；如需更新数据，新增版本并在本表登记，旧版本保留。",
]
open(OUT, "w", encoding="utf-8").write("\n".join(lines))
print("written", OUT)
