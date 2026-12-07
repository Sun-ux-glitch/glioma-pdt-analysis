# -*- coding: utf-8 -*-
"""计算数据文件 SHA256，生成 01_data/manifest.json。"""
import hashlib
import json
import os
import time

FILES = [
    (r"E:\glioma_pdt_public_data\GSE218081\GSE218081_gene_count_matrix.txt.gz", "GSE218081 count matrix"),
    (r"E:\glioma_pdt_public_data\GSE218081\GSE218081_series_matrix.txt.gz", "GSE218081 series matrix"),
    (r"E:\glioma_pdt_public_data\GSE197543\GSE197543_UMIsMatrix.txt.gz", "GSE197543 UMI matrix"),
    (r"E:\glioma_pdt_public_data\GSE197543\GSE197543_colData.txt.gz", "GSE197543 colData"),
    (r"E:\glioma_pdt_public_data\GSE237183\GSE237183_RAW.tar", "GSE237183 RAW tar"),
    (r"E:\glioma_pdt_analysis\01_data\cellxgene\diffuse_atlas.h5ad", "Adult diffuse glioma atlas h5ad"),
    (r"E:\glioma_pdt_analysis\01_data\cellxgene\pediatric_hgg_myeloid.h5ad", "Pediatric HGG myeloid atlas h5ad"),
    (r"E:\glioma_pdt_analysis\01_data\cellxgene\collections.json", "CELLxGENE collections index"),
    (r"E:\glioma_pdt_public_data\_metadata\GSE237183_series_matrix.txt.gz", "GSE237183 series matrix"),
    (r"E:\glioma_pdt_public_data\_metadata\GSE163120_family.soft.gz", "GSE163120 soft"),
    (r"E:\glioma_pdt_public_data\_metadata\GSE131928_family.soft.gz", "GSE131928 soft"),
]

OUT = r"E:\glioma_pdt_analysis\01_data\manifest.json"


def sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def main():
    out = []
    for path, label in FILES:
        t0 = time.time()
        entry = {"label": label, "path": path, "exists": os.path.exists(path)}
        if entry["exists"]:
            entry["size_bytes"] = os.path.getsize(path)
            entry["sha256"] = sha256(path)
        out.append(entry)
        print("%-40s %s (%.1fs)" % (label, entry.get("sha256", "MISSING")[:16], time.time() - t0), flush=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("written", OUT)


if __name__ == "__main__":
    main()
