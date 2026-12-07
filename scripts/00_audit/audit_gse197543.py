# -*- coding: utf-8 -*-
"""T4：GSE197543 审计（barcode 对齐、colData 修正、患者×区域配对、DC marker 先验）。

注意：colData 表头 10 列、数据 11 列；按位置映射为
barcode / sample_label / CellCyclePhase / SizeFactor / CellAnnotation / CellAnnotationFine /
nGene / pMito / pRibo / tSNE1 / tSNE2
"""
import gzip
import json
import os
import re
from collections import Counter

import numpy as np
import pandas as pd
import requests

COLDATA = r"E:\glioma_pdt_public_data\GSE197543\GSE197543_colData.txt.gz"
UMI = r"E:\glioma_pdt_public_data\GSE197543\GSE197543_UMIsMatrix.txt.gz"
OUT_T = r"E:\glioma_pdt_analysis\04_results\tables"
OUT_L = r"E:\glioma_pdt_analysis\04_results\logs"
PROXY = {"http": "http://127.0.0.1:7897", "https": "http://127.0.0.1:7897"}
MARKERS = ["CD1C", "CLEC9A", "FCER1A", "ITGAX", "THBD", "XCR1", "CLEC4C", "LILRA4",
           "HLA-DRA", "HLA-DPB1", "CD14", "FCGR3A", "LYZ", "CD68", "MRC1", "LAMP3", "CD83"]

COLNAMES = ["barcode", "sample_label", "CellCyclePhase", "SizeFactor", "CellAnnotation",
            "CellAnnotationFine", "nGene", "pMito", "pRibo", "tSNE1", "tSNE2"]


def ensembl_map(symbols):
    url = "https://rest.ensembl.org/lookup/symbol/homo_sapiens"
    r = requests.post(url, json={"symbols": symbols},
                      headers={"Content-Type": "application/json", "Accept": "application/json"},
                      proxies=PROXY, timeout=90)
    r.raise_for_status()
    data = r.json()
    out = {}
    for sym, rec in data.items():
        if isinstance(rec, dict) and rec.get("id"):
            out[sym] = rec["id"].split(".")[0]
    return out


def main():
    os.makedirs(OUT_T, exist_ok=True)
    os.makedirs(OUT_L, exist_ok=True)
    # ---- colData ----
    with gzip.open(COLDATA, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in fh]
    n_fields = Counter(len(r) for r in rows)
    assert set(n_fields) == {11}, n_fields
    cd = pd.DataFrame(rows, columns=COLNAMES)
    cd["sample_id"] = cd["sample_label"]
    cd[["patient_id", "region"]] = cd["sample_id"].str.extract(r"GBM_(\d+)_(center|periphery|PBMC)", expand=True)
    cd["patient_id"] = "GBM_" + cd["patient_id"]
    cd.to_csv(os.path.join(OUT_T, "gse197543_colData_corrected.csv"), index=False, encoding="utf-8-sig")

    # ---- 样本表 ----
    sample_tab = (cd.groupby(["sample_id", "patient_id", "region"]).size()
                  .reset_index(name="n_cells").sort_values(["patient_id", "region"]))
    sample_tab.to_csv(os.path.join(OUT_T, "gse197543_sample_table.csv"), index=False, encoding="utf-8-sig")

    # 患者 × 区域配对
    pivot = sample_tab.pivot_table(index="patient_id", columns="region", values="n_cells", aggfunc="sum").fillna(0).astype(int)
    pivot["has_center"] = (pivot.get("center", 0) > 0).astype(int)
    pivot["has_periphery"] = (pivot.get("periphery", 0) > 0).astype(int)
    pivot["has_PBMC"] = (pivot.get("PBMC", 0) > 0).astype(int)
    pivot = pivot.reset_index()
    pivot.to_csv(os.path.join(OUT_T, "gse197543_patient_region_matrix.csv"), index=False, encoding="utf-8-sig")

    # ---- UMI 矩阵 barcode 对齐 ----
    with gzip.open(UMI, "rt", encoding="utf-8", errors="replace") as fh:
        barcodes = fh.readline().rstrip("\n").split("\t")
    bc_aligned = list(barcodes) == list(cd["barcode"])
    bc_set_equal = set(barcodes) == set(cd["barcode"])

    # ---- 髓系构成 ----
    broad = cd["CellAnnotation"].value_counts().to_dict()
    fine = cd["CellAnnotationFine"].value_counts().to_dict()
    myeloid_broad = {k: v for k, v in broad.items() if k in ("Monocytes", "Macrophages", "Microglia")}
    myeloid_cells = sum(myeloid_broad.values())

    # ---- DC marker 先验（ENSG 映射 + 流式扫描） ----
    gene_map = {}
    try:
        gene_map = ensembl_map(MARKERS)
    except Exception as exc:  # noqa: BLE001
        print("ensembl mapping failed:", exc)
    ensg2sym = {v: k for k, v in gene_map.items()}
    marker_rows = {}
    with gzip.open(UMI, "rt", encoding="utf-8", errors="replace") as fh:
        fh.readline()  # barcode header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            gid = parts[0].split(".")[0]
            if gid in ensg2sym:
                marker_rows[ensg2sym[gid]] = np.array(parts[1:], dtype=float)
    celltype = cd["CellAnnotation"].values
    dc_prior = {}
    for sym, vec in marker_rows.items():
        pos = vec > 0
        rec = {}
        for ct in ("Monocytes", "Macrophages", "Microglia", "CD45- cells", "CD4+ T cells"):
            mask = celltype == ct
            if mask.sum():
                rec[ct] = {"pct_positive": round(float(pos[mask].mean() * 100), 2),
                           "mean": round(float(vec[mask].mean()), 4)}
        dc_prior[sym] = rec

    summary = {
        "colData_header_fields": len(header),
        "colData_data_fields": list(n_fields.keys()),
        "n_cells_colData": int(len(cd)),
        "n_samples": int(sample_tab.shape[0]),
        "n_patients": int(pivot.shape[0]),
        "samples_per_patient": {k: int(v) for k, v in Counter(cd["patient_id"]).items()},
        "barcode_count_matrix": len(barcodes),
        "barcode_aligned_with_colData": bc_aligned,
        "barcode_set_equal": bc_set_equal,
        "broad_composition": broad,
        "myeloid_cells": myeloid_cells,
        "patient_region_matrix": pivot.to_dict(orient="records"),
        "dc_markers_mapped": {k: gene_map.get(k, "") for k in MARKERS},
        "dc_marker_prior": dc_prior,
        "markers_found_in_matrix": sorted(marker_rows.keys()),
        "markers_not_found": sorted(set(MARKERS) - set(marker_rows.keys())),
    }
    json.dump(summary, open(os.path.join(OUT_L, "gse197543_audit.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(json.dumps({k: summary[k] for k in ("n_cells_colData", "n_samples", "n_patients", "barcode_aligned_with_colData",
                                              "barcode_count_matrix", "myeloid_cells", "markers_found_in_matrix",
                                              "markers_not_found")}, ensure_ascii=False, indent=1))
    print("written")


if __name__ == "__main__":
    main()
