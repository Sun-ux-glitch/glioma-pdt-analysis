# -*- coding: utf-8 -*-
"""Download SCP393 per-cell annotations from public API (no login).

- 分组注释：CellAssignment / Sample / GBMType / CrossSection（study scope, tSNE）
- 数值注释：MESlike1/2, AClike, OPClike, NPClike1/2, G1S, G2M（作者计算的模块得分）
- Cell State Hierarchy Plot（6,863 malignant cells）上的分组注释
输出：01_data/downloads/neftel_suppl/scp393_public_annotations.csv（7,930 Smart-seq2 细胞）
"""
import json
import os
import urllib.parse

import pandas as pd
import requests

BASE = "https://singlecell.broadinstitute.org/single_cell/api/v1/studies/SCP393"
OUT = r"E:\glioma_pdt_analysis\01_data\downloads\neftel_suppl"
S = requests.Session()
S.headers.update({"Accept": "application/json", "User-Agent": "Mozilla/5.0"})

GROUP_ANN = ["CellAssignment", "Sample", "GBMType", "CrossSection"]
NUM_ANN = ["MESlike1", "MESlike2", "AClike", "OPClike", "NPClike1", "NPClike2", "G1S", "G2M"]


def fetch(cluster, ann, typ, scope="study"):
    r = S.get(BASE + "/clusters/" + urllib.parse.quote(cluster),
              params={"annotation_name": ann, "annotation_scope": scope, "annotation_type": typ,
                      "fields": "coordinates,cells,annotation", "subsample": "all"}, timeout=180)
    if r.status_code != 200:
        print("FAIL", cluster, ann, typ, r.status_code, r.text[:100])
        return None
    return r.json().get("data")


def main():
    data = {}
    for ann in GROUP_ANN:
        d = fetch("tSNE", ann, "group")
        if d:
            for c, v in zip(d["cells"], d["annotations"]):
                data.setdefault(c, {})[ann] = v
            print("group", ann, len(d["cells"]))
    for ann in NUM_ANN:
        d = fetch("tSNE", ann, "numeric")
        if d:
            val = d.get("annotations") or d.get("values") or d.get("expression")
            if isinstance(val, list) and len(val) == len(d["cells"]):
                for c, v in zip(d["cells"], val):
                    data.setdefault(c, {})[ann] = v
                print("numeric", ann, len(val), "sample", val[:3])
            else:
                print("numeric", ann, "unexpected keys", list(d.keys()))
    rows = [{"cell_id": c, **v} for c, v in data.items()]
    df = pd.DataFrame(rows)
    print("cells", len(df), "cols", list(df.columns))
    df.to_csv(os.path.join(OUT, "scp393_public_annotations.csv"), index=False, encoding="utf-8-sig")

    # 用作者计算的数值得分做 argmax 状态（推导，但使用作者分数）
    need = ["MESlike1", "MESlike2", "AClike", "OPClike", "NPClike1", "NPClike2"]
    if all(k in df.columns for k in need):
        for k in need:
            df[k] = pd.to_numeric(df[k], errors="coerce")
        import numpy as np
        mes = df[["MESlike1", "MESlike2"]].mean(axis=1)
        npc = df[["NPClike1", "NPClike2"]].mean(axis=1)
        mat = np.vstack([mes, df["AClike"], df["OPClike"], npc]).T
        labels = np.array(["MES", "AC", "OPC", "NPC"])
        df["state_scp_argmax"] = labels[np.argmax(mat, axis=1)]
        df.to_csv(os.path.join(OUT, "scp393_public_annotations.csv"), index=False, encoding="utf-8-sig")
        print("state counts:", df["state_scp_argmax"].value_counts().to_dict())
        # 与自家推导标签比较
        der = pd.read_csv(os.path.join(r"E:\glioma_pdt_analysis\01_data\downloads", "neftel_cell_states_derived.csv"))
        der_ss = der[der.dataset == "Smartseq2"]
        m = df.merge(der_ss[["cell_id", "state"]], on="cell_id", how="inner")
        if len(m):
            agree = (m["state_scp_argmax"] == m["state"]).mean()
            print("overlap cells", len(m), "agreement with derived:", round(float(agree), 3))
            print(pd.crosstab(m["state_scp_argmax"], m["state"]))


if __name__ == "__main__":
    main()
