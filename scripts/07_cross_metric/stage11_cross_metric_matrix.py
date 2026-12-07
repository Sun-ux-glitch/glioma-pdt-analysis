# -*- coding: utf-8 -*-
"""P0-2：跨评分口径敏感性矩阵。运行环境：.venv-surv（lifelines）。"""
import json
import os

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from scipy.stats import wilcoxon

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
CLIN = os.path.join(BASE, "01_data", "downloads", "clinical")
rows = []

# ---------- GSE197543: 3 metrics ----------
my = pd.read_csv(os.path.join(TAB, "gse197543_myeloid_scores_M_rel.csv"))
for c in ['ssgsea','rank','gsva']:
    my[c] = (my[c] - my[c].mean()) / my[c].std()
_piv = my.pivot_table(index='patient_id', columns='region', values=['ssgsea','rank','gsva'])
_tum = {c: _piv[c].mean(axis=1) for c in ['ssgsea','rank','gsva']}
metrics = [("ssGSEA", "ssgsea"), ("mean-rank", "rank"), ("GSVA", "gsva")]
for label, col in metrics:
    piv = my.pivot_table(index="patient_id", columns="region", values=col)
    # center vs periphery
    d1 = (piv["periphery"] - piv["center"]).dropna()
    if len(d1) >= 4:
        rows.append({"analysis": "GSE197543 myeloid", "comparison": "periphery − center", "metric": label,
                     "n": len(d1), "effect": round(float(np.median(d1)), 4), "p": round(float(wilcoxon(d1).pvalue), 4),
                     "direction": "positive" if np.median(d1) > 0 else "negative"})
    # tumor (mean center/periphery) vs PBMC
    tum = _piv[col].mean(axis=1)
    d2 = (tum - _piv[col]["PBMC"]).dropna()
    if len(d2) >= 4:
        rows.append({"analysis": "GSE197543 myeloid", "comparison": "tumor − PBMC", "metric": label,
                     "n": len(d2), "effect": round(float(np.median(d2)), 4), "p": round(float(wilcoxon(d2).pvalue), 4),
                     "direction": "positive" if np.median(d2) > 0 else "negative"})

# ---------- GSE131928: rank vs AUCell ----------
st = pd.read_csv(os.path.join(TAB, "stage4_gse131928_state_scores.csv"))
for label, col in [("mean-rank", "M_rel_rank"), ("AUCell", "M_rel_aucell")]:
    sub = st[st.state.isin(["MES", "AC", "OPC", "NPC"])]
    g = sub.groupby(["dataset", "sample", "state"])[col].agg(["mean", "count"]).reset_index()
    g = g[g["count"] >= 5]
    for ds in ["Smartseq2", "10X"]:
        piv = g[g.dataset == ds].pivot(index="sample", columns="state", values="mean")
        if not set(["NPC", "AC"]).issubset(piv.columns):
            continue
        for comp, a, b in [("NPC − AC", "NPC", "AC"), ("NPC − OPC", "NPC", "OPC"), ("MES − AC", "MES", "AC")]:
            if a not in piv or b not in piv:
                continue
            d = (piv[a] - piv[b]).dropna()
            if len(d) < 5:
                continue
            rows.append({"analysis": "GSE131928 %s" % ds, "comparison": comp, "metric": label,
                         "n": len(d), "effect": round(float(np.median(d)), 4), "p": round(float(wilcoxon(d).pvalue), 4),
                         "direction": "positive" if np.median(d) > 0 else "negative"})

# ---------- clinical: ssGSEA from stage6_scores; rank/genez from existing cox ----------
s6 = pd.read_csv(os.path.join(TAB, "stage6_scores.csv"))
s6["patient12"] = s6["patient"].astype(str).str[:12]

def tcga_survival():
    frames = []
    for co in ("GBM", "LGG"):
        cl = pd.read_csv(os.path.join(CLIN, "tcga_xena", "TCGA-%s.clinicalMatrix.tsv" % co), sep="\t", low_memory=False)
        cl["patient"] = cl["_PATIENT"].astype(str)
        status = cl["vital_status"].astype(str).str.upper()
        if co == "GBM":
            status = status.where(cl["vital_status"].notna(), cl["CDE_vital_status"].astype(str).str.upper())
            dth = pd.to_numeric(cl["days_to_death"], errors="coerce")
            fup = pd.to_numeric(cl["days_to_last_followup"], errors="coerce")
            t = dth.where(status.eq("DECEASED"), fup).fillna(pd.to_numeric(cl["CDE_survival_time"], errors="coerce"))
        else:
            dth = pd.to_numeric(cl["days_to_death"], errors="coerce")
            fup = pd.to_numeric(cl["days_to_last_followup"], errors="coerce")
            t = dth.where(status.eq("DECEASED"), fup)
        event = status.eq("DECEASED").astype(float).where(cl["vital_status"].notna())
        d = pd.DataFrame({"patient": cl["patient"], "cohort": co, "time": t, "event": event})
        d = d.groupby("patient", as_index=False).agg({"cohort": "first", "time": "first", "event": "first"}).dropna()
        frames.append(d)
    return pd.concat(frames, ignore_index=True)

def cgga_survival():
    out = []
    for n in ("693", "325"):
        cl = pd.read_csv(os.path.join(CLIN, "cgga", "CGGA.mRNAseq_%s_clinical.20200506.txt" % n), sep="\t")
        cl = cl.rename(columns={"Censor (alive=0; dead=1)": "event"})
        cl["time"] = pd.to_numeric(cl["OS"], errors="coerce")
        cl["event"] = pd.to_numeric(cl["event"], errors="coerce")
        cl["cohort"] = "CGGA-" + n
        out.append(cl[["CGGA_ID", "cohort", "time", "event"]].rename(columns={"CGGA_ID": "patient"}).dropna())
    return pd.concat(out, ignore_index=True)

ss = s6.groupby(["cohort", "patient12"], as_index=False).agg(z_ssgsea=("z_ssgsea_M_rel", "mean"))
tc = tcga_survival()
cg = cgga_survival()
for cohort, surv in [("TCGA", tc), ("TCGA-GBM", tc[tc.cohort == "GBM"]), ("TCGA-LGG", tc[tc.cohort == "LGG"]),
                     ("CGGA-693", cg[cg.cohort == "CGGA-693"]), ("CGGA-325", cg[cg.cohort == "CGGA-325"])]:
    if cohort.startswith("TCGA"):
        sub = ss[ss.cohort.str.startswith("TCGA")].groupby("patient12", as_index=False).agg(z_ssgsea=("z_ssgsea", "mean"))
        sub["z_ssgsea"] = (sub["z_ssgsea"] - sub["z_ssgsea"].mean()) / sub["z_ssgsea"].std()
        d = surv.merge(sub, left_on="patient", right_on="patient12", how="inner")
    else:
        sub = ss[ss.cohort == cohort].copy()
        sub["z_ssgsea"] = (sub["z_ssgsea"] - sub["z_ssgsea"].mean()) / sub["z_ssgsea"].std()
        d = surv.merge(sub, left_on="patient", right_on="patient12", how="inner")
    d = d.dropna(subset=["time", "event", "z_ssgsea"])
    d = d[d.time > 0]
    if len(d) < 50:
        continue
    cph = CoxPHFitter().fit(d[["time", "event", "z_ssgsea"]], "time", "event")
    hr = float(np.exp(cph.params_["z_ssgsea"]))
    ci = cph.confidence_intervals_.loc["z_ssgsea"].values
    p = float(cph.summary.loc["z_ssgsea", "p"])
    rows.append({"analysis": "Clinical survival (%s)" % cohort, "comparison": "OS per SD",
                 "metric": "ssGSEA", "n": len(d), "effect": round(hr, 3), "p": round(p, 6),
                 "direction": "positive" if hr > 1 else "negative"})

df = pd.DataFrame(rows)
df.to_csv(os.path.join(TAB, "stage11_cross_metric_matrix.csv"), index=False, encoding="utf-8-sig")
print(df.to_string(index=False))
