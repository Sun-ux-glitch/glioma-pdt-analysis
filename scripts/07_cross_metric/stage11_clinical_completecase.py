# -*- coding: utf-8 -*-
"""P0-2 补充：临床 ssGSEA/rank complete-case Cox（n/events/CI）。"""
import os

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
CLIN = os.path.join(BASE, "01_data", "downloads", "clinical")

s6 = pd.read_csv(os.path.join(TAB, "stage6_scores.csv"))
s6["patient12"] = s6["patient"].astype(str).str[:12]
ss = s6.groupby(["cohort", "patient12"], as_index=False).agg(
    z_ssgsea=("z_ssgsea_M_rel", "mean"), z_rank=("z_rank_M_rel", "mean"))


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


tc = tcga_survival(); cg = cgga_survival()
rows = []
for cohort, surv in [("TCGA", tc), ("TCGA-GBM", tc[tc.cohort == "GBM"]), ("TCGA-LGG", tc[tc.cohort == "LGG"]),
                     ("CGGA-693", cg[cg.cohort == "CGGA-693"]), ("CGGA-325", cg[cg.cohort == "CGGA-325"])]:
    if cohort.startswith("TCGA"):
        sub = ss[ss.cohort.str.startswith("TCGA")].groupby("patient12", as_index=False).agg(z_ssgsea=("z_ssgsea", "mean"), z_rank=("z_rank", "mean"))
        d = surv.merge(sub, left_on="patient", right_on="patient12", how="inner")
    else:
        sub = ss[ss.cohort == cohort]
        d = surv.merge(sub, left_on="patient", right_on="patient12", how="inner")
    for metric, col in [("ssGSEA", "z_ssgsea"), ("mean-rank", "z_rank")]:
        dd = d.dropna(subset=["time", "event", col]).copy()
        dd = dd[dd.time > 0]
        if len(dd) < 50:
            continue
        dd[col] = (dd[col] - dd[col].mean()) / dd[col].std()
        cph = CoxPHFitter().fit(dd[["time", "event", col]], "time", "event")
        hr = float(np.exp(cph.params_[col]))
        ci = cph.confidence_intervals_.loc[col].values
        p = float(cph.summary.loc[col, "p"])
        rows.append({"analysis": "Clinical survival (%s)" % cohort, "comparison": "OS per SD", "metric": metric,
                     "n": len(dd), "events": int(dd.event.sum()), "effect": round(hr, 3),
                     "ci_low": round(float(np.exp(ci[0])), 3), "ci_high": round(float(np.exp(ci[1])), 3),
                     "p": p, "direction": "positive" if hr > 1 else "negative"})
out = pd.DataFrame(rows)
out.to_csv(os.path.join(TAB, "stage11_clinical_completecase.csv"), index=False, encoding="utf-8-sig")
print(out.to_string(index=False))
