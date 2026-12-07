# -*- coding: utf-8 -*-
"""P0-3 临床重跑：complete-covariate、原发/复发、校正森林、 multiplicity。"""
import json
import os

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
CLIN = os.path.join(BASE, "01_data", "downloads", "clinical")

s6 = pd.read_csv(os.path.join(TAB, "stage6_scores.csv"))
s6["patient12"] = s6["patient"].astype(str).str[:12]
score = s6.groupby("patient12", as_index=False).agg(z_rank=("z_rank_M_rel", "mean"))


def tcga_survival():
    frames = []
    for co in ("GBM", "LGG"):
        cl = pd.read_csv(os.path.join(CLIN, "tcga_xena", "TCGA-%s.clinicalMatrix.tsv" % co), sep="\t", low_memory=False)
        cl["patient"] = cl["_PATIENT"].astype(str)
        st = cl["vital_status"].astype(str).str.upper()
        if co == "GBM":
            st = st.where(cl["vital_status"].notna(), cl["CDE_vital_status"].astype(str).str.upper())
            dth = pd.to_numeric(cl["days_to_death"], errors="coerce")
            fup = pd.to_numeric(cl["days_to_last_followup"], errors="coerce")
            t = dth.where(st.eq("DECEASED"), fup).fillna(pd.to_numeric(cl["CDE_survival_time"], errors="coerce"))
            age = pd.to_numeric(cl["CDE_DxAge"], errors="coerce").fillna(pd.to_numeric(cl["age_at_initial_pathologic_diagnosis"], errors="coerce"))
        else:
            dth = pd.to_numeric(cl["days_to_death"], errors="coerce")
            fup = pd.to_numeric(cl["days_to_last_followup"], errors="coerce")
            t = dth.where(st.eq("DECEASED"), fup)
            age = pd.to_numeric(cl["age_at_initial_pathologic_diagnosis"], errors="coerce")
        ev = st.eq("DECEASED").astype(float).where(cl["vital_status"].notna())
        d = pd.DataFrame({"patient": cl["patient"], "cohort": co, "time": t, "event": ev, "age": age})
        d = d.groupby("patient", as_index=False).agg({"cohort": "first", "time": "first", "event": "first", "age": "first"}).dropna()
        frames.append(d)
    return pd.concat(frames, ignore_index=True)


def cgga():
    out = []
    for n in ("693", "325"):
        cl = pd.read_csv(os.path.join(CLIN, "cgga", "CGGA.mRNAseq_%s_clinical.20200506.txt" % n), sep="\t")
        cl = cl.rename(columns={"Censor (alive=0; dead=1)": "event"})
        cl["time"] = pd.to_numeric(cl["OS"], errors="coerce")
        cl["event"] = pd.to_numeric(cl["event"], errors="coerce")
        cl["age"] = pd.to_numeric(cl["Age"], errors="coerce")
        cl["idh"] = cl["IDH_mutation_status"].map({"Mutant": 1.0, "Wildtype": 0.0})
        cl["mgmt"] = cl["MGMTp_methylation_status"].map({"methylated": 1.0, "un-methylated": 0.0})
        cl["grade"] = cl["Grade"]
        cl["prs"] = cl["PRS_type"].astype(str)
        cl["cohort"] = "CGGA-" + n
        cl["patient"] = cl["CGGA_ID"]
        out.append(cl[["patient", "cohort", "time", "event", "age", "idh", "mgmt", "grade", "prs"]].dropna(subset=["time", "event"]))
    return pd.concat(out, ignore_index=True)


tc = tcga_survival(); cg = cgga()
tc = tc.merge(score, left_on="patient", right_on="patient12", how="inner")
cg = cg.merge(score, left_on="patient", right_on="patient12", how="inner")


def fit(d, cohort, model, covars):
    d = d.dropna(subset=["time", "event", "z_rank"] + covars).copy()
    d = d[d.time > 0]
    if len(d) < 60 or d.event.sum() < 20:
        return None
    d["z_rank"] = (d["z_rank"] - d["z_rank"].mean()) / d["z_rank"].std()
    X = d[["time", "event", "z_rank"] + covars].copy()
    # dummy-encode categorical grade/prs
    X = pd.get_dummies(X, columns=[c for c in covars if X[c].dtype == object], drop_first=True, dtype=float)
    cph = CoxPHFitter().fit(X, "time", "event")
    hr = float(np.exp(cph.params_["z_rank"]))
    ci = cph.confidence_intervals_.loc["z_rank"].values
    p = float(cph.summary.loc["z_rank", "p"])
    try:
        ph = float(proportional_hazard_test(cph, X, time_transform="rank").summary.loc["z_rank", "p"])
    except Exception:
        ph = None
    return {"cohort": cohort, "model": model, "covariates": "+".join(covars) if covars else "none",
            "n": len(d), "events": int(d.event.sum()), "HR": round(hr, 3),
            "ci_low": round(float(np.exp(ci[0])), 3), "ci_high": round(float(np.exp(ci[1])), 3),
            "p": p, "PH_p": None if ph is None else round(ph, 3)}


rows = []
rows.append(fit(tc, "TCGA", "core-adjusted", ["age", "cohort"]))
rows.append(fit(tc[tc.cohort == "LGG"], "TCGA-LGG", "core-adjusted", ["age"]))
rows.append(fit(tc[tc.cohort == "GBM"], "TCGA-GBM", "core-adjusted", ["age"]))
for co in ["CGGA-693", "CGGA-325"]:
    d = cg[cg.cohort == co]
    rows.append(fit(d, co, "core-adjusted", ["age", "idh", "mgmt", "grade"]))
    rows.append(fit(d, co, "fully-adjusted", ["age", "idh", "mgmt", "grade", "prs"]))
    for prs in sorted(d.prs.dropna().unique()):
        rows.append(fit(d[d.prs == prs], "%s | %s" % (co, prs), "stratified", ["age", "idh", "mgmt", "grade"]))
rows = [r for r in rows if r]
df = pd.DataFrame(rows)
# BH across core-adjusted cohort models
core = df.model == "core-adjusted"
p = df.loc[core, "p"].values
order = np.argsort(p); q = np.empty_like(p); n = len(p); prev = 1.0
for rank, idx in enumerate(order[::-1], 1):
    prev = min(prev, p[idx] * n / (n - rank + 1)); q[idx] = prev
df.loc[core, "q_BH"] = q
df.to_csv(os.path.join(TAB, "stage12_clinical_adjusted.csv"), index=False, encoding="utf-8-sig")
print(df.to_string(index=False))
json.dump({"cohorts": df.to_dict(orient="records")}, open(os.path.join(LOG, "stage12_clinical_adjusted.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
