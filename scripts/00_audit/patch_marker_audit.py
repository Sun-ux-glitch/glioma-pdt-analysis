# -*- coding: utf-8 -*-
"""修正 atlas_dc_marker_audit.py 的聚合段索引 bug（tgt_rows 与全局 mask 混用）。"""
import io

PATH = r"E:\glioma_pdt_analysis\03_scripts\00_audit\atlas_dc_marker_audit.py"
txt = io.open(PATH, encoding="utf-8").read()

start = txt.index("    ct_arr = np.array(ct_cats)[ct_codes]")
end = txt.index("    # 合并已有 JSON")
new_block = '''    ct_arr = np.array(ct_cats)[ct_codes]
    donor_arr = np.array(donor_cats)[donor_codes]
    ct_tgt = ct_arr[tgt_rows]
    donor_tgt = donor_arr[tgt_rows]
    for c in target_cts:
        m = (ct_tgt == c)
        if m.sum() == 0:
            continue
        result["celltype_counts"][c] = int(m.sum())
        stats = {}
        for slot, mname in enumerate(MARKERS):
            vals = sums[m, slot]
            p = pos[m, slot]
            stats[mname] = {
                "mean": round(float(vals.mean()), 4),
                "pct_positive": round(float(p.mean() * 100), 2),
                "n_positive": int(p.sum()),
            }
        result["marker_stats"][c] = stats
    # DC 供体分布（疾病子集内）
    dc_mask_tgt = (ct_tgt == cfg["dc"])
    dc_rows = tgt_rows[dc_mask_tgt]
    donor_of_dc = donor_tgt[dc_mask_tgt]
    result["dc_by_donor"] = dict(sorted(collections.Counter(donor_of_dc.tolist()).items(), key=lambda kv: -kv[1]))
    result["n_dc_total_in_subset"] = int(len(dc_rows))
    # 供体级 DC vs 其他髓系
    other_mask_tgt = np.isin(ct_tgt, cfg["other_myeloid"])
    key_markers = ["CD1C", "CLEC9A", "FCER1A", "HLA-DRA", "HLA-DPB1", "CD83", "CD14", "LYZ"]
    per_donor = {}
    for d in sorted(set(donor_of_dc.tolist())):
        di = np.where(dc_mask_tgt & (donor_tgt == d))[0]
        oi = np.where(other_mask_tgt & (donor_tgt == d))[0]
        if len(di) < 3 or len(oi) < 10:
            continue
        rec = {"n_dc": int(len(di)), "n_other": int(len(oi)), "markers": {}}
        for mname in key_markers:
            slot = MARKERS.index(mname)
            rec["markers"][mname] = {
                "dc_mean": round(float(sums[di, slot].mean()), 4),
                "other_mean": round(float(sums[oi, slot].mean()), 4),
                "dc_pct": round(float(pos[di, slot].mean() * 100), 2),
                "other_pct": round(float(pos[oi, slot].mean() * 100), 2),
            }
        per_donor[str(d)] = rec
    result["dc_vs_myeloid_by_donor"] = per_donor
    # LODO：排除 donor31（若存在）
    result["lodo"] = {}
    for exclude in (["donor31"] if "donor31" in set(donor_of_dc.tolist()) else []):
        keep_mask = donor_tgt != exclude
        di = np.where(dc_mask_tgt & keep_mask)[0]
        oi = np.where(other_mask_tgt & keep_mask)[0]
        lodo = {"exclude": exclude, "dc_remaining": int(len(di)), "dc_by_donor_remaining": {}, "markers": {}}
        donors_remaining = collections.Counter(donor_tgt[dc_mask_tgt & keep_mask].tolist())
        lodo["dc_by_donor_remaining"] = dict(sorted(donors_remaining.items(), key=lambda kv: -kv[1]))
        for mname in key_markers:
            slot = MARKERS.index(mname)
            lodo["markers"][mname] = {
                "dc_mean": round(float(sums[di, slot].mean()), 4),
                "other_mean": round(float(sums[oi, slot].mean()), 4),
                "dc_pct": round(float(pos[di, slot].mean() * 100), 2),
                "other_pct": round(float(pos[oi, slot].mean() * 100), 2),
            }
        dirs = {}
        for d, rec in per_donor.items():
            if d == exclude:
                continue
            dirs[d] = {mname: (rec["markers"][mname]["dc_mean"] > rec["markers"][mname]["other_mean"])
                       for mname in ("CD1C", "CLEC9A", "FCER1A", "HLA-DRA", "CD83")}
        lodo["per_donor_direction"] = dirs
        result["lodo"][exclude] = lodo
'''
txt = txt[:start] + new_block + txt[end:]
io.open(PATH, "w", encoding="utf-8").write(txt)
print("patched")
