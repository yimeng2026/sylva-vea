#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
vea_reconcile_all.py — VEA 全量对账：217 assay × 95 模型，自行重算 Spearman 与官方逐 assay 值比对。
可断点续跑（checkpoint: vea_reconcile_all_state.json）。输出 |Δ| 分布、按模型/按 assay 统计。
"""
import os, re, json, time, sys
import numpy as np
import pandas as pd

SCORES = r"D:\Synthesis\vea\pg_data\scores"
OFF    = r"D:\Synthesis\vea\data\DMS_substitutions_Spearman_DMS_level.csv"
OUTDIR = r"D:\Synthesis\vea"
STATE  = os.path.join(OUTDIR, "vea_reconcile_all_state.json")
RES    = os.path.join(OUTDIR, "vea_reconcile_all_results.json")

def norm(s):
    s = s.strip()
    s = s.replace("(single)", "_single").replace("(ensemble)", "_ensemble").replace("(ens.)", "_ensemble")
    s = s.replace("(ens)", "_ensemble")
    s = re.sub(r"[^0-9a-zA-Z]+", "_", s).strip("_").lower()
    return s

# 官方逐 assay Spearman
off = pd.read_csv(OFF)
keycol = off.columns[0]
off_map = {}
for _, row in off.iterrows():
    aid = row[keycol]
    d = {}
    for c in off.columns[1:]:
        v = row[c]
        if pd.notna(v):
            try: d[norm(c)] = float(v)
            except Exception: pass
    off_map[aid] = d

st = {"done": [], "pairs": 0, "sum_abs": 0.0, "max_abs": 0.0, "n_lt_1e3": 0, "n_lt_1e2": 0,
      "per_model": {}, "per_model_max": {}, "worst": [], "assays": 0, "skipped": []}
if os.path.exists(STATE):
    st = json.load(open(STATE, encoding="utf-8"))
done = set(st["done"])
print("resume：已完成 %d 个 assay" % len(done), flush=True)

files = sorted((f for f in os.listdir(SCORES) if f.endswith(".csv")),
               key=lambda f: os.path.getsize(os.path.join(SCORES, f)))
t0 = time.time(); n_this = 0
for fn in files:
    aid = fn[:-4]
    if aid in done: continue
    p = os.path.join(SCORES, fn)
    try:
        df = pd.read_csv(p)
    except Exception as e:
        st["skipped"].append([aid, "read:" + type(e).__name__]); done.add(aid); st["done"].append(aid); continue
    if "DMS_score" not in df.columns or aid not in off_map:
        st["skipped"].append([aid, "no DMS_score / no official"]); done.add(aid); st["done"].append(aid); continue
    y = df["DMS_score"]
    o = off_map[aid]
    for c in df.columns:
        if c in ("mutant", "mutated_sequence", "DMS_score", "DMS_score_bin"): continue
        k = norm(c)
        if k not in o: continue
        sub = df[[c, "DMS_score"]].dropna()
        if len(sub) < 50: continue
        try:
            ours = sub[c].rank(method="average").corr(sub["DMS_score"].rank(method="average"))
        except Exception:
            continue
        if ours is None or (isinstance(ours, float) and np.isnan(ours)): continue
        theirs = o[k]; ad = abs(float(ours) - theirs)
        st["pairs"] += 1; st["sum_abs"] += ad; st["max_abs"] = max(st["max_abs"], ad)
        st["n_lt_1e3"] += 1 if ad < 1e-3 else 0
        st["n_lt_1e2"] += 1 if ad < 1e-2 else 0
        pm = st["per_model"].setdefault(k, {"n": 0, "sum": 0.0, "max": 0.0})
        pm["n"] += 1; pm["sum"] += ad; pm["max"] = max(pm["max"], ad)
        st["per_model_max"][k] = max(st["per_model_max"].get(k, 0.0), ad)
        if ad > 5e-3:
            st["worst"].append([aid, c, round(float(ours), 5), round(theirs, 5), round(ad, 5)])
    done.add(aid); st["done"].append(aid); st["assays"] += 1; n_this += 1
    if n_this % 10 == 0:
        json.dump(st, open(STATE, "w", encoding="utf-8"))
        el = time.time() - t0
        print("  进度 %d/%d | pairs=%d | mean|Δ|=%.5f max=%.5f | %.0fs"
              % (len(done), len(files), st["pairs"], st["sum_abs"]/max(st["pairs"],1), st["max_abs"], el), flush=True)
json.dump(st, open(STATE, "w", encoding="utf-8"))

mean_abs = st["sum_abs"]/max(st["pairs"],1)
out = {"assays_total": len(files), "assays_done": len(done), "skipped": st["skipped"][:40],
       "pairs": st["pairs"], "mean_abs_diff": round(mean_abs, 6),
       "max_abs_diff": round(st["max_abs"], 6),
       "frac_lt_1e-3": round(st["n_lt_1e3"]/max(st["pairs"],1), 5),
       "frac_lt_1e-2": round(st["n_lt_1e2"]/max(st["pairs"],1), 5),
       "per_model": {k: {"n": v["n"], "mean_abs": round(v["sum"]/v["n"], 6), "max_abs": round(v["max"], 6)}
                     for k, v in sorted(st["per_model"].items(), key=lambda kv: -kv[1]["n"])},
       "worst_gt_5e-3": sorted(st["worst"], key=lambda x: -x[-1])[:30],
       "evidence_tier": "numerically_reproduced（全量指标层重算）"}
json.dump(out, open(RES, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("\n=== 全量对账完成 ===")
print("assay 完成 %d/%d | 对账 pairs=%d" % (len(done), len(files), st["pairs"]))
print("mean|Δ| = %.6f | max|Δ| = %.6f | <1e-3 = %.4f | <1e-2 = %.4f"
      % (mean_abs, st["max_abs"], out["frac_lt_1e-3"], out["frac_lt_1e-2"]))
print("偏差>5e-3 的条目数 =", len(st["worst"]))
print("[written]", RES)
