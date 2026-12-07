#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
vea_reproduce.py — VEA 升档核心：从官方逐 assay 打分文件**自行重算 Spearman**，
与 ProteinGym 官方公布的逐 assay Spearman 对账，量化复现保真度。
证据档：numerically_reproduced（数字由本脚本从原始打分+原始标签重算，非引用）。
"""
import csv, os, re, json, math, sys
import numpy as np
from statistics import mean, median

SCORES = r"D:\Synthesis\vea\pg_data\scores"
BENCH  = r"D:\Synthesis\vea\pg_data\bench\DMS_ProteinGym_substitutions"
OFF    = r"D:\Synthesis\vea\data\DMS_substitutions_Spearman_DMS_level.csv"
REF    = r"D:\Synthesis\vea\data\DMS_substitutions.csv"
MODELS = ["Site_Independent", "GEMME", "EVE_single", "ESM1v_single", "ESM2_650M",
          "TranceptEVE_L", "PoET_200M", "ESMC_600M"]
N_ASSAYS = int(os.environ.get("VEA_RN", "12"))
MAX_N = int(os.environ.get("VEA_MAXN", "60000"))

def norm(s):
    return re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_")

# 官方表：assay -> {归一化模型名: rho}
off = {}
with open(OFF, encoding="utf-8-sig") as f:
    rd = csv.DictReader(f)
    key = rd.fieldnames[0]
    for row in rd:
        d = {}
        for c in rd.fieldnames[1:]:
            v = row[c]
            if v not in (None, "", "NA", "nan"):
                try: d[norm(c)] = float(v)
                except Exception: pass
        off[row[key]] = d

# 选 assay：有打分文件、有官方值、n 在可用范围
cands = []
with open(REF, encoding="utf-8-sig") as f:
    for r in csv.DictReader(f):
        aid = r["DMS_id"]
        try: n = int(float(r["DMS_total_number_mutants"]))
        except Exception: continue
        if aid in off and os.path.exists(os.path.join(SCORES, aid + ".csv")) and 200 <= n <= MAX_N:
            cands.append((aid, n))
cands.sort(key=lambda x: x[1])
step = max(1, len(cands)//N_ASSAYS)
sel = [cands[i] for i in range(0, len(cands), step)][:N_ASSAYS]
print("可选 assay（n≤%d）=%d，本次对账 %d 个" % (MAX_N, len(cands), len(sel)), flush=True)

def rankdata(x):
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x), dtype=np.float64)
    sx = x[order]; i = 0
    while i < len(x):
        j = i
        while j+1 < len(x) and sx[j+1] == sx[i]:
            j += 1
        ranks[order[i:j+1]] = (i+j)/2.0 + 1
        i = j+1
    return ranks

def spearman(a, b):
    ra, rb = rankdata(a), rankdata(b)
    ra -= ra.mean(); rb -= rb.mean()
    den = math.sqrt(float((ra*ra).sum())*float((rb*rb).sum()))
    return float((ra*rb).sum()/den) if den > 0 else float("nan")

rows = []
for aid, n in sel:
    p = os.path.join(SCORES, aid + ".csv")
    with open(p, encoding="utf-8-sig", errors="replace") as f:
        rd = csv.DictReader(f)
        cols = rd.fieldnames
        present = [m for m in MODELS if m in cols]
        data = {m: [] for m in present}; y = []
        for r in rd:
            try:
                v = float(r["DMS_score"])
            except Exception:
                continue
            ok = True
            vals = {}
            for m in present:
                s = r.get(m)
                if s in (None, "", "NA", "nan"): ok = False; break
                vals[m] = float(s)
            if not ok: continue
            y.append(v)
            for m in present: data[m].append(vals[m])
    if len(y) < 200: 
        print("  skip", aid, len(y), flush=True); continue
    ya = np.array(y, dtype=np.float64)
    for m in present:
        ours = spearman(np.array(data[m], dtype=np.float64), ya)
        theirs = off.get(aid, {}).get(norm(m))
        if theirs is None: continue
        rows.append({"assay": aid, "n": len(y), "model": m,
                     "ours": round(ours, 5), "official": round(theirs, 5),
                     "abs_diff": round(abs(ours-theirs), 5)})
    print("  %-40s n=%6d 已对账 %d 模型" % (aid[:40], len(y), len(present)), flush=True)

diffs = [r["abs_diff"] for r in rows]
if diffs:
    print("\n=== 复现保真度（自算 Spearman vs 官方逐 assay 值）===")
    print("  对账条目 = %d（%d assay × 模型）" % (len(diffs), len(sel)))
    print("  |Δ| mean=%.6f  median=%.6f  p95=%.6f  max=%.6f"
          % (mean(diffs), median(diffs), sorted(diffs)[int(.95*len(diffs))-1], max(diffs)))
    print("  |Δ|<1e-3 比例 = %.3f | <1e-2 比例 = %.3f"
          % (mean([1 if d < 1e-3 else 0 for d in diffs]), mean([1 if d < 1e-2 else 0 for d in diffs])))
    per = {}
    for r in rows:
        per.setdefault(r["model"], []).append(r["abs_diff"])
    print("  按模型 |Δ| 中位：", {k: round(median(v), 5) for k, v in per.items()})
    worst = sorted(rows, key=lambda r: -r["abs_diff"])[:5]
    print("  最大偏差样本：", [(w["assay"][:24], w["model"], w["ours"], w["official"]) for w in worst])
json.dump({"n_assays": len(sel), "n_pairs": len(diffs), "diff_stats":
           {"mean": mean(diffs), "median": median(diffs), "max": max(diffs),
            "frac_lt_1e-3": mean([1 if d < 1e-3 else 0 for d in diffs])} if diffs else None,
           "rows": rows, "evidence_tier": "numerically_reproduced（Spearman 由本脚本自官方打分+原始标签重算）"},
          open(r"D:\Synthesis\vea\vea_reproduce_results.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("\n[written] vea_reproduce_results.json")
