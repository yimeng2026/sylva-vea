#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
vea_recompute.py — VEA 升档：从 ProteinGym 原始 assay 数据**端到端自算**基线预测器指标。
预测器：BLOSUM62 替换打分（简单物理化学/矩阵基线谱系，无需任何模型推理）。
产出：逐 assay Spearman（+解析零 z 与 MC 置换 p）、实测 Mann-Whitney AUC、
      实测 ROC 在 FPR≈5% 工作点的 PPV/NRR；三种聚合（等权/样本量加权/中位）；
      并与官方 Site-Independent 同队列数值对账。
证据档：numerically_reproduced（本预测器的数字全部由我们自原始数据重算，非引用）。
"""
import csv, os, re, json, math, random, sys
import numpy as np
from statistics import mean, median

BENCH = r"D:\Synthesis\vea\pg_data\bench\DMS_ProteinGym_substitutions"
REFCSV = r"D:\Synthesis\vea\data\DMS_substitutions.csv"
OFFSP = r"D:\Synthesis\vea\data\DMS_substitutions_Spearman_DMS_level.csv"
B62 = r"D:\Synthesis\vea\data\BLOSUM62"
N_ASSAYS = int(os.environ.get("VEA_N", "40"))

# ---- BLOSUM62 ----
def load_blosum(path):
    lines = [l for l in open(path, encoding="utf-8", errors="replace").read().splitlines()
             if l and not l.startswith("#")]
    aas = lines[0].split()
    m = {}
    for row in lines[1:]:
        p = row.split()
        a = p[0]; vals = p[1:]
        if len(vals) != len(aas):
            continue
        for b, v in zip(aas, vals):
            try: m[(a, b)] = float(v)
            except Exception: pass
    return m
B62M = load_blosum(B62)
def b62(a, b):
    if a not in B62M or b not in B62M and (a, b) not in B62M:
        pass
    v = B62M.get((a, b))
    if v is None: v = B62M.get((b, a))
    return 0.0 if v is None else v

# ---- 指标 ----
def rankdata(x):
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x), dtype=np.float64)
    sx = x[order]
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and sx[j+1] == sx[i]:
            j += 1
        ranks[order[i:j+1]] = (i + j) / 2.0 + 1
        i = j + 1
    return ranks

def spearman(a, b):
    ra, rb = rankdata(a), rankdata(b)
    ra = ra - ra.mean(); rb = rb - rb.mean()
    den = math.sqrt(float((ra*ra).sum()) * float((rb*rb).sum()))
    return float((ra*rb).sum()/den) if den > 0 else float("nan")

def auc_mw(score, y):
    """y=1 为'适应度低/有害'类；score 越大越耐受 → AUC(用 -score 判别)"""
    s = -np.asarray(score, dtype=np.float64); y = np.asarray(y, dtype=bool)
    n1 = int(y.sum()); n0 = int((~y).sum())
    if n1 == 0 or n0 == 0: return float("nan")
    r = rankdata(s)
    return float((r[y].sum() - n1*(n1+1)/2.0) / (n1*n0))

def ppv_at_fpr(score, y, target_fpr=0.05):
    """实测 ROC：按 -score 降序累积，取 FPR≈target 的工作点，算 PPV/NRR"""
    s = np.asarray(score, dtype=np.float64); yb = np.asarray(y, dtype=bool)
    order = np.argsort(-s, kind="mergesort")
    ysort = yb[order]
    n_pos = int(ysort.sum()); n_neg = len(ysort) - n_pos
    if n_pos == 0 or n_neg == 0: return None
    tp = np.cumsum(ysort); fp = np.cumsum(~ysort)
    tpr = tp/n_pos; fpr = fp/n_neg
    idx = int(np.searchsorted(fpr, target_fpr))
    idx = min(max(idx, 0), len(fpr)-1)
    if tp[idx] + fp[idx] == 0: return None
    ppv = float(tp[idx]) / float(tp[idx] + fp[idx])
    return {"threshold": float(s[order][idx]), "tpr": round(float(tpr[idx]), 3),
            "fpr": round(float(fpr[idx]), 3), "ppv": round(ppv, 3),
            "nrr": round(1/ppv, 1) if ppv > 0 else None,
            "prevalence": round(n_pos/len(ysort), 3), "flagged": int(tp[idx]+fp[idx])}

def mc_perm_p(score, y, reps=1000, seed=1, cap=20000):
    n = len(score)
    if n > cap: return None
    rng = random.Random(seed)
    s = list(score); obs = spearman(np.array(s), y)
    cnt = 0
    for _ in range(reps):
        p = s[:]; rng.shuffle(p)
        if spearman(np.array(p), y) >= obs: cnt += 1
    return (cnt+1)/(reps+1)

# ---- 选 assay（按官方 n 分层）----
recs = []
with open(REFCSV, encoding="utf-8-sig") as f:
    for r in csv.DictReader(f):
        try: recs.append((r["DMS_id"], int(float(r["DMS_total_number_mutants"]))))
        except Exception: pass
recs.sort(key=lambda x: x[1])
step = max(1, len(recs)//N_ASSAYS)
sel = [recs[i] for i in range(0, len(recs), step)][:N_ASSAYS]
print("选中 assay：%d 个（按 n 分层），n 范围 %d–%d" % (len(sel), sel[0][1], sel[-1][1]), flush=True)

# ---- 官方 Site-Independent 对账用 ----
off = {}
with open(OFFSP, encoding="utf-8-sig") as f:
    rd = csv.DictReader(f)
    for row in rd:
        off[row["DMS ID"]] = float(row["Site-Independent"]) if row.get("Site-Independent") not in (None, "", "NA") else None

rows = []
for name, n in sel:
    p = os.path.join(BENCH, name + ".csv")
    if not os.path.exists(p):
        print("  缺文件", name, flush=True); continue
    sc = []; ys = []
    b62v = []; dmsv = []; bins = []
    with open(p, encoding="utf-8-sig", errors="replace") as f:
        rd = csv.reader(f); h = next(rd)
        im, isc, ib = h.index("mutant"), h.index("DMS_score"), h.index("DMS_score_bin")
        for r in rd:
            if len(r) <= max(im, isc, ib): continue
            m = re.match(r"^([A-Z])(\d+)([A-Z])$", r[im])
            if not m: continue
            try:
                b62v.append(b62(m.group(1), m.group(3)))
                dmsv.append(float(r[isc])); bins.append(int(float(r[ib])))
            except Exception: continue
    if len(b62v) < 200:
        print("  跳过（有效单替换<200）", name, len(b62v), flush=True); continue
    a = np.array(b62v, dtype=np.float64); y = np.array(dmsv, dtype=np.float64); b = np.array(bins)
    rho = spearman(a, y)
    sd0 = 1.0/math.sqrt(len(a)-1); z = rho/sd0
    au = auc_mw(a, (b == 0))
    pv = ppv_at_fpr(a, (b == 0), 0.05)
    mp = mc_perm_p(b62v, y, reps=400) if len(a) <= 20000 else None
    rows.append({"assay": name, "n": len(a), "blosum_spearman": round(rho, 4),
                 "analytic_z": round(z, 2), "mc_perm_p": (round(mp, 4) if mp else None),
                 "auc_harmful": (round(au, 4) if au == au else None),
                 "ppv@fpr5": pv, "official_site_independent": off.get(name)})
    print("  %-42s n=%7d rho=%+.3f z=%7.1f AUC=%.3f PPV@5%%FPR=%s 官方SI=%s"
          % (name[:42], len(a), rho, z, au, (pv["ppv"] if pv else None), off.get(name)), flush=True)

if rows:
    rs = [r["blosum_spearman"] for r in rows]
    ns = [r["n"] for r in rows]
    wmean = sum(r*n for r, n in zip(rs, ns))/sum(ns)
    offs = [r["official_site_independent"] for r in rows if r["official_site_independent"] is not None]
    print("\n=== 自算 BLOSUM62 基线（%d 个 assay）===" % len(rows))
    print("  等权 mean rho = %.4f | 样本量加权 = %.4f | 中位 = %.4f" % (mean(rs), wmean, median(rs)))
    print("  rho>0 的 assay 比例 = %.2f | 解析 z>=1.96 比例 = %.2f"
          % (mean([1 if r > 0 else 0 for r in rs]), mean([1 if r["analytic_z"] >= 1.96 else 0 for r in rows])))
    if offs:
        print("  官方 Site-Independent 同集合：mean = %.4f | 中位 = %.4f" % (mean(offs), median(offs)))
        print("  → 简单矩阵基线 vs 统计共进化基线：差 = %+.4f（等权）" % (mean(rs)-mean(offs)))
    pvs = [r["ppv@fpr5"] for r in rows if r["ppv@fpr5"] and r["ppv@fpr5"]["ppv"] is not None]
    if pvs:
        nrrs = [p["nrr"] for p in pvs if p["nrr"] is not None]
        print("  实测 ROC 工作点(FPR≈5%%)：PPV 中位 = %.3f | NRR 中位 = %s | 队列内'有害'先验中位 = %.3f"
              % (median([p["ppv"] for p in pvs]),
                 ("%.1f" % median(nrrs)) if nrrs else "n/a",
                 median([p["prevalence"] for p in pvs])))
json.dump({"n_assays_selected": len(sel), "rows": rows,
           "predictor": "BLOSUM62 substitution score (NCBI matrix)",
           "evidence_tier": "numerically_reproduced（本预测器全部数字自原始 assay 重算）",
           "note": "MC 置换 p 仅在 n<=20000 的 assay 上做；大 assay 用已验证的解析零"},
          open(r"D:\Synthesis\vea\vea_recompute_results.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("\n[written] vea_recompute_results.json")
