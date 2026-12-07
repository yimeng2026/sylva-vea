#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""VEA 第二案 v2：修正 norm_ppf（二分法）；基率缓存；PPV=f(AUC,π) 网格；并审计官方临床 AUC 表的退化。"""
import csv, gzip, os, math, json
from statistics import mean, median
D = r"D:\Synthesis\vea\data"; CACHE = os.path.join(D, "clinvar_baserate.json")

def ncdf(x): return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))
def nppf(p, lo=-10.0, hi=10.0):
    for _ in range(80):
        mid = (lo + hi) / 2.0
        if ncdf(mid) < p: lo = mid
        else: hi = mid
    return (lo + hi) / 2.0
def eer(auc):
    d = math.sqrt(2.0) * nppf(max(min(auc, 0.9999995), 0.5000005))
    t = ncdf(d / 2.0); return t, 1.0 - t
def ppv(pi, t, f): return (pi * t) / (pi * t + (1 - pi) * f)

if os.path.exists(CACHE):
    base = json.load(open(CACHE, encoding="utf-8"))
else:
    cnt = {"P_LP": 0, "B_LB": 0, "VUS": 0, "other": 0}; gene = {}
    with gzip.open(os.path.join(D, "variant_summary.txt.gz"), "rt", encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("Type") != "single nucleotide variant": continue
            cs = (r.get("ClinicalSignificance") or "").strip(); g = r.get("GeneSymbol") or ""
            if not cs or ";" in cs or not g: continue
            if cs.startswith("Pathogenic") or cs.startswith("Likely pathogenic"): k = "P_LP"
            elif cs.startswith("Benign") or cs.startswith("Likely benign"): k = "B_LB"
            elif cs.startswith("Uncertain"): k = "VUS"
            else: k = "other"
            cnt[k] += 1
            if k in ("P_LP", "B_LB", "VUS"):
                a = gene.setdefault(g, [0, 0]); a[0 if k == "P_LP" else 1] += 1 if k != "VUS" else 0
    cls = cnt["P_LP"] + cnt["B_LB"]
    pre = [v[0] / (v[0] + v[1]) for v in gene.values() if (v[0] + v[1]) >= 50]
    base = {"counts": cnt, "pi_classified": cnt["P_LP"] / cls,
            "vus_share": cnt["VUS"] / (cnt["VUS"] + cls),
            "gene_pi": {"n_genes": len(pre), "median": median(pre),
                        "p10": sorted(pre)[len(pre)//10], "p90": sorted(pre)[9*len(pre)//10]}}
    json.dump(base, open(CACHE, "w"), indent=1)

print("ClinVar SNV: P/LP=%d B/LB=%d VUS=%d" % (base["counts"]["P_LP"], base["counts"]["B_LB"], base["counts"]["VUS"]))
print("π(已定论)=%.3f | VUS 占比=%.3f | 基因级 π(n=%d): median=%.3f p10=%.3f p90=%.3f"
      % (base["pi_classified"], base["vus_share"], base["gene_pi"]["n_genes"],
         base["gene_pi"]["median"], base["gene_pi"]["p10"], base["gene_pi"]["p90"]))

# 官方临床 AUC 表退化审计
vals = {}
with open(os.path.join(D, "clinical_substitutions_AUC_DMS_level.csv"), encoding="utf-8-sig") as f:
    rd = csv.DictReader(f); ms = [c for c in rd.fieldnames if c != "RefSeq ID"]
    acc = {m: [] for m in ms}
    for r in rd:
        for m in ms:
            try: acc[m].append(float(r[m]))
            except Exception: pass
    nrow = len(acc[ms[0]])
    for m in ms:
        if acc[m]: vals[m] = {"n": len(acc[m]), "median": round(median(acc[m]), 3),
                              "frac_ge_0.99": round(sum(1 for v in acc[m] if v >= 0.99) / len(acc[m]), 3)}
print("\n[数据质量发现] 官方 clinical AUC 表：逐蛋白 AUC 中位数与 ≥0.99 比例（n_proteins=%d）" % nrow)
for m, v in sorted(vals.items(), key=lambda kv: -kv[1]["median"]):
    print("  %-20s median=%.3f  frac(AUC≥0.99)=%.3f" % (m, v["median"], v["frac_ge_0.99"]))

print("\nPPV / NRR 网格（双正态等错误率工作点；AUC 取可核公开值，不依赖上表中位数）")
pis = [("ClinVar已定论 %.3f" % base["pi_classified"], base["pi_classified"]),
       ("基因级中位 %.3f" % base["gene_pi"]["median"], base["gene_pi"]["median"]),
       ("诊断先验 0.05", 0.05), ("诊断先验 0.02", 0.02), ("诊断先验 0.01", 0.01)]
grid = []
print("  AUC \\ π | " + " | ".join("%-14s" % n for n, _ in pis))
for auc in (0.85, 0.90, 0.93, 0.95, 0.97):
    t, f = eer(auc); cells = []
    for n, pi in pis:
        p = ppv(pi, t, f); cells.append("%.3f(%.1fx)" % (p, 1/p)); grid.append({"auc": auc, "prior": n, "ppv": round(p, 3)})
    print("  %.2f      | " % auc + " | ".join("%-14s" % c for c in cells))
json.dump({"base": base, "auc_table_quality": vals, "grid": grid,
           "assumptions": ["双正态 ROC + 等错误率工作点（解析近似）",
                           "ClinVar SNV 未按分子后果过滤（表无 consequence 列）",
                           "官方临床 AUC 表逐蛋白中位数虚高（frac≥0.99 达 %.2f）→ 不据此下结论，仅作数据质量发现"
                           % max(v["frac_ge_0.99"] for v in vals.values())],
           "evidence_tier": "machine_checked"},
          open(r"D:\Synthesis\vea\clinvar_ppv_results.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("\n[written] clinvar_ppv_results.json")
