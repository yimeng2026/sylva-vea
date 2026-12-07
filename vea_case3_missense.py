#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
VEA 第三案 B v3（离线，全量）：从 ClinVar Name 列的 HGVS 蛋白命名判定分子后果，
算错义特异基率 π_missense 与错义中 VUS 占比；随后用其重算 PPV/NRR。
诚实：基于 p. 命名的正则判定，非 VEP 全转录本注释；无 p. 的条目计入 unknown。
"""
import csv, gzip, os, json, math, re
from statistics import median
D = r"D:\Synthesis\vea\data"
AA3 = r"(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|Ter|Ext|fs|del|dup|ins)"
P_MIS = re.compile(r"p\.(%s)(\d+)(%s)" % (AA3, AA3))
P_ANY = re.compile(r"p\.(" + AA3 + r")")
def ncdf(x): return 0.5*(1.0+math.erf(x/math.sqrt(2.0)))
def nppf(p, lo=-10.0, hi=10.0):
    for _ in range(80):
        m=(lo+hi)/2
        if ncdf(m) < p: lo=m
        else: hi=m
    return (lo+hi)/2
def eer(auc):
    d=math.sqrt(2.0)*nppf(max(min(auc,0.9999995),0.5000005)); t=ncdf(d/2.0); return t,1-t
def ppv(pi,t,f): return (pi*t)/(pi*t+(1-pi)*f)

cnt = {}                       # (consequence, class) -> n
gene = {}                      # gene -> [path, benign] among missense
rows = 0
with gzip.open(os.path.join(D, "variant_summary.txt.gz"), "rt", encoding="utf-8", errors="replace") as f:
    rd = csv.reader(f, delimiter="\t"); head = next(rd)
    IN, IT, IS, IG, IC = head.index("Name"), head.index("Type"), head.index("ClinicalSignificance"), head.index("GeneSymbol"), head.index("ClinSigSimple")
    for r in rd:
        if len(r) <= IC or r[IT] != "single nucleotide variant": continue
        cs = r[IS]
        if not cs or ";" in cs: continue
        cls = ("P_LP" if cs.startswith(("Pathogenic","Likely pathogenic"))
               else "B_LB" if cs.startswith(("Benign","Likely benign"))
               else "VUS" if cs.startswith("Uncertain") else None)
        if not cls: continue
        name = r[IN]
        m = P_MIS.search(name)
        if m:
            ref, alt = m.group(1), m.group(3)
            cons = "unknown"
            if alt == "Ter": cons = "nonsense"
            elif ref == alt: cons = "synonymous"
            elif ref != alt and len(ref) == 3 and len(alt) == 3: cons = "missense"
        elif P_ANY.search(name): cons = "other_protein"
        else: cons = "no_protein_hgvs"
        rows += 1
        cnt[(cons, cls)] = cnt.get((cons, cls), 0) + 1
        if cons == "missense" and cls in ("P_LP","B_LB") and r[IG]:
            a = gene.setdefault(r[IG], [0,0]); a[0 if cls=="P_LP" else 1] += 1

def g(cons, cls): return cnt.get((cons, cls), 0)
mp, mb, mv = g("missense","P_LP"), g("missense","B_LB"), g("missense","VUS")
den = mp + mb
pi_miss = mp/den if den else float("nan")
vus_miss = mv/(mv+den) if (mv+den) else float("nan")
print("SNV(单基因分类)行数=%d" % rows)
for cons in ("missense","nonsense","synonymous","other_protein","no_protein_hgvs","unknown"):
    t = sum(g(cons,c) for c in ("P_LP","B_LB","VUS"))
    if t: print("  %-16s P/LP=%6d B/LB=%7d VUS=%7d  合计=%7d" % (cons, g(cons,"P_LP"), g(cons,"B_LB"), g(cons,"VUS"), t))
pre = [v[0]/(v[0]+v[1]) for v in gene.values() if (v[0]+v[1]) >= 50]
print("\n错义特异基率: π_missense = %d/(%d+%d) = %.4f   （全 SNV 口径 0.129）" % (mp, mp, mb, pi_miss))
print("错义中 VUS 占比 = %.3f   （全 SNV 口径 0.601）" % vus_miss)
if pre: print("错义基因级 π(n=%d,≥50): median=%.3f p10=%.3f p90=%.3f" % (len(pre), median(pre), sorted(pre)[len(pre)//10], sorted(pre)[9*len(pre)//10]))

print("\nPPV/NRR @ 错义口径（等错误率工作点）")
pis = [("π_missense %.3f" % pi_miss, pi_miss), ("错义基因级中位 %.3f" % (median(pre) if pre else 0.02), (median(pre) if pre else 0.02)),
       ("诊断先验 0.02", 0.02), ("诊断先验 0.01", 0.01)]
print("  AUC \\ π | " + " | ".join("%-16s" % n for n,_ in pis))
grid = []
for auc in (0.85, 0.90, 0.93, 0.95):
    t, f = eer(auc); cells = []
    for n, pi in pis:
        p = ppv(pi, t, f); cells.append("%.3f(%.1fx)" % (p, 1/p)); grid.append({"auc": auc, "prior": n, "ppv": round(p, 4)})
    print("  %.2f      | " % auc + " | ".join("%-16s" % c for c in cells))
json.dump({"counts": {"%s|%s" % k: v for k, v in cnt.items()}, "pi_missense": round(pi_miss, 4),
           "vus_share_missense": round(vus_miss, 4),
           "gene_pi_missense": {"n_genes": len(pre), "median": round(median(pre), 4)} if pre else None,
           "grid": grid, "method": "ClinVar Name 列 HGVS p. 命名正则判定（非 VEP 全注释）",
           "evidence_tier": "machine_checked"},
          open(r"D:\Synthesis\vea\case3_missense_baserate.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("\n[written] case3_missense_baserate.json")
