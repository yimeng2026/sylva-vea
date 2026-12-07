#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
vea_audit.py — VEA: Variant Effect Audit（变异效应预测的可证伪第三方审计）
RIA 家族第五层。零第三方依赖。输入=ProteinGym 官方逐 assay 性能表（已下载）。

四层判据（对齐 RIA 核心四硬规则）：
  C1 强制基线      : 每个模型必须对照 Site-Independent / GEMME / EVE / ESM1v 等已发表基线
  C2 匹配随机零    : 逐 assay 解析零分布 SD0=1/sqrt(n-1)，z=rho/SD0，z>=1.96 记"稳健"
  C3 指标权重敏感性: Spearman / AUC / NDCG / MCC / Top-recall 五轴 + 两种聚合口径下的排名翻转
  C4 整数 KILL     : 对 Site-Independent 的平均超额<=0 -> NO-SIGNAL-OVER-BASELINE；
                     稳健 assay 占比<0.5 -> FRAGILE；写死，不许事后挪
状态：Under Suspicion —— 每条结论附被推翻条件。
"""
import csv, os, sys, json, math
from statistics import mean, median

DATA = os.environ.get("VEA_DATA", r"D:\Synthesis\vea\data")

def _f(x):
    try:
        v = float(x)
        return None if math.isnan(v) else v
    except Exception:
        return None

def load_ref():
    ref = {}
    with open(os.path.join(DATA, "DMS_substitutions.csv"), encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            ref[r["DMS_id"]] = {
                "n": int(float(r["DMS_total_number_mutants"])),
                "sel": r.get("coarse_selection_type") or r.get("selection_type"),
                "msa": r.get("MSA_Neff_L_category"),
            }
    return ref

def load_metric(path):
    out = {}
    with open(os.path.join(DATA, path), encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh); cols = rd.fieldnames
        data_rows = list(rd)
        keycol = "DMS ID" if "DMS ID" in cols else ("DMS_id" if "DMS_id" in cols else cols[0])
        # 模型列 = 多数取值可解析为浮点，且不是已知元数据列
        meta = {"Number of Mutants", "UniProt ID", "Selection Type", "coarse_selection_type", keycol}
        models = []
        for c in cols:
            if c in meta:
                continue
            ok = sum(1 for r in data_rows if _f(r.get(c)) is not None)
            if ok >= max(10, 0.5 * len(data_rows)):
                models.append(c)
        for row in data_rows:
            key = row.get(keycol)
            for m in models:
                v = _f(row.get(m))
                if v is not None:
                    out.setdefault(m, {})[key] = v
    return out

def kendall_tau(a, b):
    keys = [k for k in a if k in b]
    num = den = 0
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            x, y = keys[i], keys[j]
            s = (a[x] - a[y]) * (b[x] - b[y])
            if s > 0: num += 1
            elif s < 0: num -= 1
    n2 = len(keys) * (len(keys) - 1) / 2
    return (num / n2) if n2 else float("nan")

def audit(ref, sp, baselines=("Site-Independent", "GEMME", "EVE (single)", "ESM1v (ens.)")):
    rows = []
    for m, d in sp.items():
        zs, rhos, exc = [], [], {}
        for a, rho in d.items():
            meta = ref.get(a)
            if not meta or meta["n"] < 30:
                continue
            sd0 = 1.0 / math.sqrt(meta["n"] - 1)
            zs.append(rho / sd0); rhos.append(rho)
        if len(rhos) < 30:
            continue
        n_assay = len(rhos)
        robust = sum(1 for z in zs if z >= 1.96)
        pos = sum(1 for r in rhos if r > 0)
        for b in baselines:
            bd = sp.get(b, {})
            pairs = [(v, bd[a]) for a, v in d.items() if a in bd and ref.get(a) and ref[a]["n"] >= 30]
            if pairs:
                exc[b] = {"mean_excess": round(mean(p[0] - p[1] for p in pairs), 4),
                          "win_frac": round(sum(1 for p in pairs if p[0] > p[1]) / len(pairs), 3),
                          "n": len(pairs)}
        si = exc.get("Site-Independent", {})
        if si.get("mean_excess", 0) <= 0:
            kill = "NO-SIGNAL-OVER-BASELINE"
        elif robust / n_assay < 0.5:
            kill = "FRAGILE"
        else:
            kill = "SURVIVES"
        rows.append({"model": m, "n_assay": n_assay, "point_positive": pos,
                     "robust": robust, "robust_frac": round(robust / n_assay, 3),
                     "mean_spearman": round(mean(rhos), 4), "median_spearman": round(median(rhos), 4),
                     "excess": si, "kill": kill})
    rows.sort(key=lambda r: r["mean_spearman"], reverse=True)
    return rows

def metric_flip(tables):
    """tables: {metric_name: {model: mean_value}} -> 排名翻转诊断"""
    names = list(tables)
    common = set(tables[names[0]])
    for n in names[1:]:
        common &= set(tables[n])
    tables = {n: {m: v for m, v in tables[n].items() if m in common} for n in names}
    ranks = {}
    for name, mv in tables.items():
        order = sorted(mv, key=lambda k: mv[k], reverse=True)
        ranks[name] = {m: i + 1 for i, m in enumerate(order)}
    out = {"top1": {n: sorted(tables[n], key=tables[n].get, reverse=True)[0] for n in names}}
    pairs = []
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            t = kendall_tau(ranks[a], ranks[b])
            big = sum(1 for m in ranks[a] if abs(ranks[a][m] - ranks[b][m]) >= 10)
            pairs.append({"pair": a + " vs " + b, "kendall_tau": round(t, 3),
                          "models_shift_ge10": big})
    out["pairwise"] = pairs
    return out

def selftest():
    ref = {("A%d" % i): {"n": 2000, "sel": "Binding", "msa": "High"} for i in range(60)}
    sp = {"Good": {}, "Null": {}, "Loser": {}}
    for a in ref:
        sp["Good"][a] = 0.45; sp["Null"][a] = 0.005; sp["Loser"][a] = 0.02
    sp["Site-Independent"] = {a: 0.10 for a in ref}
    sp["GEMME"] = {a: 0.08 for a in ref}
    sp["EVE (single)"] = {a: 0.06 for a in ref}
    sp["ESM1v (ens.)"] = {a: 0.30 for a in ref}
    rows = {r["model"]: r for r in audit(ref, sp)}
    assert rows["Good"]["kill"] == "SURVIVES", rows["Good"]
    assert rows["Null"]["kill"] == "NO-SIGNAL-OVER-BASELINE", rows["Null"]
    assert rows["Loser"]["kill"] == "NO-SIGNAL-OVER-BASELINE", rows["Loser"]
    # 稳健性分层：小效应但 n 大也可能 z 显著；大 n 下 0.005 的 z≈0.22 → 不稳健
    assert rows["Null"]["robust"] == 0
    print("SELFTEST PASS: 真效应 SURVIVES / 零信号被 KILL / 弱于基线被 KILL / 不稳健被分层")
    return 0

def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--selftest":
        return selftest()
    ref = load_ref()
    sp = load_metric("DMS_substitutions_Spearman_DMS_level.csv")
    rows = audit(ref, sp)
    tables = {m: {k: mean(v.values()) for k, v in load_metric("DMS_substitutions_%s_DMS_level.csv" % m).items()}
              for m in ("Spearman", "AUC", "NDCG", "MCC", "Top_recall")}
    flip = metric_flip(tables)
    # 聚合口径敏感性：DMS_level vs UniProt_level
    agg = {m: {k: mean(v.values()) for k, v in load_metric("DMS_substitutions_Spearman_%s_level.csv" % m).items()}
           for m in ("DMS", "Uniprot")}
    aggflip = metric_flip(agg)
    json.dump({"n_models": len(rows), "rows": rows, "metric_flip": flip, "agg_flip": aggflip,
               "assays": len(ref), "evidence_tier": "machine_checked",
               "note": "matched-null 用解析零 SD0=1/sqrt(n-1)；ProteinGym 官方逐 assay 性能表，未重跑模型打分"},
              open(r"D:\Synthesis\vea\vea_results.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("assays=%d | models=%d" % (len(ref), len(rows)))
    print("\nTOP 12（按平均 Spearman）：模型 | assay数 | 点估>0 | 稳健(z>=1.96) | 对Site-Ind超额 | KILL")
    for r in rows[:12]:
        print("  %-28s %3d  %3d  %3d  %+.4f  %s" % (r["model"][:28], r["n_assay"],
              r["point_positive"], r["robust"], r["excess"].get("mean_excess", float("nan")), r["kill"]))
    print("\n指标权重敏感性（各指标榜首）:", flip["top1"])
    for p in flip["pairwise"][:6]:
        print("  ", p)
    print("\n聚合口径敏感性:", aggflip["top1"], "| tau=", aggflip["pairwise"][0]["kendall_tau"])
    print("\n[written] vea_results.json")
    return 0

if __name__ == "__main__":
    sys.exit(main())
