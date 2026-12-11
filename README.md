# VEA — Variant Effect Audit（变异效应审计）

RIA 家族**第五层**：对变异效应预测器（pLM / 结构 / 进化 / 经典）做**独立、可复算、预注册**的第三方审计。**不训练模型、不重跑打分**——用官方公开的逐 assay / 逐蛋白性能表 + 一手临床基率，执行 RIA 核心四硬规则。

## 已出结论（Under Suspicion，可翻案）
| # | 宣称 | 裁决 |
|---|---|---|
| 1 | ProteinGym 榜首=最优 | **OVERCLAIM**：NDCG / Top-recall 下冠军翻转为 `S3F-MSA`；Spearman↔NDCG τ=0.663，43/97 模型位移≥10 |
| 2 | 超越统计共进化基线 | 该轴 **SUPPORTED**：对 `Site-Independent` 超额 +0.120~+0.173，214–217/217 assay 稳健(z≥1.96) |
| 3 | 『AUC~0.9 / 90%+ 准确』可临床判定 | **OVERCLAIM_BASE_RATE**：π=1–2% 时 PPV 仅 5.5–10.5%（NRR 9.5–18.2×）；VUS 占 60.1% |
| 4 | 官方临床 AUC 可直接聚合 | **BENCHMARK_LIMITATION**：24–53% 蛋白逐蛋白 AUC≥0.99（小样本退化） |

## 运行（零 GPU）
```bash
python vea_audit.py --selftest      # 判据台自检（真效应/零信号/弱于基线 三例）
python vea_audit.py                 # 97 模型 × 217 assays + 指标/聚合翻转诊断
python clinvar_ppv2.py              # ClinVar 基率 + PPV/NRR 网格 + AUC 退化审计
```

## 数据（一手，公开）
- OpenProteinAI/ProteinGym：`benchmarks/DMS_zero_shot/substitutions/*_DMS_level.csv`、`reference_files/DMS_substitutions.csv`、`benchmarks/clinical_zero_shot/substitutions/AUC/*`
- NCBI ClinVar：`variant_summary.txt.gz`

## 证据档与边界
全部 **machine_checked**（官方性能表 + 基率再处理，未重跑模型打分）。
升 `numerically_reproduced` 需：逐 assay 置换零（替掉解析 SD₀）、实测 ROC 曲线（替掉双正态近似）、错义特异基率（补 consequence 注释）。
升 `externally_validated` 需：独立临床/功能前瞻。**本审计不构成临床建议。**

## 合规
Apache-2.0（本审计代码/文档）。第三方模型/数据库按各自条款署名引用；AlphaMissense 数据为 **CC BY-NC-SA（仅非商业研究）**。不复制权重、不冒充发现。

## 🔗 关联项目（千界花园）

| 项目 | 关系 |
|---|---|
| [TOE-SYLVA](https://github.com/yimeng2026/TOE-SYLVA) | 母工程 |
| [evidence-schema](https://github.com/yimeng2026/evidence-schema) | 证据格式 |

**完整目录**：[garden-index](https://github.com/yimeng2026/garden-index)

---

**跨线连接层**：[映射表](https://github.com/yimeng2026/garden-crosswalk) · [领域模板](https://github.com/yimeng2026/garden-templates) · [端到端演示](https://github.com/yimeng2026/garden-demo) · [总索引](https://github.com/yimeng2026/garden-index)
