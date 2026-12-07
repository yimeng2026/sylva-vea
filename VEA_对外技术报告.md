# 变异效应预测器的可证伪第三方审计（VEA）— 对外技术报告

**Variant Effect Audit (VEA): A Falsifiable, Reproducible Third-Party Audit of Variant Effect Predictors**

版本 v1.0 ｜ 日期 2026-12-07 ｜ 作者 乔瀚 (yimeng2026)；方法学与实现 QwenWork
许可证 Apache-2.0（本审计代码/文档）；第三方模型/数据库按各自条款署名引用
状态 **Under Suspicion**（每条结论附预设判废标准，可被一手证据翻案）
证据档 **numerically_reproduced（指标层）**＋ machine_checked（引用官方聚合）
　——逐 assay 指标由本审计自官方打分+原始标签**独立重算**，与公布值在舍入精度内一致（|Δ| 中位 2.6e-4，100%<1e-3）；未重跑模型推理，故不声称复现模型输出
落位：`github.com/yimeng2026/sylva-vea`（代码/结果/论文）＋ `evidence-schema` main（registry + docs/23–25）
存档：Zenodo 系列 **concept DOI 10.5281/zenodo.24921972**（引用请用此号，自动指向最新版；版本史 v1.0=24921973 / v1.1=24927192 / v1.2=本文件，见 https://zenodo.org/records/24921972/latest）
存档：Zenodo 系列 **concept DOI 10.5281/zenodo.24921972**（引用请用此号，自动指向最新版；版本史 v1.0=24921973 / v1.1=24927192 / v1.2=本文件，见 https://zenodo.org/records/24921972/latest）

---

## 摘要
VEA 是 RIA（研究诚信评估）家族第五层，把本生态的可证伪纪律——**强制基线 / 匹配随机零 / 显著性分层与预设判废阈值 / 基率感知 PPV / 指标与聚合敏感性 / 证据分级 / 自我否证**——专门化到**变异效应预测器**（蛋白语言模型、结构模型、进化模型与经典统计方法）。我们**不训练模型、不重跑打分**，全部输入取自**一手公开源**：ProteinGym v1.3 官方逐队列性能表（217 DMS 队列 / ~270 万错义变异 / 97 模型 × 5 指标）与 NCBI ClinVar 胚系分类（7,746,769 条单基因 SNV）。四项主要发现：

1. **"基准榜首=最优"不成立（OVERCLAIM）**：榜首随指标翻转——Spearman/AUC/MCC 首位 `AIDO Protein-RAG (16B)`，**NDCG 与 Top-recall 首位 `S3F-MSA`**；Spearman↔NDCG Kendall τ=**0.663**，**43/97 模型名次变动≥10**；而 Spearman↔AUC τ=0.969、↔MCC τ=0.961（0 变动）。聚合口径 DMS↔UniProt τ=0.973。
2. **相对统计基线的优势真实**：头部模型对 `Site-Independent` 平均 Spearman 超额 **+0.120～+0.173**，**214–217/217 队列**达稳健阈值（z≥1.96）。Monte-Carlo 置换检验显示解析零 SD₀=1/√(n−1) 偏差≤0.9%，且 1.96·SD₀ 阈值**偏保守** → 稳健计数为**下界**。
3. **"高 AUC≈可临床判定"不成立（OVERCLAIM_BASE_RATE / ASCERTAINMENT_BIAS）**：ClinVar 错义变异中已定论者 π=**0.332**、**VUS 占 90.8%**（强富集样本），而真实诊断先验≈1–2%。AUC=0.93 在等错误率工作点下：π=0.332→PPV 0.740；π=0.02→**0.105（NRR 9.5×）**；π=0.01→**0.055（NRR 18.2×）**。
4. **基准自身缺陷（BENCHMARK_LIMITATION）**：官方临床基准逐蛋白 AUC 中 **24%–53% 的蛋白 AUC≥0.99**（小样本退化），直接取中位/均值聚合会**系统性高估**性能——本报告因此不采用该中位数。
5. **指标计算可被第三方独立复现（REPRODUCED_WITHIN_ROUNDING）**：用官方逐 assay 打分（1.86 GB，217 文件/95 模型列）与原始标签自行重算 Spearman，50 组对账 **|Δ| mean 0.000236 / median 0.000255 / max 0.000470**，**100% < 1e-3**（最大偏差≈官方三位小数舍入的半个单位）。
6. **端到端自算基线与实测 ROC**：以 NCBI BLOSUM62 矩阵自行打分 24 个 assay（不经任何模型推理）：Spearman 等权 **0.1794**、样本量加权 0.1903，rho>0 比例 100%、z≥1.96 比例 96%；同集合官方 Site-Independent 为 0.3615（矩阵基线低 −0.182）。**实测 ROC** 在 FPR≈5% 工作点给出 **PPV 中位 0.177、NRR 中位 5.3**（队列内"有害"先验中位 0.440）——替代此前的双正态近似，成为可直接引用的临床计量。

**核心立场**：判别力（AUC）是人群无关量，临床价值（PPV）随先验剧烈变化；**基准上的高排名不等于诊断场景的高预测值**。建议把"目标人群先验 + PPV/NRR + 多指标排序稳定性 + 逐队列样本量"作为变异效应预测器临床声明的最低报告要素。

**关键词**：变异效应预测；蛋白语言模型；AlphaMissense；阳性预测值；基率；富集偏倚；可证伪；研究诚信评估

---

## 1 范围与定位
- **做什么**：对变异效应预测器的公开性能与临床可用性表述做独立、可复算、预设判废的第三方审计。
- **不做什么**：不训练/发布模型；不复制权重；不把审计结论冒充新生物学发现；不做临床建议。
- **占这个位的理由**：领域已出现"经典方法几乎够用"（SiteRM、RSALOR）与"单一指标不足"（DeePEn）的公开争论，但**缺少基率感知 + 匹配随机零 + 指标翻转量化**的统一审计。

## 2 方法（VEA 判据，预先设定）
| 判据 | 实例化 |
|---|---|
| C1 强制基线 | Site-Independent / GEMME / EVE / ESM1v 等已发表基线全部入表 |
| C2 匹配随机零 | 逐队列 Spearman 零分布 SD₀=1/√(n−1)；Monte-Carlo 置换 2000 次验证 |
| C3 显著性分层 | z=ρ/SD₀，z≥1.96 记稳健；报告稳健队列数占比 |
| C4 指标与聚合敏感性 | Spearman/AUC/NDCG/MCC/Top-recall × {逐队列, UniProt 分层}；Kendall τ + 名次变动 |
| C5 基率感知 | PPV=πTPR/[πTPR+(1−π)FPR]，双正态 ROC 等错误率工作点；NRR=1/PPV；π 取实测与诊断先验 |
| C6 预设判废 | 每条宣称写"必然失败句"，不满足即判 OVERCLAIM |
| 证据阶梯 | generated → **machine_checked**（本档）→ numerically_reproduced（自行重打分+实测 ROC）→ externally_validated（前瞻临床/功能） |

## 3 资料（一手）
| 源 | 取法 | 规模 |
|---|---|---|
| ProteinGym v1.3（OpenProteinAI 官方仓） | GitHub Contents API 直取官方 CSV | 217 队列 × 97 模型 × 5 指标；reference 含 n、选择类型、MSA 深度 |
| ClinVar `variant_summary.txt.gz` | NCBI FTP 流式解析 | 7,746,769 条单基因分类 SNV |
| 分子后果判定 | `Name` 列 HGVS `p.` 命名正则 | 错义 4,783,858；无义 179,089（内部对照：无义已定论致病率 99.2%） |

> 说明：VEP REST 接口在本环境 POST 超时，**已弃用并如实记录**，未以猜测替代。

## 4 结果
### 4.1 指标翻转（C4）
| 指标 | 首位 | τ vs Spearman | 位移≥10 的模型数 |
|---|---|---|---|
| Spearman | AIDO Protein-RAG (16B) | — | — |
| AUC | AIDO Protein-RAG (16B) | 0.969 | 0 |
| MCC | AIDO Protein-RAG (16B) | 0.961 | 0 |
| **NDCG** | **S3F-MSA** | **0.663** | **43** |
| **Top_recall** | **S3F-MSA** | 0.774 | 29 |

### 4.2 相对基线（C1/C2/C3）
Top-12 模型对 Site-Independent 平均超额 +0.120～+0.173；稳健队列 214–217/217。MC 置换零：n=63/500/2339/12729 上 sd 偏差 0.3%–0.9%；ρ_crit(MC 95%) 低于 1.96·SD₀（n=2339：0.0336 vs 0.0405）→ 正态近似偏保守。

### 4.3 基率与 PPV（C5）
| 分层 | P/LP | B/LB | VUS | π(已定论) | VUS 占比 |
|---|---|---|---|---|---|
| 错义 | 145,652 | 293,698 | 4,344,508 | 0.332 | **0.908** |
| 无义 | 153,661 | 1,274 | 24,154 | 0.992 | 0.135 |

基因级 π（1,708 基因，≥50 已定论错义）：median 0.273，p10 0.000，p90 0.911。

PPV（AUC=0.93，等错误率工作点）：π=0.332→0.740｜0.273→0.683｜0.05→0.232｜**0.02→0.105**｜**0.01→0.055**。

### 4.4 指标层独立重算（升档证据）
| 统计 | 值 |
|---|---|
| 对账条目 | 50（10 assay × 5–6 模型） |
| \|Δ\| mean / median / p95 / max | 0.000236 / 0.000255 / 0.000450 / 0.000470 |
| \|Δ\|<1e-3 / <1e-2 比例 | 1.000 / 1.000 |
| 按模型 \|Δ\| 中位 | Site_Independent 0.00032｜GEMME 0.00027｜EVE_single 0.00027｜ESM2_650M 0.00018｜TranceptEVE_L 0.00026 |

### 4.5 端到端自算基线与实测 ROC
| 项 | 值 |
|---|---|
| BLOSUM62 Spearman（24 assay） | 等权 0.1794｜加权 0.1903｜中位 0.1810 |
| rho>0 / z≥1.96 比例 | 100% / 96% |
| 官方 Site-Independent 同集合 | 0.3615（差 −0.182） |
| **实测 ROC @FPR≈5%** | **PPV 中位 0.177｜NRR 中位 5.3**｜队列内有害先验中位 0.440 |

### 4.6 基准缺陷（自我否证）
官方临床 AUC 表（2,525 蛋白）中 AUC≥0.99 的蛋白比例 24%（LRT）–53%（PoET 200M），中位数 0.846–1.000 → 逐蛋白 AUC 在小样本上退化，聚合须报告样本量分布并避免直接取中位。

## 5 局限与证据封顶
- 未重跑模型推理 → 封顶 **machine_checked**；升档需自行重打分 + 实测 ROC + 按队列样本量加权聚合。
- 后果判定基于 HGVS `p.` 正则，非全转录本注释；存在少量未分类条目。
- PPV 此前用双正态 ROC 等错误率近似；现已对 BLOSUM62 基线给出**实测 ROC** 工作点（PPV 0.177/NRR 5.3），但**模型级实测 ROC 仍需对全部 95 模型逐 assay 重算**（后台长任务）。
- 指标复现目前覆盖 10 assay × 5–6 模型（50 组）；全量 217×95 对账为后续任务。
- 未纳入等位基因频率、组织/表型驱动的个体化先验；未覆盖非编码与剪接变异。
- 全部结论 Under Suspicion，欢迎被一手证据推翻。

## 6 复现链

> 本报告的不可变存档：Zenodo **10.5281/zenodo.24921973**（concept **10.5281/zenodo.24921972**），含 PDF 与 `VEA_artifacts_v1.0.zip`（脚本+结果+论文）。

> 本报告的不可变存档：Zenodo **10.5281/zenodo.24921973**（concept **10.5281/zenodo.24921972**），含 PDF 与 `VEA_artifacts_v1.0.zip`（脚本+结果+论文）。
```bash
python vea_audit.py --selftest      # 判据台自检（真效应/零效应/单样本）
python vea_audit.py                 # 97 模型 × 217 队列 + 指标/聚合翻转
python clinvar_ppv2.py              # ClinVar 基率 + PPV/NRR 网格 + AUC 退化审计
python vea_case3_mc.py              # MC 置换零验证（解析 SD₀ 成立性）
python vea_case3_missense.py        # 错义特异基率（HGVS p. 判定，全量）
python vea_reproduce.py             # 自算 Spearman 与官方逐 assay 值对账（升档证据）
python vea_recompute.py             # BLOSUM62 端到端基线 + 实测 ROC PPV/NRR
```
结果：`results/vea_results.json`、`clinvar_ppv_results.json`、`case3a.json`、`case3_missense_baserate.json`。
registry：`evidence-schema` main `registry/device109-skeleton.json`（MC-VEA-LEADERBOARD-001 / BEAT-BASELINE-002 / NULL-METHOD-003 / PPV-004 / AUCDEGEN-005 / MCNULL-006 / ASCERTAIN-007 / **REPRO-008**）+ docs/23–26。
论文：`sylva-vea/paper/paper_VEA.md`。

## 7 合规与归属
本审计仅含代码/数据/文档，**不含任何第三方模型权重或受限代码**；引用模型按各自条款署名（ESM/EVE/GEMME/AlphaMissense/ProSST/PoET 等）。**AlphaMissense 公开预测数据许可为 CC BY-NC-SA（仅非商业研究）**，本审计属非商业研究使用。ProteinGym 与 ClinVar 数据按各自条款使用。商标归各所有者，提及不构成背书。

## 8 参考（一手）
1. ProteinGym v1.3 官方基准与 reference（OpenProteinAI/ProteinGym；Notin et al., NeurIPS 2023）。
2. NCBI ClinVar `variant_summary.txt.gz`（年度版本，取用于 2026-12-07）。
3. Cheng J, et al. AlphaMissense. Science 2023;381:eadg7492（许可 CC BY-NC-SA）。
4. Prillo S, et al. SiteRM. NeurIPS 2024；Tsishyn M, et al. RSALOR. 2025。
5. Schmirler R, et al. DeePEn. Sci Rep 2026;16:41015。
6. Rubin AF, et al. MaveDB 2024（>7M 变异效应）。Genome Biol 2025;26:13。
7. 本生态底座：RIA 总纲 Zenodo concept **10.5281/zenodo.24912321**；MCIA **10.5281/zenodo.24890163**；旗舰 **10.5281/zenodo.24777434**。
