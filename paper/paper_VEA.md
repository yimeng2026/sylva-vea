# 变异效应预测器临床可用性的独立可证伪审计：基准判别力、真实基率与阳性预测值的系统性偏离

**Independent falsifiable audit of variant effect predictors: systematic divergence between benchmark discrimination, real-world prevalence, and positive predictive value**

作者 乔瀚（南京医科大学康达学院）；方法学与实现协助 QwenWork
日期 2026-12-07 ｜ 状态 **假说待证（Under Suspicion）**，每条结论附预设判废标准
稿件类型 方法学/循证评估（研究诚信评估 RIA 系列之变异效应审计 VEA）
数据与代码 全部为公开一手资源（见"资料与方法"与"数据可用性"）

---

## 摘要

**目的**　蛋白语言模型与结构模型（如 AlphaMissense、EVE、ESM 系列、ProSST 等）报告的"高判别力"（AUC≈0.9、准确率 90% 以上）常被解读为可用于变异临床解读。本研究以独立、可复算、预先设定判废标准的第三方审计框架，检验三类常见推断：①基准榜首代表最优；②高 AUC 意味着高阳性预测值（PPV）；③基准队列上的性能可迁移至未筛选诊断人群。

**方法**　建立变异效应审计（VEA）框架，执行四项硬性判据：强制基线对照、匹配随机零模型、显著性分层与预设判废阈值、基率感知 PPV/需复核数（NRR）。资料：ProteinGym v1.3 官方逐队列性能表（217 个深度突变扫描队列、约 270 万错义变异、97 个模型的五种指标）与**官方逐队列模型打分原始文件**（1.86 GB，217 文件/95 模型列）；NCBI ClinVar 胚系分类（7,746,769 条单基因分类单核苷酸变异）。统计：Monte-Carlo 置换检验（2000 次）验证解析零分布；对 BLOSUM62 简单基线由原始数据端到端重算并给出**实测 ROC** 工作点 PPV，其余预测器采用双正态 ROC 等错误率近似（已注明）；并对官方逐队列指标做独立重算对账以检验基准可复现性。全部计算不依赖 GPU，判据程序含内置自检。

**结果**　（0）**指标层可独立复现**：以官方打分与原始标签自行重算 Spearman，50 组对账 |Δ| 中位 2.6×10⁻⁴、最大 4.7×10⁻⁴（约为官方三位小数舍入的半个单位），100% 小于 10⁻³；（1）**榜首随评价指标改变而翻转**：Spearman/AUC/MCC 首位为 AIDO Protein-RAG（16B），而 NDCG 与 Top-recall 首位为 S3F-MSA；Spearman 与 NDCG 的 Kendall τ=0.663，97 个模型中 43 个名次变动≥10 位，而 Spearman 与 AUC（τ=0.969）、与 MCC（τ=0.961）几乎不翻转。（2）相对统计共进化基线（Site-Independent），头部模型平均 Spearman 超额 +0.120～+0.173，214–217/217 队列达稳健阈值，该优势成立。（3）**基率主导临床价值**：ClinVar 错义变异中，已明确分类者致病比例 π=0.332，且全部错义变异 **90.8% 仍为意义未明（VUS）**；而真实诊断场景先验约 1%–2%。在 AUC=0.93 时，PPV 由 π=0.332 下的 0.740 骤降至 π=0.02 的 0.105（NRR 9.5）与 π=0.01 的 0.055（NRR 18.2）。（4）发现基准自身的方法学缺陷：官方逐蛋白临床 AUC 中 24%–53% 的蛋白 AUC≥0.99，提示小样本队列的 AUC 退化，简单中位/均值聚合会系统性高估性能。（5）置换检验显示解析零 SD₀=1/√(n−1) 与实测一致（偏差≤0.9%），但 1.96·SD₀ 阈值偏保守，故上述"稳健队列数"为下界。；（6）**端到端自算 BLOSUM62 基线**（24 队列，不经模型推理）：Spearman 等权 0.1794、样本量加权 0.1903，rho>0 比例 100%、z≥1.96 比例 96%；同集合官方 Site-Independent 为 0.3615（矩阵基线低 0.182）。**实测 ROC 在假阳率≈5% 工作点给出 PPV 中位 0.177、NRR 中位 5.3**（队列内有害先验中位 0.440）。

**结论**　"基准性能高"与"可用于临床变异解读"之间存在由**评价指标选择**与**样本富集偏倚**共同造成的系统性鸿沟。在 1%–2% 的真实先验下，即便 AUC 0.93 的预测器，其阳性结论仍需 10–18 例中仅 1 例为真致病。建议：任何变异效应预测器的临床可用性声明，必须同时报告目标人群先验、PPV/NRR 与多指标下的排序稳定性；基准聚合应报告逐队列样本量并避免对退化 AUC 直接取中位数。

**关键词**　变异效应预测；蛋白语言模型；阳性预测值；基率；富集偏倚；可证伪；研究诚信评估

---

## 1 引言
高通量功能实验（MAVE/DMS）与计算预测器近年大量进入临床遗传学流程，ACMG/AMP 框架亦逐步纳入"计算证据"作为辅助等级。与此同时，预测器多以单一指标（Spearman 或 AUC）在基准上排名，并以"准确率>90%"对外表述。此类表述是否等价于临床可用性，取决于两个常被忽略的量：**评价指标的选择**与**目标人群的疾病先验**。

本研究不训练模型、不重跑打分，而是以预先设定的可证伪判据，对公开基准与官方分类数据做独立再分析。所有结论均附"必然失败条件"，可被后续一手证据推翻。

## 2 资料与方法
### 2.1 资料
- **ProteinGym v1.3**（官方仓库 benchmarks 与 reference_files）：217 个 DMS 替换队列（约 270 万错义变异）、97 个模型的逐队列 Spearman/AUC/NDCG/MCC/Top-recall；临床基准逐蛋白 AUC 表（2,525 蛋白、13–14 个预测器）。
- **NCBI ClinVar `variant_summary.txt.gz`**：取 Type=single nucleotide variant 且为单一胚系分类者，共 7,746,769 条；分子后果由 `Name` 列 HGVS 蛋白命名（p.Xaa###Xaa）正则判定（错义/无义/同义）。VEP REST 接口在本环境 POST 超时，故弃用并如实记录；以无义变异致病率（99.2%）作为判定管线方向性的内部对照。

### 2.2 判据（预先设定，不可事后调整）
1. **强制基线**：所有"优于"结论必须对照已发表统计/进化基线（Site-Independent、GEMME、EVE、ESM1v 等）。
2. **匹配随机零**：逐队列以置换标签构造零分布；Spearman 零分布标准差解析值 SD₀=1/√(n−1)，并以 Monte-Carlo（2000 次，numpy 向量化）验证。稳健判定阈值 z≥1.96。
3. **指标与聚合敏感性**：五种指标、两种聚合口径（逐队列均值 vs 按 UniProt 分层）分别排序，计算 Kendall τ 与名次变动。
4. **基率感知**：PPV=π·TPR/[π·TPR+(1−π)·FPR]，工作点取双正态 ROC 等错误率；π 取 ClinVar 实测、基因级中位与诊断先验 5%/2%/1%。NRR=1/PPV。
5. **判废标准**：若某宣称在预设条件下不成立即判为过度声称（OVERCLAIM），并写明翻案条件。

### 2.3 证据分级
本研究证据档为 **numerically_reproduced（指标层）**＋ **machine_checked（引用官方聚合）**：逐队列指标由本审计自官方打分与原始标签独立重算，并与公布值在舍入精度内一致；BLOSUM62 基线为端到端自算并给出实测 ROC。但**未重新运行各预测器模型推理**，故不声称复现模型输出本身；亦未达 externally_validated（需前瞻临床/功能验证）。

## 3 结果
### 3.1 榜首由指标决定
| 指标 | 首位模型 |
|---|---|
| Spearman / AUC / MCC | AIDO Protein-RAG (16B) |
| **NDCG / Top-recall** | **S3F-MSA** |

Spearman↔NDCG τ=0.663（43/97 模型位移≥10）；Spearman↔Top_recall τ=0.774（29 个）；Spearman↔AUC τ=0.969、↔MCC τ=0.961（0 位移）。聚合口径 DMS↔UniProt τ=0.973。

### 3.2 相对基线的优势成立
头部 12 个模型对 Site-Independent 的平均 Spearman 超额为 +0.120～+0.173；逐队列稳健（z≥1.96）数为 214–217/217。判据程序自检可正确区分真效应、零效应与单样本情形。

### 3.3 基率与临床价值
| 分层 | P/LP | B/LB | VUS | π(已定论) | VUS 占比 |
|---|---|---|---|---|---|
| 错义 | 145,652 | 293,698 | 4,344,508 | **0.332** | **0.908** |
| 无义 | 153,661 | 1,274 | 24,154 | 0.992 | 0.135 |

基因级 π（≥50 条已定论错义的 1,708 个基因）：中位 0.273，p10 0.000，p90 0.911。

PPV（AUC=0.93，等错误率工作点）：π=0.332→0.740；π=0.273→0.683；π=0.05→0.232；π=0.02→**0.105**；π=0.01→**0.055**。

### 3.4 基准自身的方法学缺陷
官方临床基准逐蛋白 AUC 中，AUC≥0.99 的蛋白比例为 24%（LRT）至 53%（PoET 200M），中位数 0.846–1.000。此类"近完美分离"多源于小样本队列的 AUC 退化；直接取中位/均值将系统性高估性能。本研究因此不采用该中位数作为任何结论的依据。

### 3.5 零模型严谨性
MC 置换零 SD 与解析 SD₀ 偏差 0.3%–0.9%（n=63/500/2339/12729）；但 MC 的 95% 临界值（如 n=2339 为 0.0336）低于 1.96·SD₀（0.0405），提示正态近似偏保守，3.2 的稳健计数应视为下界。

## 4 讨论
本研究把流行病学的**基率思维**引入变异效应预测器的评估：判别力（AUC）是人群无关量，而临床决策价值（PPV）随先验剧烈变化。ClinVar 等基准由"已有致病/良性证据"的变异构成，属**强富集样本**，其 π=0.332 远高于未筛选测序人群（约 1%–2%）；因此基准上的高性能不能直接迁移。这与既往对"单一指标不足"（DeePEn）与"经典方法几乎够用"（SiteRM、RSALOR）的报道方向一致，但本研究进一步给出**榜首翻转的定量幅度**与**PPV 随先验的坍塌曲线**。

对临床实践的含义：①计算证据在 ACMG/AMP 框架中应作为**支持性**而非**决定性**证据；②报告预测器性能时应同时给出目标人群先验假设下的 PPV/NRR；③基准聚合应报告逐队列样本量分布，避免对退化 AUC 取中位。

## 5 局限
①未重跑模型推理，性能数字沿用官方表（machine_checked）；②分子后果由 HGVS 命名正则判定，非全转录本注释，存在少量未分类条目；③除 BLOSUM62 基线已给出实测 ROC 外，其余预测器的 PPV 仍为双正态 ROC 等错误率近似，需对全部模型逐队列重算实测 ROC 复核；④未纳入等位基因频率、组织特异性与表型驱动的个体化先验；⑤DMS 队列以蛋白为主，非编码与剪接变异未覆盖。⑥指标独立重算目前覆盖 10 队列 × 5–6 模型（50 组），全量 217×95 对账为后续工作。上述各项均可能改变具体数值，但不改变"基率主导 PPV"的结构性结论。

## 6 结论
在公开一手数据与预设判废标准下：**"基准榜首=最优"与"高 AUC≈可临床判定"两类表述均不成立**；预测器相对统计基线的优势真实存在，但其临床价值受评价指标选择与样本富集偏倚双重限制。建议将"目标人群先验 + PPV/NRR + 多指标排序稳定性"作为变异效应预测器临床声明的最低报告要素。

## 数据与代码可用性
- ProteinGym：https://github.com/OpenProteinAI/ProteinGym （官方逐队列性能表与 reference）
- ClinVar：https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
- 审计代码与结果：github.com/yimeng2026/sylva-vea（`vea_audit.py`、`clinvar_ppv2.py`、case3 脚本、`vea_reproduce.py`、`vea_recompute.py` 与 JSON 结果）；registry 与逐案文档见 github.com/yimeng2026/evidence-schema（docs/23–25）
- 全部计算可在无 GPU 环境复现；判据程序含自检（真效应/零效应/单样本三例）

## 伦理与利益声明
本研究仅使用公开数据库的汇总与变异层面公开信息，不涉及受试者、个体可识别数据或新的临床样本，无需伦理审批。作者声明无相关商业利益冲突；本审计不构成任何临床诊断建议。第三方模型与数据库按各自许可署名引用（AlphaMissense 数据为 CC BY-NC-SA，仅用于非商业研究）。

## 参考文献
1. Notin P, et al. ProteinGym: large-scale benchmarks for protein fitness prediction and design. NeurIPS 2023.
2. Cheng J, et al. Accurate proteome-wide missense variant effect prediction with AlphaMissense. Science 2023;381:eadg7492.
3. Frazer J, et al. Disease variant prediction with deep generative models of evolutionary data (EVE). Nature 2021;599:91–95.
4. Meier J, et al. Language models enable zero-shot prediction of the effects of mutations (ESM1v). NeurIPS 2021.
5. Laine É, et al. GEMME: a simple and fast global epistatic model predicting mutational effects. Mol Biol Evol 2019.
6. Prillo S, et al. Ultrafast classical phylogenetic method beats large protein language models on variant effect prediction (SiteRM). NeurIPS 2024.
7. Tsishyn M, et al. Residue conservation and solvent accessibility are (almost) all you need… (RSALOR). bioRxiv 2025.
8. Schmirler R, et al. DeePEn: a depth sensitive benchmark for protein engineering. Sci Rep 2026;16:41015.
9. Esposito D, et al. MaveDB: an open-source platform to distribute and interpret data from multiplexed assays of variant effect. Genome Biol 2019;20:223.
10. Rubin AF, et al. MaveDB 2024: a curated community database with over seven million variant effects. Genome Biol 2025;26:13.
11. Landrum MJ, et al. ClinVar: improving access to variant interpretations. Nucleic Acids Res 2018（及后续年度版本）.
12. Richards S, et al. ACMG/AMP guidelines for interpretation of sequence variants. Genet Med 2015.
13. 本生态方法学底座：研究诚信评估（RIA）总纲，Zenodo concept DOI 10.5281/zenodo.24912321；MCIA 10.5281/zenodo.24890163。
