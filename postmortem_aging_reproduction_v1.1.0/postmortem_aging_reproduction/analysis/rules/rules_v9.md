# 衰老分析 分析规则 v9：三项补充分析

- 版本：v9，2026-10-29。本文件、`code/v9/` 与输入文件一起用 SHA256 冻结，记录在 `freeze_v9_sha256.txt`。冻结之后才：
  - 筛选文献并读取全文中关于死亡方式的句子；
  - 解析两个新基准的表达值；
  - 计算随机效应分类。
- 三项补充分析：
  - S：系统文献计量；
  - N：新增活体基准组织；
  - R：肌肉资源表改用随机效应。

## 0. 冻结前已知的信息

- v1–v8 全部结果。其中：
  - v5 的 B_gene_table 已含逐基因 DL 合并的每 10 岁效应量与标准误。只看过 OXPHOS 的汇总（−0.087 → −0.111），没有用它们做过分类；
  - v5 中脂肪与 TwinsUK 的一致性约 0.1，H3 无改善。
- 新基准只看过样本字段：
  - GSE71181：284 名肺腺癌手术患者的非受累肺组织；年龄 36–85 岁；男 202、女 82；几乎全为吸烟者；分发现 / 验证两批；Illumina HT-12；
  - GSE70353：METSIM 770 名芬兰男性的腹部皮下脂肪；年龄 45–68 岁；Affymetrix GPL13667。
  - 两者的 series matrix 与平台注释已下载，未解析表达值。
- 文献检索：只看过命中数。PubMed 检索式（见 S1）命中 140 条；PMC 全文中提到 Hardy 等词的约 30–140 条（不同宽窄的检索式）。

## S. 系统文献计量

- **S1 检索**（2026-10-29，PubMed，固定检索式）：
  `("GTEx"[tiab] OR "Genotype-Tissue Expression"[tiab]) AND (aging[ti] OR ageing[ti] OR "age-related"[ti] OR "age-associated"[ti] OR "chronological age"[tiab] OR "aging clock"[tiab] OR "transcriptomic age"[tiab] OR "age-associated genes"[tiab] OR "age-related genes"[tiab] OR "with age"[tiab] OR "across ages"[tiab] OR "age-dependent"[ti])`
- **S2 纳入标准**（按题目与摘要判断）：原创研究，以 GTEx 表达数据为主要数据之一，**估计基因表达（或剪接、转录本）与年龄的关系，或建立年龄预测 / 衰老时钟**。
  - 排除：综述；只用 GTEx 查某些基因在哪些组织表达；只做 eQTL / 遗传分析而年龄只作协变量；肿瘤研究；非人类主数据；GTEx 只作验证且主分析不涉及年龄与表达。
- **S3 全文核查**：对纳入且有 PMC 全文的文章，下载 PMC 全文 XML，自动抽取含以下词的句子：Hardy、DTHHRDY、death classification、death circumstance、manner of death、cause of death、ventilator、agonal、ischemic time、SMTSISCH、PEER、surrogate variable、SVA。
- **S4 分类**（逐篇人工判断，按句子内容）：
  - **处理了死亡方式**：Hardy / 死亡类别作为协变量，或按死亡类别分层、限定；
  - **提及但未处理**：只在描述中出现；
  - **未提及**。
  - 另记是否使用 PEER / SVA / 表达主成分（这些可能部分吸收死亡方式，但不等于处理）。
  - 无全文的单列，不计入比例的分母。
- **报告**：纳入数、可评估数、三类各占比例（附 Wilson 95% 区间）、逐篇表。

## N. 新增活体基准

- **基准 z**：
  - series matrix → log2 → 探针按平均表达最高者合并到基因 → 去掉平均表达最低的 1/4 → 基因在样本间 z 标准化 → 普通最小二乘：基因 ~ 年龄/10 + 协变量 → 年龄 t 转 z；
  - 肺的协变量为性别、批次（发现 / 验证）；METSIM 无协变量（全为男性）。
- **GTEx**：v10 Lung、Adipose – Subcutaneous，读取与 H1–H6 同 v5；M1 为 Spearman 相关；捐献者自助法 200 次，区间以点估计为中心；标签“改善 / 无差别 / 变差”同 v5。
- **判定**：
  - 主判定为肺的 H3 对 H1（新组织）；
  - METSIM 作为第二个脂肪基准，与 v5 的 TwinsUK 结果并列报告，不另设判定；
  - 与 v5 的 4 个组织合并描述：有基准的组织中“改善 / 无差别 / 变差”的个数。
- **Yamamoto 翻转检验**（同 v7 P），在肺和 METSIM 脂肪中报告。
- **事先已知的局限**：
  - 肺基准来自肺癌手术患者、几乎全为吸烟者；GTEx 肺受呼吸机直接影响（死亡方式效应可能特别强）；
  - METSIM 年龄跨度窄（45–68 岁），只有男性；
  - 合成数据显示，没有混杂时 H3 因功效损失可能出现小幅“变差”（约 −0.015），解读 v5 / v9 中“变差”时要考虑这一点。

## R. 肌肉资源表：随机效应重分类

- 使用 v5 B_gene_table 中 DL 随机效应合并的每 10 岁效应量与标准误（只含连续年龄队列；二分队列不在其中）。z = 估计 / 标准误，BH 校正，分类规则与 v5 相同（20 个纤维标志不参与）。
- 报告：
  - 新的分类计数；与 Stouffer 分类的交叉表；
  - B-2 重算（组成偏移与 Trappe 单纤维慢肌 − 快肌差的相关）；
  - PRKAG3 与 OXPHOS 的分类。
- **判定**：随机效应下的“组成伪影”中，≥ 50% 也是 Stouffer 伪影 → “伪影分类稳健”，否则“不稳健”。

## 合成数据测试（`v9_selftest.py`，冻结前）

- 有混杂的“肺”：H3 改善（Δ +0.69）；
- 无混杂的组织：H3 不改善（反而因功效损失小幅变差，Δ −0.015）；
- 随机效应重分类：伪影 93% 一致 → 稳健；
- 翻转检验在混杂情形中判支持。
- 输出 V9_SELFTEST_OK。

## 输出

- `results_v9/`：
  - `v9_new_benchmarks.tsv`、`v9_yamamoto_flip.tsv`、`v9_muscle_gene_table_RE.tsv`、`v9_RE_vs_stouffer_crosstab.tsv`、`v9_summary.txt`；
  - 文献计量：`v9_biblio_records.tsv`（全部检索记录与纳入判断）、`v9_biblio_sentences.tsv`（抽取的句子）、`v9_biblio_table.tsv`（逐篇分类）；
  - `_sha256.txt`。
