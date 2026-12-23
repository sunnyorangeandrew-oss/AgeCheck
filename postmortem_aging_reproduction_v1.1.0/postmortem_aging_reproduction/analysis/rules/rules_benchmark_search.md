# 27 活人基准扩充：检索与纳入规则（2026-10-30，运行前冻结）

> 目的：为纠偏工具（见 26 号设计文档）系统收集“活人组织衰老表达数据”，作为各 GTEx 组织的活人基准。
> 本轮只看系列与样本的描述信息（标题、摘要、样本字段），**不下载、不读取任何表达数值**。
> 冻结方式：本文件与 `code/bx/` 下脚本运行前计算 SHA256，记入 `freeze_bx_sha256.txt`。

---

## 一、检索范围

- 数据库：GEO（主，NCBI E-utilities）；ArrayExpress（补充，EBI BioStudies 接口，GEO 跑完后再做）。
- 限定：人类；系列（GSE）；类型为“芯片表达谱”或“高通量测序表达谱”。
- 组织：对齐 GTEx 组织，分 30 组（见 `bx_search.py` 中 TISSUES）。骨骼肌已有 28 个活检队列，本轮不检索。另加“皮肤成纤维细胞”一组，因为 GTEx 有培养成纤维细胞样本。

### 两种检索式（每组织各跑一次）

| 代号 | 检索式 | 为什么 |
|---|---|---|
| A 衰老检索 | 组织词 AND 衰老词，且样本数 ≥ 40 | 找专门研究衰老的数据 |
| B 大样本检索 | 组织词，且样本数 ≥ 100，不限主题 | 很多大队列不是为衰老而做，但样本字段里有年龄，同样可以当基准 |

衰老词：aging、ageing、age-related、chronological age、elderly、older adults、longevity、age effect。

## 二、筛选流程

### 第 1 轮：按标题与摘要自动初筛（宁宽勿严）

排除（标题或摘要命中即排除，“皮肤成纤维细胞”组不适用“培养”一项）：
- 非活体原代组织：cell line、cultured / culture、in vitro、iPSC / induced pluripotent、organoid、xenograft；
- 非人或单细胞：mouse、mice、rat、single-cell / single cell、scRNA；
- 死后取样：postmortem / post-mortem、autopsy、cadaver、deceased donor、brain bank；
- 只有肿瘤：命中 cancer、carcinoma、tumor / tumour、adenoma、neoplasm、leukemia、lymphoma、melanoma，且**没有**命中 normal、adjacent、healthy、control、non-tumor、non-malignant、benign。

初筛规则机械执行，结果全部留档，可复核。

### 第 2 轮：读样本字段（不含表达值）

对第 1 轮保留的系列，读取每个样本的描述字段，程序自动提取：
- 年龄字段：字段名含 age（排除 stage、passage、gestational 等），数值或区间（区间取中点）；只有 young / old 等分组的记为“分组年龄”；
- 有效年龄样本数、最小与最大年龄、标准差；
- 个体编号字段（subject、patient、donor、individual），用于判断一人多样本；
- 疾病、状态、组织类型等字段的取值，供人工判断人群。

### 第 3 轮：分级（数字条件程序判，人群性质人工判）

| 等级 | 条件 |
|---|---|
| A 健康大样本 | 健康人或对照组中，有数值年龄的个体 ≥ 100；年龄跨度 ≥ 30 岁且标准差 ≥ 8 岁；活体原代组织 |
| B 病人大样本 | 年龄条件同 A，人数 ≥ 100，但只有病人样本或肿瘤旁正常组织 |
| C 补充 | 有数值年龄的个体 40–99，年龄条件同上 |
| D 分组年龄 | 只有年轻组 / 老年组，没有具体年龄 |
| X 排除 | 无年龄、人数不足、年龄跨度不足，或第 2 轮发现不符合活体原代组织 |

人工判断的部分（健康与否、是否一人多样本、是否与已用基准重叠）逐条写明理由。

## 三、产出

- `external_data\benchmark_search\`：原始检索结果、样本字段原文、初筛与分级表；
- 项目内摘要：`28_基准扩充检索结果_*.md`，按 GTEx 组织列出 A、B、C 级候选（人数、年龄范围、平台、人群、局限）。

## 四、本轮不做的事

- 不下载表达矩阵，不算任何 z 值；
- 不对候选做任何“结果好不好”的判断；下载哪些，等候选清单出来后再确认。

## 五、已知局限（事先写明）

- 检索式依赖作者写的标题、摘要和字段，没写组织名或年龄的数据会漏；
- 样本数是样本而非个体，一人多样本的情况在第 2 轮才能识别；
- 健康与否靠字段和摘要判断，可能有误。
