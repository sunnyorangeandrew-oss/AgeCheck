# AgeCheck（衰老信号体检）0.1.0

检查人体组织衰老转录组分析中由**死亡方式**等造成的偏差。工具不会偷偷“纠正”数据，而是：

- 并排给出校正前、校正后两版结果；
- 用活人数据当裁判，判断哪一版更可信；
- 给出推荐做法和一份白话体检报告。

方法来自课题“死亡方式如何扭曲人体组织的衰老信号”。

## 能做什么（核心版）

| 功能 | 说明 |
|---|---|
| 体检 | 死亡分级与年龄的相关、各年龄段呼吸机死亡比例、各死亡方式人数是否够用 |
| 六种处理 | H1 不处理、H2 加死亡方式、H3 完整技术校正、H4 只用呼吸机组、H5 只用快速死亡组、H6 主成分（模拟隐变量校正） |
| 活人裁判 | 与内置活人基准逐基因对照，算一致性，按捐献者重抽求“校正带来的提高”及 95% 区间 |
| 推荐 | 只用可靠程度为高或中的基准判定：校正有益就推荐 H3，有害就推荐 H1 并提示校正过头，否则两版都报告 |
| 复查已发表名单 | 找出“不校正时与名单一致、校正后反过来”的基因，看活人站在哪一边 |
| 报告 | `report.html`（按“问题 + 结论”写）、`genes_age_t.tsv`（逐基因各处理的年龄 t、FDR、是否被校正翻转）、`concordance.tsv` |

**内置活人基准**：17 份，覆盖 10 个 GTEx 组织：
- 全血、骨骼肌、皮下脂肪、两种皮肤、肺；
- 乳腺、横结肠、乙状结肠、回肠。

运行 `benchmarks` 子命令可查看完整清单。每份都标了“可靠程度”，依据是同组织基准之间是否一致。

**许可**：内置基准的再分发许可已于 2026-10-31 核实。来源包括 CC BY 论文、GEO 和 EMBL-EBI，三者都允许注明出处后再分发。内置的只是逐基因汇总统计量，没有个人数据。详见 `ATTRIBUTION.md`。使用本工具时，请引用其中列出的原始研究。

## 用法

需要 Python 3.9+，以及 numpy、pandas、scipy。

```
# 从 GTEx 官方下载 v10 文件（核对 MD5，可断点续传；--list 列出组织和大小，--all 下载全部 54 个组织约 1.1 GB）
python -I agecheck_cli.py fetch-gtex --out D:\GTEx_v10 --tissue "Whole Blood" "Muscle - Skeletal"

# 列出本地可用的 GTEx 组织
python -I agecheck_cli.py tissues --counts-dir D:\GTEx_v10\counts --meta-dir D:\GTEx_v10\meta

# 体检一个 GTEx 组织
python -I agecheck_cli.py audit --tissue "Breast - Mammary Tissue" --counts-dir ... --meta-dir ... --out 输出目录

# 同时复查一份已发表衰老基因名单（TSV：第一列基因，第二列 +1/−1 或带符号效应）
python -I agecheck_cli.py audit --tissue "Whole Blood" ... --published 名单.tsv --out 输出目录

# 用自己的数据（计数表：基因×样本；样本表：sample, age, sex, death_class, ischemic_time, rin）
python -I agecheck_cli.py run --counts 计数.tsv --samples 样本表.tsv --tissue-label 名称 --gtex-tissue "Whole Blood" --out 输出目录

# 加入自己的活人基准（TSV：gene, z）
python -I agecheck_cli.py audit ... --benchmark 我的基准.tsv
```

- GTEx 文件说明：计数目录放 `gene_reads_v10_*.gct.gz`，表型目录放 `*SampleAttributesDS*.txt` 和 `*SubjectPhenotypesDS*.txt`，都是 GTEx 公开下载的文件。
- 按需下载：原始文件没有打包。`fetch-gtex` 或图形界面（见下）从 GTEx 官方公开存储 `storage.googleapis.com/adult-gtex` 下载，不用登录。文件固定为 v10，每个文件的大小和 MD5 记在 `agecheck/gtex_v10_files.py`（`tools/build_gtex_catalog.py` 生成，已与课题分析用的 56 个本地文件逐一核对），下载后逐个核对。只下载、不上传；走系统代理设置；环境变量 `AGECHECK_GTEX_URL` 可指向目录结构相同的镜像。
- 运行时间：每个组织重抽 200 次约 2 分钟。
- 批量复查的 `papers.tsv` 可加一列 `list_source`，说明名单来源：
  - `published`：作者发表的名单，默认值；
  - `candidate`：作者候选或部分名单；
  - `reconstructed`：按原文方法独立重建的名单。

  结果中的 `n_list` 是名单基因数，所有来源都填；`n_published` 只在来源为 `published` 时填。这样独立重建的名单不会被当成作者发表的名单。查看器的文献复查页会标出非作者名单。

## 统计口径更正（2026-11-13）

旧版计算 H1、H3 的 p 值和 FDR 时，统一用自由度 n − 3。实际上：

- GTEx 的 H1（截距、年龄、性别）是 n − 3，原本就对；
- H3 还含死亡分级的虚拟变量、缺血时间和 RIN，应为 n − 9；
- 用户数据加了批次等协变量时，H1 也不止 3 列。

现在每个模型都用自己的残差自由度（样本数 − 设计矩阵秩）。

- **受影响的**：H3 的 FDR、显著基因数和“翻转”计数。H3 在旧版里略偏宽松，修正后会略少。
- **不受影响的**：年龄 t 值、活人一致性（M1、ΔM1 及区间）、已发表名单复查的翻转数（它不设显著性门槛）。

查看器结果库已用 `tools/refresh_viewer_q.py` 更新，修正前后的对照表在 `viewer/data/df_fix_changes.tsv`。



## 测试

```
python -I tests/test_agecheck.py
python -I tests/test_extend.py
python -I tests/test_fetch.py
```

- **合成数据**：
  - 有混杂时推荐 H3；
  - 无混杂时，校正带来的变化小于 0.05；
  - 翻转检验能找出被混杂翻转的基因；
  - 体检能识别出混杂。
- **金标准复现**（需要本地 GTEx v10）：全血 × Peters 基准的结果必须等于课题已冻结的数字，即不校正 −0.115、校正后 +0.325、提高 +0.440（+0.261, +0.624）。

## 快速上手与体验数据

- 图文指南：`docs/quickstart/AgeCheck_Quick_Start_zh.html`（免安装版里在“快速上手指南”文件夹）。
- 体验数据：免安装版自带“体验数据”文件夹；源码版运行 `python -I tools/make_demo_data.py --out 体验数据` 生成。全部为模拟数据，格式与常见来源一致（计数矩阵、GEO 式 log2 表达表、论文补充表式名单、GTEx v10 官方格式的迷你目录）。

## 图形查看器

在浏览器里查看全部结果，不用读表格。界面支持 10 种语言（简体中文、繁体中文、英语、日语、韩语、西班牙语、法语、德语、葡萄牙语、俄语），离线可用，不依赖外部网站；只有在用户点了下载时才连 GTEx 官方存储（见下）。

**最简单的用法**：

| 系统 | 怎么启动 |
|---|---|
| Windows | 用免安装版里的 `AgeCheck.exe`（不用装 Python），会打开独立的程序窗口，关闭窗口即退出；或在源码版中双击 `start_viewer.bat`（装了 `pywebview` 时同样是独立窗口，否则用浏览器打开） |
| Linux / macOS | 先装 Python 3 及 numpy、pandas、scipy（`python3 -m pip install numpy pandas scipy`），再在终端运行 `./start_viewer.sh` |

Linux 和 macOS 上，如需原始表达散点，可先设置环境变量 `GTEX_COUNTS` 与 `GTEX_META` 指向本地 GTEx 目录；也可以在界面“分析”页底部填写。

**GTEx 原始文件按需下载**（界面里有三个入口，都是先列出文件和大小、用户点了才下）：
- 基因页点“加载散点”，本机没有这个组织时出现“下载并画图”；
- “分析”页底部“GTEx 数据 → 从 GTEx 官方下载”，勾选组织后下载；
- 批量复查选了本机没有的组织，“开始分析”后任务先下载再计算，进度写进任务日志。

保存位置：已设的 GTEx 目录里是官方 v10 表型文件时补进那里；否则（没设，或设的是体验数据里的模拟版）放在工作区的 `gtex_v10/counts` 与 `gtex_v10/meta`，并自动设为 GTEx 目录。可随时取消，未下完的部分留作 `.part` 续传。连不上时界面列出每个文件的地址和该放的文件夹，供手动下载。测试：`python -I tests/test_fetch.py`（本机起一个冒充 GTEx 存储的服务器，不连外网）。

**打包源码版**：`python -I tools/make_source_zip.py`。压缩包内路径统一用正斜杠，三个系统都能正常解压，`start_viewer.sh` 保留可执行权限。

**在界面里分析新数据**：点“分析”页，有三种模式：

- **死后组织数据**：选表达表和样本表；工具自动识别列名，用勾选指定死亡方式、技术变量、协变量和 H4/H5 类别；
- **活人数据**；
- **复查已发表名单**：逐行填文章名、组织、名单文件。

然后点“开始分析”：

- 文件只复制到本机工作区，用的代码与命令行完全相同；
- 任务排队运行，可看日志；
- 完成后点“查看报告”；批量复查结果自动出现在“文献复查”页。

工作区位置：

- 源码版：`workspace/`；
- 免安装版：exe 旁的 `AgeCheck_workspace/`；程序所在位置不能写入时，改用 `%LOCALAPPDATA%\AgeCheck\workspace`；
- 可在“分析”页底部“结果保存位置”另选文件夹（记在 `%APPDATA%\AgeCheck\workspace_location.txt`，重新打开后生效）；
- 环境变量 `AGECHECK_HOME` 优先于以上设置。

GTEx 目录在“分析”页底部填写一次即可，之后会记住。表格可以是 TSV 或 CSV。

**打包免安装版**：`python -I tools/build_exe.py`（需要 PyInstaller）。生成 `build_exe/dist/AgeCheck/` 和 `AgeCheck_Windows.zip`。

命令行启动：

```
# 只看预计算结果（不需要 GTEx 数据）
python -I agecheck_cli.py view

# 同时能看“原始表达 × 年龄”散点（需要本地 GTEx 目录）
python -I agecheck_cli.py view --counts-dir GTEX_COUNTS --meta-dir GTEX_META
```

浏览器会自动打开 `http://127.0.0.1:8765/`。服务只监听本机，按 Ctrl+C 退出。

页面：

- **总览**：每个组织一块，颜色就是结论（校正有益 / 校正过头 / 两版都报告 / 无活人对照）；可以排序、筛选；下方散点图显示纠缠程度与两版差别。
- **组织**：
  - 结论与警告；
  - 各年龄段的死亡方式；
  - 哪种算法最像活人（森林图）；
  - 校正前后逐基因散点（被翻转的基因标红，点击进入基因页）；
  - 可搜索、排序、导出的基因表。
- **基因**：
  - 该基因在所有组织的年龄效应（校正前后）与活人方向；
  - 原始表达散点，按死亡方式着色。年龄是 GTEx 公开的十岁段中点加随机抖动，因为确切年龄不公开。
- **文献复查**：已发表名单的翻转比例与活人裁判；可导入复核者用 `batch` 算出的 `batch_summary.tsv`。
- **活人基准**：清单、可靠程度、许可，以及同组织基准之间的一致性热图。
- **对比**：任选两个组织比较衰老基因。
- **说明与导出**：命令示例、引用与许可、下载汇总表。

每张图都能导出 PNG（SVG 图同时导出 SVG），表格能导出 TSV。

### 结果库

结果库在 `viewer/data/`，由下面的命令预计算。全部 54 个组织重抽 200 次约 1 小时，可以断点续跑：

```
python -I tools/build_viewer_db.py --counts-dir GTEX_COUNTS --meta-dir GTEX_META
```

- 只重建汇总：`--index-only`。
- 复核者的批量复查结果放进 `viewer/papers/<名字>/batch_summary.tsv`（连同 `flipped__*.tsv`），再运行 `--index-only`，文献复查页就会显示。

## 示例

- `examples/breast/`：乳腺。两份活人基准都显示校正后更接近活人，推荐 H3。
- `examples/liver/`：肝。没有活人基准，两版都报告。

## 尚未实现（下一阶段）

- 血液细胞组成模块（课题 v8）；
- 肌肉纤维组成与多队列合并模块（课题 v1、v2、v5、v9）；
- 打包发布（PyPI、Zenodo）；
- R 封装。
