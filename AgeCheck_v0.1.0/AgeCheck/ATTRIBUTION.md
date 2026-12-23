# 内置活人基准的来源、许可与署名（2026-10-31 核实）

AgeCheck 内置的 17 份活人基准，都是**逐基因的汇总统计量**（每个基因一个“随年龄变化的 z 值”），不含任何个人层面的数据。使用本工具或其结果时，请引用下列原始研究。

## 核实结论

| 来源 | 内置基准 | 许可 / 使用条款 | 结论 |
|---|---|---|---|
| Peters et al. 2015, *Nature Communications* 6:8570 | peters_blood | 原文为 CC BY 4.0；补充数据未单独声明许可 | 可再分发，须注明出处 |
| Glass et al. 2013, *Genome Biology* 14:R75 | twinsuk_adipose、twinsuk_skin | 原文为 CC BY 2.0（允许不受限制地使用、分发和复制，须正确引用）；补充数据未单独声明许可 | 可再分发，须注明出处 |
| NCBI GEO（11 个系列，以及肌肉基准用到的 28 个系列） | 其余 GEO 来源基准 | NCBI 不限制 GEO 数据的使用与分发；提交者可能主张知识产权，NCBI 不评估这类主张 | 逐个查看了系列说明，均无附加限制，可再分发，须注明出处 |
| EMBL-EBI ArrayExpress E-MTAB-8995 | skin_EMTAB8995 | EMBL-EBI 不附加使用或再分发限制，期望注明出处；数据所有权归提交者；该研究未声明额外许可 | 可再分发，须注明出处 |

**核实方法**
- 读了 GEO 免责声明、EMBL-EBI 使用条款，以及 Peters、Glass 两篇论文在 PMC 上的许可声明。
- 逐个读取 39 个 GEO 系列（11 个基准来源，加肌肉基准的 28 个队列）的系列说明，搜索 restrict、licence、copyright、permission、agreement、dbGaP、controlled、consent 等字样。
  - 命中的都与许可无关，例如“randomized controlled trial”“tightly controlled”“informed consent”“controlled by DNA sequence variants”。
- 查询了 E-MTAB-8995 的 BioStudies 元数据，其中没有许可字段。

**仍需注意**
1. 两篇论文的补充数据没有单独写明许可，按原文的 CC BY 许可理解，并注明出处。这是合理的理解，但不是作者的明确声明。正式发布前如果想更稳妥，可以写信向作者确认。
2. GEO 声明提交者“可能”主张知识产权，我们检查的系列中都没有这类声明。
3. 本工具分发的是我们自己算出的汇总统计量，不是原始数据。

## 引用

- Peters MJ, et al. The transcriptional landscape of age in human peripheral blood. *Nat Commun* 2015;6:8570.
- Glass D, et al. Gene expression changes with age in skin, adipose tissue, blood and brain. *Genome Biol* 2013;14:R75.
- GEO 系列：GSE53195、GSE58137、GSE56045、GSE65907、GSE70353（METSIM）、GSE71181、GSE164641、GSE205725、GSE193677、GSE161023、GSE95674；肌肉合并基准的 28 个系列见课题附录 2。
- ArrayExpress：E-MTAB-8995。

## 核实时查阅的页面

- GEO 免责声明：https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html
- EMBL-EBI 使用条款：https://www.ebi.ac.uk/about/terms-of-use/
- Peters 2015（PMC4639797）：https://pmc.ncbi.nlm.nih.gov/articles/PMC4639797/
- Glass 2013（PMC4054017）：https://pmc.ncbi.nlm.nih.gov/articles/PMC4054017/
