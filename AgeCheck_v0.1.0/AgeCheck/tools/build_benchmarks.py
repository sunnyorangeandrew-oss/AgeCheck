"""（内部）把课题中的活人基准逐基因 z 表打包进 agecheck/benchmarks/，并写 manifest.tsv。
来源：Peters 2015、TwinsUK（Glass 2013）、METSIM、肌肉 28 队列（v5）、肺 GSE71181（与 v9 同法重算）、results_bx 的 10 份新基准。
许可已于 2026-10-31 核实（见 ../ATTRIBUTION.md 与 31 号之后的许可核实记录）。只打包逐基因汇总统计量（z），不含任何个体数据。用法：python -I build_benchmarks.py"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); TOOL = os.path.dirname(HERE); PROJ = os.path.dirname(TOOL)
sys.path.insert(0, os.path.join(PROJ, '..', 'common')); sys.path.insert(0, os.path.join(PROJ, 'code', 'bx')); sys.path.insert(0, TOOL)
import geo
from agecheck.stats import zcols, ols_t, t_to_z
from bx_judge import glass, peters, metsim
OUT = os.path.join(TOOL, 'agecheck', 'benchmarks'); os.makedirs(OUT, exist_ok=True)
BX = os.path.join(PROJ, 'results_bx'); BEN = os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'benchmarks')

def lung():
    G2 = os.path.join(BEN, 'geo2'); meta, expr = geo.parse_series_matrix(os.path.join(G2, 'GSE71181', 'GSE71181_series_matrix.txt.gz'))
    X = geo.collapse(geo.to_log2(expr), geo.platform_map('GPL10558', G2)); meta = meta.loc[X.columns]
    age = pd.to_numeric(meta['age at diagnosis (years)'], errors='coerce'); ok = age.notna()
    cols = [np.ones(ok.sum()), age[ok].values / 10] + [pd.get_dummies(meta.loc[ok, c].astype(str), drop_first=True).astype(float).values for c in ['gender', 'batch']]
    Xe = X.loc[:, ok.values]; Xe = Xe[Xe.notna().all(1)]; Xe = Xe[Xe.mean(1) >= Xe.mean(1).quantile(0.25)]
    Y = zcols(Xe.T.values); good = np.isfinite(Y).all(0); b, se, t, df = ols_t(Y[:, good], np.column_stack(cols))
    return pd.Series(t_to_z(t, df), index=Xe.index[good])
nb = lambda n: pd.read_csv(os.path.join(BX, f'bench_{n}.tsv'), sep='\t').set_index('gene').z
B = [  # id, z, GTEx 组织, 中文名, 人群, 人数, 出处, 可靠程度, 说明
    ('peters_blood', peters(), 'Whole Blood', '全血（Peters 2015 荟萃）', '欧洲人群多队列', 14983, 'Peters et al. 2015 Nat Commun', '高', '与 GSE53195 一致（ρ 0.55）；原研究已校正细胞计数'),
    ('blood_GSE53195', nb('blood_GSE53195'), 'Whole Blood', '全血（布里斯班健康家系）', '澳大利亚健康家系', 858, 'GEO GSE53195', '高', '只有 3,388 个基因（作者将检测不到的值记为缺失）'),
    ('blood_GSE58137', nb('blood_GSE58137'), 'Whole Blood', '全血（非裔美国人）', '非裔美国人', 359, 'GEO GSE58137', '中', '两平台合并'),
    ('mono_GSE56045', nb('mono_GSE56045'), 'Whole Blood', '单核细胞（MESA）', '美国社区人群', 1202, 'GEO GSE56045', '中', '单一细胞类型，不是全血'),
    ('pbmc_GSE65907', nb('pbmc_GSE65907'), 'Whole Blood', '外周血单个核细胞', '人群队列', 2112, 'GEO GSE65907', '低', '与其他血液基准不一致（与 Peters ρ −0.01），不参与推荐判定'),
    ('muscle_meta28', pd.read_csv(os.path.join(PROJ, 'results_v5', 'muscle_benchmark_z.tsv'), sep='\t').set_index('gene').z,
     'Muscle - Skeletal', '骨骼肌（28 个活检队列合并）', '活人肌肉活检', 1448, '本课题 v5', '高', '斯托弗合并，未校正纤维组成'),
    ('twinsuk_adipose', glass('gb-2013-14-7-r75-S3.TXT'), 'Adipose - Subcutaneous', '皮下脂肪（TwinsUK）', '英国女性双胞胎', 856, 'Glass et al. 2013 Genome Biol', '低', '脂肪各基准彼此不一致（与 METSIM ρ 0.00）'),
    ('metsim_adipose', metsim(), 'Adipose - Subcutaneous', '皮下脂肪（METSIM）', '芬兰男性', 770, 'GEO GSE70353', '低', '脂肪各基准彼此不一致'),
    ('adipose_GSE95674', nb('adipose_GSE95674'), 'Adipose - Subcutaneous', '皮下脂肪（非裔美国人）', '非糖尿病非裔美国人', 256, 'GEO GSE95674', '低', '脂肪各基准彼此不一致'),
    ('twinsuk_skin', glass('gb-2013-14-7-r75-S2.TXT'), 'Skin - Not Sun Exposed (Suprapubic);Skin - Sun Exposed (Lower leg)', '皮肤（TwinsUK，腹部）', '英国女性双胞胎', 856, 'Glass et al. 2013 Genome Biol', '低', '与表皮基准不一致（ρ −0.04）'),
    ('skin_EMTAB8995', nb('skin_EMTAB8995'), 'Skin - Not Sun Exposed (Suprapubic);Skin - Sun Exposed (Lower leg)', '表皮（健康人）', '健康成人', 121, 'ArrayExpress E-MTAB-8995', '低', '只有表皮；与 TwinsUK 不一致'),
    ('lung_GSE71181', lung(), 'Lung', '肺（肺腺癌手术的非受累肺）', '吸烟的手术患者', 284, 'GEO GSE71181', '中', '人群为手术病人，几乎全吸烟'),
    ('breast_GSE164641', nb('breast_GSE164641'), 'Breast - Mammary Tissue', '乳腺（健康女性）', '美国健康女性', 187, 'GEO GSE164641', '高', '与 GSE205725 一致（ρ 0.64）'),
    ('breast_GSE205725', nb('breast_GSE205725'), 'Breast - Mammary Tissue', '乳腺（正常组织）', '美国健康女性', 190, 'GEO GSE205725', '高', '与 GSE164641 一致'),
    ('colon_GSE193677', nb('colon_GSE193677'), 'Colon - Transverse;Colon - Sigmoid', '结肠（肠镜对照活检）', '肠镜检查的非炎症性肠病对照', 236, 'GEO GSE193677', '中', '与 GSE161023 一致性低'),
    ('colon_GSE161023', nb('colon_GSE161023_nocrc'), 'Colon - Transverse;Colon - Sigmoid', '结肠（正常黏膜，无结直肠癌）', '因症肠镜就诊者', 137, 'GEO GSE161023', '中', '与 GSE193677 一致性低'),
    ('ileum_GSE193677', nb('ileum_GSE193677'), 'Small Intestine - Terminal Ileum', '回肠（肠镜对照活检）', '肠镜检查的非炎症性肠病对照', 121, 'GEO GSE193677', '中', '单一基准')]
GEO = 'GEO：NCBI 不限制使用与分发；该系列说明中无附加限制（2026-10-31 核实）；派生统计量，注明出处'
LIC = {'peters_blood': 'CC BY 4.0（Peters 2015 原文许可；补充数据未单独声明，按同一许可注明出处）；派生统计量',
       'twinsuk_adipose': 'CC BY 2.0（Glass 2013 原文许可；补充数据未单独声明，按同一许可注明出处）；派生统计量',
       'twinsuk_skin': 'CC BY 2.0（Glass 2013 原文许可；补充数据未单独声明，按同一许可注明出处）；派生统计量',
       'skin_EMTAB8995': 'EMBL-EBI：不附加使用与再分发限制，要求注明出处；该研究未声明额外许可（2026-10-31 核实）；派生统计量',
       'muscle_meta28': '本课题由 28 个 GEO 系列合并计算；各系列说明中均无附加限制（2026-10-31 核实）；派生统计量'}
rows = []
for bid, z, tis, lab, pop, n, src, rel, note in B:
    z = z[~z.index.duplicated()].dropna(); f = f'{bid}.tsv.gz'
    z.rename('z').rename_axis('gene').to_csv(os.path.join(OUT, f), sep='\t', compression='gzip', float_format='%.5g')
    rows.append(dict(id=bid, gtex_tissue=tis, label=lab, population=pop, n=n, n_genes=len(z), file=f, source=src, reliability=rel, note=note, license=LIC.get(bid, GEO)))
    print(bid, len(z), rel)
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'manifest.tsv'), sep='\t', index=False); print('BUILD_DONE')
