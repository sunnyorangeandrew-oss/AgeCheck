#!/usr/bin/env python3
"""v10 事后补充 4（2026-11-17）：把论文里其余用 50% 当“随机基线”的活人支持比例，换成按 |t1| 匹配的基线重算。
  一、两项已发表研究的各组织（图 5b：Yamamoto 肌肉、皮肤、脂肪 TwinsUK / METSIM、肺；Yang 各组织），先核对能否重现图中数字；
  二、文献复核第一层的明显反转（208/231），沿用 literature_recheck/scripts/strong.py 的口径。
基线：在“不校正时与作者同向、且有活人数据”的基因（或记录）里，按 |t1| 十等分，计算活人方向与作者相反的比例，
再按实际翻转基因的 |t1| 分布加权 —— 即随机挑出同样“好翻”的基因时，活人会“支持新方向”的比例。
用法：python -I v10_posthoc_baseline3.py"""
import os, sys, glob
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(_v, '4')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import v10_placebo as V
from agecheck import data, benchmarks
from agecheck.stats import ols_t


def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def matched(pool_t1, pool_opp, pick_t1, q=10):
    """pool 内按 |t1| 分 q 组求“活人与作者相反”的比例，再按 pick 的 |t1| 取各组比例的平均"""
    a = np.abs(np.asarray(pool_t1, float)); edges = np.unique(np.quantile(a, np.linspace(0, 1, q + 1))); edges[0], edges[-1] = -np.inf, np.inf
    b = np.digitize(a, edges[1:-1]); rate = pd.Series(np.asarray(pool_opp, float)).groupby(b).mean()
    pb = np.digitize(np.abs(np.asarray(pick_t1, float)), edges[1:-1])
    return float(rate.reindex(pb).fillna(np.mean(pool_opp)).mean())


# ---------------- 一、两项研究的各组织 ----------------
g = dict(pd=pd, np=np, os=os, PUB=os.path.join(V.DATA, 'published_lists'), BEN=os.path.join(V.DATA, 'benchmarks'), DATA=V.DATA)
v6 = V.frozen_funcs(os.path.join(V.PROJ, 'code', 'v6', 'v6_published.py'), {'yang_s1', 'peters'}, g)
v7 = V.frozen_funcs(os.path.join(V.PROJ, 'code', 'v7', 'v7_published_studies.py'), {'yamamoto'}, g)
YAM = v7['yamamoto'](); YANG = v6['yang_s1'](); PETERS = v6['peters']()
gslug = lambda s: s.replace(' - ', '_').replace(' (', '_').replace(')', '').replace(' ', '_')
MF = benchmarks.manifest(); BZ = {r.id: benchmarks.load(r._asdict()) for r in MF.itertuples()}; BZ['peters_blood'] = PETERS
JOBS = [('Whole Blood', [('Yamamoto', None), ('Yang', 'Blood')], ['peters_blood']),
        ('Muscle - Skeletal', [('Yamamoto', None), ('Yang', 'Muscle')], ['muscle_meta28']),
        ('Adipose - Subcutaneous', [('Yamamoto', None), ('Yang', 'Adipose')], ['twinsuk_adipose', 'metsim_adipose']),
        ('Skin - Not Sun Exposed (Suprapubic)', [('Yamamoto', None)], ['twinsuk_skin']),
        ('Lung', [('Yamamoto', None)], ['lung_GSE71181'])]
rows = []
for tis, studies, benches in JOBS:
    Y, genes, m = data.load_gtex(tis, V.CNT, V.META); m = m.reset_index(drop=True); genes = np.array(genes)
    t1 = V.tser(ols_t(Y, V.design(m))[2], genes); t3 = V.tser(ols_t(Y, V.design(m, m.hardy.values, True))[2], genes)
    for st, key in studies:
        if st == 'Yamamoto':
            if gslug(tis) not in YAM: continue
            pub = np.sign(YAM[gslug(tis)])
        else:
            y = YANG[key]; pub = np.sign(y[y.fdr < 0.05].coef)
        G = pub.index.intersection(t1.index); sp = pub[G]
        pool = G[(np.sign(t1[G]) == sp).values]; R = pool[(np.sign(t3[pool]) != sp[pool]).values]
        for b in benches:
            bz = BZ[b]; P = pool.intersection(bz.index); Rb = R.intersection(bz.index)
            if len(Rb) == 0: continue
            k = int((np.sign(bz[Rb]) == np.sign(t3[Rb])).sum()); lo, hi = wilson(k, len(Rb))
            opp = (np.sign(bz[P]) != sp[P]).values
            rows.append(dict(study=st, tissue=tis, benchmark=b, n_compared=len(G), n_flipped=len(R), frac_flipped=len(R) / len(G), n_flipped_bench=len(Rb),
                             support=k / len(Rb), lo95=lo, hi95=hi, base_all=float(opp.mean()), base_matched=matched(t1[P], opp, t1[Rb])))
    print(f'[一] {tis} 完成', flush=True)
A = pd.DataFrame(rows); A['excess'] = A.support - A.base_matched; A['lo_above_base'] = A.lo95 > A.base_matched; A['hi_below_base'] = A.hi95 < A.base_matched
OUT = os.path.join(V.RES, 'posthoc'); os.makedirs(OUT, exist_ok=True); A.to_csv(os.path.join(OUT, 'flip_support_baseline_tissues.tsv'), sep='\t', index=False)
pd.set_option('display.width', 250); print(A.round(3).to_string(index=False))

# ---------------- 二、文献复核第一层的明显反转（strong.py 口径） ----------------
root = V.ROOT
Gr = pd.read_csv(glob.glob(root + '/batch09_*/files/*/11_旧545组_H1H2全部方向变化.tsv.gz')[0], sep='\t', compression='gzip', low_memory=False)
H = pd.read_csv(glob.glob(root + '/batch10_*/files/*/03_作者来源已核且高覆盖_初筛组_最终.tsv')[0], sep='\t', low_memory=False)
ADJ = {'36777183', '37884865', '31560156', '34732773', '42056282', '41460210', '37211563', '33397975'}
H['p'] = H.pmid.astype(str).str.split('.').str[0]; keep = set(H[~H.p.isin(ADJ)].group_id)
Gr = Gr[Gr.group_id.isin(keep)].copy(); Gr['author_direction'] = np.sign(Gr.author_direction)
pool = Gr[np.sign(Gr.H1_t) == Gr.author_direction]
s3 = pool[(np.sign(pool.H2_t) == -pool.author_direction) & (pool.H2_t.abs() >= 3)]
print(f'\n[二] 明显反转记录 {len(s3)}（基因 {s3.gene.nunique()}）')
rel = MF[MF.reliability.isin(['高', '中'])]; out = []
for r in rel.itertuples():
    z = BZ[r.id]
    for t in str(r.gtex_tissue).split(';'):
        x = s3[(s3.tissue == t) & s3.gene.isin(z.index)]
        if len(x) == 0: continue
        P = pool[(pool.tissue == t) & pool.gene.isin(z.index)]; opp = (np.sign(z[P.gene].values) != P.author_direction.values)
        new = int((np.sign(z[x.gene].values) == np.sign(x.H2_t.values)).sum())
        out.append(dict(tissue=t, benchmark=r.id, n=len(x), n_unique_gene=x.gene.nunique(), support=new, base_all=float(opp.mean()),
                        expected_matched=matched(P.H1_t.values, opp, x.H1_t.values) * len(x)))
S = pd.DataFrame(out); S.to_csv(os.path.join(OUT, 'strong_reversal_baseline.tsv'), sep='\t', index=False); print(S.round(3).to_string(index=False))
n, k, e = S.n.sum(), S.support.sum(), S.expected_matched.sum(); lo, hi = wilson(k, n)
print(f'合计：支持 {k}/{n} = {k / n:.1%}（Wilson {lo:.1%}–{hi:.1%}）；按 |t1| 匹配的随机期望 {e:.1f}/{n} = {e / n:.1%}；未匹配基线（按记录加权） {(S.base_all * S.n).sum() / n:.1%}；不重复的（基准, 基因）对 {sum(S.n_unique_gene)}')
nc = S[~S.tissue.str.startswith('Colon')]; print(f'不含结肠：{nc.support.sum()}/{nc.n.sum()} = {nc.support.sum() / nc.n.sum():.1%}，匹配期望 {nc.expected_matched.sum() / nc.n.sum():.1%}')

# 补：论文方法写“每个（基准, 基因）对只计一次”，核对按不重复对计的结果
uq = []
for r in rel.itertuples():
    z = BZ[r.id]
    for t in str(r.gtex_tissue).split(';'):
        x = s3[(s3.tissue == t) & s3.gene.isin(z.index)]
        for gname, y in x.groupby('gene'):
            uq.append(dict(benchmark=r.id, tissue=t, gene=gname, n_rec=len(y), sign_consistent=np.sign(y.H2_t).nunique() == 1,
                           support=bool(np.sign(z[gname]) == np.sign(y.H2_t.iloc[0]))))
U = pd.DataFrame(uq); U.to_csv(os.path.join(OUT, 'strong_reversal_unique_pairs.tsv'), sep='\t', index=False)
print(f'不重复（基准, 组织, 基因）：{len(U)}，H2 方向在重复记录间一致 {U.sign_consistent.mean():.0%}；支持 {U.support.sum()}/{len(U)} = {U.support.mean():.1%}；'
      f'肌肉占 {int((U.tissue == "Muscle - Skeletal").sum())} 对、{int(U[U.tissue == "Muscle - Skeletal"].n_rec.sum())} 条记录')
print(s3.groupby(s3.pmid.astype(str).str.split('.').str[0]).size().to_string())
