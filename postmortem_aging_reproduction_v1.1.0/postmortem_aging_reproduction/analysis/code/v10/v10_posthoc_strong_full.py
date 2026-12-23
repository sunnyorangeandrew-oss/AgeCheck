#!/usr/bin/env python3
"""v10 事后补充 5（2026-11-17）：第一层全部复核者流程组（含 B/C 作者来源组，与 v10 O4 相同）的明显反转与活人支持。
先核对能否重现论文的 199 条、6 篇、208/231（按记录计），再给出按不重复（基准, 组织, 基因）计的结果和按 |t1| 匹配的随机期望。
用法：python -I v10_posthoc_strong_full.py"""
import os, sys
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
    """与 v10_posthoc_baseline3.matched 相同（复制过来，避免导入时重跑那个脚本）"""
    a = np.abs(np.asarray(pool_t1, float)); edges = np.unique(np.quantile(a, np.linspace(0, 1, q + 1))); edges[0], edges[-1] = -np.inf, np.inf
    b = np.digitize(a, edges[1:-1]); rate = pd.Series(np.asarray(pool_opp, float)).groupby(b).mean()
    pb = np.digitize(np.abs(np.asarray(pick_t1, float)), edges[1:-1])
    return float(rate.reindex(pb).fillna(np.mean(pool_opp)).mean())

groups = [g for g in V.o4_groups() if g['tier'] == '第一层']
MF = benchmarks.manifest(); rel = MF[MF.reliability.isin(['高', '中'])]
BT = {}
for r in rel.itertuples():
    for t in str(r.gtex_tissue).split(';'): BT.setdefault(t, []).append((r.id, benchmarks.load(r._asdict())))
rows = []
for (tissue, cohort) in sorted({(g['tissue'], g['cohort']) for g in groups}):
    Y, genes, m = data.load_gtex(tissue, V.CNT, V.META); m = m.reset_index(drop=True)
    sel = np.ones(len(m), bool)
    if cohort == 'female_all_age_bins': sel = (m.female == 1).values
    elif cohort == 'male_all_age_bins': sel = (m.female == 0).values
    Y, m = Y[sel], m[sel].reset_index(drop=True)
    t1 = V.tser(ols_t(Y, V.design(m))[2], np.array(genes)); t2 = V.tser(ols_t(Y, V.design(m, m.hardy.values))[2], np.array(genes))
    for g in [g for g in groups if (g['tissue'], g['cohort']) == (tissue, cohort)]:
        L = np.sign(g['list']); L = L[L.index.isin(t1.index) & (L != 0)]
        d = pd.DataFrame(dict(gene=L.index, a=L.values, t1=t1[L.index].values, t2=t2[L.index].values)).dropna()
        d = d[np.sign(d.t1) == d.a]
        rows.append(d.assign(gid=g['gid'], key=g['key'], tissue=tissue, cohort=cohort))
    print(f'{tissue} | {cohort}', flush=True)
P = pd.concat(rows, ignore_index=True)                                  # 不校正时与作者同向的全部记录（可翻转池）
S = P[(np.sign(P.t2) == -P.a) & (P.t2.abs() >= 3)]
print(f'\n明显反转：{len(S)} 条记录，{S.key.nunique()} 篇，{S.gene.nunique()} 个基因；各篇：{S.groupby("key").size().to_dict()}')
rec, uq = [], []
for t, BL in BT.items():
    for bid, z in BL:
        x = S[(S.tissue == t) & S.gene.isin(z.index)]
        if not len(x): continue
        pool = P[(P.tissue == t) & P.gene.isin(z.index)]; opp = np.sign(z[pool.gene].values) != pool.a.values
        sup = np.sign(z[x.gene].values) == np.sign(x.t2.values)
        rec.append(dict(tissue=t, benchmark=bid, n=len(x), support=int(sup.sum()), expected=matched(pool.t1.values, opp, x.t1.values) * len(x)))
        for gname, y in x.groupby('gene'):
            pu = pool[pool.gene == gname]
            uq.append(dict(tissue=t, benchmark=bid, gene=gname, support=bool(np.sign(z[gname]) == np.sign(y.t2.iloc[0])), consistent=np.sign(y.t2).nunique() == 1,
                           t1=float(y.t1.abs().median())))
R = pd.DataFrame(rec); U = pd.DataFrame(uq)
OUT = os.path.join(V.RES, 'posthoc'); R.to_csv(os.path.join(OUT, 'strong_full_records.tsv'), sep='\t', index=False); U.to_csv(os.path.join(OUT, 'strong_full_unique.tsv'), sep='\t', index=False)
n, k, e = R.n.sum(), R.support.sum(), R.expected.sum(); lo, hi = wilson(k, n)
print(R.round(2).to_string(index=False))
print(f'按记录：支持 {k}/{n} = {k / n:.1%}（Wilson {lo:.1%}–{hi:.1%}）；按 |t1| 匹配的随机期望 {e / n:.1%}')
# 不重复对：期望用同一组织、同一基准的可翻转池按 |t1| 匹配（每个基因取其各条记录 |t1| 的中位数）
eu = 0.0
for (t, bid), y in U.groupby(['tissue', 'benchmark']):
    z = dict(BT[t])[bid]; pool = P[(P.tissue == t) & P.gene.isin(z.index)]; opp = np.sign(z[pool.gene].values) != pool.a.values
    eu += matched(pool.t1.values, opp, y.t1.values) * len(y)
ku, nu = int(U.support.sum()), len(U); lo, hi = wilson(ku, nu)
pd.DataFrame([dict(count='records', n=n, support=k, chance=e / n), dict(count='unique_pairs', n=nu, support=ku, chance=eu / nu)]).to_csv(os.path.join(OUT, 'strong_full_summary.tsv'), sep='	', index=False)
print(f'按不重复（基准, 组织, 基因）：支持 {ku}/{nu} = {ku / nu:.1%}（Wilson {lo:.1%}–{hi:.1%}）；匹配随机期望 {eu / nu:.1%}；重复记录间方向一致 {U.consistent.mean():.0%}')
nc = U[~U.tissue.str.startswith('Colon')]; print(f'不含结肠：{int(nc.support.sum())}/{len(nc)}；结肠：{int(U[U.tissue.str.startswith("Colon")].support.sum())}/{int(U.tissue.str.startswith("Colon").sum())}')
