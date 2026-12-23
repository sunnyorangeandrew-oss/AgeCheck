#!/usr/bin/env python3
"""v10 事后补充（不在冻结计划内，结果另标）：
  1. 缺血时间、RNA 完整性与死亡方式（Hardy）和年龄的关系（10 个有基准的组织）；
  2. 两项已发表研究在“只加 Hardy”（H2）下的翻转比例与活人支持，及安慰剂 P2（每型 200 次，与 v10 同一套随机数规则）。
用法：python -I v10_posthoc.py"""
import os, sys
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(_v, '4')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
import v10_placebo as V
from agecheck import data, benchmarks
from agecheck.stats import ols_t

OUT = os.path.join(V.RES, 'posthoc'); os.makedirs(OUT, exist_ok=True)
M = benchmarks.manifest(); tissues = sorted({t for s in M.gtex_tissue.astype(str) for t in s.split(';')})
rows = []
for t in tissues:
    _, _, m = data.load_gtex(t, V.CNT, V.META)
    vent = (m.hardy == 0)
    rows.append(dict(tissue=t, n=len(m), rho_hardy_isch=stats.spearmanr(m.hardy, m.isch)[0], rho_hardy_rin=stats.spearmanr(m.hardy, m.rin)[0],
                     rho_age_isch=stats.spearmanr(m.age10, m.isch)[0], rho_age_rin=stats.spearmanr(m.age10, m.rin)[0],
                     isch_median_vent=float(m.isch[vent].median()), isch_median_other=float(m.isch[~vent].median()),
                     rin_median_vent=float(m.rin[vent].median()), rin_median_other=float(m.rin[~vent].median())))
R = pd.DataFrame(rows); R.to_csv(os.path.join(OUT, 'tech_vs_hardy.tsv'), sep='\t', index=False); print(R.round(3).to_string())

Y, genes, m = data.load_gtex('Whole Blood', V.CNT, V.META); m = m.reset_index(drop=True); genes = np.array(genes)
lists, peters = V.two_studies()
t1 = V.tser(ols_t(Y, V.design(m))[2], genes); t2 = V.tser(ols_t(Y, V.design(m, m.hardy.values))[2], genes)
out = [dict(study=k, kind='real_H2', i=-1, **V.flips(v, t1, t2, peters)) for k, v in lists.items()]
for kind in 'AB':
    for i in range(V.K1):
        hp = V.placebo(m.hardy.values, m.age10.values, kind, V.rng_for(kind, i, 'Whole Blood'))
        p2 = V.tser(ols_t(Y, V.design(m, hp))[2], genes)
        out += [dict(study=k, kind=kind, i=i, **V.flips(v, t1, p2, peters)) for k, v in lists.items()]
D = pd.DataFrame(out); D.to_csv(os.path.join(OUT, 'two_studies_H2.tsv'), sep='\t', index=False)
for st, x in D.groupby('study'):
    r = x[x.kind == 'real_H2'].iloc[0]; line = f'{st}: H2 flipped {r.n_flipped} ({r.frac_flipped:.1%}), bench {r.n_flipped_bench}, support {r.frac_support:.1%}'
    for k in 'AB':
        y = x[x.kind == k]; a = V.q(y.frac_flipped); b = V.q(y.frac_support)
        line += f' | P2{k} flipped {a[0]:.1%} ({a[1]:.1%}-{a[2]:.1%}), support {b[0]:.1%} ({b[1]:.1%}-{b[2]:.1%})'
    print(line)
