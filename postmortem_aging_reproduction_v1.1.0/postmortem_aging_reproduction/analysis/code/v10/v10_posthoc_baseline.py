# 检查：若翻转是随机的，活人支持新方向的基线是不是 50%
import os, sys
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(_v, '4')
sys.path.insert(0, sys.argv[1])
import numpy as np, pandas as pd
import v10_placebo as V
from agecheck import data
from agecheck.stats import ols_t
Y, genes, m = data.load_gtex('Whole Blood', V.CNT, V.META); m = m.reset_index(drop=True); genes = np.array(genes)
lists, bz = V.two_studies()
t1 = V.tser(ols_t(Y, V.design(m))[2], genes)
t2 = V.tser(ols_t(Y, V.design(m, m.hardy.values))[2], genes)
t3 = V.tser(ols_t(Y, V.design(m, m.hardy.values, tech=True))[2], genes) if 'tech' in V.design.__code__.co_varnames else None
print('design args:', V.design.__code__.co_varnames[:V.design.__code__.co_argcount])
for k, pub in lists.items():
    G = pub.index.intersection(t1.index); sp = pub[G]
    pool = G[(np.sign(t1[G]) == sp).values]; pb = pool.intersection(bz.index)
    base = float((np.sign(bz[pb]) != sp[pb]).mean())
    allb = G.intersection(bz.index); agree_all = float((np.sign(bz[allb]) == sp[allb]).mean())
    print(f'{k}: 可比 {len(G)}，H1 与作者同向 {len(pool)}（有活人 {len(pb)}）；其中活人方向与作者相反 {base:.1%} = 随机翻转时的“支持”基线；全部可比基因作者方向与活人一致 {agree_all:.1%}')
    for nm, ts in (('H2', t2), ('H3', t3)):
        if ts is None: continue
        R = pool[(np.sign(ts[pool]) != sp[pool]).values]; Rb = R.intersection(bz.index); N = pool.difference(R).intersection(bz.index)
        print(f'   {nm}: 翻转 {len(R)}，支持新方向 {(np.sign(bz[Rb]) == np.sign(ts[Rb])).mean():.1%}；未翻转基因中活人与作者同向 {(np.sign(bz[N]) == sp[N]).mean():.1%}')
