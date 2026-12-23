# 复核上一条回答里的说法：
# 1) 随机翻转的支持基线：全体可翻转基因 vs 按 |t1| 匹配（翻转的基因多是不校正时信号弱的）
# 2) 37%/44% 的“随机约 50% 一致”：取决于作者与活人各自上调/下调的比例
# 3) 只加 Hardy 后血液一致性是否为 +0.21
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
T = {'H2': V.tser(ols_t(Y, V.design(m, m.hardy.values))[2], genes), 'H3': V.tser(ols_t(Y, V.design(m, m.hardy.values, tech=True))[2], genes)}
for k, pub in lists.items():
    G = pub.index.intersection(t1.index); sp = pub[G]
    pool = G[(np.sign(t1[G]) == sp).values].intersection(bz.index)
    opp = (np.sign(bz[pool]) != sp[pool]).astype(float)
    a1 = t1[pool].abs(); bins = pd.qcut(a1, 10, labels=False, duplicates='drop')
    rate = opp.groupby(bins).mean()
    print(f'{k}: 可翻转且有活人 {len(pool)}；活人与作者相反 全体 {opp.mean():.1%}；按 |t1| 十等分各组: ' + ' '.join(f'{v:.0%}' for v in rate.values))
    for h, ts in T.items():
        R = pool[(np.sign(ts[pool]) != sp[pool]).values]
        sup = (np.sign(bz[R]) == np.sign(ts[R])).mean()
        matched = rate.reindex(bins[R]).values.mean()
        print(f'   {h}: 翻转且有活人 {len(R)}，|t1| 中位 {t1[R].abs().median():.2f}（全体可翻转 {a1.median():.2f}）；实际支持 {sup:.1%}；全体基线 {opp.mean():.1%}；按 |t1| 匹配的基线 {matched:.1%}')
    A = G.intersection(bz.index); pu = (sp[A] > 0).mean(); lu = (bz[A] > 0).mean()
    obs = (np.sign(bz[A]) == sp[A]).mean(); chance = pu * lu + (1 - pu) * (1 - lu)
    print(f'   作者方向 vs 活人（{len(A)} 个基因）：一致 {obs:.1%}；作者上调占 {pu:.1%}，活人上调占 {lu:.1%}，两者无关时的期望一致 {chance:.1%}')
r = pd.read_csv(os.path.join(V.RES, 'o1_real.tsv'), sep='\t'); print(r[r.benchmark == 'peters_blood'][['M1_H1', 'M1_H2', 'M1_H3']].round(3).to_string(index=False))
