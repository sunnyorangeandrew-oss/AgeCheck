#!/usr/bin/env python3
"""【事后探索，2026-10-28，结果已见】检验矛盾的三个候选原因：
 (1) 合并方式：Δ 的标准误随 |Δ| 变小而变小 → 逆方差合并偏向 0。比较：逆方差 DL 合并 Δ；分别合并 β_fib 与 γ 再相乘（delta 法 CI）；
     按样本量加权；不加权均值与中位数。
 (2) 平台：去掉全转录本芯片（WT-array）后重算。
 (3) 年龄与“纤维–OXPHOS 脱钩”：个体层面，在每个活检连续队列内拟合 yz ~ 年龄 + fz + 年龄×fz（+性别），合并交互项；
     并按年龄段（<40、40–59、≥60）估计 β_fib，按队列合并。
只读 processed/ 与 results_posthoc/e01。用法：python -I e02_candidates.py"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
HERE = os.path.dirname(os.path.abspath(__file__)); PROJ = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(os.path.dirname(PROJ), 'common')); import scores as S
PROC, OUT = os.path.join(PROJ, 'processed'), os.path.join(PROJ, 'results_posthoc')
T = pd.read_csv(os.path.join(OUT, 'e01_cohort_table.tsv'), sep='\t')
z = lambda s: (s - s.mean()) / s.std()
def dl(est, se):
    est, se = np.asarray(est, float), np.asarray(se, float); w = 1 / se ** 2; fe = (w * est).sum() / w.sum(); Q = (w * (est - fe) ** 2).sum(); k = len(est)
    t2 = max(0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if k > 1 else 0; wr = 1 / (se ** 2 + t2); m = (wr * est).sum() / wr.sum(); s = np.sqrt(1 / wr.sum())
    return m, s
out = []
def report(label, g):
    m, s = dl(g.delta, g.delta_se)
    mb, sb = dl(g.bfib, g.bfib_se); mg, sg = dl(g.gamma, g.gamma_se); prod = -mb * mg; sp = np.sqrt(mb ** 2 * sg ** 2 + mg ** 2 * sb ** 2)
    wn = g.n / g.n.sum()
    r = dict(set=label, k=len(g), dl_delta=m, dl_lo=m - 1.96 * s, dl_hi=m + 1.96 * s, bfib=mb, gamma=mg, product=prod, prod_lo=prod - 1.96 * sp, prod_hi=prod + 1.96 * sp,
             n_weighted=(wn * g.delta).sum(), unweighted_mean=g.delta.mean(), median=g.delta.median(), corr_absdelta_se=stats.spearmanr(g.delta.abs(), g.delta_se)[0])
    out.append(r)
    print(f"{label:34s} k={r['k']:2d} DL Δ={m:+.3f} ({r['dl_lo']:+.3f},{r['dl_hi']:+.3f}) | −β×γ={prod:+.3f} ({r['prod_lo']:+.3f},{r['prod_hi']:+.3f}) "
          f"[β_fib {mb:.3f}, γ {mg:.3f}] | 按n加权 {r['n_weighted']:+.3f} | 不加权 {r['unweighted_mean']:+.3f} | 中位数 {r['median']:+.3f} | ρ(|Δ|,se)={r['corr_absdelta_se']:+.2f}")
cont = T[(T.expo == 'age10') & (T.sampling == 'biopsy')]
print('== (1) 合并方式（每 10 岁，活检连续队列）==')
report('确证集 C', cont[cont.set == 'C'])
report('发现集 D（活检）', cont[cont.set == 'D'])
report('C + D（活检）', cont)
report('确证集 C 去掉 GSE117525', cont[(cont.set == 'C') & (cont.cohort != 'GSE117525')])
print('== (2) 去掉全转录本芯片 ==')
report('确证集 C 去掉 WT-array', cont[(cont.set == 'C') & (cont.platform != 'WT-array')])
report('C + D 去掉 WT-array', cont[cont.platform != 'WT-array'])
pd.DataFrame(out).to_csv(os.path.join(OUT, 'e02_pooling.tsv'), sep='\t', index=False)

print('== (3) 个体层面：年龄 × 纤维 交互，与按年龄段的 β_fib ==')
rows, band = [], []
for k in cont.cohort:
    d = pd.read_csv(os.path.join(PROC, f'{k}.tsv'), sep='\t', index_col=0)
    d = d[d['main'].astype(str).str.lower().isin(['true', '1', '1.0'])].dropna(subset=['OXPHOS', 'fiber', 'age'])
    d = d.assign(yz=z(d.OXPHOS), fz=z(d.fiber), age10c=(d.age - 50) / 10)
    d['agexf'] = d.age10c * d.fz
    cov = ['female'] if d.female.notna().mean() > 0.8 and d.female.nunique() > 1 else []
    r = S.ols(d.dropna(subset=cov), 'yz', ['age10c', 'fz', 'agexf'] + cov)
    rows.append(dict(cohort=k, set=T.set[T.cohort == k].iat[0], n=r['agexf'][3], inter=r['agexf'][0], inter_se=r['agexf'][1], bfib_at50=r['fz'][0], bfib_at50_se=r['fz'][1]))
    for lo, hi, lab in [(0, 40, '<40'), (40, 60, '40-59'), (60, 200, '>=60')]:
        dd = d[(d.age >= lo) & (d.age < hi)]
        if len(dd) >= 12:
            dd = dd.assign(yz=z(dd.OXPHOS), fz=z(dd.fiber))
            q = S.ols(dd, 'yz', ['fz', 'age'] + [c for c in cov if dd[c].nunique() > 1])['fz']
            band.append(dict(cohort=k, band=lab, n=q[3], bfib=q[0], se=q[1]))
R = pd.DataFrame(rows); Bd = pd.DataFrame(band)
R.to_csv(os.path.join(OUT, 'e02_age_x_fibre.tsv'), sep='\t', index=False); Bd.to_csv(os.path.join(OUT, 'e02_bfib_by_ageband.tsv'), sep='\t', index=False)
for lab, g in [('全部活检连续队列', R), ('确证集', R[R.set == 'C']), ('发现集', R[R.set == 'D'])]:
    m, s = dl(g.inter, g.inter_se); print(f'{lab:12s} 年龄×纤维 交互（每 10 岁 β_fib 的变化）= {m:+.3f} ({m - 1.96 * s:+.3f}, {m + 1.96 * s:+.3f}) k={len(g)}, p={2 * stats.norm.sf(abs(m / s)):.3f}')
for lab, g in Bd.groupby('band', sort=False):
    m, s = dl(g.bfib, g.se); print(f'年龄段 {lab:6s} β_fib = {m:.3f} ({m - 1.96 * s:.3f}, {m + 1.96 * s:.3f}) k={len(g)} n={int(g.n.sum())}')
