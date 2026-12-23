#!/usr/bin/env python3
"""【事后探索，2026-10-28，结果已见】发现集“掩盖明显”与确证集“接近 0”的矛盾：差在哪里？
Δ = −β_fib × γ。逐队列比较 γ 与 β_fib（纤维–OXPHOS 耦合，单位无关：SD/SD），并与队列特征对照：
平台类型、年龄结构、样本量、性别构成、纤维指数与 OXPHOS 得分的“内部一致性”（原始得分的标准差）等。
只读 processed/ 与 results/，不读新数据。用法：python -I e01_exploration.py"""
import os, sys, glob
import numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
HERE = os.path.dirname(os.path.abspath(__file__)); PROJ = os.path.dirname(os.path.dirname(HERE))
PROC, RES = os.path.join(PROJ, 'processed'), os.path.join(PROJ, 'results')
OUT = os.path.join(PROJ, 'results_posthoc'); os.makedirs(OUT, exist_ok=True)
PLAT = {  # 第 2 步元数据中的平台（人工整理）
    'GSE117525': 'WT-array', 'GSE71614': 'WT-array', 'GSE72462': 'WT-array', 'GSE136344': 'WT-array',
    'GSE48278': 'Affy-3prime', 'GSE47874': 'Affy-3prime', 'GSE59880': 'Affy-3prime', 'GSE9103': 'Affy-3prime', 'GSE9676': 'Affy-3prime',
    'GSE47881': 'Affy-3prime', 'GSE28422': 'Affy-3prime', 'GSE25462': 'Affy-3prime', 'GSE18732': 'Affy-3prime(custom)',
    'GSE83352': 'Illumina', 'GSE40645': 'Illumina', 'GSE87105': 'Illumina', 'GSE95675': 'Illumina', 'GSE117339': 'Illumina', 'GSE8479': 'Illumina',
}
per = pd.read_csv(os.path.join(RES, 'A_per_cohort.tsv'), sep='\t')
S2 = per[(per.set == 'S2_myh') & (per.outcome == 'OXPHOS')].set_index('cohort')
per = per[per.set.isin(['C', 'D']) & (per.outcome == 'OXPHOS')]
rows = []
for k, g in per.groupby('cohort'):
    d = pd.read_csv(os.path.join(PROC, f'{k}.tsv'), sep='\t', index_col=0)
    d = d[d['main'].astype(str).str.lower().isin(['true', '1', '1.0'])]
    r = g[g.fib == 'fiber'].iloc[0]
    rr = dict(cohort=k, set=r.set, expo=r.expo, n=r.n, sampling=r.sampling, platform=PLAT.get(k, 'RNA-seq'),
              gamma=r.gamma, gamma_se=r.gamma_se, bfib=r.bfib, bfib_se=r.bfib_se, delta=r.delta, delta_se=r.delta_se,
              mask_frac=r.delta / r.A1 if r.A1 else np.nan, A0=r.A0, A1=r.A1,
              age_mean=d.age.mean(), age_sd=d.age.std(), age_max=d.age.max(), pct_female=d.female.mean(),
              sd_fiber_raw=d.fiber.std(), sd_oxphos_raw=d.OXPHOS.std(), r_fib_ox_raw=d[['fiber', 'OXPHOS']].corr().iat[0, 1],
              r_myh_ox_raw=d[['fiber_myh', 'OXPHOS']].corr().iat[0, 1], r_fib_myh=d[['fiber', 'fiber_myh']].corr().iat[0, 1])
    rr['bfib_fiber_myh'] = S2.bfib.get(k, np.nan)
    rows.append(rr)
T = pd.DataFrame(rows).sort_values(['set', 'platform'])
T.to_csv(os.path.join(OUT, 'e01_cohort_table.tsv'), sep='\t', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print(T[['set', 'cohort', 'platform', 'expo', 'n', 'gamma', 'bfib', 'bfib_fiber_myh', 'delta', 'mask_frac', 'age_mean', 'age_sd', 'sd_fiber_raw', 'sd_oxphos_raw', 'r_fib_ox_raw', 'r_fib_myh']].round(3).to_string(index=False))

def pool(est, se):
    est, se = np.asarray(est, float), np.asarray(se, float); w = 1 / se ** 2; fe = (w * est).sum() / w.sum(); Q = (w * (est - fe) ** 2).sum(); k = len(est)
    t2 = max(0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if k > 1 else 0; wr = 1 / (se ** 2 + t2); m = (wr * est).sum() / wr.sum(); s = np.sqrt(1 / wr.sum())
    return m, m - 1.96 * s, m + 1.96 * s, k, max(0, (Q - (k - 1)) / Q) if Q > 0 else 0
bio = T[T.sampling == 'biopsy']
print('\n== 合并 β_fib（纤维–OXPHOS 耦合，校正年龄）与 γ，按组 ==')
for lab, g in [('确证集 C（全部）', bio[bio.set == 'C']), ('发现集 D（活检）', bio[bio.set == 'D'])] + [(f'平台 {p}', g) for p, g in bio.groupby('platform')]:
    m = pool(g.bfib, g.bfib_se); print(f'{lab:28s} β_fib={m[0]:.3f} ({m[1]:.3f}, {m[2]:.3f}) k={m[3]} I2={m[4]:.2f}')
print('\n== Δ 合并中各队列的权重（确证集连续队列）==')
c = T[(T.set == 'C') & (T.expo == 'age10')]; w = 1 / c.delta_se ** 2
print((c.assign(weight=w / w.sum())[['cohort', 'platform', 'n', 'delta', 'delta_se', 'weight']]).sort_values('weight', ascending=False).round(3).to_string(index=False))
print('\n== 队列特征与 β_fib 的关系（活检队列，按 1/se² 加权的元回归，事后、描述）==')
for x in ['age_mean', 'age_sd', 'n', 'pct_female', 'sd_fiber_raw', 'sd_oxphos_raw', 'r_fib_myh']:
    g = bio.dropna(subset=[x, 'bfib']); W = 1 / g.bfib_se ** 2
    X = np.column_stack([np.ones(len(g)), g[x]]); b = np.linalg.lstsq(X * np.sqrt(W.values)[:, None], g.bfib * np.sqrt(W.values), rcond=None)[0]
    rho, p = stats.spearmanr(g[x], g.bfib)
    print(f'{x:14s} 加权斜率={b[1]:+.4f}  Spearman ρ={rho:+.2f} (p={p:.3f}) k={len(g)}')
g = bio.copy(); g['wt'] = (g.platform == 'WT-array').astype(float); W = 1 / g.bfib_se ** 2
X = np.column_stack([np.ones(len(g)), g.wt]); b = np.linalg.lstsq(X * np.sqrt(W.values)[:, None], g.bfib * np.sqrt(W.values), rcond=None)[0]
print(f'WT-array 指示变量：加权差 = {b[1]:+.3f}')
