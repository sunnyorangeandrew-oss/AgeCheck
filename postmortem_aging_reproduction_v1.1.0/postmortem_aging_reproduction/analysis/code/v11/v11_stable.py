#!/usr/bin/env python3
"""v11：稳定基因规则的置信区间与安慰剂。规则见 rules_v11.md（事后分析）。
用法：python v11_stable.py；V11_NB / V11_NH / V11_NP 可改次数做自检。"""
import os, sys, json, time
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(_v, '2')
import numpy as np, pandas as pd
from scipy import stats
from concurrent.futures import ProcessPoolExecutor
PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(os.path.dirname(PROJ), 'agecheck_tool')); sys.path.append(os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'pydeps'))
from agecheck import data, benchmarks
from agecheck.stats import ols_t
from agecheck.core import _cat
CNT, META = os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_counts'), os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_meta')
E = os.environ.get; NB, NH, NP = int(E('V11_NB', '400')), int(E('V11_NH', '200')), int(E('V11_NP', '200'))
RES = E('V11_RES', os.path.join(PROJ, 'results_v11')); SEED = 20261222; SMALL = E('V11_TISSUES')

def design(m, h=None):
    c = [np.ones(len(m)), m.age10.values]
    if m.female.std() > 0: c.append(m.female.values)
    if h is not None: c.append(pd.get_dummies(_cat(pd.Series(np.asarray(h))), prefix='h', drop_first=True).astype(float).values)
    return np.column_stack(c)

def sig(t, df):
    p = 2 * stats.t.sf(np.abs(t), df); p = np.where(np.isfinite(p), p, 1.0); i = np.argsort(p); q = np.empty(len(p)); r = p[i] * len(p) / np.arange(1, len(p) + 1)
    q[i] = np.minimum.accumulate(r[::-1])[::-1]; return q < 0.05

def D(t1, d1, t2, d2, Z):
    s1, s2 = sig(t1, d1), sig(t2, d2); out = []
    for z in Z:
        ok = np.isfinite(z) & s1; st = ok & s2 & (t1 * t2 > 0); ot = ok & ~st; ag = np.sign(t1) == np.sign(z)
        if st.sum() < 20 or ot.sum() < 20: out.append((np.nan,) * 3); continue
        e = np.quantile(np.abs(t1[ok]), np.linspace(0, 1, 21)); k = np.clip(np.searchsorted(e, np.abs(t1), side='right') - 1, 0, 19)
        a = np.bincount(k[st], minlength=20); aa = np.bincount(k[st], ag[st], 20); c = np.bincount(k[ot], minlength=20); ca = np.bincount(k[ot], ag[ot], 20)
        u = (a > 0) & (c >= 10)
        if not a[u].sum(): out.append((np.nan,) * 3); continue
        ps, po = aa[u].sum() / a[u].sum(), (a[u] * ca[u] / c[u]).sum() / a[u].sum(); out.append((100 * ps, 100 * po, 100 * (ps - po)))
    return out

def run(tissue, subj_all):
    t0 = time.time(); Y, genes, m = data.load_gtex(tissue, CNT, META); m = m.reset_index(drop=True); genes = pd.Index(genes)
    keep = ~genes.duplicated(); Y, genes = Y[:, keep], genes[keep]
    M = benchmarks.manifest(); bm = M[M.gtex_tissue.astype(str).str.split(';').apply(lambda L: tissue in L)]
    ids = [r.id for r in bm.itertuples()]; Z = [benchmarks.load(r._asdict()).reindex(genes).values.astype(float) for r in bm.itertuples()]
    def fit(idx, h=None):
        mb = m.iloc[idx].reset_index(drop=True); Yb = Y[idx]
        _, _, t1, d1 = ols_t(Yb, design(mb)); _, _, t2, d2 = ols_t(Yb, design(mb, mb.hardy.values if h is None else h)); return D(t1, d1, t2, d2, Z)
    full = np.arange(len(m)); rows = [dict(tissue=tissue, benchmark=b, kind='point', i=-1, stable=v[0], other=v[1], diff=v[2]) for b, v in zip(ids, fit(full))]
    where = {s: i for i, s in enumerate(m.subj)}; pos = np.array([where.get(s, -1) for s in subj_all])
    for kind, n in (('boot', NB), ('half', NH), ('placebo', NP)):
        for b in range(n):
            rng = np.random.default_rng([SEED, {'boot': 1, 'half': 2, 'placebo': 3}[kind], b]); N = len(subj_all); h = None
            if kind == 'boot': idx = pos[rng.integers(0, N, N)]; idx = idx[idx >= 0]
            elif kind == 'half': idx = pos[rng.permutation(N)[:N // 2]]; idx = idx[idx >= 0]
            else:                                   # 同一捐献者在各组织得到同一个打乱后的分级：在全体捐献者中按年龄段置换
                idx = full; h = np.array([PL[b][s] for s in m.subj])
            rows += [dict(tissue=tissue, benchmark=x, kind=kind, i=b, stable=v[0], other=v[1], diff=v[2]) for x, v in zip(ids, fit(idx, h))]
    print(f'{tissue}: {len(m)} donors {len(genes)} genes {len(ids)} bench {time.time()-t0:.0f}s', flush=True); return rows

def init(pl): global PL; PL = pl

if __name__ == '__main__':
    os.makedirs(RES, exist_ok=True); M = benchmarks.manifest(); T = sorted({x for s in M.gtex_tissue.astype(str) for x in s.split(';') if x and x != 'nan'})
    if SMALL: T = SMALL.split(';')
    PH = pd.read_csv(os.path.join(META, 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt'), sep='\t').dropna(subset=['DTHHRDY']); PH = PH.sort_values('SUBJID').reset_index(drop=True)
    subj = PH.SUBJID.values; hd = PH.DTHHRDY.values; ag = PH.AGE.values; pl = []
    for b in range(NP):
        rng = np.random.default_rng([SEED, 4, b]); o = hd.copy()
        for a in np.unique(ag): i = np.where(ag == a)[0]; o[i] = hd[i[rng.permutation(len(i))]]
        pl.append(dict(zip(subj, o)))
    print(len(T), T, len(subj), flush=True); R = []
    with ProcessPoolExecutor(min(5, len(T)), initializer=init, initargs=(pl,)) as ex:
        for r in ex.map(run, T, [subj] * len(T)): R += r
    d = pd.DataFrame(R); d.to_csv(os.path.join(RES, 'v11_replicates.tsv.gz'), sep='\t', index=False)
    out = []
    def summ(name, bench, pt, bo, ha, pb):
        c = bo - np.nanmean(bo) + pt; out.append(dict(tissue=name, benchmark=bench, D=pt, lo=np.nanpercentile(c, 2.5), hi=np.nanpercentile(c, 97.5), lo_raw=np.nanpercentile(bo, 2.5), hi_raw=np.nanpercentile(bo, 97.5),
            half_median=np.nanmedian(ha), half_pos=(ha[np.isfinite(ha)] > 0).mean(), half_nan=int(np.isnan(ha).sum()), placebo_median=np.nanmedian(pb), placebo_hi=np.nanpercentile(pb, 97.5), n_nan=int(np.isnan(bo).sum())))
    for (t, b), g in d.groupby(['tissue', 'benchmark'], sort=False):
        k = {x: v.sort_values('i')['diff'].values for x, v in g.groupby('kind')}; summ(t, b, k['point'][0], k['boot'], k['half'], k['placebo'])
    tm = d.groupby(['kind', 'i', 'tissue'])['diff'].mean().groupby(['kind', 'i']).mean()
    for nm, s in (('ALL (mean of tissues)', tm),): summ(nm, 'all', s['point'].values[0], s['boot'].values, s['half'].values, s['placebo'].values)
    o = pd.DataFrame(out); p = d[d.kind == 'point'][['tissue', 'benchmark', 'stable', 'other']]; o = o.merge(p, how='left', on=['tissue', 'benchmark'])
    o.to_csv(os.path.join(RES, 'v11_summary.tsv'), sep='\t', index=False, float_format='%.2f'); print(o.round(1).to_string())
