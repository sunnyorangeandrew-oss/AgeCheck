#!/usr/bin/env python3
"""衰老分析 a03：按《rules_v1.md》做 A（主）、A′、纤维指数校验、敏感性 S1–S10、B1–B6。
输入 processed/*.tsv；输出 results/。用法：python -I a03_analysis.py"""
import os, sys, glob, hashlib
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import aging_config as C
sys.path.insert(0, C.COMMON)
import scores as S
os.makedirs(C.RES, exist_ok=True)
z = lambda s: (s - s.mean()) / s.std()
SUMM = pd.read_csv(os.path.join(C.PROC, '_cohort_summary.tsv'), sep='\t')
OK = set(SUMM.cohort[SUMM.read_ok.astype(str).str.lower().eq('true')])
D = {os.path.basename(f)[:-4]: pd.read_csv(f, sep='\t', index_col=0) for f in glob.glob(os.path.join(C.PROC, '*.tsv'))
     if not os.path.basename(f).startswith('_') and os.path.basename(f)[:-4] in OK}
B = lambda s: s.astype(str).str.lower().isin(['true', '1', '1.0'])

# ---------------- 单队列：A0 / A1 / γ / Δ ----------------
def avail(d, cs):
    return [c for c in cs if c in d and d[c].notna().mean() > 0.8 and d[c].nunique() > 1]

def design(d, disc):
    """协变量矩阵列：性别 +（新队列）设计协变量（分类变量转哑变量）"""
    cov = avail(d, ['female'])
    if not disc:
        for c in ['batch', 'ethnicity', 'trained']:
            if c in avail(d, [c]):
                if c == 'trained': cov.append(c)
                else:
                    dm = pd.get_dummies(d[c].astype(str), prefix=c, drop_first=True).astype(float)
                    for k in dm: d[k] = dm[k]; cov.append(k)
    return d, cov

def coefs(Y, E, F, Z):
    """一次性求 β(A0)、β(A1)、β_fib(A1)、γ（纤维~年龄）"""
    n = len(Y); one = np.ones((n, 1))
    X0 = np.column_stack([one, E, Z]) if Z.size else np.column_stack([one, E])
    X1 = np.column_stack([X0, F])
    b0 = np.linalg.lstsq(X0, Y, rcond=None)[0]; b1 = np.linalg.lstsq(X1, Y, rcond=None)[0]; g = np.linalg.lstsq(X0, F, rcond=None)[0]
    return b0[1], b1[1], b1[-1], g[1]

_CACHE = {}
def fit_cohort(d0, expo, fib='fiber', y='OXPHOS', disc=False, extra=(), boot=True):
    key = (d0['cohort'].iat[0], tuple(d0.index), expo, fib, y, disc, tuple(extra), boot)   # 同一输入只算一次（逐一剔除等会重复）
    if key not in _CACHE: _CACHE[key] = _fit(d0, expo, fib, y, disc, extra, boot)
    return dict(_CACHE[key]) if _CACHE[key] else None

def _fit(d0, expo, fib, y, disc, extra, boot):
    d = d0.copy()
    if expo == 'age10': d['age10'] = d['age'] / 10
    d, cov = design(d, disc); cov += [c for c in extra if c in avail(d, [c])]
    d = d.dropna(subset=[y, expo, fib] + cov)
    if expo == 'age10':
        if len(d) < 15 or d['age'].std() < 5: return None
    elif min((d[expo] == 1).sum(), (d[expo] == 0).sum()) < 5: return None
    d['yz'] = z(d[y]); d['fz'] = z(d[fib])
    if d['yz'].isna().all() or d['fz'].isna().all(): return None
    r0 = S.ols(d, 'yz', [expo] + cov)[expo]; r1 = S.ols(d, 'yz', [expo] + cov + ['fz'])
    rg = S.ols(d, 'fz', [expo] + cov)[expo]
    Y, E, F = d['yz'].values, d[expo].values.astype(float), d['fz'].values
    Zm = d[cov].values.astype(float) if cov else np.empty((len(d), 0))
    a0, a1, bf, g = coefs(Y, E, F, Zm); delta = a1 - a0
    out = dict(n=len(d), covariates='+'.join(cov), A0=r0[0], A0_se=r0[1], A0_p=r0[2], A1=r1[expo][0], A1_se=r1[expo][1], A1_p=r1[expo][2],
               bfib=r1['fz'][0], bfib_se=r1['fz'][1], gamma=rg[0], gamma_se=rg[1], gamma_p=rg[2], delta=delta,
               delta_se_delta=np.sqrt(g ** 2 * r1['fz'][1] ** 2 + bf ** 2 * rg[1] ** 2))
    if boot:
        rng = np.random.default_rng(C.SEED); bs = []
        for _ in range(C.NBOOT):
            i = rng.integers(0, len(d), len(d))
            try:
                b = coefs(Y[i], E[i], F[i], Zm[i] if Zm.size else Zm[i]); bs.append(b[1] - b[0])
            except np.linalg.LinAlgError: pass
        out['delta_se'] = float(np.std(bs, ddof=1)); out['n_boot'] = len(bs)
    else:
        out['delta_se'] = out['delta_se_delta']
    return out

def expo_of(d):
    if 'old' in d and d['old'].notna().sum() >= 10 and d['old'].nunique() == 2: return 'old'
    if 'age' in d and d['age'].notna().sum() >= 10 and d['age'].std() > 5: return 'age10'
    return None

def cohort_set(roles, pop='main'):
    out = {}
    for k, d in D.items():
        if d['role'].iat[0] not in roles: continue
        m = B(d['main']) | (B(d['clin']) if pop == 'main+clin' else False)
        dd = d[m]
        if len(dd): out[k] = dd
    return out

# ---------------- 合并 ----------------
def pool(est, se):
    """DL（主）与 REML + 修正 HK（S4）；与配套项目 第 15 步相同的实现"""
    y, v = np.asarray(est, float), np.asarray(se, float) ** 2; ok = np.isfinite(y) & np.isfinite(v) & (v > 0); y, v = y[ok], v[ok]; k = len(y)
    if k == 0: return {}
    w = 1 / v; fe = (w * y).sum() / w.sum(); Q = (w * (y - fe) ** 2).sum()
    t2dl = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if k > 1 else 0.0
    wr = 1 / (v + t2dl); mu = (wr * y).sum() / wr.sum(); se_ = np.sqrt(1 / wr.sum())
    r = dict(k=k, est=mu, se=se_, lo95=mu - 1.96 * se_, hi95=mu + 1.96 * se_, lo90=mu - 1.645 * se_, hi90=mu + 1.645 * se_,
             p=2 * stats.norm.sf(abs(mu / se_)), tau2=t2dl, I2=max(0.0, (Q - (k - 1)) / Q) if Q > 0 and k > 1 else 0.0,
             n_neg=int((y < 0).sum()), n_pos=int((y > 0).sum()), fe_est=fe, fe_se=np.sqrt(1 / w.sum()))
    t2 = t2dl
    for _ in range(200):
        wr = 1 / (v + t2); m_ = (wr * y).sum() / wr.sum()
        new = max(0.0, ((wr ** 2) * ((y - m_) ** 2 - v)).sum() / (wr ** 2).sum() + 1 / wr.sum())
        if abs(new - t2) < 1e-10: t2 = new; break
        t2 = new
    wr = 1 / (v + t2); m_ = (wr * y).sum() / wr.sum()
    if k > 1:
        q = max(1.0, (wr * (y - m_) ** 2).sum() / (k - 1)); s = np.sqrt(q / wr.sum()); tc = stats.t.ppf(0.975, k - 1)
        r.update(reml_mhk_est=m_, reml_mhk_lo=m_ - tc * s, reml_mhk_hi=m_ + tc * s, reml_mhk_p=2 * stats.t.sf(abs(m_ / s), k - 1))
    return r

PER = []; POOL = []
def run_set(label, cohorts, fib='fiber', y='OXPHOS', disc_names=(), extra=(), boot=True, expo_kind=None):
    rows = []
    for k, d in cohorts.items():
        e = expo_of(d)
        if e is None or (expo_kind and e != expo_kind): continue
        r = fit_cohort(d, e, fib, y, disc=k in disc_names, extra=extra, boot=boot)
        if r is None: continue
        r.update(set=label, cohort=k, expo=e, fib=fib, outcome=y, role=d['role'].iat[0], assay=d['assay'].iat[0], sampling=d['sampling'].iat[0]); rows.append(r)
    PER.extend(rows); R = pd.DataFrame(rows)
    for e in ['age10', 'old']:
        g = R[R.expo == e] if len(R) else R
        if not len(g): continue
        for q, (est, se) in {'A0': ('A0', 'A0_se'), 'A1': ('A1', 'A1_se'), 'gamma': ('gamma', 'gamma_se'), 'delta': ('delta', 'delta_se')}.items():
            p = pool(g[est], g[se])
            if p: POOL.append(dict(set=label, expo=e, quantity=q, fib=fib, outcome=y, cohorts=','.join(g.cohort), **p))
    return R

def decide(pd_, pg):
    if not pd_: return '无法判定（无队列）'
    if pd_['hi95'] < 0 and pg and pg['lo95'] > 0: return '支持掩盖'
    if pd_['lo90'] > -C.EQ_BOUND and pd_['hi90'] < C.EQ_BOUND: return '无实质掩盖'
    if pd_['lo95'] > 0: return '方向相反'
    return '不确定'

def get_pool(label, e, q, fib='fiber', y='OXPHOS'):
    for p in POOL[::-1]:
        if p['set'] == label and p['expo'] == e and p['quantity'] == q and p['fib'] == fib and p['outcome'] == y: return p
    return {}

C_MAIN = cohort_set({'C_cont', 'C_bin'})
DISC = cohort_set({'D'}); DISC_NAMES = set(DISC)
out_txt = []
# ---- A 主分析 ----
run_set('C', C_MAIN)
pdl, pg = get_pool('C', 'age10', 'delta'), get_pool('C', 'age10', 'gamma')
lab = decide(pdl, pg); a1 = get_pool('C', 'age10', 'A1'); a0 = get_pool('C', 'age10', 'A0')
out_txt.append(f'【主判定 A】确证集连续队列 k={pdl.get("k")}: Δ={pdl.get("est", np.nan):.4f} (95%CI {pdl.get("lo95", np.nan):.4f}, {pdl.get("hi95", np.nan):.4f}; '
               f'90%CI {pdl.get("lo90", np.nan):.4f}, {pdl.get("hi90", np.nan):.4f}); γ={pg.get("est", np.nan):.4f} ({pg.get("lo95", np.nan):.4f}, {pg.get("hi95", np.nan):.4f}) → 标签：{lab}')
out_txt.append(f'   β(A0)={a0.get("est", np.nan):.4f} ({a0.get("lo95", np.nan):.4f}, {a0.get("hi95", np.nan):.4f}); β(A1)={a1.get("est", np.nan):.4f} ({a1.get("lo95", np.nan):.4f}, {a1.get("hi95", np.nan):.4f}); '
               f'掩盖比例 Δ/β(A1)={pdl.get("est", np.nan) / a1.get("est", np.nan):.3f}（描述）')
out_txt.append(f'   合理性：β(A1) 95%CI 上限 < 0？{a1.get("hi95", np.nan) < 0}')
pb = get_pool('C', 'old', 'delta')
out_txt.append(f'【次要】确证集二分队列 k={pb.get("k")}: Δ={pb.get("est", np.nan):.4f} ({pb.get("lo95", np.nan):.4f}, {pb.get("hi95", np.nan):.4f})')
# ---- 发现集、全体 ----
run_set('D', DISC, disc_names=DISC_NAMES)
run_set('C+D', {**C_MAIN, **DISC}, disc_names=DISC_NAMES)
# ---- 次要结局 ----
for yy in ['TCA', 'MITORIBO', 'FAO']: run_set('C', C_MAIN, y=yy)
# ---- 敏感性 ----
run_set('S1_frt', C_MAIN, fib='fiber_frt')
run_set('S2_myh', C_MAIN, fib='fiber_myh')
run_set('S3_bmi', {k: d for k, d in C_MAIN.items() if avail(d, ['bmi'])}, extra=('bmi',))
for k in [c for c, d in C_MAIN.items() if expo_of(d) == 'age10']:
    run_set(f'S5_without_{k}', {c: d for c, d in C_MAIN.items() if c != k})
S6 = cohort_set({'C_cont', 'C_bin', 'S6'}, pop='main+clin'); run_set('S6_with_clinical', S6)
run_set('S7_without_GSE72462', {k: d for k, d in C_MAIN.items() if k != 'GSE72462'})
run_set('S8_array_only', {k: d for k, d in C_MAIN.items() if d['assay'].iat[0] == 'array'})
run_set('S8_rnaseq_only', {k: d for k, d in C_MAIN.items() if d['assay'].iat[0] == 'rnaseq'})
s9 = {k: d for k, d in DISC.items() if k != 'GSE28422'}
s9.update(cohort_set({'S9'})); run_set('S9_disc_GSE25941_for_GSE28422', s9, disc_names=DISC_NAMES)
run_set('S10_delta_method_se', C_MAIN, boot=False)
SENS = []
for lbl in sorted({p['set'] for p in POOL if p['set'].startswith('S')}):
    p = get_pool(lbl, 'age10', 'delta', fib={'S1_frt': 'fiber_frt', 'S2_myh': 'fiber_myh'}.get(lbl, 'fiber'))
    g = get_pool(lbl, 'age10', 'gamma', fib={'S1_frt': 'fiber_frt', 'S2_myh': 'fiber_myh'}.get(lbl, 'fiber'))
    if p: SENS.append(dict(set=lbl, k=p['k'], delta=p['est'], lo95=p['lo95'], hi95=p['hi95'], reml_mhk_lo=p.get('reml_mhk_lo'), reml_mhk_hi=p.get('reml_mhk_hi'),
                           gamma=g.get('est'), gamma_lo95=g.get('lo95'), label=decide(p, g)))
pm = get_pool('C', 'age10', 'delta')
SENS.append(dict(set='S4_REML_mHK', k=pm.get('k'), delta=pm.get('reml_mhk_est'), lo95=pm.get('reml_mhk_lo'), hi95=pm.get('reml_mhk_hi'), label='（只看区间）'))
pd.DataFrame(SENS).to_csv(os.path.join(C.RES, 'A_sensitivity.tsv'), sep='\t', index=False)

# ---------------- A′：纤维类型内部 ----------------
AP = []
def two_group(d, label, ft, contrast):
    d = d.dropna(subset=['OXPHOS', 'old']); d = d.assign(yz=z(d['OXPHOS']))
    if min((d.old == 1).sum(), (d.old == 0).sum()) < 2: return
    r = S.ols(d, 'yz', ['old'])['old']
    AP.append(dict(dataset=label, contrast=contrast, fibre_type=ft, est=r[0], se=r[1], p=r[2], n=r[3],
                   n_old=int((d.old == 1).sum()), n_young=int((d.old == 0).sum())))
if 'GSE28392' in D:
    d = D['GSE28392']
    for ft in ['slow', 'fast']: two_group(d[d.fibre_type == ft], 'GSE28392', ft, 'old women vs young women (T1 basal)')
if 'GSE235781' in D:
    d = D['GSE235781']
    for ft in ['slow', 'fast']:
        pre = d[(d.fibre_type == ft) & (d.time == 'PRE') & d.group.isin(['LLE', 'YE'])].assign(old=lambda x: (x.group == 'LLE').astype(float))
        two_group(pre, 'GSE235781', ft, 'LLE vs YE (PRE) [primary]')
        post = d[(d.fibre_type == ft) & (d.time == 'POST') & d.group.isin(['OH', 'YE'])].assign(old=lambda x: (x.group == 'OH').astype(float))
        two_group(post, 'GSE235781', ft, 'OH vs YE (POST) [secondary]')
AP = pd.DataFrame(AP); APP = []
for ft in ['slow', 'fast']:
    g = AP[(AP.fibre_type == ft) & (AP.dataset.eq('GSE28392') | AP.contrast.str.contains('primary'))] if len(AP) else AP
    if len(g):
        w = 1 / g.se ** 2; est = (w * g.est).sum() / w.sum(); se = np.sqrt(1 / w.sum())
        APP.append(dict(fibre_type=ft, k=len(g), fe_est=est, lo95=est - 1.96 * se, hi95=est + 1.96 * se, p=2 * stats.norm.sf(abs(est / se))))
APP = pd.DataFrame(APP)
if len(APP) == 2:
    if (APP.fe_est < 0).all() and (APP.hi95 < 0).any(): lab2 = '纤维内下降获得支持（小样本证据）'
    elif (APP.fe_est >= 0).all(): lab2 = '不支持'
    else: lab2 = '不确定'
else: lab2 = '无法判定（数据不全）'
out_txt.append(f'【A′】纤维类型内部（固定效应合并）：' + '; '.join(f"{r.fibre_type}: {r.fe_est:.3f} ({r.lo95:.3f}, {r.hi95:.3f}), k={r.k}" for r in APP.itertuples()) + f' → 标签：{lab2}')
AP.to_csv(os.path.join(C.RES, 'Aprime_per_dataset.tsv'), sep='\t', index=False); APP.to_csv(os.path.join(C.RES, 'Aprime_pooled.tsv'), sep='\t', index=False)

# ---------------- 纤维指数校验（GSE200398） ----------------
VAL = []
if 'GSE200398' in D:
    d = D['GSE200398']
    for c in ['fiber', 'fiber_frt', 'fiber_myh', 'OXPHOS']:
        dd = d[[c, 'pct_fast']].dropna(); rho, p = stats.spearmanr(dd[c], dd.pct_fast); n = len(dd)
        zr, se = np.arctanh(rho), 1 / np.sqrt(max(n - 3, 1))
        VAL.append(dict(index=c, n=n, spearman_rho=rho, lo95=np.tanh(zr - 1.96 * se), hi95=np.tanh(zr + 1.96 * se), p=p,
                        qualifies=(rho <= -0.5) if c != 'OXPHOS' else None))
VAL = pd.DataFrame(VAL); VAL.to_csv(os.path.join(C.RES, 'fibre_index_validation.tsv'), sep='\t', index=False)
if len(VAL):
    q = VAL[VAL['index'] == 'fiber']
    out_txt.append(f'【纤维指数校验】主指数 ρ={q.spearman_rho.iat[0]:.3f} ({q.lo95.iat[0]:.3f}, {q.hi95.iat[0]:.3f}), n={q.n.iat[0]} → '
                   + ('合格' if bool(q.qualifies.iat[0]) else '不合格：A 的结论须写成“以标志基因指数为纤维代理时”'))

# ---------------- B（探索性） ----------------
BR = []
if 'GTEx' in D:                                                           # B1
    d = D['GTEx'][B(D['GTEx']['main'])].copy()
    strata = {'hardy 1-2 (fast death)': d.hardy.isin([1, 2]), 'hardy 0 (ventilator)': d.hardy.eq(0), 'hardy 3-4': d.hardy.isin([3, 4]), 'all': pd.Series(True, index=d.index)}
    for s_, m_ in strata.items():
        r = fit_cohort(d[m_], 'age10', disc=True)
        if r: BR.append(dict(analysis='B1 GTEx', stratum=s_, **{k: r[k] for k in ['n', 'A0', 'A0_se', 'A1', 'A1_se', 'gamma', 'gamma_se', 'delta', 'delta_se']}))
    dd = pd.concat([d, pd.get_dummies(d.hardy.astype('Int64').astype(str), prefix='hardy', drop_first=True).astype(float)], axis=1)
    r = fit_cohort(dd, 'age10', disc=True, extra=['SMTSISCH'] + [c for c in dd.columns if c.startswith('hardy_')])
    if r: BR.append(dict(analysis='B1 GTEx', stratum='all + ischaemic time + Hardy', **{k: r[k] for k in ['n', 'A0', 'A0_se', 'A1', 'A1_se', 'gamma', 'gamma_se', 'delta', 'delta_se']}))

def paired(d, a, b_list, label, unit='subject'):
    for v in ['OXPHOS', 'fiber']:
        p = d.pivot_table(index=unit, columns='site', values=v, aggfunc='mean')
        bcols = [c for c in b_list if c in p]
        if a not in p or not bcols: continue
        diff = (p[bcols].mean(axis=1) - p[a]).dropna(); n = len(diff)
        if n < 2: continue
        se = diff.std(ddof=1) / np.sqrt(n); tc = stats.t.ppf(0.975, n - 1)
        BR.append(dict(analysis=label, stratum=f'{"+".join(bcols)} minus {a}', variable=v, n=n, est=diff.mean(), se=se, lo95=diff.mean() - tc * se, hi95=diff.mean() + tc * se))
        if 'old' in d and d.old.notna().any() and v == 'OXPHOS':
            og = d.groupby(unit).old.first().reindex(diff.index)
            g1, g0 = diff[og == 1], diff[og == 0]
            if len(g1) >= 2 and len(g0) >= 2:
                t = stats.ttest_ind(g1, g0, equal_var=False)
                BR.append(dict(analysis=label, stratum='site difference: old minus young (site x age interaction)', variable=v, n=n,
                               est=g1.mean() - g0.mean(), se=np.sqrt(g1.var() / len(g1) + g0.var() / len(g0)), p=t.pvalue))
if 'GSE4667' in D:                                                         # B2
    d = D['GSE4667']; paired(d, 'quadriceps', ['gastrocnemius'], 'B2 GSE4667 autopsy')
    for site in ['quadriceps', 'gastrocnemius']:
        dd = d[d.site == site].dropna(subset=['OXPHOS', 'old'])
        if len(dd) >= 4 and dd.old.nunique() == 2:
            r = S.ols(dd.assign(yz=z(dd.OXPHOS)), 'yz', ['old'])['old']
            BR.append(dict(analysis='B2 GSE4667 autopsy', stratum=f'{site}: geriatric vs pediatric', variable='OXPHOS', n=r[3], est=r[0], se=r[1], p=r[2]))
if 'GSE310878' in D:                                                       # B3
    d = D['GSE310878']; paired(d, 'vastus_lat', ['gastrocnemius_caput_lat', 'gastrocnemius_caput_mediale'], 'B3 GSE310878 autopsy')
    paired(d, 'vastus_lat', ['soleus'], 'B3 GSE310878 autopsy')
for g_ in ['GSE271607', 'GSE310858']:                                      # B4
    if g_ in D: paired(D[g_], 'vastus_lat', ['soleus'], f'B4 {g_} living baseline')
for g_ in ['GSE5086', 'GSE38718']:                                         # B5
    if g_ in D:
        d = D[g_][B(D[g_]['main'])]; e = expo_of(d); r = fit_cohort(d, e) if e else None
        if r: BR.append(dict(analysis=f'B5 {g_} {d.site.iat[0]}', stratum=e, **{k: r[k] for k in ['n', 'A0', 'A0_se', 'A1', 'A1_se', 'gamma', 'gamma_se', 'delta', 'delta_se']}))
# B6：按部位/取样类别比较每 10 岁 A0 与 γ（描述）
cls = []
for r in PER:
    if r['set'] != 'C+D' or r['expo'] != 'age10' or r['fib'] != 'fiber' or r['outcome'] != 'OXPHOS': continue
    cls.append(dict(cohort=r['cohort'], cls='postmortem gastrocnemius' if r['sampling'] == 'postmortem' else 'VL biopsy', A0=r['A0'], A0_se=r['A0_se'], gamma=r['gamma'], gamma_se=r['gamma_se']))
if 'GSE5086' in D:
    d = D['GSE5086'][B(D['GSE5086']['main'])]; r = fit_cohort(d, 'age10')
    if r: cls.append(dict(cohort='GSE5086', cls='non-VL living (rectus abdominis)', A0=r['A0'], A0_se=r['A0_se'], gamma=r['gamma'], gamma_se=r['gamma_se']))
cls = pd.DataFrame(cls)
for q in ['A0', 'gamma']:
    parts = []
    for c_, g in cls.groupby('cls') if len(cls) else []:
        p = pool(g[q], g[f'{q}_se']); parts.append((c_, p))
        BR.append(dict(analysis='B6 class comparison', stratum=c_, variable=q, n=len(g), est=p.get('est'), se=p.get('se'), lo95=p.get('lo95'), hi95=p.get('hi95')))
    if len(parts) > 1:
        e_ = np.array([p['est'] for _, p in parts]); s_ = np.array([p['se'] for _, p in parts]); w = 1 / s_ ** 2
        Qb = (w * (e_ - (w * e_).sum() / w.sum()) ** 2).sum()
        BR.append(dict(analysis='B6 class comparison', stratum='Q between classes', variable=q, est=Qb, p=stats.chi2.sf(Qb, len(parts) - 1)))
BR = pd.DataFrame(BR); BR.to_csv(os.path.join(C.RES, 'B_exploratory.tsv'), sep='\t', index=False)

# ---------------- 输出 ----------------
pd.DataFrame(PER).to_csv(os.path.join(C.RES, 'A_per_cohort.tsv'), sep='\t', index=False)
pd.DataFrame(POOL).to_csv(os.path.join(C.RES, 'A_pooled.tsv'), sep='\t', index=False)
out_txt.append('【敏感性】Δ（每 10 岁）：' + '; '.join(f"{r['set']}: {r['delta']:.3f} ({r['lo95']:.3f}, {r['hi95']:.3f}) [{r['label']}]" for r in SENS if r.get('delta') is not None))
open(os.path.join(C.RES, 'summary.txt'), 'w', encoding='utf-8').write('\n'.join(out_txt) + '\n')
sha = [f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {os.path.basename(f)}" for f in sorted(glob.glob(os.path.join(C.RES, '*'))) if not f.endswith('_sha256.txt')]
open(os.path.join(C.RES, '_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(sha) + '\n')
sys.stdout.reconfigure(encoding='utf-8', errors='replace'); print('\n'.join(out_txt))
