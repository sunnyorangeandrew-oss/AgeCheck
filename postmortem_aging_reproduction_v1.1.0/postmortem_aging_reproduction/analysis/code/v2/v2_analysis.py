#!/usr/bin/env python3
"""v2 分析：按《rules_v2.md》做 P1（主）、S1–S6、P2、P3（如可得）、R1–R2（已见数据，描述）。
输入 processed_v2/（v2 新数据）与 processed/（v1 已见数据，只用于 R1–R2）；输出 results_v2/。用法：python -I v2_analysis.py"""
import os, sys, glob, hashlib
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE)
import aging_config as C
sys.path.insert(0, C.COMMON)
import scores as S
PROC2 = os.environ.get('AGING_V2_PROC', os.path.join(C.PROJ, 'processed_v2'))
PROC1 = os.environ.get('AGING_V1_PROC', os.path.join(C.PROJ, 'processed'))
RES = os.environ.get('AGING_V2_RES', os.path.join(C.PROJ, 'results_v2')); os.makedirs(RES, exist_ok=True)
B = lambda s: s.astype(str).str.lower().isin(['true', '1', '1.0'])
z = lambda s: (s - s.mean()) / s.std()
rng0 = lambda: np.random.default_rng(C.SEED)
NB = 1000

def load(proc):
    sm = pd.read_csv(os.path.join(proc, '_cohort_summary.tsv'), sep='\t')
    ok = set(sm.cohort[B(sm.read_ok)])
    return {os.path.basename(f)[:-4]: pd.read_csv(f, sep='\t', index_col=0) for f in glob.glob(os.path.join(proc, '*.tsv'))
            if not os.path.basename(f).startswith('_') and os.path.basename(f)[:-4] in ok}, sm
D2, SUM2 = load(PROC2)
GP = D2.pop('GESTALT_protein', None)                     # 蛋白表单独处理（P2）
avail = lambda d, cs: [c for c in cs if c in d and d[c].notna().mean() > 0.8 and d[c].nunique() > 1]
def dummies(d, cs):
    out = []
    for c in cs:
        if c in avail(d, [c]):
            if c in ('trained', 'female', 'age'): out.append(c)
            else:
                dm = pd.get_dummies(d[c].astype(str), prefix=c, drop_first=True).astype(float)
                for k in dm: d[k] = dm[k]; out.append(k)
    return d, out
def fe_pool(est, se):
    est, se = np.asarray(est, float), np.asarray(se, float); w = 1 / se ** 2; m = (w * est).sum() / w.sum(); s = np.sqrt(1 / w.sum()); return m, s
def dl_pool(est, se):
    est, se = np.asarray(est, float), np.asarray(se, float); k = len(est); w = 1 / se ** 2; fe = (w * est).sum() / w.sum(); Q = (w * (est - fe) ** 2).sum()
    t2 = max(0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if k > 1 else 0; wr = 1 / (se ** 2 + t2); m = (wr * est).sum() / wr.sum()
    return m, np.sqrt(1 / wr.sum()), t2, (max(0, (Q - (k - 1)) / Q) if Q > 0 and k > 1 else 0)
def ci(m, s, zc=1.96): return m - zc * s, m + zc * s
OUT = []; TXT = []

# ---------------- P1 来源 (i)：同一数据集内 ----------------
def within(d, fib='fiber'):
    d = d[B(d['include'])].dropna(subset=['OXPHOS', fib, 'old_group']).copy()
    d['yz'] = z(d.OXPHOS); d['fz'] = z(d[fib]); d['fxo'] = d.fz * d.old_group
    cov = avail(d, ['female']); r = S.ols(d, 'yz', ['fz', 'old_group', 'fxo'] + cov)
    return dict(n=r['fxo'][3], n_old=int((d.old_group == 1).sum()), n_young=int((d.old_group == 0).sum()), D=r['fxo'][0], D_se=r['fxo'][1], D_p=r['fxo'][2],
                b_young=r['fz'][0], b_young_se=r['fz'][1], b_old=r['fz'][0] + r['fxo'][0])
def source_i(roles=('W',), fib='fiber', label='P1'):
    rows = []
    for k, d in D2.items():
        if d['role'].iat[0] in roles:
            r = within(d, fib); r.update(analysis=label, part='i', cohort=k, fib=fib); rows.append(r)
    R = pd.DataFrame(rows); OUT.extend(rows)
    return (fe_pool(R.D, R.D_se) if len(R) else (np.nan, np.nan)), R

# ---------------- P1 来源 (ii)：只有老年人 vs 只有年轻人 ----------------
def coupling(d, fib='fiber', use_age=True, drop_sarc=False):
    d = d[B(d['include'])].copy()
    if drop_sarc and 'sarc' in d and d.sarc.notna().any(): d = d[d.sarc != 1]
    d = d.dropna(subset=['OXPHOS', fib])
    if len(d) < 15: return None
    d['yz'] = z(d.OXPHOS); d['fz'] = z(d[fib])
    d, cov = dummies(d, ['female'] + (['age'] if use_age else []) + ['batch', 'trained'])
    d = d.dropna(subset=cov); r = S.ols(d, 'yz', ['fz'] + cov)['fz']
    return dict(n=r[3], b=r[0], b_se=r[1], covariates='+'.join(cov))
def source_ii(old_roles=('OLD',), young_roles=('YOUNG',), fib='fiber', use_age=True, drop_sarc=False, label='P1'):
    rows = []
    for k, d in D2.items():
        role = d['role'].iat[0]
        if role in old_roles + young_roles:
            r = coupling(d, fib, use_age, drop_sarc and role in old_roles)
            if r: r.update(analysis=label, part='ii', cohort=k, group='old' if role in old_roles else 'young', fib=fib, wt=k in WT); rows.append(r)
    R = pd.DataFrame(rows); OUT.extend(rows)
    o, y = R[R.group == 'old'], R[R.group == 'young']
    if not len(o) or not len(y): return (np.nan, np.nan), R, {}
    mo, so, t2o, i2o = dl_pool(o.b, o.b_se); my, sy, t2y, i2y = dl_pool(y.b, y.b_se)
    return (mo - my, np.sqrt(so ** 2 + sy ** 2)), R, dict(b_old=mo, b_old_se=so, k_old=len(o), I2_old=i2o, b_young=my, b_young_se=sy, k_young=len(y), I2_young=i2y)
WT = {'GSE48264', 'GSE123993', 'GSE136395', 'GSE104235'}

def combine(a, b):
    est = [x for x in (a, b) if np.isfinite(x[0])]
    return fe_pool([e for e, _ in est], [s for _, s in est]) if est else (np.nan, np.nan)
def label(m, s):
    if not np.isfinite(m): return '无法判定'
    if m + 1.96 * s < 0: return '支持 H-decouple'
    if m - 1.645 * s > -0.05: return '与预测不符'
    return '不确定'
POOLS = []
def run_p1(name, i_roles=('W',), old_roles=('OLD',), young_roles=('YOUNG',), fib='fiber', use_age=True, drop_sarc=False):
    (dw, sw), Ri = source_i(i_roles, fib, name)
    (db, sb), Rii, info = source_ii(old_roles, young_roles, fib, use_age, drop_sarc, name)
    dm, sm = combine((dw, sw), (db, sb))
    r = dict(analysis=name, D=dm, D_se=sm, lo95=dm - 1.96 * sm, hi95=dm + 1.96 * sm, lo90=dm - 1.645 * sm, hi90=dm + 1.645 * sm, label=label(dm, sm),
             D_w=dw, D_w_lo=dw - 1.96 * sw, D_w_hi=dw + 1.96 * sw, k_w=len(Ri), D_b=db, D_b_lo=db - 1.96 * sb, D_b_hi=db + 1.96 * sb, **info)
    POOLS.append(r); return r, Ri, Rii

main, Ri, Rii = run_p1('P1_main')
TXT.append(f"【P1 主判定】D = {main['D']:+.3f}（95%CI {main['lo95']:+.3f}, {main['hi95']:+.3f}；90%CI {main['lo90']:+.3f}, {main['hi90']:+.3f}）→ 标签：{main['label']}")
TXT.append(f"   来源(i) 同数据集内 D_w = {main['D_w']:+.3f}（{main['D_w_lo']:+.3f}, {main['D_w_hi']:+.3f}），k={main['k_w']}：" +
           '; '.join(f"{r.cohort} D={r.D:+.3f}±{r.D_se:.3f} (β年轻 {r.b_young:.3f} → β老 {r.b_old:.3f}; 年轻 {r.n_young}/老 {r.n_old})" for r in Ri.itertuples()))
TXT.append(f"   来源(ii) D_b = {main['D_b']:+.3f}（{main['D_b_lo']:+.3f}, {main['D_b_hi']:+.3f}）：老年队列 β={main.get('b_old', np.nan):.3f}±{main.get('b_old_se', np.nan):.3f}（k={main.get('k_old')}, I²={main.get('I2_old', np.nan):.2f}）；"
           f"年轻队列 β={main.get('b_young', np.nan):.3f}±{main.get('b_young_se', np.nan):.3f}（k={main.get('k_young')}）")
# ---- 敏感性 ----
run_p1('S1_with_arrays', old_roles=('OLD', 'OLD_ARR'), young_roles=('YOUNG', 'YOUNG_ARR'))
s1 = pd.DataFrame([r for r in OUT if r.get('analysis') == 'S1_with_arrays' and r.get('part') == 'ii'])
if len(s1) > 2:
    W = 1 / s1.b_se ** 2; X = np.column_stack([np.ones(len(s1)), (s1.group == 'old').astype(float)] + ([s1.wt.astype(float)] if s1.wt.astype(float).nunique() > 1 else []))
    XtW = X.T * W.values; beta = np.linalg.solve(XtW @ X, XtW @ s1.b.values); cov = np.linalg.inv(XtW @ X)
    POOLS.append(dict(analysis='S1_metareg_old_adj_WT', D=beta[1], D_se=np.sqrt(cov[1, 1]), lo95=beta[1] - 1.96 * np.sqrt(cov[1, 1]), hi95=beta[1] + 1.96 * np.sqrt(cov[1, 1]),
                      label='（固定效应元回归，校正全转录本芯片）', wt_coef=beta[2] if len(beta) > 2 else np.nan))
run_p1('S2_with_GSE104235', i_roles=('W', 'W_S2'))
run_p1('S3_drop_sarcopenic', drop_sarc=True)
run_p1('S4_myh_index', fib='fiber_myh')
run_p1('S6_no_age_cov', use_age=False)
# S5：单阶段，按队列整群自助法
def stack_p1(roles_i=('W',), roles_old=('OLD',), roles_young=('YOUNG',)):
    parts = []
    for k, d in D2.items():
        role = d['role'].iat[0]
        if role not in roles_i + roles_old + roles_young: continue
        d = d[B(d['include'])].dropna(subset=['OXPHOS', 'fiber']).copy()
        d['yz'] = z(d.OXPHOS); d['fz'] = z(d.fiber)
        d['old'] = d.old_group if role in roles_i else (1.0 if role in roles_old else 0.0)
        d['female'] = d.female.fillna(d.female.mean() if d.female.notna().any() else 0.5)
        d['within'] = 1.0 if role in roles_i else 0.0; d['coh'] = k
        parts.append(d[['yz', 'fz', 'old', 'female', 'within', 'coh']].dropna())
    return pd.concat(parts)
def fit_stack(T, terms):
    coh = pd.get_dummies(T.coh, drop_first=True).astype(float)
    X = np.column_stack([np.ones(len(T))] + [t(T) for t in terms] + [coh.values]); b = np.linalg.lstsq(X, T.yz.values, rcond=None)[0]; return b
def cluster_boot(T, stat, nb=NB):
    rng = rng0(); cs = T.coh.unique(); out = []
    for _ in range(nb):
        pick = rng.choice(cs, len(cs), replace=True)
        Tb = pd.concat([T[T.coh == c].assign(coh=f'{c}#{i}') for i, c in enumerate(pick)])
        try: out.append(stat(Tb))
        except Exception: pass
    return np.nanpercentile(out, [2.5, 97.5]), len(out)
T5 = stack_p1()
st5 = lambda T: fit_stack(T, [lambda t: t.fz, lambda t: t.fz * t.old, lambda t: t.old * t.within, lambda t: t.female])[2]
d5 = st5(T5); (lo5, hi5), nb5 = cluster_boot(T5, st5)
POOLS.append(dict(analysis='S5_one_stage_cluster_boot', D=d5, lo95=lo5, hi95=hi5, label=f'（整群自助 {nb5} 次）', n=len(T5), k=T5.coh.nunique()))
P = pd.DataFrame(POOLS); P.to_csv(os.path.join(RES, 'P1_pooled.tsv'), sep='\t', index=False)
TXT.append('【P1 敏感性】' + '; '.join(f"{r.analysis}: {r.D:+.3f} ({r.lo95:+.3f}, {r.hi95:+.3f}) {r.label}" for r in P.iloc[1:].itertuples()))

# ---------------- P2：GESTALT 蛋白 ----------------
P2 = []
if GP is not None:
    g = GP.dropna(subset=['OXPHOS_prot', 'fiber_prot', 'age']).copy()
    for fib in ['fiber_prot', 'fiber_prot_myh']:
        d = g.dropna(subset=[fib]).copy(); d['yz'] = z(d.OXPHOS_prot); d['fz'] = z(d[fib]); d['a'] = (d.age - 50) / 10; d['axf'] = d.a * d.fz
        d, cov = dummies(d, ['female', 'tmt'])
        r = S.ols(d, 'yz', ['a', 'fz', 'axf'] + cov)
        P2.append(dict(analysis='P2a age x fibre (protein)', fib=fib, n=r['axf'][3], est=r['axf'][0], se=r['axf'][1], p=r['axf'][2],
                       lo95=r['axf'][0] - 1.96 * r['axf'][1], hi95=r['axf'][0] + 1.96 * r['axf'][1], b_fib_at50=r['fz'][0]))
        # P2b：A0 / A1 / Δ（自助法 2000 次）
        d['age10'] = d.age / 10; r0 = S.ols(d, 'yz', ['age10'] + cov)['age10']; r1 = S.ols(d, 'yz', ['age10', 'fz'] + cov); rg = S.ols(d, 'fz', ['age10'] + cov)['age10']
        Y, E, F, Zm = d.yz.values, d.age10.values, d.fz.values, d[cov].values.astype(float)
        def dlt(i):
            X0 = np.column_stack([np.ones(len(i)), E[i], Zm[i]]); X1 = np.column_stack([X0, F[i]])
            return np.linalg.lstsq(X1, Y[i], rcond=None)[0][1] - np.linalg.lstsq(X0, Y[i], rcond=None)[0][1]
        rng = rng0(); bs = [dlt(rng.integers(0, len(d), len(d))) for _ in range(2000)]
        P2.append(dict(analysis='P2b A0/A1/Δ (protein, per decade)', fib=fib, n=r0[3], A0=r0[0], A0_se=r0[1], A1=r1['age10'][0], A1_se=r1['age10'][1],
                       gamma=rg[0], gamma_se=rg[1], est=r1['age10'][0] - r0[0], se=float(np.std(bs, ddof=1)),
                       lo95=float(np.percentile(bs, 2.5)), hi95=float(np.percentile(bs, 97.5))))
P2 = pd.DataFrame(P2); P2.to_csv(os.path.join(RES, 'P2_protein.tsv'), sep='\t', index=False)
if len(P2):
    a = P2[(P2.analysis.str.startswith('P2a')) & (P2.fib == 'fiber_prot')].iloc[0]
    TXT.append(f"【P2 蛋白】年龄×纤维 = {a.est:+.3f}（{a.lo95:+.3f}, {a.hi95:+.3f}），n={int(a.n)} → " + ('蛋白层面支持' if a.hi95 < 0 else '未达支持标准（只报告估计）'))
    b = P2[(P2.analysis.str.startswith('P2b')) & (P2.fib == 'fiber_prot')].iloc[0]
    TXT.append(f"   蛋白 A0={b.A0:+.3f} A1={b.A1:+.3f} γ={b.gamma:+.3f} Δ={b.est:+.3f}（{b.lo95:+.3f}, {b.hi95:+.3f}）（每 10 岁，只报告）")
else:
    TXT.append('【P2 蛋白】数据读取失败，见 processed_v2/_cohort_summary.tsv')
TXT.append('【P3 单纤维蛋白组】Murgia 2017 补充表不可得（期刊网站 403）→ 不可检验')

# ---------------- R1–R2：已见数据的方法修正复算（描述） ----------------
D1, _ = load(PROC1)
def stack_v1(roles):
    parts = []
    for k, d in D1.items():
        if d['role'].iat[0] not in roles or d['sampling'].iat[0] != 'biopsy': continue
        d = d[B(d['main'])].dropna(subset=['OXPHOS', 'fiber', 'age']).copy()
        if len(d) < 15 or d.age.std() < 5: continue
        d['yz'] = z(d.OXPHOS); d['fz'] = z(d.fiber); d['age10'] = d.age / 10; d['a50'] = (d.age - 50) / 10
        d['female'] = d.female.fillna(d.female.mean() if d.female.notna().any() else 0.5); d['coh'] = k
        parts.append(d[['yz', 'fz', 'age10', 'a50', 'female', 'coh']].dropna())
    return pd.concat(parts)
R = []
for lab_, roles in [('C', ('C_cont',)), ('D', ('D',)), ('C+D', ('C_cont', 'D'))]:
    T = stack_v1(roles)
    def dstat(T):
        b0 = fit_stack(T, [lambda t: t.age10, lambda t: t.female]); b1 = fit_stack(T, [lambda t: t.age10, lambda t: t.female, lambda t: t.fz]); return b1[1] - b0[1]
    est = dstat(T); (lo, hi), nb = cluster_boot(T, dstat)
    R.append(dict(analysis='R1 one-stage Δ (seen data)', set=lab_, k=T.coh.nunique(), n=len(T), est=est, lo95=lo, hi95=hi, n_boot=nb))
    istat = lambda T: fit_stack(T, [lambda t: t.a50, lambda t: t.fz, lambda t: t.a50 * t.fz, lambda t: t.female])[3]
    est = istat(T); (lo, hi), nb = cluster_boot(T, istat)
    R.append(dict(analysis='R2 one-stage age x fibre (seen data)', set=lab_, k=T.coh.nunique(), n=len(T), est=est, lo95=lo, hi95=hi, n_boot=nb))
R = pd.DataFrame(R); R.to_csv(os.path.join(RES, 'R_seen_data_reanalysis.tsv'), sep='\t', index=False)
TXT.append('【R1/R2 已见数据（描述）】' + '; '.join(f"{r.analysis} [{r.set}, k={r.k}]: {r.est:+.3f} ({r.lo95:+.3f}, {r.hi95:+.3f})" for r in R.itertuples()))

pd.DataFrame(OUT).to_csv(os.path.join(RES, 'P1_per_cohort.tsv'), sep='\t', index=False)
open(os.path.join(RES, 'summary_v2.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n')
sha = [f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {os.path.basename(f)}" for f in sorted(glob.glob(os.path.join(RES, '*'))) if not f.endswith('_sha256.txt')]
open(os.path.join(RES, '_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(sha) + '\n')
sys.stdout.reconfigure(encoding='utf-8', errors='replace'); print('\n'.join(TXT))
