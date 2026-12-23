#!/usr/bin/env python3
"""v5 B 部分：肌肉衰老转录组的全基因组成校正。按 v1 的读取方式重新读入各活检队列的基因矩阵，逐基因拟合 A0 / A1，
Stouffer 合并后分类（稳健 / 校正后才出现 / 组成伪影），并做 B-1～B-3。另输出 A 部分用的肌肉活体基准 z（A0）。
用法：python -I v5_muscle.py → results_v5/B_*.tsv、muscle_benchmark_z.tsv"""
import os, sys, glob
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE); sys.path.insert(0, HERE)
import aging_config as C
RES = os.environ.get('V5_RES', os.path.join(C.PROJ, 'results_v5')); os.makedirs(RES, exist_ok=True)
VOISIN = os.environ.get('V5_VOISIN', os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'benchmarks', 'voisin', 'ACEL-23-e13859-s001.xlsx'))
_src = open(os.path.join(CODE, 'a02_build.py'), encoding='utf-8').read().split('\nsummary = []')[0]
ns = {'__name__': 'v1_funcs', '__file__': os.path.join(CODE, 'a02_build.py')}; exec(_src, ns)
geo, S, NEW, T1C = ns['geo'], ns['S'], ns['NEW'], ns['T1COHORTS']
from v5_lib import zcols, ols_t, t_to_z, stouffer, dl_vec, bh, classify
B = lambda s: s.astype(str).str.lower().isin(['true', '1', '1.0'])
MARKERS = set(S.SLOW + S.FAST)

def new_matrix(name):
    role, how, rule = NEW[name]
    parts = ns['read_series'](name, how[1] if how[0] == 'series' else None)
    meta = pd.concat([p[0] for p in parts]); std = rule(meta)
    if how[0] == 'series':
        m_, expr = parts[0]; pm = geo.platform_map(m_.platform.iat[0], C.DATA, gtf=C.GTF); X = geo.to_log2(geo.collapse(expr, pm))
    else:
        X = ns['load_new'](name, how, meta)[0]
    return X, std
def disc_matrix(name):
    kind, rule, _, _ = T1C[name]
    out = ns['t1_load'](name, kind, rule); return [(sub, X, m) for sub, X, m, _ in out]

def align(X, std, proc):
    """处理后的表（processed/<队列>.tsv）以 GSM 或个体为行；必要时按个体对 X 的列取平均"""
    cols = [i for i in proc.index if i in X.columns]
    if len(cols) >= 0.9 * len(proc): return X[cols], proc.loc[cols]
    subj = std['subject'].reindex(X.columns)
    Xg = X.T.groupby(subj.values).mean().T; cols = [i for i in proc.index if i in Xg.columns]
    return Xg[cols], proc.loc[cols]

def design(d, disc):
    cov = [c for c in ['female'] if c in d and d[c].notna().mean() > 0.8 and d[c].nunique() > 1]
    if not disc:
        for c in ['batch', 'ethnicity', 'trained']:
            if c in d and d[c].notna().mean() > 0.8 and d[c].nunique() > 1:
                if c == 'trained': cov.append(c)
                else:
                    dm = pd.get_dummies(d[c].astype(str), prefix=c, drop_first=True).astype(float)
                    for k in dm: d[k] = dm[k]; cov.append(k)
    return d, cov
def expo_of(d):
    if 'old' in d and d['old'].notna().sum() >= 10 and d['old'].nunique() == 2: return 'old'
    if 'age' in d and d['age'].notna().sum() >= 10 and d['age'].std() > 5: return 'age10'
    return None

def cohort_fit(name, X, proc, disc):
    d = proc[B(proc['main'])].copy(); e = expo_of(d)
    if e is None: return None
    if e == 'age10': d['age10'] = d.age / 10
    d, cov = design(d, disc); d = d.dropna(subset=[e, 'fiber'] + cov)
    if (e == 'age10' and (len(d) < 15 or d.age.std() < 5)) or (e == 'old' and min((d.old == 1).sum(), (d.old == 0).sum()) < 5): return None
    Xm = X[d.index]; genes = [g for g in S.expressed(Xm) if Xm.loc[g].notna().all()]
    Y = zcols(Xm.loc[genes].T.values); ok = np.isfinite(Y).all(0); Y = Y[:, ok]; genes = np.array(genes)[ok]
    fz = ((d.fiber - d.fiber.mean()) / d.fiber.std()).values
    X0 = np.column_stack([np.ones(len(d)), d[e].values.astype(float)] + [d[c].values.astype(float) for c in cov]); X1 = np.column_stack([X0, fz])
    b0, s0, t0, df0 = ols_t(Y, X0); b1, s1, t1, df1 = ols_t(Y, X1)
    return pd.DataFrame({'z0': t_to_z(t0, df0), 'z1': t_to_z(t1, df1), 'b0': b0, 'se0': s0, 'b1': b1, 'se1': s1}, index=genes), dict(cohort=name, n=len(d), expo=e, n_genes=len(genes), covariates='+'.join(cov))

SUM = pd.read_csv(os.path.join(C.PROC, '_cohort_summary.tsv'), sep='\t'); OK = set(SUM.cohort[B(SUM.read_ok)])
res, info = {}, []
for name, (role, how, rule) in NEW.items():
    if role not in ('C_cont', 'C_bin') or name not in OK: continue
    proc = pd.read_csv(os.path.join(C.PROC, f'{name}.tsv'), sep='\t', index_col=0)
    X, std = new_matrix(name); Xa, pa = align(X, std, proc); r = cohort_fit(name, Xa, pa, disc=False)
    if r: res[name], i_ = r; info.append(i_); print(i_, flush=True)
for name in ['GSE95675', 'GSE47881', 'GSE28422', 'GSE8479', 'GSE164471', 'GSE18732', 'GSE25462', 'GSE19420', 'GSE117339', 'GSE202295']:
    for sub, X, m in disc_matrix(name):
        if sub not in OK: continue
        proc = pd.read_csv(os.path.join(C.PROC, f'{sub}.tsv'), sep='\t', index_col=0)
        Xa, pa = align(X, m, proc); r = cohort_fit(sub, Xa, pa, disc=True)
        if r: res[sub], i_ = r; info.append(i_); print(i_, flush=True)
INFO = pd.DataFrame(info); INFO.to_csv(os.path.join(RES, 'B_per_cohort.tsv'), sep='\t', index=False)
coh = list(res); allg = sorted(set().union(*[set(r.index) for r in res.values()]))
M = {k: pd.DataFrame({c: res[c][k].reindex(allg) for c in coh}) for k in ['z0', 'z1', 'b0', 'se0', 'b1', 'se1']}
present = M['z0'].notna().sum(1); keep = present >= 0.6 * len(coh); G = [g for g, k in zip(allg, keep) if k]
W = np.tile(np.sqrt(INFO.set_index('cohort').loc[coh, 'n'].values.astype(float)), (len(G), 1))
Z0, n0 = stouffer(M['z0'].loc[G].values, W); Z1, _ = stouffer(M['z1'].loc[G].values, W)
P0, P1 = 2 * stats.norm.sf(np.abs(Z0)), 2 * stats.norm.sf(np.abs(Z1)); Q0, Q1 = bh(P0), bh(P1)
cont = [c for c in coh if INFO.set_index('cohort').at[c, 'expo'] == 'age10']
E0, SE0 = dl_vec(M['b0'].loc[G, cont].values, M['se0'].loc[G, cont].values); E1, SE1 = dl_vec(M['b1'].loc[G, cont].values, M['se1'].loc[G, cont].values)
T = pd.DataFrame({'z_A0': Z0, 'z_A1': Z1, 'q_A0': Q0, 'q_A1': Q1, 'n_cohorts': n0, 'beta_A0_per_decade': E0, 'se_A0': SE0, 'beta_A1_per_decade': E1, 'se_A1': SE1}, index=G)
T['is_marker'] = T.index.isin(MARKERS); T['is_oxphos'] = T.index.isin(S.oxphos_genes(T.index))
T['class'] = classify(T.z_A0.values, T.z_A1.values, T.q_A0.values, T.q_A1.values); T.loc[T.is_marker, 'class'] = 'fibre_marker_excluded'
T['shift'] = T.z_A0 - T.z_A1
T.to_csv(os.path.join(RES, 'B_gene_table.tsv'), sep='\t')
pd.DataFrame({'gene': T.index, 'z': T.z_A0.values}).to_csv(os.path.join(RES, 'muscle_benchmark_z.tsv'), sep='\t', index=False)
TXT = [f"[B] 队列 {len(coh)}（连续 {len(cont)}），总人数 {int(INFO.n.sum())}；基因 {len(G)}（≥60% 队列中存在）",
       '[B] 分类：' + '; '.join(f'{k}={v}' for k, v in T['class'].value_counts().items())]
# B-1
nt = T[~T.is_marker]; a = int((nt.is_oxphos & (nt['class'] == 'revealed_after_correction')).sum()); b_ = int(nt.is_oxphos.sum())
c = int((~nt.is_oxphos & (nt['class'] == 'revealed_after_correction')).sum()); d_ = int((~nt.is_oxphos).sum())
odds, pf = stats.fisher_exact([[a, b_ - a], [c, d_ - c]])
TXT.append(f"[B-1] OXPHOS 基因中“校正后才出现”{a}/{b_}（{a / max(b_, 1):.1%}），其他基因 {c}/{d_}（{c / max(d_, 1):.1%}），Fisher OR={odds:.2f} p={pf:.2g}；"
           f"OXPHOS 的 z_A1−z_A0 中位数 {np.median(-nt.loc[nt.is_oxphos, 'shift']):+.2f}；OXPHOS z_A0 中位数 {nt.loc[nt.is_oxphos, 'z_A0'].median():+.2f} → z_A1 {nt.loc[nt.is_oxphos, 'z_A1'].median():+.2f}")
# B-2：Trappe 组 YE PRE 慢肌−快肌
try:
    X, std = new_matrix('GSE235781'); s_ = std[std.include.astype(bool)]
    s_ = s_.assign(fibre_type=s_['fibre_type'].astype(str), group=s_['group'].astype(str))
    pre = s_[(s_.group == 'YE') & (s_.time == 'PRE')]; diffs = []
    for subj, g in pre.groupby('subject'):
        sl, fa = g.index[g.fibre_type == 'slow'], g.index[g.fibre_type == 'fast']
        if len(sl) and len(fa) and all(i in X.columns for i in list(sl) + list(fa)): diffs.append(X[list(sl)].mean(1) - X[list(fa)].mean(1))
    sf = pd.concat(diffs, axis=1).mean(1); common = [g for g in nt.index if g in sf.index]
    rho, pr = stats.spearmanr(nt.loc[common, 'shift'], sf[common])
    TXT.append(f"[B-2] 组成偏移量（z_A0−z_A1）与单纤维慢肌−快肌差的 Spearman ρ={rho:+.3f}（p={pr:.2g}，基因 {len(common)}，YE 受试者 {len(diffs)}）")
    pd.DataFrame({'slow_minus_fast': sf}).to_csv(os.path.join(RES, 'B2_trappe_slow_minus_fast.tsv'), sep='\t')
except Exception as e:
    TXT.append(f'[B-2] 未能完成：{e}')
# B-3：Voisin 2024 的 330 个年龄差异基因
try:
    V = pd.read_excel(VOISIN, sheet_name='Supp Table 4', header=1); V = V.rename(columns={V.columns[0]: 'gene'})
    fcol = [c for c in V.columns if str(c).startswith('FDR age')][0]; lcol = [c for c in V.columns if str(c).startswith('log2FC per year')][0]
    V = V[pd.to_numeric(V[fcol], errors='coerce') < 0.005]; V = V[V.gene.isin(T.index)]
    cls = T.loc[V.gene, 'class'].value_counts().to_dict(); agree = float((np.sign(V[lcol].values) == np.sign(T.loc[V.gene, 'z_A0'].values)).mean())
    TXT.append(f"[B-3] Voisin 年龄差异基因中本表覆盖 {len(V)} 个，分类 {cls}；与本研究 A0 方向一致率 {agree:.1%}")
except Exception as e:
    TXT.append(f'[B-3] 未能完成：{e}')
open(os.path.join(RES, 'B_summary.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n')
sys.stdout.reconfigure(encoding='utf-8', errors='replace'); print('\n'.join(TXT))
