#!/usr/bin/env python3
"""v3：蛋白层面的纤维掩盖（H-prot）。按《rules_v3.md》读取 Lewis 2026（YvO）与 Kurochkina 2024，
计算 OXPHOS 蛋白得分与纤维蛋白指数，估计 A0 / A1 / γ / Δ 并判定。输出 results_v3/。
用法：python -I v3_analysis.py   （路径可用环境变量 V3_YVO、V3_KUR、V3_RES 改，供合成数据测试）"""
import os, sys, re, glob, hashlib
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE)
import aging_config as C
sys.path.insert(0, C.COMMON)
import scores as S
YVO = os.environ.get('V3_YVO', os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'proteomics_raw', 'yvo'))
KUR = os.environ.get('V3_KUR', os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'proteomics_raw', 'kurochkina'))
RES = os.environ.get('V3_RES', os.path.join(C.PROJ, 'results_v3')); os.makedirs(RES, exist_ok=True)
z = lambda s: (s - s.mean()) / s.std()
TXT, ROWS = [], []

# ---------------- 打分（与 v2 GESTALT 相同的规则） ----------------
def log_align(P):
    v = P.values[np.isfinite(P.values)]
    if v.size and np.nanmax(v) > 50: P = np.log2(P.where(P > 0))
    return P - P.median(axis=0)                                   # 样本中位数对齐
def scores(P, thr=0.8):
    P = P.groupby(level=0).mean(); P = P[P.notna().mean(axis=1) >= thr]
    Z = P.sub(P.mean(axis=1), axis=0).div(P.std(axis=1), axis=0)
    def sc(genes):
        g = [x for x in genes if x in Z.index]
        if len(g) < 3: return pd.Series(np.nan, index=Z.columns), len(g)
        return Z.loc[g].mean(axis=0).where(Z.loc[g].notna().sum(axis=0) >= 3), len(g)
    ox, nox = sc(S.oxphos_genes(Z.index)); sl, nsl = sc(S.SLOW); fa, nfa = sc(S.FAST)
    myh = (Z.loc['MYH7'] - Z.loc[[g for g in ('MYH2', 'MYH1') if g in Z.index]].mean(axis=0)) if 'MYH7' in Z.index else pd.Series(np.nan, index=Z.columns)
    return pd.DataFrame({'ox': ox, 'fib': sl - fa, 'fib_myh': myh}), dict(n_proteins=len(Z), n_oxphos=nox, n_slow=nsl, n_fast=nfa, has_MYH7='MYH7' in Z.index)

# ---------------- A0 / A1 / γ / Δ ----------------
def fit(d, expo, fib='fib', cov=(), nb=2000):
    d = d.dropna(subset=['ox', fib, expo] + list(cov)).copy(); d['y'] = z(d.ox); d['f'] = z(d[fib])
    E = d[expo].values.astype(float); Y = d.y.values; F = d.f.values; Zc = d[list(cov)].values.astype(float) if cov else np.empty((len(d), 0))
    def est(i):
        one = np.ones((len(i), 1)); X0 = np.column_stack([one, E[i], Zc[i]]); X1 = np.column_stack([X0, F[i]])
        a0 = np.linalg.lstsq(X0, Y[i], rcond=None)[0][1]; a1 = np.linalg.lstsq(X1, Y[i], rcond=None)[0][1]; g = np.linalg.lstsq(X0, F[i], rcond=None)[0][1]
        return a0, a1, g, a1 - a0
    full = est(np.arange(len(d))); rng = np.random.default_rng(C.SEED); bs = []
    for _ in range(nb):
        i = rng.integers(0, len(d), len(d))
        if np.unique(E[i]).size < 2: continue
        bs.append(est(i))
    bs = np.array(bs); q = lambda j, a, b: np.percentile(bs[:, j], [a, b])
    out = dict(n=len(d), A0=full[0], A1=full[1], gamma=full[2], delta=full[3], n_boot=len(bs))
    for j, k in enumerate(['A0', 'A1', 'gamma', 'delta']):
        out[f'{k}_lo95'], out[f'{k}_hi95'] = q(j, 2.5, 97.5); out[f'{k}_lo90'], out[f'{k}_hi90'] = q(j, 5, 95)
    out['mask_frac'] = full[3] / full[1] if full[1] else np.nan
    return out
def label(r, eq):
    if r['delta_hi95'] < 0 and r['gamma_lo95'] > 0: return '支持蛋白层面掩盖'
    if r['delta_lo90'] > -eq and r['delta_hi90'] < eq: return '无实质掩盖'
    if r['delta_lo95'] > 0: return '方向相反'
    return '不确定'
def record(analysis, r, info, lab=''):
    ROWS.append(dict(analysis=analysis, label=lab, **r, **info))
    return f"{analysis}: n={r['n']} A0={r['A0']:+.3f} A1={r['A1']:+.3f} γ={r['gamma']:+.3f} ({r['gamma_lo95']:+.3f}, {r['gamma_hi95']:+.3f}) " \
           f"Δ={r['delta']:+.3f} (95%CI {r['delta_lo95']:+.3f}, {r['delta_hi95']:+.3f}; 90%CI {r['delta_lo90']:+.3f}, {r['delta_hi90']:+.3f}) 掩盖比例={r['mask_frac']:.2f}" + (f" → {lab}" if lab else '')

# ---------------- Lewis 2026（YvO） ----------------
meta = pd.read_excel(os.path.join(YVO, '00_input__YvO_meta.xlsx')).set_index('Col_ID')
pre = meta[meta.Timepoint == 'Pre'].copy(); pre['old'] = (pre.Group == 'Old').astype(float); pre['age10'] = pre.Age / 10
N = pd.read_csv(os.path.join(YVO, '01_normalization__c_data__02_normalized.csv'))
Pn = N.set_index(N.gene.astype(str))[[c for c in N.columns if c in pre.index]].apply(pd.to_numeric, errors='coerce')
Pn = Pn[~Pn.index.isin(['nan', ''])]
sc, info = scores(Pn); d = pre.join(sc, how='inner')
TXT.append(f"[Lewis 读取] 归一化矩阵 Pre 样本 {len(d)}（年轻 {int((d.old == 0).sum())}、年长 {int((d.old == 1).sum())}）；{info}")
r = fit(d, 'old'); lab = label(r, 0.10)
TXT.append('【P1 主判定】' + record('P1 Lewis old vs young (normalized)', r, info, lab))
TXT.append('   次要描述：' + record('P1b Lewis per decade (normalized)', fit(d, 'age10'), info))
TXT.append('   ' + record('S2 Lewis MYH-only index', fit(d, 'old', fib='fib_myh'), info, label(fit(d, 'old', fib='fib_myh'), 0.10)))
ps = pd.get_dummies(d.parent_study.astype(str), prefix='ps', drop_first=True).astype(float)
ps = ps.loc[:, [c for c in ps if ps[c].nunique() > 1]]
if ps.shape[1] and np.linalg.matrix_rank(np.column_stack([np.ones(len(d)), d.old, ps.values])) == 2 + ps.shape[1]:
    d3 = d.join(ps); r3 = fit(d3, 'old', cov=list(ps.columns)); TXT.append('   ' + record('S3 Lewis + parent_study', r3, info, label(r3, 0.10)))
else:
    TXT.append('   S3 跳过：来源试验与组别共线（或只有一个水平）')
    ROWS.append(dict(analysis='S3 Lewis + parent_study', label='跳过：共线'))
sc4, info4 = scores(Pn, thr=1.0); d4 = pre.join(sc4, how='inner'); r4 = fit(d4, 'old')
TXT.append('   ' + record('S4 Lewis proteins 100% present', r4, info4, label(r4, 0.10)))
R = pd.read_excel(os.path.join(YVO, '00_input__YvO_raw.xlsx'))
Pr = R.set_index(R.gene.astype(str))[[c for c in R.columns if c in pre.index]].apply(pd.to_numeric, errors='coerce')
Pr = log_align(Pr[~Pr.index.isin(['nan', ''])]); sc1, info1 = scores(Pr); d1 = pre.join(sc1, how='inner'); r1 = fit(d1, 'old')
TXT.append('   ' + record('S1 Lewis raw matrix (log2, median-aligned)', r1, info1, label(r1, 0.10)))

# ---------------- Kurochkina 2024 ----------------
titles = {}
for l in open(os.path.join(KUR, 'GSE343072_gsm_brief.txt'), encoding='utf-8'):
    m = re.match(r'^!Sample_title = (\S+?), (.+?), (\d+)-year-old (male|female)', l.strip())
    if m: titles[m.group(1)] = dict(age=float(m.group(3)), female=float(m.group(4) == 'female'))
def kkey(lbl):
    b = lbl.rsplit('_', 1)[0]; m = re.match(r'^(\d+)\.0\.v$', b)
    return f'IMBPV{m.group(1)}.0' if m else b
X = pd.read_excel(glob.glob(os.path.join(KUR, 'x', '*-s003.xlsx'))[0], header=None)
lab2 = X.iloc[1].astype(str).str.strip(); cols = [j for j, v in lab2.items() if re.match(r'^.+_(YH|YP|OP)$', v)]
genes = X.iloc[2:, 3].astype(str).str.split(';').str[0].str.strip()
Pk = X.iloc[2:, cols].apply(pd.to_numeric, errors='coerce'); Pk.columns = [lab2[j] for j in cols]; Pk.index = genes.values
Pk = log_align(Pk[~Pk.index.isin(['nan', ''])])
km = pd.DataFrame({'grp': [c.rsplit('_', 1)[1] for c in Pk.columns]}, index=Pk.columns)
km['age'] = [titles.get(kkey(c), {}).get('age', np.nan) for c in Pk.columns]; km['female'] = [titles.get(kkey(c), {}).get('female', np.nan) for c in Pk.columns]
km['age10'] = km.age / 10
pat = km[km.grp.isin(['YP', 'OP'])].index
scp, infop = scores(Pk[pat]); dp = km.loc[pat].join(scp)
TXT.append(f"[Kurochkina 读取] 样本 {dict(km.grp.value_counts())}；有年龄的患者 {int(dp.age.notna().sum())}（{dp.age.min():.0f}–{dp.age.max():.0f} 岁）；{infop}")
r2 = fit(dp, 'age10', cov=['female']); TXT.append('【P2 次要】' + record('P2 Kurochkina patients per decade', r2, infop, label(r2, 0.03) + '（临床人群次要证据）'))
sca, infoa = scores(Pk); da = km.join(sca)
for a, b, nm in [('OP', 'YH', 'OP vs YH (disease-confounded)'), ('YP', 'YH', 'YP vs YH (disease only)')]:
    dd = da[da.grp.isin([a, b])].assign(old=lambda x: (x.grp == a).astype(float))
    dd['female'] = dd.female.fillna(dd.female.mean())
    TXT.append('   描述 ' + record(f'Kurochkina {nm}', fit(dd, 'old', cov=['female']), infoa))

TXT.append('【对照（只作描述）】转录组层面掩盖比例约 0.2（v2 R1 确证集，已见数据）；GESTALT 转录组 Δ −0.021/10 岁（v1），GESTALT 蛋白 Δ −0.101/10 岁（v2 P2b）')
pd.DataFrame(ROWS).to_csv(os.path.join(RES, 'v3_results.tsv'), sep='\t', index=False)
d.to_csv(os.path.join(RES, 'v3_lewis_scores.tsv'), sep='\t'); dp.to_csv(os.path.join(RES, 'v3_kurochkina_patient_scores.tsv'), sep='\t')
open(os.path.join(RES, 'summary_v3.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n')
sha = [f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {os.path.basename(f)}" for f in sorted(glob.glob(os.path.join(RES, '*'))) if not f.endswith('_sha256.txt')]
open(os.path.join(RES, '_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(sha) + '\n')
sys.stdout.reconfigure(encoding='utf-8', errors='replace'); print('\n'.join(TXT))
