#!/usr/bin/env python3
"""v4（探索性）：E1 GTEx 死亡方式与衰老斜率的稳健性（v8）+ v10 新增捐献者方向核对；E2 GESTALT 同一批人 mRNA–蛋白掩盖量配对比较。
规则见《rules_v4.md》。用法：python -I v4_explore.py（路径可用环境变量改，供合成数据测试）"""
import os, sys, glob, hashlib, collections
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE)
import aging_config as C
sys.path.insert(0, C.COMMON)
import scores as S, geo
E = os.environ.get
GT8 = E('V4_GTEX8_PROC', os.path.join(C.PROJ, 'processed', 'GTEx.tsv'))
GT8_ATTR = E('V4_GTEX8_ATTR', C.GTEX['samples'])
V10 = E('V4_V10_DIR', os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_meta'))
RNA = E('V4_GESTALT_RNA', os.path.join(C.PROJ, 'processed', 'GSE164471.tsv'))
PROT = E('V4_GESTALT_PROT', os.path.join(C.PROJ, 'processed_v2', 'GESTALT_protein.tsv'))
RES = E('V4_RES', os.path.join(C.PROJ, 'results_v4')); os.makedirs(RES, exist_ok=True)
z = lambda s: (s - s.mean()) / s.std()
TXT, ROWS = [], []

def ols(d, y, xs):
    X = np.column_stack([np.ones(len(d))] + [d[x].values.astype(float) for x in xs]); Y = d[y].values
    b, *_ = np.linalg.lstsq(X, Y, rcond=None); r = Y - X @ b; df = len(Y) - X.shape[1]
    V = (r @ r / df) * np.linalg.pinv(X.T @ X); return b, V, xs
def slope_parts(b, V, xs):
    i, j = xs.index('age10') + 1, xs.index('axf') + 1
    vent = b[i]; fast = b[i] + b[j]; se_v = np.sqrt(V[i, i]); se_f = np.sqrt(V[i, i] + V[j, j] + 2 * V[i, j]); se_x = np.sqrt(V[j, j])
    return dict(slope_vent=vent, slope_vent_lo=vent - 1.96 * se_v, slope_vent_hi=vent + 1.96 * se_v, slope_fast=fast, slope_fast_lo=fast - 1.96 * se_f,
                slope_fast_hi=fast + 1.96 * se_f, interaction=b[j], inter_lo=b[j] - 1.96 * se_x, inter_hi=b[j] + 1.96 * se_x)

# ---------------- E1a：GTEx v8 ----------------
g = pd.read_csv(GT8, sep='\t', index_col=0)
at = pd.read_csv(GT8_ATTR, sep='\t', usecols=['SAMPID', 'SMRIN', 'SMCENTER'], low_memory=False).set_index('SAMPID')
g = g.join(at, how='left')
desc = g.groupby('hardy').agg(n=('OXPHOS', 'size'), oxphos_mean=('OXPHOS', 'mean'), age_median=('age', 'median'), pct_age60plus=('age', lambda a: (a >= 60).mean()))
desc.to_csv(os.path.join(RES, 'E1a_hardy_description.tsv'), sep='\t')
TXT.append('[E1a 描述] 各 Hardy 级别：' + '; '.join(f"Hardy {int(h)}: n={int(r.n)} OXPHOS均值={r.oxphos_mean:+.2f} 年龄中位={r.age_median:.0f} 60岁以上={r.pct_age60plus:.0%}" for h, r in desc.iterrows()))
d0 = g[g.hardy.isin([0, 1, 2])].copy()
d0['fast'] = d0.hardy.isin([1, 2]).astype(float); d0['age10'] = d0.age / 10; d0['y'] = z(d0.OXPHOS); d0['f'] = z(d0.fiber); d0['axf'] = d0.age10 * d0.fast
cen = pd.get_dummies(d0.SMCENTER.astype(str), prefix='c', drop_first=True).astype(float); d0 = d0.join(cen)
SETS = {'(a) sex': [], '(b) +ischaemic': ['SMTSISCH'], '(c) +RIN': ['SMRIN'], '(d) +centre': list(cen.columns), '(e) all': ['SMTSISCH', 'SMRIN'] + list(cen.columns)}
for nm, cov in SETS.items():
    for fib in (False, True):
        xs = ['age10', 'fast', 'axf', 'female'] + cov + (['f'] if fib else [])
        dd = d0.dropna(subset=['y'] + xs); b, V, xs_ = ols(dd, 'y', xs); r = slope_parts(b, V, xs_)
        r.update(analysis='E1a GTEx v8', covariates=nm + (' + fibre' if fib else ''), n=len(dd), n_fast=int(dd.fast.sum())); ROWS.append(r)
        TXT.append(f"[E1a] {r['covariates']:24s} n={len(dd)}：快速死亡斜率 {r['slope_fast']:+.3f} ({r['slope_fast_lo']:+.3f}, {r['slope_fast_hi']:+.3f})；"
                   f"呼吸机斜率 {r['slope_vent']:+.3f} ({r['slope_vent_lo']:+.3f}, {r['slope_vent_hi']:+.3f})；交互 {r['interaction']:+.3f} ({r['inter_lo']:+.3f}, {r['inter_hi']:+.3f})")

# ---------------- E1b：GTEx v10 新增捐献者 ----------------
s10 = pd.read_csv(os.path.join(V10, 'GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt'), sep='\t', low_memory=False, usecols=['SAMPID', 'SMTSD', 'SMAFRZE'])
p10 = pd.read_csv(os.path.join(V10, 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt'), sep='\t').set_index('SUBJID')
v8ids = set(pd.read_csv(GT8_ATTR, sep='\t', usecols=['SAMPID', 'SMTSD', 'SMAFRZE'], low_memory=False).query("SMTSD == 'Muscle - Skeletal' and SMAFRZE == 'RNASEQ'").SAMPID)
subj = lambda i: '-'.join(i.split('-')[:2])
v8subj = {subj(i) for i in v8ids}
X = pd.read_csv(os.path.join(V10, 'gene_reads_v10_muscle_skeletal.gct.gz'), sep='\t', skiprows=2)
sym = X['Description']; X = X.drop(columns=[c for c in ['id', 'Name', 'Description'] if c in X.columns]).set_index(sym)
cnt = X.groupby(level=0).sum(); lc = geo.counts_to_logcpm(cnt)
sc, nox = S.set_score(lc, S.gene_sets(lc.index)['OXPHOS']); fi, _ = S.fiber_index(lc)
new = [c for c in lc.columns if subj(c) not in v8subj]
first = {}
for c in new: first.setdefault(subj(c), c)
n10 = pd.DataFrame({'sample': list(first.values())}, index=list(first.keys()))
n10['age'] = p10.loc[n10.index, 'AGE'].str[:2].astype(int).values + 5; n10['female'] = (p10.loc[n10.index, 'SEX'].values == 2).astype(float)
n10['hardy'] = p10.loc[n10.index, 'DTHHRDY'].values; n10['ox'] = sc.reindex(n10['sample']).values; n10['fib'] = fi.reindex(n10['sample']).values
n10 = n10.dropna(subset=['ox']); n10['y'] = z(n10.ox); n10['age10'] = n10.age / 10
n10.to_csv(os.path.join(RES, 'E1b_v10_new_donors.tsv'), sep='\t')
hd = pd.get_dummies(n10.hardy.astype('Int64').astype(str), prefix='h', drop_first=True).astype(float); nn = n10.join(hd)
b, V, xs = ols(nn.dropna(subset=['hardy']), 'y', ['age10', 'female'] + list(hd.columns)); i = 1
E1b = dict(n=len(nn), slope_all=b[i], slope_all_se=np.sqrt(V[i, i]))
for lab, m in [('fast', n10.hardy.isin([1, 2])), ('vent', n10.hardy.eq(0))]:
    dd = n10[m].copy(); dd['y'] = z(dd.ox); bb, VV, _ = ols(dd, 'y', ['age10'])
    E1b[f'n_{lab}'] = len(dd); E1b[f'slope_{lab}'] = bb[1]; E1b[f'slope_{lab}_se'] = np.sqrt(VV[1, 1])
E1b['direction'] = '方向一致' if (E1b['slope_fast'] < 0 and E1b['slope_fast'] < E1b['slope_vent']) else '方向不一致'
ROWS.append(dict(analysis='E1b GTEx v10 new donors', **E1b))
TXT.append(f"[E1b v10 新捐献者] 全体 n={E1b['n']}（校正性别与 Hardy）斜率 {E1b['slope_all']:+.3f}±{E1b['slope_all_se']:.3f}；快速死亡 n={E1b['n_fast']} 斜率 {E1b['slope_fast']:+.3f}±{E1b['slope_fast_se']:.3f}；"
           f"呼吸机 n={E1b['n_vent']} 斜率 {E1b['slope_vent']:+.3f}±{E1b['slope_vent_se']:.3f} → {E1b['direction']}（只作方向核对，n 太小）")

# ---------------- E2：GESTALT mRNA–蛋白配对 ----------------
r = pd.read_csv(RNA, sep='\t', index_col=0); r = r[r['main'].astype(str).str.lower().isin(['true', '1', '1.0'])] if 'main' in r else r
p = pd.read_csv(PROT, sep='\t', index_col=0)
r['key'] = list(zip(r.age.astype(int), r.female.astype(int))); p['key'] = list(zip(p.age.astype(int), p.female.astype(int)))
cr, cp = collections.Counter(r.key), collections.Counter(p.key); keys = [k for k in cr if cr[k] == 1 and cp.get(k) == 1]
M = pd.DataFrame({'age': [k[0] for k in keys], 'female': [float(k[1]) for k in keys],
                  'ox_m': [r.loc[r.key == k, 'OXPHOS'].iat[0] for k in keys], 'f_m': [r.loc[r.key == k, 'fiber'].iat[0] for k in keys],
                  'ox_p': [p.loc[p.key == k, 'OXPHOS_prot'].iat[0] for k in keys], 'f_p': [p.loc[p.key == k, 'fiber_prot'].iat[0] for k in keys]}).dropna()
M.to_csv(os.path.join(RES, 'E2_gestalt_paired.tsv'), sep='\t', index=False)
A = M.age.values / 10; F = M.female.values
def deltas(i):
    out = []
    for oy, fy in (('ox_m', 'f_m'), ('ox_p', 'f_p')):
        Y = z(M[oy].iloc[i]).values; Fi = z(M[fy].iloc[i]).values; X0 = np.column_stack([np.ones(len(i)), A[i], F[i]]); X1 = np.column_stack([X0, Fi])
        a0 = np.linalg.lstsq(X0, Y, rcond=None)[0][1]; a1 = np.linalg.lstsq(X1, Y, rcond=None)[0][1]; out += [a0, a1, a1 - a0]
    return out
full = deltas(np.arange(len(M))); rng = np.random.default_rng(C.SEED); bs = np.array([deltas(rng.integers(0, len(M), len(M))) for _ in range(2000)])
diff = bs[:, 5] - bs[:, 2]
E2 = dict(analysis='E2 GESTALT paired', n=len(M), A0_mRNA=full[0], A1_mRNA=full[1], delta_mRNA=full[2], delta_mRNA_lo=np.percentile(bs[:, 2], 2.5), delta_mRNA_hi=np.percentile(bs[:, 2], 97.5),
          A0_prot=full[3], A1_prot=full[4], delta_prot=full[5], delta_prot_lo=np.percentile(bs[:, 5], 2.5), delta_prot_hi=np.percentile(bs[:, 5], 97.5),
          diff_prot_minus_mRNA=full[5] - full[2], diff_lo=np.percentile(diff, 2.5), diff_hi=np.percentile(diff, 97.5),
          mask_frac_mRNA=full[2] / full[1] if full[1] else np.nan, mask_frac_prot=full[5] / full[4] if full[4] else np.nan,
          r_fibre_mRNA_prot=np.corrcoef(M.f_m, M.f_p)[0, 1], r_oxphos_mRNA_prot=np.corrcoef(M.ox_m, M.ox_p)[0, 1])
ROWS.append(E2)
TXT.append(f"[E2 GESTALT 配对 n={E2['n']}] mRNA：A0 {E2['A0_mRNA']:+.3f} → A1 {E2['A1_mRNA']:+.3f}，Δ {E2['delta_mRNA']:+.3f} ({E2['delta_mRNA_lo']:+.3f}, {E2['delta_mRNA_hi']:+.3f})；"
           f"蛋白：A0 {E2['A0_prot']:+.3f} → A1 {E2['A1_prot']:+.3f}，Δ {E2['delta_prot']:+.3f} ({E2['delta_prot_lo']:+.3f}, {E2['delta_prot_hi']:+.3f})；"
           f"Δ蛋白−ΔmRNA = {E2['diff_prot_minus_mRNA']:+.3f} ({E2['diff_lo']:+.3f}, {E2['diff_hi']:+.3f})；纤维指数 mRNA–蛋白相关 r={E2['r_fibre_mRNA_prot']:.2f}，OXPHOS r={E2['r_oxphos_mRNA_prot']:.2f}")
pd.DataFrame(ROWS).to_csv(os.path.join(RES, 'v4_results.tsv'), sep='\t', index=False)
open(os.path.join(RES, 'summary_v4.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n')
sha = [f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {os.path.basename(f)}" for f in sorted(glob.glob(os.path.join(RES, '*'))) if not f.endswith('_sha256.txt')]
open(os.path.join(RES, '_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(sha) + '\n')
sys.stdout.reconfigure(encoding='utf-8', errors='replace'); print('\n'.join(TXT))
