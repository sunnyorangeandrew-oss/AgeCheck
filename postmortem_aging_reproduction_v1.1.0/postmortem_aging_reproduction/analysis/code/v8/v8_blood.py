#!/usr/bin/env python3
"""v8：GTEx 全血衰老信号为什么与活人方向相反——血细胞组成能解释多少。
活体基准 Peters 2015 校正了血细胞计数；GTEx 分析通常不校正组成。用标志基因得分估计 8 类血细胞的相对含量，比较：
  H1 年龄+性别；H3 +Hardy+缺血时间+RIN；C1 H1+细胞得分；C3 H3+细胞得分。
用法：python -I v8_blood.py ；V8_SYNTH=目录 时读合成数据（自检用）。"""
import os, sys, glob, gzip, hashlib, pickle
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE)
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, 'v5'))
import aging_config as C
sys.path.insert(0, C.COMMON)
from v5_lib import zcols, ols_t
E = os.environ.get
DATA = os.environ.get('AGING_DATA', 'external_data'); RES = E('V8_RES', os.path.join(C.PROJ, 'results_v8')); os.makedirs(RES, exist_ok=True)
SYN = E('V8_SYNTH'); NB = int(E('V8_NBOOT', '200')); SEED = C.SEED
# 冻结的标志基因（规则第 2 节）；每类至少 3 个在表达基因中才计分
MARKERS = {
    'neutrophil': ['FCGR3B', 'CSF3R', 'CXCR2', 'FPR1', 'FPR2', 'MNDA', 'CMTM2', 'PROK2', 'MME', 'AQP9'],
    'T_cell': ['CD3D', 'CD3E', 'CD3G', 'CD2', 'CD247', 'LCK', 'CD6', 'CD28', 'TRAT1', 'CD5'],
    'naive_T': ['CCR7', 'LEF1', 'TCF7', 'CD27', 'NOSIP', 'LRRN3'],
    'B_cell': ['MS4A1', 'CD79A', 'CD79B', 'CD19', 'CD22', 'BANK1', 'FCRL1', 'PAX5'],
    'NK': ['GNLY', 'NKG7', 'KLRD1', 'KLRF1', 'PRF1', 'SH2D1B', 'GZMB'],
    'monocyte': ['CD14', 'CSF1R', 'FCN1', 'VCAN', 'CD68', 'LILRB2'],
    'erythroid': ['ALAS2', 'CA1', 'SLC4A1', 'EPB42', 'HBD', 'GYPA'],
    'platelet': ['PPBP', 'PF4', 'ITGA2B', 'GP9', 'TUBB1', 'GP1BB']}
ALLM = sorted({g for v in MARKERS.values() for g in v})

def zc(v): v = np.asarray(v, float); return (v - v.mean()) / v.std()
def cell_scores(Y, genes):
    S = {}
    for k, gs in MARKERS.items():
        ix = np.where(np.isin(genes, gs))[0]
        if len(ix) >= 3: S[k] = zc(Y[:, ix].mean(1))
    return pd.DataFrame(S)
def designs(m, S):
    one = np.ones(len(m)); base = [one, m.age10.values, m.female.values]
    hd = pd.get_dummies(m.hardy.astype(int).astype(str), prefix='h', drop_first=True).astype(float).values
    death = [hd, zc(m.isch), zc(m.rin)]; cells = [S.values]
    return {'H1': np.column_stack(base), 'H3': np.column_stack(base + death), 'C1': np.column_stack(base + cells), 'C3': np.column_stack(base + death + cells)}
def concord(t, genes, bz, keep):
    g = genes[keep]; tt = t[keep]; b = bz.reindex(g).values; ok = np.isfinite(b) & np.isfinite(tt)
    return stats.spearmanr(tt[ok], b[ok])[0]
def run_models(Y, m, genes, keep, bz):
    S = cell_scores(Y, genes); D = designs(m, S)
    T = {k: ols_t(Y, X)[2] for k, X in D.items()}
    return T, {k: concord(v, genes, bz, keep) for k, v in T.items()}, S

def load_blood():
    import geo
    META = os.path.join(DATA, 'gtex_v10_meta'); CNT = os.path.join(DATA, 'gtex_v10_counts')
    SA = pd.read_csv(os.path.join(META, 'GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt'), sep='\t', low_memory=False,
                     usecols=['SAMPID', 'SMTSD', 'SMAFRZE', 'SMTSISCH', 'SMRIN']).drop_duplicates('SAMPID').set_index('SAMPID')
    PH = pd.read_csv(os.path.join(META, 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt'), sep='\t').set_index('SUBJID')
    f = os.path.join(CNT, 'gene_reads_v10_whole_blood.gct.gz')
    for _try in range(3):                                              # 同 v5-2 / v7-1：读出 0 个基因时重读
        X = pd.read_csv(f, sep='\t', skiprows=2); sym = X['Description'].astype(str)
        X = X.drop(columns=[c for c in ['id', 'Name', 'Description'] if c in X.columns]); X.index = sym
        sa = SA.reindex(X.columns); X = X.loc[:, (sa.SMAFRZE == 'RNASEQ').values]
        subj = pd.Series(['-'.join(c.split('-')[:2]) for c in X.columns], index=X.columns); first = ~subj.duplicated()
        X = X.loc[:, first.values]; subj = subj[first.values]
        m = pd.DataFrame(index=X.columns); m['subj'] = subj.values; m['age10'] = (PH.loc[m.subj, 'AGE'].str[:2].astype(int).values + 5) / 10
        m['female'] = (PH.loc[m.subj, 'SEX'].values == 2).astype(float); m['hardy'] = PH.loc[m.subj, 'DTHHRDY'].values
        m['isch'] = SA.loc[m.index, 'SMTSISCH'].values; m['rin'] = SA.loc[m.index, 'SMRIN'].values
        m = m.dropna(subset=['age10', 'female', 'hardy', 'isch', 'rin']); X = X[m.index]
        X = X.groupby(level=0).sum(); cpm = X.div(X.sum()) * 1e6; X = X[(cpm >= 1).mean(1) >= 0.2]
        Y = zcols(geo.counts_to_logcpm(X).T.values); ok = np.isfinite(Y).all(0)
        if ok.sum() > 0: break
    return Y[:, ok], np.array(X.index)[ok], m
def peters():
    X = pd.read_excel(os.path.join(DATA, 'benchmarks', 'peters', 'x', 'ncomms9570-s2.xlsx'), sheet_name='Data.1', header=None)
    h = X.iloc[2].astype(str).tolist(); body = X.iloc[3:]
    jw = h.index('DISC: WB'); jz = next(j for j in range(jw, len(h)) if h[j] == 'Zscore'); jg = h.index('NEW-Gene-ID'); js = h.index('sign-DISC')
    z = pd.to_numeric(body.iloc[:, jz], errors='coerce')
    if not (z < 0).any(): z = z * body.iloc[:, js].astype(str).map(lambda s: -1.0 if s.strip().startswith('-') else 1.0)
    out = pd.Series(z.values, index=body.iloc[:, jg].astype(str).str.strip().values).dropna(); return out[~out.index.duplicated()]

if SYN:
    D0 = pickle.load(open(os.path.join(SYN, 'synth.pkl'), 'rb')); Y, genes, m, bz = D0['Y'], D0['genes'], D0['m'], D0['bench']
else:
    Y, genes, m = load_blood(); bz = peters()
keep = ~np.isin(genes, ALLM)                                           # 一致性计算不用标志基因本身
T, M1, S = run_models(Y, m, genes, keep, bz)
TXT = [f"全血：捐献者 {len(m)}，表达基因 {len(genes)}，计分细胞类型 {list(S.columns)}；与基准共有的非标志基因 {int(np.isin(genes[keep], bz.index).sum())}"]
TXT.append('M1（GTEx 年龄 t 与 Peters z 的 Spearman）：' + '；'.join(f'{k} {v:+.3f}' for k, v in M1.items()))
# 自助法：ΔM1
rng = np.random.default_rng(SEED); pairs = [('C1', 'H1'), ('H3', 'H1'), ('C3', 'H1'), ('C3', 'H3'), ('C3', 'C1')]; boot = {p: [] for p in pairs}
for _ in range(NB):
    idx = rng.integers(0, len(m), len(m)); _, Mb, _ = run_models(Y[idx], m.iloc[idx].reset_index(drop=True), genes, keep, bz)
    for a, b in pairs: boot[(a, b)].append(Mb[a] - Mb[b])
ROWS = []
for a, b in pairs:
    d = np.array(boot[(a, b)]); pt = M1[a] - M1[b]; d = d - d.mean() + pt; lo, hi = np.percentile(d, [2.5, 97.5])
    ROWS.append(dict(contrast=f'{a}-{b}', dM1=pt, lo95=lo, hi95=hi)); TXT.append(f"ΔM1 {a}−{b}：{pt:+.3f}（{lo:+.3f}, {hi:+.3f}）")
R = pd.DataFrame(ROWS); R.to_csv(os.path.join(RES, 'v8_concordance.tsv'), sep='\t', index=False)
pd.DataFrame([M1]).to_csv(os.path.join(RES, 'v8_M1.tsv'), sep='\t', index=False)
r = R.set_index('contrast')
c1 = r.loc['C1-H1']
main = ('支持：血细胞组成是 GTEx 血液衰老信号反向的主要途径' if (c1.lo95 > 0 and M1['C1'] > 0) else
        ('不支持' if c1.hi95 < 0 else '不确定'))
TXT.append(f"【v8 主判定】{main}（ΔM1 C1−H1 {c1.dM1:+.3f}，{c1.lo95:+.3f}, {c1.hi95:+.3f}；M1(C1) {M1['C1']:+.3f}）")
c33 = r.loc['C3-H3']; TXT.append(f"【次要】在已校正死法（H3）之外，组成仍有贡献：{'是' if c33.lo95 > 0 else ('否（变差）' if c33.hi95 < 0 else '不确定')}（ΔM1 C3−H3 {c33.dM1:+.3f}，{c33.lo95:+.3f}, {c33.hi95:+.3f}）")
# 机制描述：细胞得分 ~ 死法（呼吸机 对 快速死亡）与年龄
MR = []
s02 = np.isin(m.hardy.values, [0, 1, 2])
for k in S.columns:
    s = S[k].values
    Xd = np.column_stack([np.ones(s02.sum()), (m.hardy.values[s02] == 0).astype(float), m.age10.values[s02], m.female.values[s02]])
    bv, sev, tv, dfv = ols_t(s[s02][:, None], Xd)                    # 第 1 列 = 呼吸机（Hardy 0）对 快速死亡（Hardy 1–2）
    out = dict(cell=k, vent_vs_fast_beta=float(bv[0]), vent_vs_fast_t=float(tv[0]))
    for nm, X in designs(m, S).items():
        if nm in ('H1', 'H3'): b_, se_, t_, _ = ols_t(s[:, None], X); out[f'age_beta_{nm}'] = float(b_[0]); out[f'age_t_{nm}'] = float(t_[0])
    MR.append(out)
MRd = pd.DataFrame(MR); MRd.to_csv(os.path.join(RES, 'v8_cell_mechanism.tsv'), sep='\t', index=False)
for _, x in MRd.iterrows():
    TXT.append(f"[细胞 {x.cell}] 呼吸机 对 快速死亡 {x.vent_vs_fast_beta:+.2f} SD（t {x.vent_vs_fast_t:+.1f}）；每 10 岁 H1 {x.age_beta_H1:+.3f}（t {x.age_t_H1:+.1f}）→ H3 {x.age_beta_H3:+.3f}（t {x.age_t_H3:+.1f}）")
# 逐基因描述：H1→C3 的变化与“中性粒 − T 细胞”轴载荷的关系
if {'neutrophil', 'T_cell'} <= set(S.columns):
    axis = (S['neutrophil'] - S['T_cell']).values; load = np.array([stats.pearsonr(Y[:, j], axis)[0] for j in range(Y.shape[1])])
    dt = T['H1'] - T['C3']; ok = keep
    TXT.append(f"[逐基因] (t_H1 − t_C3) 与“中性粒−T 细胞”载荷的 Spearman ρ = {stats.spearmanr(dt[ok], load[ok])[0]:+.3f}；"
               f"Peters z 与该载荷的 ρ = {stats.spearmanr(bz.reindex(genes[ok]).values[np.isfinite(bz.reindex(genes[ok]).values)], load[ok][np.isfinite(bz.reindex(genes[ok]).values)])[0]:+.3f}")
open(os.path.join(RES, 'v8_summary.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n')
sha = [f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {os.path.basename(f)}" for f in sorted(glob.glob(os.path.join(RES, '*'))) if not f.endswith('_sha256.txt')]
open(os.path.join(RES, '_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(sha) + '\n')
sys.stdout.reconfigure(encoding='utf-8', errors='replace'); print('\n'.join(TXT))
