#!/usr/bin/env python3
"""v9 第二、三部分。
  N：新增活体基准——肺（GSE71181，肺癌手术切除的非受累肺组织）与第二个皮下脂肪基准（GSE70353，METSIM 男性）；
     GTEx v10 肺、皮下脂肪的 H1–H6 一致性（同 v5），ΔM1 捐献者自助法；Yamamoto 逐基因翻转检验（同 v7 P）。
  R：肌肉组成伪影分类改用逐基因 DL 随机效应（连续年龄队列，v5 已算好的每 10 岁效应量与标准误）。
用法：python -I v9_bench_muscle.py ；V9_SYNTH=目录 时读合成数据（自检用）。"""
import os, sys, glob, gzip, hashlib, pickle
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE)
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, 'v5')); sys.path.append(os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'pydeps'))
import aging_config as C
sys.path.insert(0, C.COMMON)
from v5_lib import zcols, ols_t, top_pcs, bh, classify
E = os.environ.get
DATA = os.environ.get('AGING_DATA', 'external_data'); G2 = os.path.join(DATA, 'benchmarks', 'geo2'); RES = E('V9_RES', os.path.join(C.PROJ, 'results_v9')); os.makedirs(RES, exist_ok=True)
SYN = E('V9_SYNTH'); NB = int(E('V9_NBOOT', '200')); SEED = C.SEED; TXT = []
def zc(v): v = np.asarray(v, float); return (v - v.mean()) / v.std()

# ---------------- N1：活体基准 z ----------------
def bench_from_geo(gse, gpl, age_col, extra):
    """series matrix → 基因 × 样本（log2，探针取平均表达最高者）；基因 ~ 年龄/10 + 协变量，返回年龄 z（t 转 z）"""
    import geo
    meta, expr = geo.parse_series_matrix(os.path.join(G2, gse, f'{gse}_series_matrix.txt.gz'))
    X = geo.collapse(geo.to_log2(expr), geo.platform_map(gpl, G2))
    meta = meta.loc[X.columns]; age = pd.to_numeric(meta[age_col], errors='coerce'); ok = age.notna()
    cols = [np.ones(ok.sum()), age[ok].values / 10]
    for c in extra:
        d = pd.get_dummies(meta.loc[ok, c].astype(str), drop_first=True).astype(float).values
        if d.shape[1]: cols.append(d)
    Xd = np.column_stack(cols); Xe = X.loc[:, ok.values]
    Xe = Xe[Xe.notna().all(1)]; Xe = Xe[Xe.mean(1) >= Xe.mean(1).quantile(0.25)]       # 去掉表达最低的 1/4
    Y = zcols(Xe.T.values); good = np.isfinite(Y).all(0); b, se, t, df = ols_t(Y[:, good], Xd)
    z = np.sign(t) * stats.norm.isf(np.clip(2 * stats.t.sf(np.abs(t), df), 1e-300, 1) / 2)
    return pd.Series(z, index=Xe.index[good]), int(ok.sum())

# ---------------- N2：GTEx（与 v5 完全相同的读取与模型） ----------------
def load_gtex(tissue):
    import geo
    META = os.path.join(DATA, 'gtex_v10_meta'); CNT = os.path.join(DATA, 'gtex_v10_counts')
    SA = pd.read_csv(os.path.join(META, 'GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt'), sep='\t', low_memory=False,
                     usecols=['SAMPID', 'SMTSD', 'SMAFRZE', 'SMTSISCH', 'SMRIN']).drop_duplicates('SAMPID').set_index('SAMPID')
    PH = pd.read_csv(os.path.join(META, 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt'), sep='\t').set_index('SUBJID')
    for f in sorted(glob.glob(os.path.join(CNT, 'gene_reads_v10_*.gct.gz'))):
        with gzip.open(f, 'rt') as h: h.readline(); h.readline(); hdr = h.readline().rstrip('\n').split('\t')
        sid = [c for c in hdr if c.startswith('GTEX-')][:1]
        if sid and sid[0] in SA.index and SA.at[sid[0], 'SMTSD'] == tissue: break
    for _try in range(3):                                              # 同 v5-2：读出 0 个基因时重读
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
    return Y[:, ok], np.array(X.index)[ok], m.reset_index(drop=True)
def handling_t(Yb, mb):
    one = np.ones(len(mb)); out = {}; base = [one, mb.age10.values, mb.female.values]
    hd = pd.get_dummies(mb.hardy.astype(int).astype(str), prefix='h', drop_first=True).astype(float).values
    out['H1'] = ols_t(Yb, np.column_stack(base))[2]; out['H2'] = ols_t(Yb, np.column_stack(base + [hd]))[2]
    out['H3'] = ols_t(Yb, np.column_stack(base + [hd, zc(mb.isch), zc(mb.rin)]))[2]
    for k, sel in [('H4', mb.hardy.values == 0), ('H5', np.isin(mb.hardy.values, [1, 2]))]:
        out[k] = ols_t(Yb[sel], np.column_stack([one[sel], mb.age10.values[sel], mb.female.values[sel]]))[2] if sel.sum() >= 30 else np.full(Yb.shape[1], np.nan)
    out['H6'] = ols_t(Yb, np.column_stack(base + [top_pcs(Yb - Yb.mean(0), 15)]))[2]
    return out
def m1(t, genes, bz):
    s = pd.Series(t, index=genes); s = s[~s.index.duplicated()]; g = s.index.intersection(bz.index)
    ok = np.isfinite(s[g].values) & np.isfinite(bz[g].values); return stats.spearmanr(s[g].values[ok], bz[g].values[ok])[0], int(ok.sum())
def concordance(Y, genes, m, bz, label):
    full = handling_t(Y, m); base = {k: m1(v, genes, bz) for k, v in full.items()}
    rng = np.random.default_rng(SEED); boot = {k: [] for k in full}
    for _ in range(NB):
        idx = rng.integers(0, len(m), len(m)); bt = handling_t(Y[idx], m.iloc[idx].reset_index(drop=True))
        for k, v in bt.items(): boot[k].append(m1(v, genes, bz)[0])
    rows = []; b1 = np.array(boot['H1'])
    for k in full:
        pt = base[k][0] - base['H1'][0]; d = np.array(boot[k]) - b1; d = d - np.nanmean(d) + pt
        lo, hi = (np.nanpercentile(d, [2.5, 97.5]) if k != 'H1' else (np.nan, np.nan))
        lab = '' if k == 'H1' else ('改善' if lo > 0 else ('变差' if hi < 0 else '无差别'))
        rows.append(dict(benchmark=label, handling=k, n_donors=len(m), n_genes=base[k][1], M1=base[k][0], dM1=pt, lo95=lo, hi95=hi, label=lab))
    return rows, full

# ---------------- 主体 N ----------------
if SYN:
    D = pickle.load(open(os.path.join(SYN, 'synth.pkl'), 'rb')); NSETS = D['nsets']; BT = D['btable']; YAM = D['yam']
else:
    lung, nl = bench_from_geo('GSE71181', 'GPL10558', 'age at diagnosis (years)', ['gender', 'batch'])
    metsim, nm = bench_from_geo('GSE70353', 'GPL13667', 'age', [])
    TXT.append(f'[基准] 肺 GSE71181：{nl} 人、{len(lung)} 个基因；METSIM 脂肪 GSE70353：{nm} 人、{len(metsim)} 个基因')
    NSETS = {'Lung': [('肺 GSE71181', lung)], 'Adipose - Subcutaneous': [('脂肪 METSIM GSE70353', metsim)]}
    BT = pd.read_csv(os.path.join(C.PROJ, 'results_v5', 'B_gene_table.tsv'), sep='\t', index_col=0); YAM = None
ROWS, PROWS = [], []
for tis, benches in NSETS.items():
    Y, genes, m = (D['gtex'][tis] if SYN else load_gtex(tis))
    for label, bz in benches:
        rows, full = concordance(Y, genes, m, bz, label); ROWS += rows
        TXT.append(f'[{tis} × {label}] 捐献者 {len(m)}，共同基因 {rows[0]["n_genes"]}：' + '；'.join(
            f"{r['handling']} {r['M1']:+.3f}" + ('' if r['handling'] == 'H1' else f" Δ{r['dM1']:+.3f}（{r['lo95']:+.3f}, {r['hi95']:+.3f}）{r['label']}") for r in rows))
        # Yamamoto 逐基因翻转检验（同 v7 P）
        if YAM is None and not SYN:
            Yx = pd.read_excel(os.path.join(DATA, 'published_lists', 'yamamoto2022', 'x', 'multiSNP_results.xlsx'), usecols=['Tissue', 'gene', 'Age Coef']).dropna(subset=['gene'])
            Yx['coef'] = pd.to_numeric(Yx['Age Coef'], errors='coerce'); Yx = Yx[Yx.coef.notna() & (Yx.coef != 0)]; Yx = Yx[~Yx.duplicated(['Tissue', 'gene'], keep=False)]
            YAM = {t: g.set_index('gene').coef for t, g in Yx.groupby('Tissue')}
        yt = tis.replace(' - ', '_').replace(' ', '_')
        if yt in YAM:
            T = pd.DataFrame({'L1': full['H1'], 'L3': full['H3']}, index=genes); T = T[~T.index.duplicated()]
            pub = np.sign(YAM[yt]); G = pub.index.intersection(T.index); sp = pub[G]; s1, s3 = np.sign(T.loc[G, 'L1']), np.sign(T.loc[G, 'L3'])
            R = G[((s1 == sp) & (s3 != sp)).values]; Rb = R.intersection(bz.index); k = int((np.sign(bz[Rb]) == np.sign(T.loc[Rb, 'L3'])).sum()); n = len(Rb)
            p = k / n if n else np.nan; z = 1.959964; dd = 1 + z * z / max(n, 1); cc = (p + z * z / (2 * max(n, 1))) / dd; hh = z * np.sqrt(p * (1 - p) / max(n, 1) + z * z / (4 * max(n, 1) ** 2)) / dd
            lab = ('支持（活体站在校正后一侧）' if cc - hh > 0.5 else ('相反（活体站在已发表一侧）' if cc + hh < 0.5 else '不确定')) if n else '无数据'
            PROWS.append(dict(tissue=tis, benchmark=label, n_pub=len(G), n_reversed=len(R), frac_reversed=len(R) / max(len(G), 1), n_reversed_bench=n, p_bench_sides_H3=p, lo95=cc - hh, hi95=cc + hh, label=lab))
            TXT.append(f"[Yamamoto 翻转 {tis} × {label}] 被校正翻转 {len(R)}（{len(R) / max(len(G), 1):.1%}），有基准 {n}：活体站在校正后一侧 {p:.1%}（{cc - hh:.1%}–{cc + hh:.1%}）→ {lab}")
pd.DataFrame(ROWS).to_csv(os.path.join(RES, 'v9_new_benchmarks.tsv'), sep='\t', index=False); pd.DataFrame(PROWS).to_csv(os.path.join(RES, 'v9_yamamoto_flip.tsv'), sep='\t', index=False)
lungrow = [r for r in ROWS if r['benchmark'].startswith('肺') and r['handling'] == 'H3']
TXT.append('【N 判定：肺 H3 对 H1】' + (lungrow[0]['label'] if lungrow else '无数据'))

# ---------------- R：随机效应重分类 ----------------
nt = BT[~BT.is_marker.astype(bool)].copy()
for a in ('A0', 'A1'):
    z = nt[f'beta_{a}_per_decade'] / nt[f'se_{a}']; nt[f'zRE_{a}'] = z; nt[f'qRE_{a}'] = bh(2 * stats.norm.sf(np.abs(z.values)))
ok = nt[['zRE_A0', 'zRE_A1']].notna().all(1); nt = nt[ok]
nt['class_RE'] = classify(nt.zRE_A0.values, nt.zRE_A1.values, nt.qRE_A0.values, nt.qRE_A1.values)
ct = pd.crosstab(nt['class'], nt['class_RE']); ct.to_csv(os.path.join(RES, 'v9_RE_vs_stouffer_crosstab.tsv'), sep='\t')
nt[['beta_A0_per_decade', 'se_A0', 'beta_A1_per_decade', 'se_A1', 'zRE_A0', 'zRE_A1', 'qRE_A0', 'qRE_A1', 'class', 'class_RE', 'is_oxphos']].to_csv(os.path.join(RES, 'v9_muscle_gene_table_RE.tsv'), sep='\t')
cnt = nt.class_RE.value_counts().to_dict(); art_s = nt['class'] == 'composition_artefact'; art_r = nt.class_RE == 'composition_artefact'
keep_frac = float((art_s & art_r).sum() / max(art_r.sum(), 1)); retain = float((art_s & art_r).sum() / max(art_s.sum(), 1))
TXT.append(f"[R] 随机效应分类（{len(nt)} 个基因）：{cnt}；随机效应伪影 {int(art_r.sum())} 个中 {keep_frac:.1%} 也是 Stouffer 伪影；Stouffer 伪影 {int(art_s.sum())} 个中 {retain:.1%} 在随机效应下仍为伪影")
if not SYN:
    sf = pd.read_csv(os.path.join(C.PROJ, 'results_v5', 'B2_trappe_slow_minus_fast.tsv'), sep='\t', index_col=0).iloc[:, 0]
    shift = nt.zRE_A0 - nt.zRE_A1; cg = shift.index.intersection(sf.index); rho, pr = stats.spearmanr(shift[cg], sf[cg])
    TXT.append(f"[R B-2] 随机效应组成偏移量与单纤维慢肌−快肌差 ρ = {rho:+.3f}（p = {pr:.2g}，{len(cg)} 个基因）；随机效应伪影基因的慢肌−快肌差中位数 {sf.reindex(nt.index[art_r]).median():+.2f}，其他基因 {sf.reindex(nt.index[~art_r]).median():+.2f}")
    TXT.append(f"[R] PRKAG3：Stouffer {nt.loc['PRKAG3', 'class'] if 'PRKAG3' in nt.index else '缺'} → 随机效应 {nt.loc['PRKAG3', 'class_RE'] if 'PRKAG3' in nt.index else '缺'}；"
               f"OXPHOS 随机效应分类 {nt[nt.is_oxphos.astype(bool)].class_RE.value_counts().to_dict()}")
lab_r = '伪影分类稳健' if (art_r.sum() > 0 and keep_frac >= 0.5) else '伪影分类不稳健'
TXT.append(f'【R 判定】{lab_r}（随机效应伪影中与 Stouffer 一致的比例 {keep_frac:.1%}，界值 50%）')
open(os.path.join(RES, 'v9_summary.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n')
sha = [f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {os.path.basename(f)}" for f in sorted(glob.glob(os.path.join(RES, '*'))) if not f.endswith('_sha256.txt')]
open(os.path.join(RES, '_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(sha) + '\n')
sys.stdout.reconfigure(encoding='utf-8', errors='replace'); print('\n'.join(TXT))
