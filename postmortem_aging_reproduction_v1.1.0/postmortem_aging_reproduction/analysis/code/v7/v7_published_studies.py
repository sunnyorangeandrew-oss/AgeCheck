#!/usr/bin/env python3
"""v7：两项已发表 GTEx 衰老结论在死亡方式校正后会不会变。
  L  Stoeger 2022 Nature Aging：长转录本随年龄相对下降（基因长度与年龄效应的 Spearman ρ < 0）。
  M  Yamamoto 2022 Nat Commun：线粒体与翻译因子基因在各组织中协同下降（集合相对其他基因的秩 AUC）。
  P  Yamamoto 2022 逐基因年龄系数：被死亡方式校正翻转的基因，活体基准站哪边（同 v6 规则）。
用法：python -I v7_published_studies.py ；环境变量 V7_SYNTH=目录 时读合成数据（自检用）。"""
import os, sys, glob, gzip, hashlib, pickle
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE)
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, 'v5')); sys.path.append(os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'pydeps'))
import aging_config as C
sys.path.insert(0, C.COMMON)
from v5_lib import zcols, ols_t, bh
E = os.environ.get
DATA = os.environ.get('AGING_DATA', 'external_data'); CNT = os.path.join(DATA, 'gtex_v10_counts'); META = os.path.join(DATA, 'gtex_v10_meta'); ANN = os.path.join(DATA, 'annotation')
BEN = os.path.join(DATA, 'benchmarks'); RES = E('V7_RES', os.path.join(C.PROJ, 'results_v7')); os.makedirs(RES, exist_ok=True)
SYN = E('V7_SYNTH'); NB = int(E('V7_NBOOT', '100')); SEED = C.SEED; MIN_PAN = 200
BENCH_TIS = {'Whole Blood': 'Blood', 'Muscle - Skeletal': 'Muscle', 'Adipose - Subcutaneous': 'Adipose', 'Skin - Not Sun Exposed (Suprapubic)': 'Skin'}
THR_RHO, THR_AUC = -0.05, 0.60
TXT = []

def wilson(k, n):
    if n == 0: return np.nan, np.nan, np.nan
    p = k / n; z = 1.959964; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, c - h, c + h
def ratio_label(n1, n3, what):
    if n1 < 5: return f'未复现（不校正时只有 {n1} 个组织呈现{what}），不判定'
    r = n3 / n1
    return ('主要来自死亡方式' if r < 0.5 else ('校正后稳健' if r >= 0.8 else '部分减弱')) + f'（{n1} → {n3}，比值 {r:.2f}）'
def auc_low(t, inset):
    """集合基因的年龄 t 低于其他基因的概率（秩 AUC）；> 0.5 表示集合相对下降"""
    a, b = t[inset], t[~inset]
    if len(a) < 10: return np.nan
    U = stats.mannwhitneyu(b, a, alternative='two-sided').statistic; return U / (len(a) * len(b))
def zc(v): v = np.asarray(v, float); return (v - v.mean()) / v.std()

# ---------------- 年龄模型（读取与 v5 相同） ----------------
def fits(Y, m):
    """返回各模型的年龄 t：L1/L3 = 线性年龄 H1/H3（全部捐献者）；B1/B3 = 60–79 对 20–39 岁（Stoeger 设计）H1/H3；以及自由度"""
    out = {}; one = np.ones(len(m))
    def design(mm, expo, full):
        o = np.ones(len(mm)); X = [o, expo, mm.female.values]
        if full:
            X += [pd.get_dummies(mm.hardy.astype(int).astype(str), prefix='h', drop_first=True).astype(float).values, zc(mm.isch), zc(mm.rin)]
        return np.column_stack(X)
    for tag, full in (('1', False), ('3', True)):
        r = ols_t(Y, design(m, m.age10.values, full)); out['L' + tag], out['dfL' + tag] = r[2], r[3]
    sel = np.isin(m.age10.values, [2.5, 3.5, 6.5, 7.5])
    if (np.isin(m.age10.values, [2.5, 3.5]).sum() >= 30) and (np.isin(m.age10.values, [6.5, 7.5]).sum() >= 30):
        mm = m[sel]; old = (mm.age10.values >= 6.5).astype(float)
        for tag, full in (('1', False), ('3', True)):
            r = ols_t(Y[sel], design(mm, old, full)); out['B' + tag] = r[2]
    return out
def load_tissue(f, SA, PH):
    import geo
    for _try in range(3):                                              # 同 v5 修订 v5-2
        X = pd.read_csv(f, sep='\t', skiprows=2)
        if len(X) > 0: break
    sym = X['Description'].astype(str); X = X.drop(columns=[c for c in ['id', 'Name', 'Description'] if c in X.columns]); X.index = sym
    sa = SA.reindex(X.columns); X = X.loc[:, (sa.SMAFRZE == 'RNASEQ').values]
    subj = pd.Series(['-'.join(c.split('-')[:2]) for c in X.columns], index=X.columns); first = ~subj.duplicated()
    X = X.loc[:, first.values]; subj = subj[first.values]
    m = pd.DataFrame(index=X.columns); m['subj'] = subj.values; m['age10'] = (PH.loc[m.subj, 'AGE'].str[:2].astype(int).values + 5) / 10
    m['female'] = (PH.loc[m.subj, 'SEX'].values == 2).astype(float); m['hardy'] = PH.loc[m.subj, 'DTHHRDY'].values
    m['isch'] = SA.loc[m.index, 'SMTSISCH'].values; m['rin'] = SA.loc[m.index, 'SMRIN'].values
    m = m.dropna(subset=['age10', 'female', 'hardy', 'isch', 'rin']); X = X[m.index]
    X = X.groupby(level=0).sum(); cpm = X.div(X.sum()) * 1e6; X = X[(cpm >= 1).mean(1) >= 0.2]
    Y = zcols(geo.counts_to_logcpm(X).T.values); ok = np.isfinite(Y).all(0)
    return Y[:, ok], np.array(X.index)[ok], m

# ---------------- 注释、基准、已发表结果 ----------------
def annotations():
    tx = pd.read_csv(os.path.join(ANN, 'biomart_transcript_length.tsv'), sep='\t')
    tx.columns = ['gid', 'sym', 'gtype', 'tid', 'ttype', 'tlen']
    pc = tx[tx.gtype == 'protein_coding'].dropna(subset=['sym'])
    L = pc.groupby(['gid', 'sym']).tlen.median().reset_index()
    L = L[~L.sym.duplicated(keep=False)]                                 # 一个基因名对应多个基因的不用
    length = L.set_index('sym').tlen
    mito = set(pd.read_excel(os.path.join(ANN, 'Human.MitoCarta3.0.xls'), sheet_name='A Human MitoCarta3.0', engine='xlrd').Symbol.astype(str))
    trans = set(pd.read_csv(os.path.join(ANN, 'quickgo_translation_init_elong_term.tsv'), sep='\t').SYMBOL.astype(str))
    return length, mito, trans
def glass(fn):
    g = pd.read_csv(os.path.join(BEN, 'glass', 'x', fn), sep='\t').dropna(subset=['HGNC_symbol'])
    g['z'] = np.sign(g.Beta) * stats.norm.isf(np.clip(g.Pr.astype(float), 1e-300, 1) / 2)
    return g.sort_values('Pr').drop_duplicates('HGNC_symbol').set_index('HGNC_symbol').z
def peters():
    X = pd.read_excel(os.path.join(BEN, 'peters', 'x', 'ncomms9570-s2.xlsx'), sheet_name='Data.1', header=None)
    h = X.iloc[2].astype(str).tolist(); body = X.iloc[3:]
    jw = h.index('DISC: WB'); jz = next(j for j in range(jw, len(h)) if h[j] == 'Zscore'); jg = h.index('NEW-Gene-ID'); js = h.index('sign-DISC')
    z = pd.to_numeric(body.iloc[:, jz], errors='coerce')
    if not (z < 0).any(): z = z * body.iloc[:, js].astype(str).map(lambda s: -1.0 if s.strip().startswith('-') else 1.0)
    out = pd.Series(z.values, index=body.iloc[:, jg].astype(str).str.strip().values).dropna(); return out[~out.index.duplicated()]
def yamamoto():
    X = pd.read_excel(os.path.join(DATA, 'published_lists', 'yamamoto2022', 'x', 'multiSNP_results.xlsx'), usecols=['Tissue', 'gene', 'Age Coef'])
    X = X.dropna(subset=['gene']); X['coef'] = pd.to_numeric(X['Age Coef'], errors='coerce'); X = X[X.coef.notna() & (X.coef != 0)]
    X = X[~X.duplicated(['Tissue', 'gene'], keep=False)]
    return {t: g.set_index('gene').coef for t, g in X.groupby('Tissue')}
gslug = lambda s: s.replace(' - ', '_').replace(' (', '_').replace(')', '').replace(' ', '_')

# ---------------- 主体 ----------------
if SYN:
    D = pickle.load(open(os.path.join(SYN, 'synth.pkl'), 'rb')); length, mito, trans, BENCH, YAM = D['length'], D['mito'], D['trans'], D['bench'], D['yam']
    TISSUES = D['tissues']                                               # {组织: (Y, genes, m)}
    loader = lambda tis: TISSUES[tis]; tissue_list = list(TISSUES)
else:
    length, mito, trans = annotations()
    BENCH = {'Whole Blood': peters(), 'Muscle - Skeletal': pd.read_csv(os.path.join(C.PROJ, 'results_v5', 'muscle_benchmark_z.tsv'), sep='\t').set_index('gene').z,
             'Adipose - Subcutaneous': glass('gb-2013-14-7-r75-S3.TXT'), 'Skin - Not Sun Exposed (Suprapubic)': glass('gb-2013-14-7-r75-S2.TXT')}
    YAM = None                                                           # 40 MB，只在基准组织中需要时才读
    SA = pd.read_csv(os.path.join(META, 'GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt'), sep='\t', low_memory=False,
                     usecols=['SAMPID', 'SMTSD', 'SMAFRZE', 'SMTSISCH', 'SMRIN']).drop_duplicates('SAMPID').set_index('SAMPID')
    PH = pd.read_csv(os.path.join(META, 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt'), sep='\t').set_index('SUBJID')
    files = {}
    for f in sorted(glob.glob(os.path.join(CNT, 'gene_reads_v10_*.gct.gz'))):
        with gzip.open(f, 'rt') as h: h.readline(); h.readline(); hdr = h.readline().rstrip('\n').split('\t')
        sid = [c for c in hdr if c.startswith('GTEX-')][:1]
        if sid and sid[0] in SA.index: files[SA.at[sid[0], 'SMTSD']] = f
    def loader(tis):
        # 修订 v7-1（冻结后，只改运行方式）：与 v5-2 相同，读出 0 个基因时整体重读，最多 3 次（首轮 Pituitary 读出 0 个基因）
        for _try in range(3):
            Y, genes, m = load_tissue(files[tis], SA, PH)
            if len(genes) > 0: break
        return Y, genes, m
    tissue_list = sorted(files)
ONLY, MERGE = E('V7_ONLY'), E('V7_MERGE') == '1'                         # 运行方式：只算某一个组织（并行用，结果另存）；或只合并各组织结果
if ONLY: tissue_list = [ONLY]
if MERGE: tissue_list = []
PAN, PROWS, BROWS = [], [], []
for tis in tissue_list:
    Y, genes, m = loader(tis)
    if len(m) < MIN_PAN or len(genes) == 0: continue
    F = fits(Y, m); lg = np.array([length.get(g, np.nan) for g in genes]); hasL = np.isfinite(lg); llg = np.log10(np.where(hasL, lg, 1))
    pc = hasL                                                            # 长度与集合分析只用有长度的蛋白编码基因
    imito, itrans = np.isin(genes, list(mito)) & pc, np.isin(genes, list(trans)) & pc
    row = dict(tissue=tis, n=len(m), n_genes_pc=int(pc.sum()), rho_age_hardy=stats.spearmanr(m.age10, m.hardy)[0])
    for k in ('L1', 'L3', 'B1', 'B3'):
        if k in F:
            row['rhoLen_' + k] = stats.spearmanr(llg[pc], F[k][pc])[0]
            row['aucMito_' + k] = auc_low(F[k][pc], imito[pc]); row['aucTrans_' + k] = auc_low(F[k][pc], itrans[pc])
    # 描述：死亡方式本身的效应与长度的关系（Hardy 0–2 中，快速死亡 对 呼吸机）
    s02 = np.isin(m.hardy.values, [0, 1, 2])
    if s02.sum() >= 100:
        mm = m[s02]; Xd = np.column_stack([np.ones(len(mm)), np.isin(mm.hardy.values, [1, 2]).astype(float), mm.age10.values, mm.female.values, zc(mm.isch), zc(mm.rin)])
        td = ols_t(Y[s02], Xd)[2]; row['rhoLen_fastVsVent'] = stats.spearmanr(llg[pc], td[pc])[0]
        row['aucMito_fastVsVent'] = auc_low(-td[pc], imito[pc]); row['aucTrans_fastVsVent'] = auc_low(-td[pc], itrans[pc])   # > 0.5 = 集合在快速死亡者中更高（呼吸机者更低）
    if tis in BENCH:
        bz = BENCH[tis]; bi = np.array([g in bz.index for g in genes]) & pc; bzz = bz.reindex(genes[bi]).values
        row['rhoLen_bench'] = stats.spearmanr(llg[bi], bzz)[0]
        row['aucMito_bench'] = auc_low(bzz, imito[bi]); row['aucTrans_bench'] = auc_low(bzz, itrans[bi])
        # 捐献者自助法：Δρ_len（B3−B1）与 ΔAUC（L3−L1）
        rng = np.random.default_rng(SEED); dd = {'dRhoLen_B': [], 'dAucMito_L': [], 'dAucTrans_L': []}
        for _ in range(NB):
            idx = rng.integers(0, len(m), len(m)); Fb = fits(Y[idx], m.iloc[idx])
            if 'B1' in Fb: dd['dRhoLen_B'].append(stats.spearmanr(llg[pc], Fb['B3'][pc])[0] - stats.spearmanr(llg[pc], Fb['B1'][pc])[0])
            dd['dAucMito_L'].append(auc_low(Fb['L3'][pc], imito[pc]) - auc_low(Fb['L1'][pc], imito[pc]))
            dd['dAucTrans_L'].append(auc_low(Fb['L3'][pc], itrans[pc]) - auc_low(Fb['L1'][pc], itrans[pc]))
        pt = {'dRhoLen_B': row.get('rhoLen_B3', np.nan) - row.get('rhoLen_B1', np.nan), 'dAucMito_L': row['aucMito_L3'] - row['aucMito_L1'], 'dAucTrans_L': row['aucTrans_L3'] - row['aucTrans_L1']}
        for k, v in dd.items():
            v = np.array(v, float); v = v - np.nanmean(v) + pt[k] if len(v) else v         # 以点估计为中心（同 v5）
            row[k], row[k + '_lo'], row[k + '_hi'] = pt[k], *(np.nanpercentile(v, [2.5, 97.5]) if len(v) else (np.nan, np.nan))
        # P：Yamamoto 逐基因年龄系数（GTEx v8，未处理死亡方式）在 v10 中被死亡方式校正翻转的基因
        ytis = gslug(tis)
        if YAM is None: YAM = yamamoto()
        if ytis in YAM:
            T = pd.DataFrame({'L1': F['L1'], 'L3': F['L3']}, index=genes); T = T[~T.index.duplicated()]
            pub = np.sign(YAM[ytis]); G = pub.index.intersection(T.index); sp = pub[G]; s1, s3 = np.sign(T.loc[G, 'L1']), np.sign(T.loc[G, 'L3'])
            R = G[((s1 == sp) & (s3 != sp)).values]; Rb = R.intersection(bz.index)
            k = int((np.sign(bz[Rb]) == np.sign(T.loc[Rb, 'L3'])).sum()); p, lo, hi = wilson(k, len(Rb))
            Gb = G.intersection(bz.index)
            PROWS.append(dict(tissue=tis, n_pub_nonzero=len(pub), n_pub_in_v10=len(G), same_sign_H1=float((s1 == sp).mean()), same_sign_H3=float((s3 == sp).mean()),
                              n_reversed=len(R), frac_reversed=len(R) / len(G) if len(G) else np.nan, n_reversed_bench=len(Rb), p_bench_sides_H3=p, lo95=lo, hi95=hi,
                              label=('支持（活体站在校正后一侧）' if lo > 0.5 else ('相反（活体站在已发表一侧）' if hi < 0.5 else '不确定')) if len(Rb) else '无数据',
                              agree_bench_published=float((np.sign(bz[Gb]) == sp[Gb]).mean()) if len(Gb) else np.nan))
    PAN.append(row)
P = pd.DataFrame(PAN); PR = pd.DataFrame(PROWS)
if MERGE:
    rd = lambda pat: [pd.read_csv(f, sep='\t') for f in sorted(glob.glob(os.path.join(RES, pat))) if os.path.getsize(f) > 2]
    P = pd.concat(rd('v7_pantissue__*.tsv'), ignore_index=True); PR = pd.concat(rd('v7_yamamoto_genes__*.tsv') or [pd.DataFrame()], ignore_index=True)
suffix = ('__' + gslug(ONLY)) if ONLY else ''
P.to_csv(os.path.join(RES, f'v7_pantissue{suffix}.tsv'), sep='\t', index=False); PR.to_csv(os.path.join(RES, f'v7_yamamoto_genes{suffix}.tsv'), sep='\t', index=False)
if ONLY: sys.exit(0)

def summarize(P, PR):
    out = []
    q = P.dropna(subset=['rhoLen_B1', 'rhoLen_B3'])
    nB1, nB3 = int((q.rhoLen_B1 < THR_RHO).sum()), int((q.rhoLen_B3 < THR_RHO).sum())
    out.append(f"[L] Stoeger 设计（60–79 对 20–39 岁）{len(q)} 个组织：长度–年龄效应 ρ 中位数 H1 {q.rhoLen_B1.median():+.3f} → H3 {q.rhoLen_B3.median():+.3f}；ρ < {THR_RHO} 的组织 {nB1} → {nB3}")
    out.append('【L 判定】' + ratio_label(nB1, nB3, '长基因下降'))
    q2 = P.dropna(subset=['rhoLen_L1'])
    out.append(f"[L 敏感性：线性年龄] ρ 中位数 H1 {q2.rhoLen_L1.median():+.3f} → H3 {q2.rhoLen_L3.median():+.3f}；ρ < {THR_RHO} 的组织 {int((q2.rhoLen_L1 < THR_RHO).sum())} → {int((q2.rhoLen_L3 < THR_RHO).sum())}")
    if 'rhoLen_fastVsVent' in P: out.append(f"[L 描述] 快速死亡对呼吸机的效应与长度的 ρ 中位数 {P.rhoLen_fastVsVent.median():+.3f}（> 0 表示呼吸机组长基因更低）")
    for s, nm in (('Mito', '线粒体（MitoCarta3.0）'), ('Trans', '翻译（GO 起始/延伸/终止）')):
        a1, a3 = P['auc%s_L1' % s], P['auc%s_L3' % s]; n1, n3 = int((a1 > THR_AUC).sum()), int((a3 > THR_AUC).sum())
        out.append(f"[M] {nm}：相对下降 AUC 中位数 H1 {a1.median():.3f} → H3 {a3.median():.3f}；AUC > {THR_AUC} 的组织 {n1} → {n3}")
        out.append(f'【M 判定：{nm}】' + ratio_label(n1, n3, '协同下降'))
    for _, r in P.dropna(subset=['rhoLen_bench']).iterrows():
        out.append(f"[基准 {BENCH_TIS[r.tissue]}] 长度 ρ：活体 {r.rhoLen_bench:+.3f}，GTEx B1 {r.get('rhoLen_B1', np.nan):+.3f} → B3 {r.get('rhoLen_B3', np.nan):+.3f}（Δ {r.dRhoLen_B:+.3f}，{r.dRhoLen_B_lo:+.3f}, {r.dRhoLen_B_hi:+.3f}）；"
                   f"线粒体 AUC 活体 {r.aucMito_bench:.3f}，L1 {r.aucMito_L1:.3f} → L3 {r.aucMito_L3:.3f}；翻译 AUC 活体 {r.aucTrans_bench:.3f}，L1 {r.aucTrans_L1:.3f} → L3 {r.aucTrans_L3:.3f}")
    for _, r in PR.iterrows():
        out.append(f"[P {BENCH_TIS[r.tissue]}] Yamamoto 非零年龄系数基因 {r.n_pub_nonzero}，v10 可比 {r.n_pub_in_v10}；同向 H1 {r.same_sign_H1:.1%} → H3 {r.same_sign_H3:.1%}；"
                   f"被校正翻转 {r.n_reversed}（{r.frac_reversed:.1%}），有基准 {r.n_reversed_bench}：活体站在校正后一侧 {r.p_bench_sides_H3:.1%}（{r.lo95:.1%}–{r.hi95:.1%}）→ {r.label}；已发表方向与活体一致 {r.agree_bench_published:.1%}")
    pb = PR[PR.tissue == 'Whole Blood']
    out.append('【P 判定（全血）】' + (pb.label.iat[0] if len(pb) else '无数据'))
    return out
TXT += summarize(P, PR)
open(os.path.join(RES, 'v7_summary.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n')
sha = [f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {os.path.basename(f)}" for f in sorted(glob.glob(os.path.join(RES, '*'))) if not f.endswith('_sha256.txt')]
open(os.path.join(RES, '_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(sha) + '\n')
sys.stdout.reconfigure(encoding='utf-8', errors='replace'); print('\n'.join(TXT))
