#!/usr/bin/env python3
"""v6：已发表 GTEx 衰老基因（Yang 2015 Sci Rep，GTEx v3，未处理死亡方式）在 GTEx v10 中经死亡方式校正（H3）后会改变多少，
以及改变的方向是否更接近活体基准。用法：python -I v6_published.py
环境变量 V6_SYNTH=目录 时改读合成数据（自检用）。"""
import os, sys, re, glob, gzip, hashlib
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE)
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, 'v5')); sys.path.append(os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'pydeps'))
import aging_config as C
sys.path.insert(0, C.COMMON)
from v5_lib import zcols, ols_t, bh
E = os.environ.get
PUB = E('V6_PUB', os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'published_lists')); CNT = os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_counts'); META = os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_meta')
BEN = os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'benchmarks'); RES = E('V6_RES', os.path.join(C.PROJ, 'results_v6')); os.makedirs(RES, exist_ok=True)
SYN = E('V6_SYNTH')
# 已发表组织 → GTEx v10 组织（规则 2.2）
MAP = {'Blood': 'Whole Blood', 'Muscle': 'Muscle - Skeletal', 'Adipose': 'Adipose - Subcutaneous', 'Skin': 'Skin - Sun Exposed (Lower leg)'}
PRIMARY = 'Blood'
TXT, ROWS, TERMS = [], [], []

def wilson(k, n):
    if n == 0: return np.nan, np.nan, np.nan
    p = k / n; z = 1.959964; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, c - h, c + h
def label(lo, hi):
    return '支持（活体站在校正后一侧）' if lo > 0.5 else ('相反（活体站在已发表一侧）' if hi < 0.5 else '不确定')

# ---------------- 已发表结果 ----------------
def yang_s1():
    """Yang 2015 Supplementary Data S1：每个基因 × 9 个组织的 Age Coef / p-value / FDR"""
    X = pd.read_excel(os.path.join(PUB, 'yang2015', 'x', 'srep15145-s2.xls'), header=None, engine='xlrd')
    tis_row, hdr_row = X.iloc[4].tolist(), X.iloc[5].astype(str).tolist(); body = X.iloc[6:]
    sym = body.iloc[:, hdr_row.index('Gene Symbol')].astype(str).str.strip(); out = {}
    for j, t in enumerate(tis_row):
        if not isinstance(t, str) or not t.strip(): continue
        t = t.strip(); k = max(i for i in range(j + 1) if hdr_row[i].strip() == 'Age Coef')   # 组织名写在三列的中间一列上方
        assert hdr_row[k + 2].strip() == 'FDR', (t, k)
        coef = pd.to_numeric(body.iloc[:, k], errors='coerce'); fdr = pd.to_numeric(body.iloc[:, k + 2], errors='coerce')
        d = pd.DataFrame({'gene': sym.values, 'coef': coef.values, 'fdr': fdr.values}).dropna()
        d = d[(d.gene != 'nan') & (d.gene != 'NULL')]
        d = d.reindex(d.fdr.sort_values().index).drop_duplicates('gene')        # 同名基因取 FDR 最小的一行
        out[t] = d.set_index('gene')
    return out
def yang_terms():
    """Yang 2015 Supplementary Data S3（文件 s4）：各组织上调 / 下调基因的 DAVID 富集条目"""
    f = os.path.join(PUB, 'yang2015', 'x', 'srep15145-s4.xls'); rows = []
    for sh, X in pd.read_excel(f, sheet_name=None, header=None, engine='xlrd').items():
        X = X.astype(object)
        for i in range(len(X)):
            for j in range(X.shape[1]):
                v = X.iat[i, j]
                if isinstance(v, str) and re.search(r':\s*(Up|Down)-regulated', v):
                    tis = v.split(':')[0].strip(); dirn = 1 if 'Up' in v else -1
                    h = i + 1
                    while h < len(X) and str(X.iat[h, j]).strip() != 'Category': h += 1
                    if h >= len(X): continue
                    cols = [str(X.iat[h, j + k]).strip() for k in range(13) if j + k < X.shape[1]]
                    r = h + 1
                    while r < len(X) and isinstance(X.iat[r, j], str) and X.iat[r, j].strip():
                        rec = {cols[k]: X.iat[r, j + k] for k in range(len(cols))}
                        rows.append(dict(tissue=tis, direction=dirn, term=str(rec.get('Term')), benjamini=pd.to_numeric(rec.get('Benjamini'), errors='coerce'),
                                         genes=[g.strip().upper() for g in str(rec.get('Genes')).split(',') if g.strip()]))
                        r += 1
    return pd.DataFrame(rows)

# ---------------- 活体基准（与 v5 相同） ----------------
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

# ---------------- GTEx v10：H1 / H3（与 v5 完全相同的读取与模型） ----------------
def gtex_t(tissue):
    SA = pd.read_csv(os.path.join(META, 'GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt'), sep='\t', low_memory=False,
                     usecols=['SAMPID', 'SMTSD', 'SMAFRZE', 'SMTSISCH', 'SMRIN']).drop_duplicates('SAMPID').set_index('SAMPID')
    PH = pd.read_csv(os.path.join(META, 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt'), sep='\t').set_index('SUBJID')
    import geo
    for f in sorted(glob.glob(os.path.join(CNT, 'gene_reads_v10_*.gct.gz'))):
        with gzip.open(f, 'rt') as h: h.readline(); h.readline(); hdr = h.readline().rstrip('\n').split('\t')
        sid = [c for c in hdr if c.startswith('GTEX-')][:1]
        if sid and sid[0] in SA.index and SA.at[sid[0], 'SMTSD'] == tissue: break
    else: raise FileNotFoundError(tissue)
    for _try in range(3):                                              # 同 v5 修订 v5-2：偶发读出 0 个基因时重读
        X = pd.read_csv(f, sep='\t', skiprows=2); sym = X['Description'].astype(str)
        X = X.drop(columns=[c for c in ['id', 'Name', 'Description'] if c in X.columns]); X.index = sym
        if len(X) > 0: break
    sa = SA.reindex(X.columns); X = X.loc[:, (sa.SMAFRZE == 'RNASEQ').values]
    subj = pd.Series(['-'.join(c.split('-')[:2]) for c in X.columns], index=X.columns); first = ~subj.duplicated()
    X = X.loc[:, first.values]; subj = subj[first.values]
    m = pd.DataFrame(index=X.columns); m['subj'] = subj.values; m['age10'] = (PH.loc[m.subj, 'AGE'].str[:2].astype(int).values + 5) / 10
    m['female'] = (PH.loc[m.subj, 'SEX'].values == 2).astype(float); m['hardy'] = PH.loc[m.subj, 'DTHHRDY'].values
    m['isch'] = SA.loc[m.index, 'SMTSISCH'].values; m['rin'] = SA.loc[m.index, 'SMRIN'].values
    m = m.dropna(subset=['age10', 'female', 'hardy', 'isch', 'rin']); X = X[m.index]
    X = X.groupby(level=0).sum(); cpm = X.div(X.sum()) * 1e6; X = X[(cpm >= 1).mean(1) >= 0.2]
    Y = zcols(geo.counts_to_logcpm(X).T.values); ok = np.isfinite(Y).all(0); Y = Y[:, ok]; genes = np.array(X.index)[ok]
    return model_t(Y, m), genes, len(m)
def zc(v): v = np.asarray(v, float); return (v - v.mean()) / v.std()
def model_t(Y, m):
    one = np.ones(len(m)); base = [one, m.age10.values, m.female.values]
    hd = pd.get_dummies(m.hardy.astype(int).astype(str), prefix='h', drop_first=True).astype(float).values
    r1 = ols_t(Y, np.column_stack(base)); r3 = ols_t(Y, np.column_stack(base + [hd, zc(m.isch), zc(m.rin)]))
    return {'H1': r1[2], 'H3': r3[2], 'df1': r1[3], 'df3': r3[3]}

# ---------------- 主体 ----------------
if SYN:
    import pickle; D = pickle.load(open(os.path.join(SYN, 'synth.pkl'), 'rb'))
    PUBT, BENCH, TERMDF = D['pub'], D['bench'], D['terms']; GT = D['gtex']          # GT[tissue] = (t dict, genes, n)
else:
    PUBT = yang_s1(); TERMDF = yang_terms()
    BENCH = {'Blood': peters(), 'Muscle': pd.read_csv(os.path.join(C.PROJ, 'results_v5', 'muscle_benchmark_z.tsv'), sep='\t').set_index('gene').z,
             'Adipose': glass('gb-2013-14-7-r75-S3.TXT'), 'Skin': glass('gb-2013-14-7-r75-S2.TXT')}
    GT = {}
TXT.append(f"已发表表中的组织：{sorted(PUBT)}；富集条目 {len(TERMDF)} 条")
for ptis, gtis in MAP.items():
    if ptis not in PUBT: TXT.append(f'[{ptis}] 已发表表中缺失'); continue
    t, genes, n = GT[ptis] if SYN else gtex_t(gtis)
    T = pd.DataFrame({'H1': t['H1'], 'H3': t['H3']}, index=genes); T = T[~T.index.duplicated()]
    T['q1'] = bh(2 * stats.t.sf(np.abs(T.H1), t['df1'])); T['q3'] = bh(2 * stats.t.sf(np.abs(T.H3), t['df3']))
    P = PUBT[ptis]; pub = P[P.fdr < 0.05]; s_pub = np.sign(pub.coef)
    G = pub.index.intersection(T.index); sp = s_pub[G]; tt = T.loc[G]; bz = BENCH[ptis]
    s1, s3 = np.sign(tt.H1), np.sign(tt.H3)
    rep1 = float(((tt.q1 < 0.05) & (s1 == sp)).mean()); rep3 = float(((tt.q3 < 0.05) & (s3 == sp)).mean())
    same1, same3 = float((s1 == sp).mean()), float((s3 == sp).mean())
    flip3sig = float(((tt.q3 < 0.05) & (s3 != sp)).mean())
    # 主检验：已发表方向 = v10 H1 方向、但与 v10 H3 方向相反的基因（被死法校正翻转），活体基准站在哪一边
    R = G[((s1 == sp) & (s3 != sp)).values]; Rb = R.intersection(bz.index)
    k = int((np.sign(bz[Rb]) == np.sign(T.loc[Rb, 'H3'])).sum()); p, lo, hi = wilson(k, len(Rb))
    Rs = Rb[(T.loc[Rb, 'q3'] < 0.05).values]; ks = int((np.sign(bz[Rs]) == np.sign(T.loc[Rs, 'H3'])).sum()); ps, los, his = wilson(ks, len(Rs))
    # 描述：整张已发表名单与活体的方向一致率；同样长度的 v10 H1 / H3 名单的一致率
    Gb = G.intersection(bz.index); a_pub = float((np.sign(bz[Gb]) == sp[Gb]).mean()) if len(Gb) else np.nan
    U = P.index.intersection(T.index).intersection(bz.index); N = len(Gb)
    def topagree(col):
        if N == 0: return np.nan
        top = T.loc[U, col].abs().sort_values(ascending=False).index[:N]; return float((np.sign(bz[top]) == np.sign(T.loc[top, col])).mean())
    a1, a3 = topagree('H1'), topagree('H3')
    ROWS.append(dict(published_tissue=ptis, gtex_tissue=gtis, n_donors_v10=n, n_pub_sig=len(pub), n_pub_up=int((s_pub > 0).sum()), n_pub_down=int((s_pub < 0).sum()),
                     n_pub_in_v10=len(G), replicated_H1=rep1, replicated_H3=rep3, same_sign_H1=same1, same_sign_H3=same3, flipped_sig_H3=flip3sig,
                     n_reversed_by_H3=len(R), frac_reversed_by_H3=len(R) / len(G) if len(G) else np.nan, n_reversed_in_bench=len(Rb),
                     p_bench_sides_H3=p, lo95=lo, hi95=hi, label=label(lo, hi) if len(Rb) else '无数据',
                     n_reversed_sigH3_in_bench=len(Rs), p_bench_sides_H3_sigH3=ps, lo95_sigH3=los, hi95_sigH3=his,
                     agree_bench_published=a_pub, agree_bench_topN_v10H1=a1, agree_bench_topN_v10H3=a3, N_topN=N))
    TXT.append(f"[{ptis} → {gtis}] 已发表年龄基因 {len(pub)}（上 {int((s_pub>0).sum())}/下 {int((s_pub<0).sum())}），v10 中可比 {len(G)}；"
               f"v10 复现（FDR<0.05 同向）H1 {rep1:.1%} → H3 {rep3:.1%}；同向 H1 {same1:.1%} → H3 {same3:.1%}；H3 显著反向 {flip3sig:.1%}；"
               f"被死法校正翻转 {len(R)}（{(len(R)/len(G) if len(G) else np.nan):.1%}），其中有基准 {len(Rb)}：活体站在校正后一侧 {p:.1%}（{lo:.1%}–{hi:.1%}）→ {label(lo, hi) if len(Rb) else '无数据'}；"
               f"仅 H3 显著者 {len(Rs)}：{ps:.1%}；名单与活体方向一致率：已发表 {a_pub:.1%}，同长度 v10 H1 {a1:.1%}，v10 H3 {a3:.1%}")
    # 通路层面：已发表富集条目（Benjamini<0.05）在 v10 中的平均 t 方向
    for _, r in TERMDF[(TERMDF.tissue.str.lower() == ptis.lower()) & (TERMDF.benjamini < 0.05)].iterrows():
        gi = [g for g in r.genes if g in T.index]
        if len(gi) < 3: continue
        m1, m3 = float(T.loc[gi, 'H1'].mean()), float(T.loc[gi, 'H3'].mean()); gb = [g for g in gi if g in bz.index]
        TERMS.append(dict(tissue=ptis, direction=r.direction, term=r.term, benjamini=r.benjamini, n_genes=len(gi), mean_t_H1=m1, mean_t_H3=m3,
                          kept_H1=np.sign(m1) == r.direction, kept_H3=np.sign(m3) == r.direction,
                          mean_bench_z=float(bz[gb].mean()) if len(gb) >= 3 else np.nan))
R_ = pd.DataFrame(ROWS); R_.to_csv(os.path.join(RES, 'v6_published_genes.tsv'), sep='\t', index=False)
TT = pd.DataFrame(TERMS); TT.to_csv(os.path.join(RES, 'v6_published_terms.tsv'), sep='\t', index=False)
if len(TT):
    for ptis, g in TT.groupby('tissue'):
        bb = g.dropna(subset=['mean_bench_z'])
        TXT.append(f"[通路 {ptis}] 已发表富集条目 {len(g)}：方向保留 H1 {g.kept_H1.mean():.1%} → H3 {g.kept_H3.mean():.1%}；"
                   f"有基准的条目 {len(bb)} 中，活体方向与已发表一致 {(np.sign(bb.mean_bench_z) == bb.direction).mean() if len(bb) else np.nan:.1%}")
pr = R_[R_.published_tissue == PRIMARY]
TXT.append(f"【v6 主判定（{PRIMARY}）】" + (pr.label.iat[0] if len(pr) else '无数据'))
open(os.path.join(RES, 'v6_summary.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n')
sha = [f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {os.path.basename(f)}" for f in sorted(glob.glob(os.path.join(RES, '*'))) if not f.endswith('_sha256.txt')]
open(os.path.join(RES, '_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(sha) + '\n')
sys.stdout.reconfigure(encoding='utf-8', errors='replace'); print('\n'.join(TXT))
