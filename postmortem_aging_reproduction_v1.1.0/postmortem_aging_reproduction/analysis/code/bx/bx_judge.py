"""活人基准扩充 第 6 步：rules_benchmark_addition.md的检验 1（同组织基准间一致性）与检验 2（新基准判断 GTEx 校正死亡方式是否有益）。
GTEx 读取、H1–H6、一致性 M1、按捐献者重抽 200 次、区间以点估计为中心——与 v5 / v9 相同（函数沿用 v9_bench_muscle.py；
唯一增加：某组织或子集全为一种性别时去掉性别列以免设计矩阵奇异，两性都有时结果与原函数逐位相同）。随机种子同 aging_config.SEED。
同一组织的多个基准共用同一组重抽样本。用法：python -I bx_judge.py；BX_SYNTH=1 时用合成数据自检。"""
import os, sys, glob, gzip, hashlib
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); PROJ = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(PROJ, '..', 'common')); sys.path.insert(0, os.path.join(PROJ, 'code', 'v5')); sys.path.insert(0, os.path.join(PROJ, 'code'))
from v5_lib import zcols, ols_t, top_pcs
RES = os.path.join(PROJ, 'results_bx'); DATA = os.environ.get('AGING_DATA', 'external_data'); BEN = os.path.join(DATA, 'benchmarks')
NB = int(os.environ.get('BX_NBOOT', '200')); SEED = 20261028; SYN = os.environ.get('BX_SYNTH')
def zc(v): v = np.asarray(v, float); return (v - v.mean()) / v.std()

# ---------- 已有基准（与 v5 / v9 相同的读取） ----------
def glass(fn):
    g = pd.read_csv(os.path.join(BEN, 'glass', 'x', fn), sep='\t'); g = g.dropna(subset=['HGNC_symbol'])
    g['z'] = np.sign(g.Beta) * stats.norm.isf(np.clip(g.Pr.astype(float), 1e-300, 1) / 2)
    return g.sort_values('Pr').drop_duplicates('HGNC_symbol').set_index('HGNC_symbol').z
def peters():
    X = pd.read_excel(os.path.join(BEN, 'peters', 'x', 'ncomms9570-s2.xlsx'), sheet_name='Data.1', header=None)
    h = X.iloc[2].astype(str).tolist(); body = X.iloc[3:]
    jw = h.index('DISC: WB'); jz = next(j for j in range(jw, len(h)) if h[j] == 'Zscore'); jg = h.index('NEW-Gene-ID'); js = h.index('sign-DISC')
    z = pd.to_numeric(body.iloc[:, jz], errors='coerce')
    if not (z < 0).any(): z = z * body.iloc[:, js].astype(str).map(lambda s: -1.0 if s.strip().startswith('-') else 1.0)
    out = pd.Series(z.values, index=body.iloc[:, jg].astype(str).str.strip().values).dropna()
    return out[~out.index.duplicated()]
def metsim():
    import geo
    G2 = os.path.join(BEN, 'geo2'); meta, expr = geo.parse_series_matrix(os.path.join(G2, 'GSE70353', 'GSE70353_series_matrix.txt.gz'))
    X = geo.collapse(geo.to_log2(expr), geo.platform_map('GPL13667', G2)); meta = meta.loc[X.columns]
    age = pd.to_numeric(meta['age'], errors='coerce'); ok = age.notna(); Xe = X.loc[:, ok.values]
    Xe = Xe[Xe.notna().all(1)]; Xe = Xe[Xe.mean(1) >= Xe.mean(1).quantile(0.25)]
    Y = zcols(Xe.T.values); good = np.isfinite(Y).all(0); b, se, t, df = ols_t(Y[:, good], np.column_stack([np.ones(ok.sum()), age[ok].values / 10]))
    return pd.Series(np.sign(t) * stats.norm.isf(np.clip(2 * stats.t.sf(np.abs(t), df), 1e-300, 1) / 2), index=Xe.index[good])
def newb(name): return pd.read_csv(os.path.join(RES, f'bench_{name}.tsv'), sep='\t').set_index('gene').z

# ---------- GTEx（与 v9 load_gtex / handling_t / m1 逐字相同） ----------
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
    else: raise RuntimeError('no GTEx file for ' + tissue)
    for _try in range(3):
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
    if mb.female.std() == 0: base = [one, mb.age10.values]                   # 单一性别组织（如乳腺以女性为主时仍保留；全为一种性别时去掉性别列）
    hd = pd.get_dummies(mb.hardy.astype(int).astype(str), prefix='h', drop_first=True).astype(float).values
    out['H1'] = ols_t(Yb, np.column_stack(base))[2]; out['H2'] = ols_t(Yb, np.column_stack(base + [hd]))[2]
    out['H3'] = ols_t(Yb, np.column_stack(base + [hd, zc(mb.isch), zc(mb.rin)]))[2]
    for k, sel in [('H4', mb.hardy.values == 0), ('H5', np.isin(mb.hardy.values, [1, 2]))]:
        bs = [one[sel], mb.age10.values[sel]] + ([mb.female.values[sel]] if mb.female.values[sel].std() > 0 else [])
        out[k] = ols_t(Yb[sel], np.column_stack(bs))[2] if sel.sum() >= 30 else np.full(Yb.shape[1], np.nan)
    out['H6'] = ols_t(Yb, np.column_stack(base + [top_pcs(Yb - Yb.mean(0), 15)]))[2]
    return out
def m1(t, genes, bz):
    s = pd.Series(t, index=genes); s = s[~s.index.duplicated()]; g = s.index.intersection(bz.index)
    ok = np.isfinite(s[g].values) & np.isfinite(bz[g].values); return stats.spearmanr(s[g].values[ok], bz[g].values[ok])[0], int(ok.sum())
def concordance_multi(Y, genes, m, benches, tissue):
    full = handling_t(Y, m); base = {lab: {k: m1(v, genes, bz) for k, v in full.items()} for lab, bz in benches}
    rng = np.random.default_rng(SEED); boot = {lab: {k: [] for k in full} for lab, _ in benches}
    for _ in range(NB):
        idx = rng.integers(0, len(m), len(m)); bt = handling_t(Y[idx], m.iloc[idx].reset_index(drop=True))
        for lab, bz in benches:
            for k, v in bt.items(): boot[lab][k].append(m1(v, genes, bz)[0])
    rows = []
    for lab, _ in benches:
        b1 = np.array(boot[lab]['H1'])
        for k in full:
            pt = base[lab][k][0] - base[lab]['H1'][0]; d = np.array(boot[lab][k]) - b1; d = d - np.nanmean(d) + pt
            lo, hi = (np.nanpercentile(d, [2.5, 97.5]) if k != 'H1' else (np.nan, np.nan))
            lab_ = '' if k == 'H1' else ('改善' if lo > 0 else ('变差' if hi < 0 else '无差别'))
            rows.append(dict(tissue=tissue, benchmark=lab, handling=k, n_donors=len(m), n_genes=base[lab][k][1], M1=base[lab][k][0], dM1=pt, lo95=lo, hi95=hi, label=lab_))
    return rows

if __name__ == '__main__':
    TXT = []
    if SYN:   # 合成数据自检：死亡方式与年龄混杂且影响表达 → H3 应优于 H1；无混杂 → 无差别
        rng = np.random.default_rng(1); n, p = 400, 600; genes = np.array([f'g{i}' for i in range(p)])
        age = rng.uniform(2, 8, n); hardy = np.where(rng.uniform(size=n) < 1 / (1 + np.exp(age - 5)), 0, 2)
        beta = rng.normal(0, 1, p); gam = rng.normal(0, 1, p)
        for conf in (True, False):
            Yr = np.outer(age, beta) * 0.15 + (np.outer(hardy == 0, gam) * 1.0 if conf else 0) + rng.normal(0, 1, (n, p))
            m = pd.DataFrame(dict(age10=age, female=rng.integers(0, 2, n).astype(float), hardy=hardy, isch=rng.normal(size=n), rin=rng.normal(size=n)))
            bz = pd.Series(beta, index=genes); NB = 50
            r = pd.DataFrame(concordance_multi(zcols(Yr), genes, m, [('synth', bz)], 'synth'))
            lab = r[r.handling == 'H3'].label.iloc[0]; TXT.append(f'[自检] 混杂={conf}：H1 M1 {r.M1.iloc[0]:+.3f}，H3 {r[r.handling=="H3"].M1.iloc[0]:+.3f} → {lab}')
            sys.stdout.reconfigure(encoding='utf-8'); print(TXT[-1], r[['handling', 'M1', 'dM1', 'lo95', 'hi95']].round(3).to_string(), flush=True)
            d3 = r[r.handling == 'H3'].dM1.iloc[0]   # 无混杂时校正只因功效损失小幅变差（v9 已记录），要求 |ΔM1| < 0.05
            assert (lab == '改善') if conf else (abs(d3) < 0.05), (lab, d3)
        TXT.append('BX_JUDGE_SELFTEST_OK'); print('\n'.join(TXT)); sys.exit(0)
    # ---------- 检验 1：同组织基准间一致性 ----------
    B = {'Peters 全血': peters(), 'TwinsUK 脂肪': glass('gb-2013-14-7-r75-S3.TXT'), 'TwinsUK 皮肤': glass('gb-2013-14-7-r75-S2.TXT'), 'METSIM 脂肪': metsim()}
    for f in sorted(glob.glob(os.path.join(RES, 'bench_*.tsv'))):
        nm = os.path.basename(f)[6:-4]
        if nm != 'summary': B[nm] = newb(nm)
    PAIRS = [('Peters 全血', 'blood_GSE53195'), ('Peters 全血', 'blood_GSE58137'), ('Peters 全血', 'pbmc_GSE65907'), ('Peters 全血', 'mono_GSE56045'),
             ('blood_GSE53195', 'blood_GSE58137'), ('blood_GSE53195', 'pbmc_GSE65907'), ('blood_GSE53195', 'mono_GSE56045'),
             ('blood_GSE58137', 'pbmc_GSE65907'), ('blood_GSE58137', 'mono_GSE56045'), ('pbmc_GSE65907', 'mono_GSE56045'),
             ('TwinsUK 脂肪', 'adipose_GSE95674'), ('METSIM 脂肪', 'adipose_GSE95674'), ('TwinsUK 脂肪', 'METSIM 脂肪'),
             ('TwinsUK 皮肤', 'skin_EMTAB8995'), ('breast_GSE164641', 'breast_GSE205725'),
             ('colon_GSE193677', 'colon_GSE161023_nocrc'), ('colon_GSE193677', 'colon_GSE161023_all')]
    R1 = []
    for a, b in PAIRS:
        if a in B and b in B:
            g = B[a].index.intersection(B[b].index); r = stats.spearmanr(B[a][g], B[b][g])[0]
            R1.append(dict(a=a, b=b, n_genes=len(g), rho=r, flag='基准间一致性低' if r < 0.1 else ''))
    pd.DataFrame(R1).to_csv(os.path.join(RES, 'test1_between_benchmarks.tsv'), sep='\t', index=False)
    TXT += ['【检验 1：同组织基准间一致性】'] + [f"  {r['a']} × {r['b']}：ρ = {r['rho']:+.3f}（{r['n_genes']} 个基因）{r['flag']}" for r in R1]
    # ---------- 检验 2：GTEx H1–H6 对新基准 ----------
    PLAN = [('Whole Blood', ['Peters 全血', 'blood_GSE53195', 'blood_GSE58137', 'pbmc_GSE65907', 'mono_GSE56045']),
            ('Colon - Transverse', ['colon_GSE193677', 'colon_GSE161023_nocrc', 'colon_GSE161023_all']),
            ('Colon - Sigmoid', ['colon_GSE193677', 'colon_GSE161023_nocrc', 'colon_GSE161023_all']),
            ('Small Intestine - Terminal Ileum', ['ileum_GSE193677']),
            ('Breast - Mammary Tissue', ['breast_GSE164641', 'breast_GSE205725']),
            ('Adipose - Subcutaneous', ['TwinsUK 脂肪', 'METSIM 脂肪', 'adipose_GSE95674']),
            ('Skin - Not Sun Exposed (Suprapubic)', ['TwinsUK 皮肤', 'skin_EMTAB8995']),
            ('Skin - Sun Exposed (Lower leg)', ['TwinsUK 皮肤', 'skin_EMTAB8995'])]
    ROWS = []
    for tis, labs in PLAN:
        benches = [(l, B[l]) for l in labs if l in B]
        if not benches: continue
        Y, genes, m = load_gtex(tis); rows = concordance_multi(Y, genes, m, benches, tis); ROWS += rows
        pd.DataFrame(ROWS).to_csv(os.path.join(RES, 'test2_gtex_handling.tsv'), sep='\t', index=False)
        for lab in [l for l, _ in benches]:
            rr = [r for r in rows if r['benchmark'] == lab]
            TXT.append(f'[{tis} × {lab}] 捐献者 {rr[0]["n_donors"]}，共同基因 {rr[0]["n_genes"]}：' + '；'.join(
                f"{r['handling']} {r['M1']:+.3f}" + ('' if r['handling'] == 'H1' else f" Δ{r['dM1']:+.3f}（{r['lo95']:+.3f}, {r['hi95']:+.3f}）{r['label']}") for r in rr))
        print(TXT[-1], flush=True)
    D2 = pd.DataFrame(ROWS); h3 = D2[(D2.handling == 'H3')]
    wb = h3[(h3.tissue == 'Whole Blood') & h3.benchmark.isin(['blood_GSE53195', 'blood_GSE58137'])]
    rep = '血液结论得到独立重复' if ((wb.label == '改善').any() and not (wb.label == '变差').any()) else '血液结论未得到独立重复'
    TXT.append(f'【总判定·血液重复】{rep}（新全血基准 H3：' + '，'.join(f"{r.benchmark} {r.label}" for r in wb.itertuples()) + '）')
    for t in ('Colon - Transverse', 'Colon - Sigmoid', 'Small Intestine - Terminal Ileum', 'Breast - Mammary Tissue'):
        s = h3[h3.tissue == t]
        if len(s): TXT.append(f'【新组织·{t}】' + '，'.join(f"{r.benchmark} {r.label}" for r in s.itertuples()))
    open(os.path.join(RES, 'bx_summary.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n')
    sha = [f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {os.path.basename(f)}" for f in sorted(glob.glob(os.path.join(RES, '*'))) if not f.endswith('_sha256.txt')]
    open(os.path.join(RES, '_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(sha) + '\n')
    sys.stdout.reconfigure(encoding='utf-8', errors='replace'); print('\n'.join(TXT))
