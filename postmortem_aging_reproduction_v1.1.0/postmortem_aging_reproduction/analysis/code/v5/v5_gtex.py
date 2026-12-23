#!/usr/bin/env python3
"""v5 A 部分：GTEx v10 中不同死亡方式处理（H1–H6）下的逐基因年龄 t 值，与活体基准（肌肉自建、Glass 皮肤/脂肪、Peters 血液）的一致性；
捐献者自助法求 ΔM1；以及泛组织描述（H1 对 H3）。需要先运行 v5_muscle.py（产生肌肉基准）。用法：python -I v5_gtex.py"""
import os, sys, glob, re
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE); sys.path.insert(0, HERE)
import aging_config as C
sys.path.insert(0, C.COMMON)
import scores as S, geo
from v5_lib import zcols, ols_t, top_pcs, bh
E = os.environ.get
CNT = E('V5_GTEX_COUNTS', os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_counts')); META = E('V5_GTEX_META', os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_meta'))
BEN = E('V5_BENCH', os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'benchmarks')); RES = E('V5_RES', os.path.join(C.PROJ, 'results_v5')); os.makedirs(RES, exist_ok=True)
NB = int(E('V5_NBOOT', '200')); MIN_PAN = int(E('V5_MIN_PAN', '200'))
TXT, ROWS, PAN = [], [], []

# ---------------- 基准 ----------------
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
BENCH = {'Muscle - Skeletal': pd.read_csv(os.path.join(RES, 'muscle_benchmark_z.tsv'), sep='\t').set_index('gene').z,
         'Adipose - Subcutaneous': glass('gb-2013-14-7-r75-S3.TXT'), 'Skin - Not Sun Exposed (Suprapubic)': glass('gb-2013-14-7-r75-S2.TXT'),
         'Skin - Sun Exposed (Lower leg)': glass('gb-2013-14-7-r75-S2.TXT'), 'Whole Blood': peters()}
MAIN4 = ['Muscle - Skeletal', 'Adipose - Subcutaneous', 'Skin - Not Sun Exposed (Suprapubic)', 'Whole Blood']

# ---------------- GTEx ----------------
SA = pd.read_csv(os.path.join(META, 'GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt'), sep='\t', low_memory=False,
                 usecols=['SAMPID', 'SMTSD', 'SMAFRZE', 'SMTSISCH', 'SMRIN']).drop_duplicates('SAMPID').set_index('SAMPID')
PH = pd.read_csv(os.path.join(META, 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt'), sep='\t').set_index('SUBJID')
def load_tissue(path):
    X = pd.read_csv(path, sep='\t', skiprows=2); sym = X['Description'].astype(str)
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
    return Y[:, ok], np.array(X.index)[ok], m
def zc(v): v = np.asarray(v, float); return (v - v.mean()) / v.std()
def handling_t(Y, m, idx):
    """返回 {处理方式: 每个基因的年龄 t}；idx 为（可重复的）样本行号"""
    Yb, mb = Y[idx], m.iloc[idx]; one = np.ones(len(idx)); out = {}
    base = [one, mb.age10.values, mb.female.values]
    hd = pd.get_dummies(mb.hardy.astype(int).astype(str), prefix='h', drop_first=True).astype(float).values
    out['H1'] = ols_t(Yb, np.column_stack(base))[2]
    out['H2'] = ols_t(Yb, np.column_stack(base + [hd]))[2]
    out['H3'] = ols_t(Yb, np.column_stack(base + [hd, zc(mb.isch), zc(mb.rin)]))[2]
    for k, sel in [('H4', mb.hardy.values == 0), ('H5', np.isin(mb.hardy.values, [1, 2]))]:
        out[k] = ols_t(Yb[sel], np.column_stack([one[sel], mb.age10.values[sel], mb.female.values[sel]]))[2] if sel.sum() >= 30 else np.full(Y.shape[1], np.nan)
    Yc = Yb - Yb.mean(0); out['H6'] = ols_t(Yb, np.column_stack(base + [top_pcs(Yc, 15)]))[2]
    return out
def metrics(t, genes, bz):
    common = [i for i, g in enumerate(genes) if g in bz.index]; gi = np.array(common); b = bz.reindex(genes[gi]).values; tt = t[gi]
    ok = np.isfinite(tt) & np.isfinite(b); tt, b = tt[ok], b[ok]
    m1 = stats.spearmanr(tt, b)[0]; top = np.argsort(-np.abs(b))[:500]; m2 = float((np.sign(tt[top]) == np.sign(b[top])).mean())
    return m1, m2, int(ok.sum())
tissue_files = {}
for f in sorted(glob.glob(os.path.join(CNT, 'gene_reads_v10_*.gct.gz'))):
    with __import__('gzip').open(f, 'rt') as h: h.readline(); h.readline(); hdr = h.readline().rstrip('\n').split('\t')
    sid = [c for c in hdr if c.startswith('GTEX-')][:1]
    if sid and sid[0] in SA.index: tissue_files[SA.at[sid[0], 'SMTSD']] = f
# 运行方式补充（冻结后，2026-10-29，只改运行方式、不改计算）：V5_ONLY=某组织 时只算该组织；V5_PAN_ONLY=1 时只做泛组织描述。
# 每个组织的随机种子本来就在循环内单独设定，所以分进程并行的结果与串行完全相同；由 v5_merge.py 合并并按原规则判定。
ONLY, PAN_ONLY = E('V5_ONLY'), E('V5_PAN_ONLY') == '1'
slug = lambda s: re.sub(r'[^A-Za-z0-9]+', '_', s).strip('_')
TARGETS = [] if PAN_ONLY else ([ONLY] if ONLY else MAIN4 + ['Skin - Sun Exposed (Lower leg)'])
for tis in TARGETS:
    if tis not in tissue_files: TXT.append(f'[A] {tis}: 缺少计数文件'); continue
    Y, genes, m = load_tissue(tissue_files[tis]); bz = BENCH[tis]; full = handling_t(Y, m, np.arange(len(m)))
    oxi = np.isin(genes, S.oxphos_genes(genes)); boz = bz.reindex(genes[oxi]).mean()
    base = {k: metrics(v, genes, bz) for k, v in full.items()}
    rng = np.random.default_rng(C.SEED); boot = {k: [] for k in full}
    for _ in range(NB):
        idx = rng.integers(0, len(m), len(m)); bt = handling_t(Y, m, idx)
        for k, v in bt.items(): boot[k].append(metrics(v, genes, bz)[0])
    b1 = np.array(boot['H1'])
    for k in full:
        d = np.array(boot[k]) - b1; pt = base[k][0] - base['H1'][0]
        d = d - np.nanmean(d) + pt                                   # 以点估计为中心（重抽样中的重复样本会使子集处理的分布整体偏移）
        lo, hi = (np.nanpercentile(d, [2.5, 97.5]) if k != 'H1' else (np.nan, np.nan))
        lab = '' if k == 'H1' else ('改善' if lo > 0 else ('变差' if hi < 0 else '无差别'))
        ROWS.append(dict(tissue=tis, handling=k, n_donors=len(m), n_genes_common=base[k][2], M1=base[k][0], M2_sign_top500=base[k][1],
                         dM1_vs_H1=base[k][0] - base['H1'][0], dM1_lo95=lo, dM1_hi95=hi, label=lab, M3_gtex_oxphos_mean_t=float(np.nanmean(full[k][oxi])), M3_bench_oxphos_mean_z=boz))
    TXT.append(f"[A] {tis}（捐献者 {len(m)}，共同基因 {base['H1'][2]}）：" + '; '.join(
        f"{r['handling']} M1={r['M1']:+.3f}" + (f" Δ={r['dM1_vs_H1']:+.3f} ({r['dM1_lo95']:+.3f}, {r['dM1_hi95']:+.3f}) {r['label']}" if r['handling'] != 'H1' else '') for r in ROWS if r['tissue'] == tis))
if ONLY:
    pd.DataFrame(ROWS).to_csv(os.path.join(RES, f'A_concordance__{slug(ONLY)}.tsv'), sep='\t', index=False)
    open(os.path.join(RES, f'A_summary__{slug(ONLY)}.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n'); sys.exit(0)
def verdict(R):
    """A-1 / A-2 判定（与冻结版相同的规则）；v5_merge.py 也调用这一函数"""
    lab3 = {t: R[(R.tissue == t) & (R.handling == 'H3')].label.iat[0] for t in MAIN4 if ((R.tissue == t) & (R.handling == 'H3')).any()}
    nimp, nwor = sum(v == '改善' for v in lab3.values()), sum(v == '变差' for v in lab3.values())
    overall = '支持' if (nimp >= 3 and nwor == 0) else ('不支持' if (nimp <= 1 or nwor >= 2) else '部分支持')
    return [f"【A-1 总判定】H3 对 H1：{lab3} → {overall}", '【A-2】H6 对 H1：' + str({t: R[(R.tissue == t) & (R.handling == 'H6')].label.iat[0] for t in lab3})]
if not PAN_ONLY:
    R = pd.DataFrame(ROWS); R.to_csv(os.path.join(RES, 'A_concordance.tsv'), sep='\t', index=False); TXT += verdict(R)
for tis, f in tissue_files.items():
    try:
        for _try in range(3):                                         # 修订 v5-2：长循环中偶发读出 0 个基因（原因未查明，单独读取正常）→ 重读
            Y, genes, m = load_tissue(f)
            if len(genes) > 0: break
        if len(m) < MIN_PAN: continue
        t = handling_t(Y, m, np.arange(len(m))); oxi = np.isin(genes, S.oxphos_genes(genes))
        q1 = bh(2 * stats.t.sf(np.abs(t['H1']), len(m) - 3)); q3 = bh(2 * stats.t.sf(np.abs(t['H3']), len(m) - 10))
        PAN.append(dict(tissue=tis, n=len(m), genes=len(genes), rho_H1_H3=stats.spearmanr(t['H1'], t['H3'])[0], n_fdr_H1=int((q1 < 0.05).sum()), n_fdr_H3=int((q3 < 0.05).sum()),
                        oxphos_t_H1=float(np.mean(t['H1'][oxi])), oxphos_t_H3=float(np.mean(t['H3'][oxi])), rho_age_hardy=stats.spearmanr(m.age10, m.hardy)[0]))
    except Exception as e:
        PAN.append(dict(tissue=tis, error=str(e)))
P = pd.DataFrame(PAN); P.to_csv(os.path.join(RES, 'A_pantissue.tsv'), sep='\t', index=False)
if 'rho_H1_H3' in P:
    q = P.dropna(subset=['rho_H1_H3'])
    TXT.append(f"[泛组织] {len(q)} 个组织：H1 与 H3 年龄 t 的相关中位数 {q.rho_H1_H3.median():.2f}（{q.rho_H1_H3.min():.2f}–{q.rho_H1_H3.max():.2f}）；"
               f"OXPHOS 平均 t 由 H1 到 H3 变得更负的组织 {int((q.oxphos_t_H3 < q.oxphos_t_H1).sum())}/{len(q)}；FDR 年龄基因数中位数 H1 {q.n_fdr_H1.median():.0f} → H3 {q.n_fdr_H3.median():.0f}")
if PAN_ONLY:
    open(os.path.join(RES, 'A_summary__pantissue.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n'); sys.exit(0)
open(os.path.join(RES, 'A_summary.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n')
import hashlib
sha = [f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {os.path.basename(f)}" for f in sorted(glob.glob(os.path.join(RES, '*'))) if not f.endswith('_sha256.txt')]
open(os.path.join(RES, '_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(sha) + '\n')
sys.stdout.reconfigure(encoding='utf-8', errors='replace'); print('\n'.join(TXT))
