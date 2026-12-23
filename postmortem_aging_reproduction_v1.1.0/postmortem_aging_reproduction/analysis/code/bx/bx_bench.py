"""活人基准扩充 第 5 步：按 rules_benchmark_addition.md计算 10 份新基准的逐基因年龄 z 值。
输出 results_bx/bench_<名称>.tsv（gene, z）与 results_bx/bench_summary.tsv。用法：python -I bx_bench.py"""
import os, sys, re, io, gzip, shutil, tarfile
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); PROJ = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(PROJ, '..', 'common')); sys.path.insert(0, os.path.join(PROJ, 'code', 'v5'))
import geo
from v5_lib import zcols, ols_t
D = os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'benchmarks', 'geo3'); RES = os.path.join(PROJ, 'results_bx'); os.makedirs(RES, exist_ok=True)

# ---------- 平台注释与基因编号对照（本地准备，不联网） ----------
PL = os.path.join(D, 'platforms')
for g in ('GPL6947', 'GPL10904'):
    out = os.path.join(PL, f'{g}_table.tsv')
    if not os.path.exists(out):
        L = open(os.path.join(PL, f'{g}_full.txt'), encoding='utf-8', errors='replace').read().splitlines()
        i, j = L.index('!platform_table_begin'), L.index('!platform_table_end')
        open(out, 'w', encoding='utf-8').write('\n'.join(L[i + 1:j]) + '\n')
for src, dst in [(os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'benchmarks', 'geo2', 'platforms', 'GPL10558_table.tsv'), 'GPL10558_table.tsv'),
                 (os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'data_v2', 'platforms', 'Homo_sapiens.gene_info.gz'), 'Homo_sapiens.gene_info.gz')]:
    if not os.path.exists(os.path.join(PL, dst)): shutil.copy(src, os.path.join(PL, dst))

# ---------- 公共函数 ----------
def num(s): return pd.to_numeric(pd.Series(s).astype(str).str.extract(r'(\d+(?:\.\d+)?)')[0], errors='coerce').values
def dummies(s): return pd.get_dummies(pd.Series(s).astype(str).values, drop_first=True).astype(float).values
def zfit(X, age, covs=(), drop_low=True):
    """X：基因 × 样本（已取对数）；age：每样本年龄；covs：协变量矩阵列表。返回年龄 z（t 转 z，带方向）与人数。"""
    X = X[X.notna().all(1)]
    if drop_low: X = X[X.mean(1) >= X.mean(1).quantile(0.25)]
    cols = [np.ones(X.shape[1]), np.asarray(age, float) / 10] + [c for c in covs if c.shape[1]]
    Y = zcols(X.T.values); good = np.isfinite(Y).all(0) & (np.nanstd(X.T.values, 0) > 0)
    b, se, t, df = ols_t(Y[:, good], np.column_stack(cols))
    z = np.sign(t) * stats.norm.isf(np.clip(2 * stats.t.sf(np.abs(t), df), 1e-300, 1) / 2)
    return pd.Series(z, index=X.index[good]), X.shape[1]
def seq_logcpm(C):
    """计数：Ensembl → 基因符号求和；至少 20% 样本 CPM ≥ 1；logCPM。"""
    C = geo.counts_by_symbol(C, D); cpm = C.div(C.sum()) * 1e6
    return geo.counts_to_logcpm(C[(cpm >= 1).mean(1) >= 0.2])
def array_expr(path, gpl):
    meta, expr = geo.parse_series_matrix(path)
    return meta, geo.collapse(geo.to_log2(expr), geo.platform_map(gpl, D))
OUT, LOG = {}, []
def save(name, z, n, note):
    OUT[name] = z; z.rename('z').rename_axis('gene').to_csv(os.path.join(RES, f'bench_{name}.tsv'), sep='\t')
    LOG.append(dict(benchmark=name, n=n, n_genes=len(z), note=note)); print(name, n, len(z), note, flush=True)
SM = lambda g, f=None: os.path.join(D, g, f or f'{g}_series_matrix.txt.gz')

# ---------- 1 结肠：GSE193677 非炎症性肠病对照 ----------
meta, _ = geo.parse_series_matrix(SM('GSE193677'))
meta['name'] = meta.title.str.split(',').str[0].str.strip(); meta['subj'] = meta.name.str.extract(r'(reGRID_\d+)')[0]
ctl = meta[(meta['diseasetypere'] == 'Control.NonI') & meta['study_eligibility_age_at_endo'].notna()].copy()
ctl['age'] = num(ctl['study_eligibility_age_at_endo'])
with gzip.open(os.path.join(D, 'GSE193677', 'GSE193677_MSCCR_Biopsy_counts.txt.gz'), 'rt') as f: hdr = [h.strip('"') for h in f.readline().split()]
need = set(ctl.name)
idx = [0] + [i + 1 for i, h in enumerate(hdr) if h in need]
C = pd.read_csv(os.path.join(D, 'GSE193677', 'GSE193677_MSCCR_Biopsy_counts.txt.gz'), sep=r'\s+', header=None, skiprows=1, usecols=idx, index_col=0, quotechar='"')
C.columns = [hdr[i - 1] for i in idx[1:]]
PRI = ['Sigmoid', 'Rectum', 'LeftColon', 'Transverse', 'RightColon', 'Cecum']
for part, regions in (('colon_GSE193677', PRI), ('ileum_GSE193677', ['Ileum'])):
    s = ctl[ctl['regionre'].isin(regions)].copy(); s['pri'] = s['regionre'].map({r: k for k, r in enumerate(regions)})
    s = s.sort_values('pri').drop_duplicates('subj')
    if len(s) < 40: LOG.append(dict(benchmark=part, n=len(s), n_genes=0, note='不足 40 人，未计算')); continue
    X = seq_logcpm(C[s.name.values]); covs = [dummies(s['demographics_gender'])] + ([dummies(s['regionre'])] if part.startswith('colon') else [])
    z, n = zfit(X, s.age.values, covs, drop_low=False); save(part, z, n, '对照，每人一个活检；协变量 性别' + ('、部位' if part.startswith('colon') else ''))
del C

# ---------- 2 结肠：GSE161023 正常黏膜 ----------
meta, X = array_expr(SM('GSE161023'), 'GPL10558')
crc = meta['colorectal cancer status (1=crc, 0=no crc)']; age = num(meta['age']); sex = meta['gender']
ok = np.isfinite(age) & sex.isin(['0', '1']).values
for name, sel, covs in (('colon_GSE161023_nocrc', ok & (crc == '0').values, lambda m: [dummies(sex[m])]),
                        ('colon_GSE161023_all', ok & crc.isin(['0', '1']).values, lambda m: [dummies(sex[m]), dummies(crc[m])])):
    z, n = zfit(X.loc[:, sel], age[sel], covs(sel)); save(name, z, n, '主：无结直肠癌' if 'nocrc' in name else '次：全部，加癌症状态')

# ---------- 3 乳腺：GSE164641、GSE205725（逐样本计数） ----------
for g in ('GSE164641', 'GSE205725'):
    meta, _ = geo.parse_series_matrix(SM(g)); cols = {}
    with tarfile.open(os.path.join(D, g, f'{g}_RAW.tar')) as tf:
        for m in tf.getmembers():
            gsm = m.name.split('_')[0]
            s = pd.read_csv(gzip.open(tf.extractfile(m), 'rt'), sep='\t', index_col=0).iloc[:, 0]; cols[gsm] = s
    C = pd.DataFrame(cols); age = num(meta.loc[C.columns, 'age']); ok = np.isfinite(age)
    C = C.loc[:, ok]; X = seq_logcpm(C)
    z, n = zfit(X, age[ok], [], drop_low=False); save(f'breast_{g}', z, n, '全部女性；不校正绝经')

# ---------- 4 血液 ----------
meta, X = array_expr(SM('GSE53195'), 'GPL10558'); age = num(meta['age']); ok = np.isfinite(age)
z, n = zfit(X.loc[:, ok], age[ok], [dummies(meta['gender'][ok])]); save('blood_GSE53195', z, n, '全血，健康家系；协变量 性别')
parts = []
for f, gpl in (('GSE58137-GPL10558_series_matrix.txt.gz', 'GPL10558'), ('GSE58137-GPL6947_series_matrix.txt.gz', 'GPL6947')):
    meta, X = array_expr(SM('GSE58137', f), gpl); age = num(meta['age']); ok = np.isfinite(age)
    zp, npart = zfit(X.loc[:, ok], age[ok], [dummies(meta['gender'][ok])]); parts.append((zp, npart))
G = parts[0][0].index.union(parts[1][0].index); num_ = sum(np.sqrt(n_) * zp.reindex(G).fillna(0) for zp, n_ in parts)
den = np.sqrt(sum(n_ * zp.reindex(G).notna() for zp, n_ in parts)); z = (num_ / den).dropna()
save('blood_GSE58137', z, sum(n_ for _, n_ in parts), f'全血，两平台（{parts[0][1]}、{parts[1][1]} 人）斯托弗合并；协变量 性别')
meta, X = array_expr(SM('GSE65907'), 'GPL10558'); age = num(meta['age (yrs)']); ok = np.isfinite(age)
z, n = zfit(X.loc[:, ok], age[ok], [dummies(meta['gender'][ok])]); save('pbmc_GSE65907', z, n, '外周血单个核细胞；协变量 性别')
meta, X = array_expr(SM('GSE56045'), 'GPL10558'); age = num(meta['age']); ok = np.isfinite(age)
z, n = zfit(X.loc[:, ok], age[ok], [dummies(meta['racegendersite'][ok])]); save('mono_GSE56045', z, n, '单核细胞；协变量 种族×性别×中心')
del X

# ---------- 5 皮下脂肪：GSE95674 ----------
meta, X = array_expr(SM('GSE95674'), 'GPL10904'); age = num(meta['age at recruitment 1dp']); ok = np.isfinite(age)
z, n = zfit(X.loc[:, ok], age[ok], [dummies(meta['gender'][ok])]); save('adipose_GSE95674', z, n, '非糖尿病非裔美国人；协变量 性别')

# ---------- 6 皮肤（表皮）：E-MTAB-8995 ----------
T = pd.read_csv(os.path.join(D, 'E-MTAB-8995', 'SIT_gene_TPMs.tsv'), sep='\t').set_index('gene_id')
S = pd.read_csv(os.path.join(D, 'E-MTAB-8995', 'E-MTAB-8995.sdrf.txt'), sep='\t').drop_duplicates('Source Name').set_index('Source Name')
sexcol = next(c for c in S.columns if re.search(r'characteristics\s*\[sex\]', c, re.I))
T = T.loc[:, T.columns.intersection(S.index)]; sym = geo.ids_to_symbols(T.index, D); T = T[(sym != '').values]; T.index = sym[(sym != '').values].values
X = np.log2(T.groupby(level=0).sum() + 1); age = num(S.loc[X.columns, 'Characteristics[age]']); ok = np.isfinite(age)
z, n = zfit(X.loc[:, ok], age[ok], [dummies(S.loc[X.columns[ok], sexcol])]); save('skin_EMTAB8995', z, n, '健康人表皮 TPM；协变量 性别')

pd.DataFrame(LOG).to_csv(os.path.join(RES, 'bench_summary.tsv'), sep='\t', index=False); print('BENCH_DONE')
