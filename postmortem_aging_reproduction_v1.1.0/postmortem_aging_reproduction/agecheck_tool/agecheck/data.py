"""读取数据，统一成：Y（样本×基因，已 logCPM 并逐基因标准化）、genes（基因符号）、meta（每样本一行）。
meta 必需列：age10（年龄/10）、female（0/1）、hardy（死亡分级 0–4）、isch（离体时间）、rin（RNA 完整性）。

两种来源：
  GTEx：本地的 GTEx v10（或 v8）公开文件——计数目录里的 gene_reads_*.gct.gz，表型目录里的 *SampleAttributesDS*.txt 与 *SubjectPhenotypesDS*.txt。
  自带：计数表（基因×样本，行名为基因符号）+ 样本表（sample, age, sex, death_class, ischemic_time, rin）。
处理与课题 v5 / v9 完全相同：每位捐献者一个样本；去掉 CPM≥1 的样本不足 20% 的基因；logCPM；逐基因标准化。"""
import os, glob, gzip
import numpy as np, pandas as pd
from .stats import zcols, counts_to_logcpm


def _sep(path):
    """看第一行判断分隔符：有制表符用制表符，否则用逗号（TSV / CSV，可为 .gz）"""
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt', encoding='utf-8-sig', errors='replace') as h: line = h.readline()
    return '\t' if '\t' in line else ','



def read_table(path, sep=None, **kw):
    """读研究者给的 TSV / CSV（可为 .gz）。先按 UTF-8 读；不是 UTF-8 时按 GB18030 再读一次
    （中文 Windows 下 Excel“另存为 CSV”默认是 GBK 编码，样本名、死亡方式写中文时会遇到）"""
    sep = sep or _sep(path)
    try: return pd.read_csv(path, sep=sep, encoding='utf-8-sig', **kw)
    except UnicodeDecodeError: return pd.read_csv(path, sep=sep, encoding='gb18030', **kw)


def _finish(X, m):
    X = X.groupby(level=0).sum(); cpm = X.div(X.sum()) * 1e6; X = X[(cpm >= 1).mean(1) >= 0.2]
    Y = zcols(counts_to_logcpm(X).T.values); ok = np.isfinite(Y).all(0)
    return Y[:, ok], np.array(X.index)[ok], m.reset_index(drop=True)


def gtex_meta(meta_dir):
    sa_f = sorted(glob.glob(os.path.join(meta_dir, '*SampleAttributesDS*.txt'))); ph_f = sorted(glob.glob(os.path.join(meta_dir, '*SubjectPhenotypesDS*.txt')))
    if not sa_f or not ph_f: raise FileNotFoundError(f'在 {meta_dir} 中找不到 GTEx 样本属性（SampleAttributesDS）或捐献者表型（SubjectPhenotypesDS）文件')
    SA = pd.read_csv(sa_f[0], sep='\t', low_memory=False, usecols=['SAMPID', 'SMTSD', 'SMAFRZE', 'SMTSISCH', 'SMRIN']).drop_duplicates('SAMPID').set_index('SAMPID')
    PH = pd.read_csv(ph_f[0], sep='\t').set_index('SUBJID')
    return SA, PH


def gtex_tissues(counts_dir, meta_dir):
    """本地有计数文件的 GTEx 组织 → 文件路径（读每个文件第一个样本的组织）"""
    SA, _ = gtex_meta(meta_dir); out = {}
    for f in sorted(glob.glob(os.path.join(counts_dir, 'gene_reads_*.gct.gz'))):
        with gzip.open(f, 'rt') as h: h.readline(); h.readline(); hdr = h.readline().rstrip('\n').split('\t')
        sid = [c for c in hdr if c.startswith('GTEX-')][:1]
        if sid and sid[0] in SA.index: out[SA.at[sid[0], 'SMTSD']] = f
    return out


def load_gtex(tissue, counts_dir, meta_dir, tries=3):
    """读一个 GTEx 组织。曾偶发读出 0 个基因（供者数正常）的情况且无法稳定复现，
    因此读完检查：基因数为 0 或计数含缺失值就重读，连续失败则报错，绝不静默返回空结果。"""
    msg = ''
    for _ in range(tries):
        try:
            Y, genes, m = _load_gtex_once(tissue, counts_dir, meta_dir)
            if len(genes) > 0: return Y, genes, m
            msg = f'读出 0 个基因（供者 {len(m)}）'
        except _ReadIncomplete as e:
            msg = str(e)
    raise RuntimeError(f'组织“{tissue}”连续 {tries} 次读取异常：{msg}。请检查计数文件是否完整，或稍后重试。')


class _ReadIncomplete(Exception):
    pass


def _load_gtex_once(tissue, counts_dir, meta_dir):
    SA, PH = gtex_meta(meta_dir); files = gtex_tissues(counts_dir, meta_dir)
    if tissue not in files: raise KeyError(f'本地没有组织“{tissue}”的计数文件。可用：{sorted(files)}')
    X = pd.read_csv(files[tissue], sep='\t', skiprows=2); sym = X['Description'].astype(str)
    num = X.drop(columns=[c for c in ['id', 'Name', 'Description'] if c in X.columns])
    if num.isna().any().any(): raise _ReadIncomplete(f'计数表含 {int(num.isna().sum().sum())} 个缺失值')
    X = X.drop(columns=[c for c in ['id', 'Name', 'Description'] if c in X.columns]); X.index = sym
    sa = SA.reindex(X.columns); X = X.loc[:, (sa.SMAFRZE == 'RNASEQ').values]
    subj = pd.Series(['-'.join(c.split('-')[:2]) for c in X.columns], index=X.columns); first = ~subj.duplicated()
    X = X.loc[:, first.values]; subj = subj[first.values]
    m = pd.DataFrame(index=X.columns); m['subj'] = subj.values
    m['age10'] = (PH.loc[m.subj, 'AGE'].str[:2].astype(int).values + 5) / 10
    m['female'] = (PH.loc[m.subj, 'SEX'].values == 2).astype(float); m['hardy'] = PH.loc[m.subj, 'DTHHRDY'].values
    m['isch'] = SA.loc[m.index, 'SMTSISCH'].values; m['rin'] = SA.loc[m.index, 'SMRIN'].values
    m = m.dropna(subset=['age10', 'female', 'hardy', 'isch', 'rin']); X = X[m.index]
    return _finish(X, m)


def _sex(s):
    return s.astype(str).str.strip().str.lower().str[0].map({'f': 1.0, 'm': 0.0, '女': 1.0, '男': 0.0, '2': 1.0, '1': 0.0})


def load_user(counts_path, samples_path, death_col='death_class', tech_cols=('ischemic_time', 'rin'), cat_covs=(), num_covs=(),
              h4=None, h5=None, expr_type='counts'):
    """自带死后组织数据。计数表：TSV，第一列基因符号，其余列为样本。样本表：TSV，必须有 sample、age 两列，其余都可选：
      sex（F/M、female/male、女/男）；死亡方式列（任意类别，如 0–4 分级、“呼吸机 / 快速 / 缓慢”、濒死评分）；
      技术变量列（离体时间、RNA 完整性、pH 等，有几个用几个）；其他分类 / 数值协变量（批次、种族等）。
    h4 / h5：“只用一类死亡方式”分析要用的类别（不给就不做 H4 / H5）。返回 Y、genes、meta、spec。"""
    X = read_table(counts_path, index_col=0)
    S = read_table(samples_path, dtype=str).set_index('sample')
    if 'age' not in S.columns: raise ValueError('样本表必须有 age 列')
    S = S.loc[S.index.intersection(X.columns)]
    m = pd.DataFrame(index=S.index); m['age10'] = pd.to_numeric(S.age, errors='coerce') / 10
    if 'sex' in S.columns: m['female'] = _sex(S.sex)
    d = death_col if (death_col and death_col in S.columns) else None
    if d: m[d] = S[d].astype(str).str.strip().replace({'': np.nan, 'nan': np.nan, 'NA': np.nan})
    tech = [c for c in tech_cols if c in S.columns]
    for c in tech + list(num_covs): m[c] = pd.to_numeric(S[c], errors='coerce')
    for c in cat_covs: m[c] = S[c].astype(str)
    m = m.dropna()
    spec = dict(death=d, ordinal=bool(d) and pd.to_numeric(m[d], errors='coerce').notna().all(), labels={}, tech=tech,
                cat=list(cat_covs), num=list(num_covs), h4=[str(x) for x in (h4 or [])], h5=[str(x) for x in (h5 or [])],
                h4_name=f'死亡方式为 {"/".join(map(str, h4 or []))} 的组', h5_name=f'死亡方式为 {"/".join(map(str, h5 or []))} 的组', source='user')
    Xs = X[m.index]
    if expr_type == 'counts': Y, genes, m2 = _finish(Xs, m)
    else:
        L = Xs.astype(float) if expr_type == 'log' else np.log2(Xs.astype(float) + 1)
        L = L.groupby(level=0).mean(); L = L[L.mean(1) >= L.mean(1).quantile(0.25)]
        Y = zcols(L.T.values); ok = np.isfinite(Y).all(0); Y, genes, m2 = Y[:, ok], np.array(L.index)[ok], m.reset_index(drop=True)
    return Y, genes, m2, spec


def load_living(expr_path, samples_path, expr_type='counts', cat_covs=(), num_covs=()):
    """活人数据：表达表（基因×样本）+ 样本表（sample, age，可选 sex 与协变量）。返回 X（基因×样本，已取对数）、年龄、协变量矩阵列表、样本数"""
    X = read_table(expr_path, index_col=0); S = read_table(samples_path, dtype=str).set_index('sample')
    S = S.loc[S.index.intersection(X.columns)]; age = pd.to_numeric(S.age, errors='coerce'); S = S[age.notna()]; age = age[age.notna()]
    X = X[S.index].astype(float)
    if expr_type == 'counts':
        X = X.groupby(level=0).sum(); cpm = X.div(X.sum()) * 1e6; X = counts_to_logcpm(X[(cpm >= 1).mean(1) >= 0.2]); drop_low = False
    else:
        X = (X if expr_type == 'log' else np.log2(X + 1)).groupby(level=0).mean(); drop_low = True
    covs = []
    if 'sex' in S.columns and _sex(S.sex).notna().all() and _sex(S.sex).std() > 0: covs.append(_sex(S.sex).values)
    for c in cat_covs: covs.append(pd.get_dummies(S[c].astype(str), drop_first=True).astype(float).values)
    for c in num_covs:
        v = pd.to_numeric(S[c], errors='coerce').values; covs.append((v - np.nanmean(v)) / np.nanstd(v))
    return X, age.values, covs, len(S), drop_low
