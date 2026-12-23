#!/usr/bin/env python3
"""衰老分析 a02：把每个队列整理成“样本 × 指标”表 processed/<队列>.tsv 与 processed/_cohort_summary.tsv。
指标：OXPHOS/TCA/MITORIBO/FAO 得分、纤维指数（主：20 标志；S1：FibeRtypeR 117；S2：只用肌球蛋白）、表达推断性别。
得分在每个队列“全部可用基线样本”（include）上计算；A′ 数据按纤维类型分别计算。用法：python -I a02_build.py"""
import os, sys, re, glob, gzip, io, tarfile
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import aging_config as C
from aging_cohorts import NEW, DISCOVERY
sys.path.insert(0, C.COMMON)
import geo, scores as S
os.makedirs(C.PROC, exist_ok=True)

# ---- 从配套项目 只读引用：读取函数 load()、性别推断 infer_sex()、FibeRtypeR 标志基因 ----
os.environ['T1_DATA'] = C.DISC_DATA; os.environ['T1_GTF'] = C.GTF
sys.path.insert(1, C.TOPIC1)
import config as T1C                                   # 配套项目 的 config.py（先导入以便改路径，不写配套项目 目录）
T1C.PROC_DIR = os.path.join(C.PROC, '_t1_unused'); T1C.LOCAL = dict(C.GTEX)
_src = open(os.path.join(C.TOPIC1, '02_build.py'), encoding='utf-8').read()
_ns = {'__name__': 't1_build'}; exec(_src.split('\nsummary = []')[0], _ns)
t1_load, infer_sex = _ns['load'], _ns['infer_sex']
from cohorts import COHORTS as T1COHORTS
_f8 = open(os.path.join(C.TOPIC1, '08_fiber_frt.py'), encoding='utf-8').read()
FRT_SLOW = eval('(' + _f8.split('SLOW = (')[1].split(').split()')[0] + ')').split()
FRT_FAST = eval('(' + _f8.split('FAST = (')[1].split(').split()')[0] + ')').split()
assert len(FRT_SLOW) == 65 and len(FRT_FAST) == 52

# ---------------- 读取 ----------------
def raw_chars(path, keys=('!Sample_characteristics_ch1',)):
    """系列矩阵中指定字段的全部原始行（如无“键: 值”格式的 characteristics、多行 description），每个 GSM 合并为一个字符串"""
    gsm, rows = None, []
    with geo._open(path) as f:
        for l in f:
            if l.startswith('!Sample_geo_accession'): gsm = [x.strip('"') for x in l.rstrip('\r\n').split('\t')[1:]]
            elif l.startswith(keys): rows.append([x.strip('"') for x in l.rstrip('\r\n').split('\t')[1:]])
            elif l.startswith('!series_matrix_table_begin'): break
    return pd.Series([' | '.join(r[i] for r in rows if i < len(r)) for i in range(len(gsm))], index=gsm)

def read_series(name, gpl):
    paths = sorted(glob.glob(os.path.join(C.DATA, name, '*_series_matrix.txt.gz')))
    if not paths: raise RuntimeError('没有系列矩阵')
    parts = []
    for p in paths:
        meta, expr = geo.parse_series_matrix(p); meta['char_raw'] = raw_chars(p).reindex(meta.index).fillna('')
        meta['desc_all'] = raw_chars(p, ('!Sample_description', '!Sample_supplementary_file', '!Sample_relation')).reindex(meta.index).fillna('')
        parts.append((meta, expr))
    if gpl: parts = [(m, e) for m, e in parts if m.platform.iat[0] == gpl]
    if not parts: raise RuntimeError(f'没有平台 {gpl} 的系列矩阵')
    return parts

def gsm_texts(meta):
    cols = [c for c in meta.columns if c not in ('platform',)]
    return meta[cols].astype(str).agg(' | '.join, axis=1)

def core(c):
    c = os.path.basename(str(c))
    return re.sub(r'(\.sorted\.bam|\.bam|_GeneCount|\.fastq\.count|_sequence\.fastq\.gz|\.fastq\.gz)$', '', c).strip()

def map_generic(cols, meta):
    T = gsm_texts(meta); titles = meta['title'].astype(str)
    out = {}
    for c in cols:
        k = core(c)
        if not k: continue
        pat = re.compile(r'(?<![A-Za-z0-9])' + re.escape(k) + r'(?![A-Za-z0-9])')
        h = [g for g, t in T.items() if pat.search(t)]
        if len(h) != 1:                                           # 后备：去掉结尾的 _数字 后与标题完全相同
            k2 = re.sub(r'_\d+$', '', k); h = list(titles.index[titles.eq(k2)])
        if len(h) == 1: out[c] = h[0]
    return out

def map_gse97084(cols, meta):
    first = meta['title'].astype(str).str.split().str[0]
    out = {}
    for c in cols:
        m = re.match(r'^s_(\w+?)-180_GeneCount$', str(c))
        if m:
            h = list(first.index[first.eq(m.group(1))])
            if len(h) == 1: out[c] = h[0]
    return out

def map_trappe(cols, meta):
    fixed = {c: str(c).replace('Sample_YEM_', 'Sample_YE_').replace('Sample_OHM_', 'Sample_OH_') for c in cols}
    m = map_generic(list(fixed.values()), meta); inv = {v: k for k, v in fixed.items()}
    return {inv[k]: g for k, g in m.items()}

def map_gse310858(cols, meta):
    tit = meta['title'].astype(str).str.strip()
    out = {}
    for c in cols:
        m = re.match(r'^(\d+)-([01])-([sv])_S\d+', core(c))
        if m:
            want = f"{'Sol' if m.group(3) == 's' else 'Vas'} {'before' if m.group(2) == '0' else 'after'} {m.group(1)}"
            h = list(tit.index[tit.eq(want)])
            if len(h) == 1: out[c] = h[0]
    return out

MAPPERS = {'generic': map_generic, 'gse97084': map_gse97084, 'trappe': map_trappe, 'gse310858': map_gse310858}

def read_counts_table(path):
    raw = pd.read_csv(path, sep=None, engine='python')
    if raw.columns[0].startswith('Unnamed') or raw.iloc[:, 0].dtype == object:
        for gc in ['gene_name', 'GeneName']:                     # 有基因名列时优先用基因名
            if gc in raw.columns: return raw.set_index(raw[gc].astype(str))
        return raw.set_index(raw.columns[0])
    return raw                                                   # 表头比数据少一列时 pandas 已自动把第一列作行名

def load_new(name, how, meta):
    """返回 (X log2 基因×GSM, counts 或 None, extra 每样本附加列, assay)"""
    if how[0] == 'series':
        return None
    if how[0] == 'tarcounts':
        t = tarfile.open(glob.glob(os.path.join(C.DATA, name, '*_RAW.tar'))[0]); cols = {}
        for mem in t.getmembers():
            g = re.match(r'^(GSM\d+)_.*counts\.txt\.gz$', os.path.basename(mem.name))
            if not g: continue
            d = pd.read_csv(io.BytesIO(gzip.decompress(t.extractfile(mem).read())), sep='\t', header=None, index_col=0)
            d = d[~d.index.astype(str).str.startswith('__')]; cols[g.group(1)] = d.iloc[:, 0]
        cnt = pd.DataFrame(cols); extra = pd.DataFrame(index=cnt.columns)
    else:
        tabs, extra = [], []
        for i, fn in enumerate(how[1].split('|')):
            raw = read_counts_table(os.path.join(C.DATA, name, fn))
            mp = MAPPERS[how[2]](list(raw.columns), meta)
            tab = raw[list(mp)].apply(pd.to_numeric, errors='coerce'); tab.columns = [mp[c] for c in mp]
            tab = tab.groupby(level=0).sum()                         # 重复的基因行先合并，便于多文件对齐
            tabs.append(tab); extra.append(pd.DataFrame({'batch': f'file{i + 1}'}, index=tab.columns))
        cnt = pd.concat(tabs, axis=1, join='inner'); extra = pd.concat(extra)   # 多个计数文件：只保留共有基因
        if len(tabs) == 1: extra = extra.drop(columns='batch')
    # 读取修复 1（冻结后，2026-10-28）：GSE157585 的行名为 “ENSG…版本_基因名”，取下划线后的基因名
    sym = pd.Index(cnt.index.astype(str)).str.extract(r'^ENSG\d+(?:\.\d+)?_(.+)$')[0]
    if sym.notna().mean() > 0.5: cnt.index = sym.fillna(pd.Series(cnt.index.astype(str))).values
    cnt = geo.counts_by_symbol(cnt.fillna(0), C.DATA)
    return geo.counts_to_logcpm(cnt), cnt, extra, 'rnaseq'

# ---------------- 指标 ----------------
def myh_index(X):
    z = lambda g: (X.loc[g] - X.loc[g].mean()) / X.loc[g].std() if g in X.index and X.loc[g].std() > 0 else None
    s = z('MYH7'); f = [v for v in (z('MYH2'), z('MYH1')) if v is not None]
    return s - pd.concat(f, axis=1).mean(axis=1) if s is not None and f else pd.Series(np.nan, index=X.columns)

def add_scores(m, X, idx):
    """在样本 idx 上计算各指标并写入 m（idx 之外为缺失）"""
    Xi = X[idx]
    for k, genes in S.gene_sets(X.index).items():
        if k not in ('OXPHOS', 'TCA', 'MITORIBO', 'FAO'): continue
        sc, n = S.set_score(Xi, genes); m.loc[idx, k] = sc; m.loc[idx, f'n_{k}'] = n
    fi, (ns, nf) = S.fiber_index(Xi); m.loc[idx, 'fiber'] = fi; m.loc[idx, 'n_fiber'] = f'{ns}/{nf}'
    s1, n1 = S.set_score(Xi, FRT_SLOW); f1, n2 = S.set_score(Xi, FRT_FAST); m.loc[idx, 'fiber_frt'] = s1 - f1; m.loc[idx, 'n_fiber_frt'] = f'{n1}/{n2}'
    m.loc[idx, 'fiber_myh'] = myh_index(Xi)

def finish(name, role, assay, X, m, map_rate, sampling='biopsy'):
    m = m.copy(); m['n_fiber'] = ''; m['n_fiber_frt'] = ''
    inc = list(m.index[m.include.astype(bool)])
    for c in ['OXPHOS', 'TCA', 'MITORIBO', 'FAO', 'fiber', 'fiber_frt', 'fiber_myh']: m[c] = np.nan
    m['sex_inferred_female'] = infer_sex(X[inc]).reindex(m.index) if inc else np.nan
    if m['female'].isna().all(): m['female'] = m['sex_inferred_female']
    if role == 'FIB':
        for ft in ['slow', 'fast']:
            idx = [i for i in inc if m.at[i, 'fibre_type'] == ft]
            if idx: add_scores(m, X, idx)
    elif inc: add_scores(m, X, inc)
    m = m.loc[inc]
    key = m['subject'].astype(str) + '|' + m['fibre_type'].astype(str) + '|' + m['site'].astype(str) + '|' + m.get('time', pd.Series('', index=m.index)).astype(str)
    if key.duplicated().any():                                  # 技术重复：同一人同一状态取平均
        numc = [c for c in m.select_dtypes('number').columns]
        agg = m.groupby(key)[numc].mean(); first = m.groupby(key).first().drop(columns=numc, errors='ignore')
        m = agg.join(first); m.index.name = 'unit'
    m['cohort'] = name; m['role'] = role; m['assay'] = assay; m['sampling'] = sampling
    m.to_csv(os.path.join(C.PROC, f'{name}.tsv'), sep='\t')
    sc = ''
    if 'sex_recorded' in m and m['sex_recorded'].notna().any():
        t = pd.crosstab(m['sex_recorded'].astype(str), m['sex_inferred_female'].fillna(-1))
        sc = '; '.join(f'{i}->女{int(t.loc[i].get(1.0, 0))}/男{int(t.loc[i].get(0.0, 0))}/未定{int(t.loc[i].get(-1.0, 0))}' for i in t.index)
    return dict(cohort=name, role=role, assay=assay, n_units=len(m), n_main=int(m.main.astype(bool).sum()), n_clin=int(m.clin.astype(bool).sum()),
                map_rate=round(map_rate, 3), read_ok=map_rate >= 0.9,
                n_OXPHOS=int(np.nanmax(m['n_OXPHOS'])) if 'n_OXPHOS' in m and m['n_OXPHOS'].notna().any() else 0,
                fiber_markers=';'.join(sorted(set(m['n_fiber'].astype(str)))), sex_check=sc,
                age_range=f"{m.age.min():.0f}-{m.age.max():.0f}" if m.age.notna().any() else '', n_old=int((m.old == 1).sum()), n_young=int((m.old == 0).sum()))

summary = []
for name, (role, how, rule) in NEW.items():
    try:
        parts = read_series(name, how[1] if how[0] == 'series' else None)
        meta = pd.concat([p[0] for p in parts]); std = rule(meta)
        if how[0] == 'series':
            if len(parts) > 1: raise RuntimeError(f'{len(parts)} 个平台的系列矩阵，规则未指定平台')
            meta, expr = parts[0]; pm = geo.platform_map(meta.platform.iat[0], C.DATA, gtf=C.GTF)
            X = geo.to_log2(geo.collapse(expr, pm)); assay = 'array'; extra = pd.DataFrame(index=X.columns)
        else:
            X, _, extra, assay = load_new(name, how, meta)
        for c in extra.columns: std[c] = extra[c].reindex(std.index)
        want = list(std.index[std.include.astype(bool)])
        have = [g for g in want if g in X.columns]
        rate = len(have) / len(want) if want else 0.0
        std = std.loc[[g for g in std.index if g in X.columns]]
        summary.append(finish(name, role, assay, X[std.index], std, rate))
    except Exception as e:
        summary.append(dict(cohort=name, role=role, read_ok=False, status=f'失败: {e}'))
    print(summary[-1], flush=True)

for name in DISCOVERY:
    kind, rule, uses, desc = T1COHORTS[name]
    try:
        for sub, X, m, cnt in t1_load(name, kind, rule):
            o = pd.DataFrame(index=m.index)
            o['include'] = m.include.astype(bool); o['main'] = m.include.astype(bool) & m.aging_use.astype(bool); o['clin'] = False
            for c in ['age', 'old', 'female', 'bmi', 'sex_recorded', 'subject', 'hardy', 'SMTSISCH']:
                o[c] = m[c] if c in m else np.nan
            for c in ['batch', 'ethnicity', 'trained', 'fibre_type', 'group', 'site', 'pct_fast']: o[c] = np.nan
            o['group'] = m['group'] if 'group' in m else np.nan
            o = o.loc[[g for g in o.index if g in X.columns]]
            summary.append(finish(sub, 'D', 'rnaseq' if cnt is not None else 'array', X[o.index], o, 1.0,
                                  sampling='postmortem' if sub == 'GTEx' else 'biopsy'))
            print(summary[-1], flush=True)
    except Exception as e:
        summary.append(dict(cohort=name, role='D', read_ok=False, status=f'失败: {e}')); print(summary[-1], flush=True)
pd.DataFrame(summary).to_csv(os.path.join(C.PROC, '_cohort_summary.tsv'), sep='\t', index=False)
print('完成：processed/_cohort_summary.tsv')
