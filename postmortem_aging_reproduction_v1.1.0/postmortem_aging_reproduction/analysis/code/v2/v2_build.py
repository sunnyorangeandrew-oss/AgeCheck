#!/usr/bin/env python3
"""v2 读取：下载并整理 v2 新队列 → processed_v2/<队列>.tsv、_cohort_summary.tsv；GESTALT 蛋白 → processed_v2/GESTALT_protein.tsv。
复用 v1 冻结代码 a02_build.py 中的读取与打分函数（exec 其函数部分，不改动 v1 文件），只补充 v2 需要的列名对应与行名规范化。
用法：python -I v2_build.py"""
import os, sys, re, glob
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE); sys.path.insert(0, HERE)
import aging_config as C
PROJ = C.PROJ
C.DATA = os.environ.get('AGING_V2_DATA', os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'data_v2'))
C.PROC = os.environ.get('AGING_V2_PROC', os.path.join(PROJ, 'processed_v2')); os.makedirs(C.PROC, exist_ok=True)
_src = open(os.path.join(CODE, 'a02_build.py'), encoding='utf-8').read().split('\nsummary = []')[0]
ns = {'__name__': 'v1_build_funcs', '__file__': os.path.join(CODE, 'a02_build.py')}; exec(_src, ns)
geo, S = ns['geo'], ns['S']
from v2_cohorts import V2, WT_ARRAY

# ---- v2 补充：列名对应 ----
def m_gse174106(cols, meta):
    t = meta['title'].astype(str).str.strip(); out = {}
    for c in cols:
        h = list(t.index[t.eq(str(c).split('|')[0])])
        if len(h) == 1: out[c] = h[0]
    return out
def m_gse226151(cols, meta):
    key = meta['title'].astype(str).str.split(', ').str[-1].str.extract(r'^([A-Za-z]+) (\d+)$')
    key = key[0].str.upper() + '_' + key[1].astype(float).astype('Int64').astype(str); out = {}
    for c in cols:
        h = list(key.index[key.eq(str(c).upper())])
        if len(h) == 1: out[c] = h[0]
    return out
def m_gse277819(cols, meta):
    t = meta['title'].astype(str).str.strip(); out = {}
    for c in cols:
        h = list(t.index[t.eq(str(c).replace('_', ''))])
        if len(h) == 1: out[c] = h[0]
    return out
def m_gse209880(cols, meta):
    t = meta['title'].astype(str).str.strip(); out = {}
    for c in cols:
        m = re.match(r'^(PH\d+)_(pre|h3|h24)$', str(c))
        if m:
            h = list(t.index[t.eq(f'muscle_longRNA_{m.group(1)}_w0{m.group(2)}')])
            if len(h) == 1: out[c] = h[0]
    return out
ns['MAPPERS'].update(gse174106=m_gse174106, gse226151=m_gse226151, gse277819=m_gse277819, gse209880=m_gse209880)

# ---- v2 补充：计数表读取与行名规范化 ----
_orig_read = ns['read_counts_table']
def read_counts_v2(path):
    if os.path.basename(path).startswith('GSE151066'):            # 空格分隔、带引号，表头比数据少一列
        raw = pd.read_csv(path, sep=r'\s+', engine='python', quotechar='"')
    else:
        raw = _orig_read(path)
    # 读取修复 v2-1（冻结后，2026-10-29）：GSE151066 的行名与列名带引号 → 去掉引号
    raw.columns = [str(c).strip('"') for c in raw.columns]
    idx = pd.Index(raw.index.astype(str).str.strip('"')); raw.index = idx
    if idx.str.match(r'^ENSG\d+(\.\d+)?@').mean() > 0.5: raw.index = idx.str.split('@').str[0]          # GSE249921：ENSG@基因名@起点@终点
    elif idx.str.match(r'^[^|]+\|\d+$').mean() > 0.5: raw.index = idx.str.split('|').str[0]            # GSE174106：基因名|Entrez
    elif 0.3 <= idx.str.startswith('ENSG').mean() < 0.5:
        # 读取修复 v2-2（冻结后，2026-10-29）：GSE209880 约一半行是 LNCipedia 编号（lnc-…），ENSG 只占 48%，
        # 低于通用转换的 50% 门槛 → 只保留 ENSG 行再转换
        raw = raw[idx.str.startswith('ENSG')]
    return raw
ns['read_counts_table'] = read_counts_v2

def download(name, how):
    geo.download_series(name, C.DATA)
    if how[0] == 'counts':
        for fn in how[1].split('|'): geo.download_suppl(name, '^' + fn.replace('.', r'\.') + '$', C.DATA)

summary = []
for name, (role, how, rule) in V2.items():
    try:
        download(name, how)
        parts = ns['read_series'](name, how[1] if how[0] == 'series' else None)
        meta = pd.concat([p[0] for p in parts]); std = rule(meta)
        if how[0] == 'series':
            if len(parts) > 1: raise RuntimeError(f'{len(parts)} 个平台的系列矩阵，规则未指定平台')
            meta, expr = parts[0]
            if pd.Index(expr.index.astype(str)).str.match(r'^ENST\d+$').mean() > 0.5:
                # 读取修复 v2-3（冻结后，2026-10-29）：GSE104235（GPL24047）的探针就是不带 “_at” 的 Ensembl 转录本号，
                # 平台表只有 ID/SPOT_ID → 用 Ensembl 112 GTF 把转录本号转为基因名
                mp = geo.enst_symbols(C.GTF, C.DATA); pm = pd.Series({i: mp[i] for i in expr.index.astype(str) if i in mp})
            else:
                pm = geo.platform_map(meta.platform.iat[0], C.DATA, gtf=C.GTF)
            X = geo.to_log2(geo.collapse(expr, pm)); assay = 'array'; extra = pd.DataFrame(index=X.columns)
        else:
            X, _, extra, assay = ns['load_new'](name, how, meta)
        for c in extra.columns: std[c] = extra[c].reindex(std.index)
        want = list(std.index[std.include.astype(bool)]); have = [g for g in want if g in X.columns]
        rate = len(have) / len(want) if want else 0.0
        std = std.loc[[g for g in std.index if g in X.columns]]
        r = ns['finish'](name, role, assay, X[std.index], std, rate)
        r['wt_array'] = name in WT_ARRAY; summary.append(r)
    except Exception as e:
        summary.append(dict(cohort=name, role=role, read_ok=False, status=f'失败: {e}'))
    print(summary[-1], flush=True)

# ---- GESTALT 蛋白组（P2） ----
def gestalt():
    import openpyxl
    f = glob.glob(os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'proteomics_raw', 'gestalt', 'x', 'elife-49874-fig1-data3.xlsx'))[0]
    lab = pd.read_excel(f, sheet_name='Sample-Labeling_Details', header=1)
    lab.columns = [str(c).strip() for c in lab.columns]
    lab['key'] = lab['TMT Experiments'].astype(str).str.strip() + '|' + lab['TMT Channel'].astype(str).str.strip()
    raw = pd.read_excel(f, sheet_name='All-Proteins-5891-Quantified', header=None)
    tmt = raw.iloc[2].astype(str).str.strip(); ch = raw.iloc[3].astype(str).str.replace(r'\.0$', '', regex=True).str.strip()
    body = raw.iloc[4:]; prot = body.iloc[:, 1].astype(str).str.strip()
    cols = {j: f'{tmt.iat[j]}|{ch.iat[j]}' for j in range(2, raw.shape[1])}
    keep = {j: k for j, k in cols.items() if k in set(lab.key)}
    P = body[list(keep)].apply(pd.to_numeric, errors='coerce'); P.columns = [keep[j] for j in keep]; P.index = prot.values
    U = pd.read_csv(os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'ref', 'uniprot_human_reviewed_entry2gene.tsv.gz'), sep='\t')
    e2g = dict(zip(U['Entry Name'], U['Gene Names (primary)']))
    P.index = [e2g.get(p, '') for p in P.index]; P = P[[i not in ('', 'nan') and isinstance(i, str) for i in P.index]]
    P = P.groupby(level=0).mean()
    P = P[P.notna().mean(axis=1) >= 0.8]
    v = P.values[np.isfinite(P.values)]
    if v.min() > 0 and 0.5 < np.median(v) < 2: P = np.log2(P)        # 预设：若为相对参照通道的比值，先取 log2
    Z = P.sub(P.mean(axis=1), axis=0).div(P.std(axis=1), axis=0)
    def score(genes):
        g = [x for x in genes if x in Z.index]; s = Z.loc[g].mean(axis=0) if len(g) >= 3 else pd.Series(np.nan, index=Z.columns)
        return s.where(Z.loc[g].notna().sum(axis=0) >= 3) if len(g) >= 3 else s, len(g)
    ox, nox = score(S.oxphos_genes(Z.index)); sl, ns_ = score(S.SLOW); fa, nf = score(S.FAST)
    myh = Z.loc['MYH7'] - Z.loc[[g for g in ['MYH2', 'MYH1'] if g in Z.index]].mean(axis=0) if 'MYH7' in Z.index else np.nan
    L = lab.set_index('key').reindex(Z.columns)
    out = pd.DataFrame({'donor': L['Donors'].values, 'tmt': L['TMT Experiments'].values, 'age': pd.to_numeric(L['Age'], errors='coerce').values,
                        'female': (L['Gender'].astype(str).str.lower() == 'female').astype(float).values, 'OXPHOS_prot': ox.values,
                        'fiber_prot': (sl - fa).values, 'fiber_prot_myh': np.asarray(myh, float) if not np.isscalar(myh) else np.nan}, index=Z.columns)
    out.to_csv(os.path.join(C.PROC, 'GESTALT_protein.tsv'), sep='\t')
    return dict(cohort='GESTALT_protein', role='P2', assay='proteome', n_units=len(out), n_proteins=len(Z), n_OXPHOS=nox,
                fiber_markers=f'{ns_}/{nf}', has_MYH7='MYH7' in Z.index, read_ok=len(out) >= 50 and nox >= 10, map_rate=len(keep) / max(len(lab), 1))
try:
    summary.append(gestalt())
except Exception as e:
    summary.append(dict(cohort='GESTALT_protein', role='P2', read_ok=False, status=f'失败: {e}'))
print(summary[-1], flush=True)
pd.DataFrame(summary).to_csv(os.path.join(C.PROC, '_cohort_summary.tsv'), sep='\t', index=False)
print('完成：processed_v2/_cohort_summary.tsv')
