"""示例：从 Yang 2015 补充数据 S1 生成两份“已发表名单”（全血、骨骼肌，FDR<0.05，方向取年龄系数正负），写 papers.tsv。
提取规则与课题 v6 完全相同（yang_s1 逐字复制），用于验证批量命令能重现 v6 的结果。"""
import os, sys
sys.path.append(os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'pydeps'))   # 读 .xls 需要 xlrd（本机装在此处）
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); PUB = os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'published_lists')
def yang_s1():
    X = pd.read_excel(os.path.join(PUB, 'yang2015', 'x', 'srep15145-s2.xls'), header=None, engine='xlrd')
    tis_row, hdr_row = X.iloc[4].tolist(), X.iloc[5].astype(str).tolist(); body = X.iloc[6:]
    sym = body.iloc[:, hdr_row.index('Gene Symbol')].astype(str).str.strip(); out = {}
    for j, t in enumerate(tis_row):
        if not isinstance(t, str) or not t.strip(): continue
        t = t.strip(); k = max(i for i in range(j + 1) if hdr_row[i].strip() == 'Age Coef')
        assert hdr_row[k + 2].strip() == 'FDR', (t, k)
        coef = pd.to_numeric(body.iloc[:, k], errors='coerce'); fdr = pd.to_numeric(body.iloc[:, k + 2], errors='coerce')
        d = pd.DataFrame({'gene': sym.values, 'coef': coef.values, 'fdr': fdr.values}).dropna()
        d = d[(d.gene != 'nan') & (d.gene != 'NULL')]
        d = d.reindex(d.fdr.sort_values().index).drop_duplicates('gene'); out[t] = d.set_index('gene')
    return out
S = yang_s1(); print(list(S))
rows = []
for key, tis in (('Blood', 'Whole Blood'), ('Muscle', 'Muscle - Skeletal')):
    t = next(k for k in S if k.lower().startswith(key.lower()))
    d = S[t]; d = d[d.fdr < 0.05]; f = f'yang2015_{key.lower()}.tsv'
    d.coef.rename('direction').rename_axis('gene').to_csv(os.path.join(HERE, f), sep='\t')
    rows.append(dict(paper_id='Yang2015', gtex_tissue=tis, list_file=f, pmid='26477495', source='Supplementary Data S1', sheet='', column='Age Coef', filter='FDR<0.05', note=f'S1 组织列“{t}”'))
pd.DataFrame(rows).to_csv(os.path.join(HERE, 'papers.tsv'), sep='\t', index=False); print(rows)
