# 为图 1c、图 3a、图 4 导出全血的逐基因年龄效应（H1、C1、H3）和逐捐献者细胞类型得分。
# 直接执行 code/v8/v8_blood.py 中到“模型拟合”为止的部分（数据读取、标志基因、模型都不改），不做自助法，不写 results_v8。
import os, sys
for k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ[k] = '2'
HERE = os.path.dirname(os.path.abspath(__file__)); PROJ = os.path.dirname(os.path.dirname(HERE))
src_path = os.path.join(PROJ, 'analysis', 'code', 'v8', 'v8_blood.py'); src = open(src_path, encoding='utf-8').read()
os.environ['V8_RES'] = os.path.join(HERE, '_tmp_v8'); cut = src.index('# 自助法')
g = {'__file__': src_path, '__name__': 'v8_export'}; exec(compile(src[:cut], src_path, 'exec'), g)
import numpy as np, pandas as pd
T, M1, S, m, genes, keep, bz = (g[k] for k in ('T', 'M1', 'S', 'm', 'genes', 'keep', 'bz'))
print('M1', {k: round(v, 4) for k, v in M1.items()}, 'donors', len(m), 'genes', len(genes))
assert abs(M1['H1'] + 0.1192) < 5e-4 and abs(M1['C1'] - 0.1186) < 5e-4 and abs(M1['H3'] - 0.3185) < 5e-4
pd.DataFrame({'gene': genes, 'marker': ~keep, 't_H1': T['H1'], 't_C1': T['C1'], 't_H3': T['H3'], 'peters_z': bz.reindex(genes).values}).to_csv(
    os.path.join(HERE, 'gtex_v10_blood_gene_age_t.tsv'), sep='\t', index=False, float_format='%.5f')
d = S.copy(); d.insert(0, 'hardy', m.hardy.values.astype(int)); d.insert(1, 'age10', m.age10.values); d.insert(2, 'female', m.female.values)
d.to_csv(os.path.join(HERE, 'gtex_v10_blood_donor_cell_scores.tsv'), sep='\t', index=False, float_format='%.5f')
os.rmdir(os.environ['V8_RES']); print('ok')
