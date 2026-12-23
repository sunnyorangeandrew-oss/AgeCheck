# 导出全血若干基因的逐捐献者表达（log CPM 标准化）和协变量，供图 2 使用。数据读取沿用 code/v8/v8_blood.py，不改模型，不写 results_v8。
import os, sys
for k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ[k] = '4'
HERE = os.path.dirname(os.path.abspath(__file__)); PROJ = os.path.dirname(os.path.dirname(HERE)); src_path = os.path.join(PROJ, 'analysis', 'code', 'v8', 'v8_blood.py'); src = open(src_path, encoding='utf-8').read()
os.environ['V8_RES'] = os.path.join(HERE, '_tmp_v8g'); cut = src.index('if SYN:'); g = {'__file__': src_path, '__name__': 'v8_export'}; exec(compile(src[:cut], src_path, 'exec'), g)
import numpy as np, pandas as pd
Y, genes, m = g['load_blood'](); ix = {x: i for i, x in enumerate(genes)}
d = pd.DataFrame({'hardy': m.hardy.values.astype(int), 'age10': m.age10.values, 'female': m.female.values, 'isch': m.isch.values, 'rin': m.rin.values})
for x in sys.argv[1:]: d[x] = Y[:, ix[x]]
d.to_csv(os.path.join(HERE, 'gtex_v10_blood_example_genes.tsv'), sep='\t', index=False, float_format='%.5f'); os.rmdir(os.environ['V8_RES']); print(d.shape)
