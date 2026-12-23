#!/usr/bin/env python3
"""合成数据检查 v4_explore.py：快速死亡组设定斜率 −0.3/10 岁、呼吸机组为 0；配对数据中蛋白层面的掩盖大于 mRNA。
检查程序能跑通，并能还原设定的方向。不接触真实数据。用法：python -I v4_selftest.py <临时目录>"""
import os, sys, subprocess, shutil, gzip
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
tmp = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import aging_config as C
sys.path.insert(0, C.COMMON); import scores as S
shutil.rmtree(tmp, ignore_errors=True); os.makedirs(os.path.join(tmp, 'v10')); rng = np.random.default_rng(5)
n = 600; ids = [f'GTEX-{i:04d}-0001-SM-A' for i in range(n)]; hardy = rng.choice([0, 1, 2, 3, 4], n); age = rng.choice([25, 35, 45, 55, 65], n).astype(float)
fast = np.isin(hardy, [1, 2]); ox = np.where(fast, -0.3 * age / 10, 0.0) + rng.normal(0, 1, n)
pd.DataFrame(dict(OXPHOS=ox, fiber=rng.normal(0, 1, n), age=age, female=rng.integers(0, 2, n).astype(float), hardy=hardy.astype(float),
                  SMTSISCH=rng.normal(500, 100, n)), index=ids).to_csv(os.path.join(tmp, 'gt8.tsv'), sep='\t')
attr = pd.DataFrame(dict(SAMPID=ids, SMRIN=rng.normal(7, 1, n), SMCENTER=rng.choice(['B1', 'C1'], n), SMTSD='Muscle - Skeletal', SMAFRZE='RNASEQ'))
attr.to_csv(os.path.join(tmp, 'attr8.txt'), sep='\t', index=False)
# v10：旧捐献者 + 60 名新捐献者
nid = [f'GTEX-N{i:03d}-0001-SM-B' for i in range(60)]; allid = ids[:100] + nid
hd = rng.choice([0, 1, 2], 60); ag = rng.choice([25, 35, 45, 55, 65], 60)
lat = np.concatenate([rng.normal(0, 1, 100), np.where(np.isin(hd, [1, 2]), -0.4 * ag / 10, 0) + rng.normal(0, .5, 60)])
genes = S.oxphos_genes(['NDUFA%d' % i for i in range(1, 13)] + ['ATP5F1A', 'COX5A', 'UQCRC1', 'SDHA']) + S.SLOW + S.FAST + ['F%d' % i for i in range(300)]
cnt = np.array([np.round(2 ** (10 + (3 + lat if g in set(S.oxphos_genes(genes)) else 0) + rng.normal(0, .3, 160))) for g in genes])
gct = pd.DataFrame(cnt, columns=allid); gct.insert(0, 'Description', genes); gct.insert(0, 'Name', [f'ENSG{i:011d}' for i in range(len(genes))])
with gzip.open(os.path.join(tmp, 'v10', 'gene_reads_v10_muscle_skeletal.gct.gz'), 'wt') as f: f.write('#1.2\n%d\t%d\n' % (len(genes), 160)); gct.to_csv(f, sep='\t', index=False)
pd.DataFrame(dict(SAMPID=allid, SMTSD='Muscle - Skeletal', SMAFRZE='RNASEQ')).to_csv(os.path.join(tmp, 'v10', 'GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt'), sep='\t', index=False)
subj = sorted({'-'.join(i.split('-')[:2]) for i in allid})
ph = pd.DataFrame(dict(SUBJID=subj)); ph['SEX'] = 1; ph['AGE'] = '50-59'; ph['DTHHRDY'] = 0.0
for i, s_ in enumerate(nid): k = '-'.join(s_.split('-')[:2]); ph.loc[ph.SUBJID == k, ['AGE', 'DTHHRDY']] = [f'{ag[i] - 5}-{ag[i] + 4}', float(hd[i])]
ph.to_csv(os.path.join(tmp, 'v10', 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt'), sep='\t', index=False)
# GESTALT 配对：蛋白层面纤维随年龄偏移且与 OXPHOS 耦合更强
m = 40; a = rng.permutation(np.arange(20, 60)).astype(float); fe = rng.integers(0, 2, m).astype(float); fib = 0.3 * a / 10 + rng.normal(0, 1, m)
pd.DataFrame(dict(age=a, female=fe, OXPHOS=-0.1 * a / 10 + 0.1 * fib + rng.normal(0, 1, m), fiber=fib, main=True)).to_csv(os.path.join(tmp, 'rna.tsv'), sep='\t')
pd.DataFrame(dict(age=a, female=fe, OXPHOS_prot=-0.1 * a / 10 + 0.9 * fib + rng.normal(0, .7, m), fiber_prot=fib + rng.normal(0, .3, m))).to_csv(os.path.join(tmp, 'prot.tsv'), sep='\t')
env = dict(os.environ, V4_GTEX8_PROC=os.path.join(tmp, 'gt8.tsv'), V4_GTEX8_ATTR=os.path.join(tmp, 'attr8.txt'), V4_V10_DIR=os.path.join(tmp, 'v10'),
           V4_GESTALT_RNA=os.path.join(tmp, 'rna.tsv'), V4_GESTALT_PROT=os.path.join(tmp, 'prot.tsv'), V4_RES=os.path.join(tmp, 'res'))
o = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'v4_explore.py')], env=env, capture_output=True, text=True, encoding='utf-8', errors='replace')
print(o.stdout[-4000:]); print(o.stderr[-2000:])
assert o.returncode == 0
assert '方向一致' in o.stdout and '[E2 GESTALT 配对' in o.stdout
print('V4_SELFTEST_OK')
