#!/usr/bin/env python3
"""v9 冻结：规则、代码、引用代码与输入文件的 SHA256 → freeze_v9_sha256.txt。用法：python -I v9_freeze.py"""
import os, sys, glob, hashlib, datetime
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE)
import aging_config as C
def sha(f):
    h = hashlib.sha256()
    with open(f, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''): h.update(b)
    return h.hexdigest()
D = os.environ.get('AGING_DATA', 'external_data')
files = ([os.path.join(C.PROJ, 'rules_v9.md')] + sorted(glob.glob(os.path.join(HERE, '*.py')))
         + [os.path.join(CODE, 'aging_config.py'), os.path.join(CODE, 'v5', 'v5_lib.py'), os.path.join(C.COMMON, 'geo.py')]
         + [os.path.join(D, 'benchmarks', 'geo2', g, f'{g}_series_matrix.txt.gz') for g in ('GSE71181', 'GSE70353')]
         + [os.path.join(D, 'benchmarks', 'geo2', 'platforms', f'{p}_table.tsv') for p in ('GPL10558', 'GPL13667')]
         + [os.path.join(C.PROJ, 'results_v5', f) for f in ('B_gene_table.tsv', 'B2_trappe_slow_minus_fast.tsv')]
         + [os.path.join(D, 'published_lists', 'yamamoto2022', 'x', 'multiSNP_results.xlsx')]
         + [os.path.join(D, 'gtex_v10_meta', f) for f in ('GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt', 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt')]
         + sorted(glob.glob(os.path.join(D, 'gtex_v10_counts', 'gene_reads_v10_*.gct.gz'))))
lines = [f'# v9 冻结 {datetime.datetime.now():%Y-%m-%d %H:%M:%S}，{len(files)} 个文件'] + [f'{sha(f)}  {f}' for f in files]
open(os.path.join(C.PROJ, 'freeze_v9_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
sys.stdout.reconfigure(encoding='utf-8'); print(lines[0])
