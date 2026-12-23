#!/usr/bin/env python3
"""v7 冻结：规则、代码、引用代码与全部输入文件的 SHA256 → freeze_v7_sha256.txt。用法：python -I v7_freeze.py"""
import os, sys, glob, hashlib, datetime
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE)
import aging_config as C
def sha(f):
    h = hashlib.sha256()
    with open(f, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''): h.update(b)
    return h.hexdigest()
D = os.environ.get('AGING_DATA', 'external_data')
files = ([os.path.join(C.PROJ, 'rules_v7.md')] + sorted(glob.glob(os.path.join(HERE, '*.py')))
         + [os.path.join(CODE, 'aging_config.py'), os.path.join(CODE, 'v5', 'v5_lib.py'), os.path.join(C.COMMON, 'geo.py')]
         + [os.path.join(D, 'annotation', f) for f in ('biomart_transcript_length.tsv', 'Human.MitoCarta3.0.xls', 'quickgo_translation_init_elong_term.tsv')]
         + [os.path.join(D, 'published_lists', 'yamamoto2022', 'x', f) for f in ('multiSNP_results.xlsx', 'README.md')]
         + [os.path.join(D, 'benchmarks', 'glass', 'x', f) for f in ('gb-2013-14-7-r75-S2.TXT', 'gb-2013-14-7-r75-S3.TXT')]
         + [os.path.join(D, 'benchmarks', 'peters', 'x', 'ncomms9570-s2.xlsx'), os.path.join(C.PROJ, 'results_v5', 'muscle_benchmark_z.tsv')]
         + [os.path.join(D, 'gtex_v10_meta', f) for f in ('GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt', 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt')]
         + sorted(glob.glob(os.path.join(D, 'gtex_v10_counts', 'gene_reads_v10_*.gct.gz'))) + sorted(glob.glob(os.path.join(D, 'pydeps', 'xlrd', '*.py'))))
lines = [f'# v7 冻结 {datetime.datetime.now():%Y-%m-%d %H:%M:%S}，{len(files)} 个文件'] + [f'{sha(f)}  {f}' for f in files]
open(os.path.join(C.PROJ, 'freeze_v7_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
sys.stdout.reconfigure(encoding='utf-8'); print(lines[0])
