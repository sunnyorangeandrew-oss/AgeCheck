"""只读 series matrix 的样本描述行（!Sample_...，遇到表格开始即停止），汇总各字段取值；另读计数文件 / TPM 表的表头（第一行）与 SDRF。
不读取任何表达数值。用法：python -I bx_meta.py [目录]"""
import os, sys, gzip, glob, collections, tarfile
d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'benchmarks', 'geo3')
def meta(path):
    rows = collections.defaultdict(list)
    with gzip.open(path, 'rt', errors='replace') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'): break
            if line.startswith('!Sample_'):
                k, *v = line.rstrip('\n').split('\t'); rows[k].append([x.strip('"') for x in v])
    return rows
for p in sorted(glob.glob(os.path.join(d, 'GSE*', '*_series_matrix.txt.gz'))):
    R = meta(p); n = len(R.get('!Sample_geo_accession', [[]])[0])
    print(f'\n## {os.path.basename(p)}  samples={n}')
    for k in ('!Sample_title', '!Sample_source_name_ch1', '!Sample_platform_id'):
        if k in R: print(f'  {k}: {collections.Counter(R[k][0]).most_common(3)}')
    for v in R.get('!Sample_characteristics_ch1', []):
        keys = collections.Counter(x.split(':', 1)[0] for x in v if x)
        for key in keys:
            vals = collections.Counter(x.split(':', 1)[1].strip() for x in v if x.startswith(key + ':'))
            print(f'  char[{key}]: n={sum(vals.values())} distinct={len(vals)} top={vals.most_common(6)}')
for p in [os.path.join(d, 'GSE193677', 'GSE193677_MSCCR_Biopsy_counts.txt.gz')]:
    with gzip.open(p, 'rt') as f: h = f.readline().rstrip('\n').split('\t'); r1 = f.readline().split('\t')[0]
    print('\n## GSE193677 counts header:', len(h), h[:4], '... first row id:', r1)
for t in ('GSE164641', 'GSE205725'):
    with tarfile.open(os.path.join(d, t, f'{t}_RAW.tar')) as tf:
        m = tf.getmembers()[0]; g = gzip.open(tf.extractfile(m), 'rt'); lines = [g.readline().rstrip() for _ in range(3)]
    print(f'\n## {t} member {m.name}: first lines (ids only):', [l.split("\t")[0] for l in lines], 'ncol', len(lines[1].split('\t')))
with open(os.path.join(d, 'E-MTAB-8995', 'SIT_gene_TPMs.tsv')) as f: h = f.readline().rstrip('\n').split('\t'); r1 = f.readline().split('\t')[:2]
print('\n## E-MTAB-8995 TPM header:', len(h), h[:5], 'first row ids:', r1)
L = [l.rstrip('\n').split('\t') for l in open(os.path.join(d, 'E-MTAB-8995', 'E-MTAB-8995.sdrf.txt'), encoding='utf-8')]
print('## sdrf columns:', L[0]); print('   row1:', L[1])
