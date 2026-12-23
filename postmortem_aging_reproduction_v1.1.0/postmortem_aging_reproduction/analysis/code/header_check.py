"""冻结前的表头核查（2026-10-28）：下载 RNA-seq 计数文件，只读第一行（列名 = 样本名），不解析任何数值行。
目的：让读取规则里的“列名 → GSM”对应写得准确，减少冻结后的读取修复。用法：python -I header_check.py <数据目录>"""
import sys, os, gzip, re, json, urllib.request
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
DATA = sys.argv[1]
UA = {'User-Agent': 'Mozilla/5.0 (research script)'}
FILES = {
    'GSE303107': 'GSE303107_counts.csv.gz', 'GSE144304': 'GSE144304_JoinedCounts.txt.gz',
    'GSE167186': 'GSE167186_counts.csv.gz', 'GSE175495': 'GSE175495_Muscle_simple_counts.txt.gz',
    'GSE97084': 'GSE97084_GeneCount_raw.tsv.gz', 'GSE97084b': 'GSE97084_GeneCount_raw_2.tsv.gz',
    'GSE113165': 'GSE113165_counts.txt.gz', 'GSE157585': 'GSE157585_Kulkarni_Peck_et_al_MASTERS_raw_counts.txt.gz',
    'GSE235781': 'GSE235781_counts_geo.txt.gz', 'GSE200398': 'GSE200398_Kallisto_raw_counts.csv.gz',
    'GSE271607': 'GSE271607_Read_counts.txt.gz', 'GSE310858': 'GSE310858_Read_counts.txt.gz',
    'GSE310878': 'GSE310878_GeneCounts.tsv.gz', 'GSE242202': 'GSE242202_Read_counts.txt.gz',
}
def stub(a):
    p, n = re.match(r'([A-Z]+)(\d+)$', a).groups(); return p + (n[:-3] if len(n) > 3 else '') + 'nnn'
out = {}
for key, fn in FILES.items():
    g = key.rstrip('b'); dest = os.path.join(DATA, g, fn); os.makedirs(os.path.dirname(dest), exist_ok=True)
    if not os.path.exists(dest):
        u = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{stub(g)}/{g}/suppl/{fn}'
        with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=300) as r, open(dest + '.part', 'wb') as f: f.write(r.read())
        os.replace(dest + '.part', dest)
    with gzip.open(dest, 'rt', errors='replace') as f: header = f.readline().rstrip('\r\n')
    sep = ',' if header.count(',') > header.count('\t') else '\t'
    cols = [c.strip('"') for c in header.split(sep)]
    out[key] = cols
    print(f'## {key} {fn} sep={"comma" if sep == "," else "tab"} ncol={len(cols)}')
    print('   ', cols[:8], '...', cols[-4:])
json.dump(out, open(os.path.join(DATA, '_header_check.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=0)
