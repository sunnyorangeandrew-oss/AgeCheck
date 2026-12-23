"""v2 冻结前的表头核查：下载 v2 新队列的计数文件，只读第一行（样本名）与第一列名，不解析数值；并测试列名 → GSM 的对应。
用法：python -I v2_header_check.py <数据目录> <gsm_raw_dir>"""
import sys, os, gzip, re, json, urllib.request
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
DATA, RAW = sys.argv[1], sys.argv[2]
UA = {'User-Agent': 'Mozilla/5.0 (research script)'}
FILES = {'GSE249921': 'GSE249921_20231208-For-GEO-Raw-Counts.tsv.gz', 'GSE111016': 'GSE111016_allSamplesCounts_htseqcov1_sss_forGEO.csv.gz',
         'GSE111010': 'GSE111010_allSamplesCounts_htseqcov1_jss_forGEO.csv.gz', 'GSE111006': 'GSE111006_allSamplesCounts_htseqcov1_hss_forGEO.csv.gz',
         'GSE174106': 'GSE174106_Bechet_Raw_Counts.txt.gz', 'GSE226151': 'GSE226151_SKELETAL_MUSCLE_READ_COUNT.txt.gz',
         'GSE224900': 'GSE224900_19565R_counts.txt.gz', 'GSE224900b': 'GSE224900_20063R_counts.txt.gz', 'GSE277819': 'GSE277819_raw_counts.txt.gz',
         'GSE151066': 'GSE151066_rsem_genes_count.txt.gz', 'GSE209880': 'GSE209880_muscle_long_counts.txt.gz', 'GSE267512': 'GSE267512_GeneCounts_RAW_DATA.csv.gz'}
def stub(a):
    p, n = re.match(r'([A-Z]+)(\d+)$', a).groups(); return p + (n[:-3] if len(n) > 3 else '') + 'nnn'
def gsm_text(g):
    t = open(os.path.join(RAW, f'{g}_gsm.txt'), encoding='utf-8').read(); out = {}
    for s in t.split('^SAMPLE = ')[1:]:
        acc = s.split('\n', 1)[0].strip()
        out[acc] = ' | '.join(l.split(' = ', 1)[1] for l in s.splitlines() if l.startswith(('!Sample_title', '!Sample_description', '!Sample_characteristics')))
    return out
res = {}
for key, fn in FILES.items():
    g = key.rstrip('b'); dest = os.path.join(DATA, g, fn); os.makedirs(os.path.dirname(dest), exist_ok=True)
    if not os.path.exists(dest):
        with urllib.request.urlopen(urllib.request.Request(f'https://ftp.ncbi.nlm.nih.gov/geo/series/{stub(g)}/{g}/suppl/{fn}', headers=UA), timeout=600) as r, open(dest + '.part', 'wb') as f: f.write(r.read())
        os.replace(dest + '.part', dest)
    with gzip.open(dest, 'rt', errors='replace') as f: header = f.readline().rstrip('\r\n')
    sep = ',' if header.count(',') > header.count('\t') else '\t'
    cols = [c.strip('"') for c in header.split(sep)]; res[key] = cols
    T = gsm_text(g); hit = 0; amb = 0
    for c in cols[1:]:
        k = re.sub(r'(\.sorted\.bam|\.bam|\.genes\.results|_counts?)$', '', os.path.basename(c)).strip()
        if not k: continue
        h = [a for a, t in T.items() if re.search(r'(?<![A-Za-z0-9])' + re.escape(k) + r'(?![A-Za-z0-9])', t)]
        hit += len(h) == 1; amb += len(h) > 1
    print(f'## {key}: ncol={len(cols)} GSM={len(T)} unique-match={hit} ambiguous={amb}  first={cols[:4]} last={cols[-2:]}')
    print('   gsm example:', list(T.items())[0][1][:200])
json.dump(res, open(os.path.join(DATA, '_v2_header_check.json'), 'w', encoding='utf-8'), ensure_ascii=False)
