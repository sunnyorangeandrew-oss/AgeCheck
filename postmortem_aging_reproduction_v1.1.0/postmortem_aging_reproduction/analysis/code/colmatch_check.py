"""冻结前核查：计数表列名能否对应到 GSM（只用表头与 GEO 样本描述）。用法：python -I colmatch_check.py <header_json> <gsm_raw_dir>"""
import sys, os, re, json
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
H = json.load(open(sys.argv[1], encoding='utf-8')); RAW = sys.argv[2]
def gsm_text(g):
    t = open(os.path.join(RAW, f'{g}_gsm.txt'), encoding='utf-8').read()
    out = {}
    for s in t.split('^SAMPLE = ')[1:]:
        acc = s.split('\n', 1)[0].strip()
        keep = [l.split(' = ', 1)[1] for l in s.splitlines() if l.startswith(('!Sample_title', '!Sample_description', '!Sample_supplementary_file', '!Sample_characteristics', '!Sample_platform_id'))]
        out[acc] = ' | '.join(keep)
    return out
def core(c):
    c = os.path.basename(c)
    c = re.sub(r'(\.sorted\.bam|\.bam|_GeneCount|\.fastq\.count|_sequence\.fastq\.gz|\.fastq\.gz)$', '', c)
    return c.strip()
for key, cols in H.items():
    g = key.rstrip('b'); T = gsm_text(g)
    data_cols = cols[1:]
    hits = {}; amb = []; miss = []
    for c in data_cols:
        k = core(c)
        if not k or k.lower() in ('chr', 'geneid', 'genename', 'start', 'stop', 'end', 'strand', 'length', 'codinglength', 'gene_name', 'gene_biotype', 'symbol'): continue
        h = [a for a, t in T.items() if re.search(r'(?<![A-Za-z0-9])' + re.escape(k) + r'(?![A-Za-z0-9])', t)]
        if len(h) == 1: hits[c] = h[0]
        elif h: amb.append((k, len(h)))
        else: miss.append(k)
    print(f'## {key}: GSM={len(T)} cols={len(data_cols)} unique={len(hits)} ambiguous={len(amb)} missing={len(miss)}')
    if amb: print('   amb', amb[:4])
    if miss: print('   miss', miss[:6])
    ex = list(T.items())[0]; print('   gsm example:', ex[0], ex[1][:230])
