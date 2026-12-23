"""活人基准扩充 人工审阅辅助：对指定候选，列出“有数值年龄的样本”在各状态/组织字段上的取值分布与年龄范围，用于确定健康或对照子集人数。
只读样本描述原文（GEO fields_raw、ArrayExpress ae_sdrf），不含表达值。用法：python -I bx_subsets.py <检索输出目录> ACC1 ACC2 ..."""
import sys, os, re, json, collections, statistics
d = sys.argv[1]
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bx_fields.py'), encoding='utf-8').read()
ns = {'re': re}; exec(src[src.index('AGE_KEY ='):src.index('gses =')], ns)
pa, AK, AB = ns['parse_age'], ns['AGE_KEY'], ns['AGE_BAD']
STAT = re.compile(r'disease|status|diagnos|condition|group|phenotype|health|tissue|cell type|source|organism part|clinical|smok|crc|state|treatment|visit|time', re.I)
def geo_samples(g):
    t = open(os.path.join(d, 'fields_raw', g + '_gsm.txt'), encoding='utf-8').read()
    out = []
    for s in t.split('^SAMPLE = ')[1:]:
        ch = {}
        for line in s.splitlines():
            if line.startswith('!Sample_characteristics_ch1 = '):
                v = line.split(' = ', 1)[1]
                k, val = (v.split(':', 1) + [''])[:2] if ':' in v else ('(no key)', v)
                ch[k.strip().lower()] = val.strip()
            elif line.startswith('!Sample_source_name_ch1'): ch['source'] = line.split(' = ', 1)[1]
        out.append(ch)
    return out
def ae_samples(a):
    L = [l.split('\t') for l in open(os.path.join(d, 'ae_sdrf', a + '.sdrf.txt'), encoding='utf-8').read().splitlines() if l.strip()]
    h = [c.strip() for c in L[0]]; seen = {}; ind = next((i for i, c in enumerate(h) if re.search(r'individual|donor|subject', c, re.I)), 0)
    for r in L[1:]:
        r = r + [''] * (len(h) - len(r))
        seen.setdefault(r[ind], {h[i].lower(): r[i] for i in range(len(h))})
    return list(seen.values())
for acc in sys.argv[2:]:
    S = ae_samples(acc) if acc.startswith('E-') else geo_samples(acc)
    keys = collections.Counter(k for s in S for k in s)
    ak = [k for k in keys if AK.search(k) and not AB.search(k)]
    ak = max(ak, key=lambda k: sum(pa(s.get(k, '')) is not None for s in S)) if ak else None
    A = [s for s in S if ak and pa(s.get(ak, '')) is not None]
    print(f'== {acc}: samples {len(S)}, with age {len(A)} (key={ak})')
    for k in keys:
        if not STAT.search(k) or k == ak: continue
        c = collections.Counter(s.get(k, '') for s in A)
        if 1 < len(c) <= 12 or (k == 'source' and len(c) <= 12):
            parts = []
            for v, n in c.most_common(8):
                ages = [pa(s[ak]) for s in A if s.get(k, '') == v]
                parts.append(f"{v[:40]!r}:{n}({min(ages):.0f}-{max(ages):.0f})")
            print(f'   {k[:40]}: ' + '; '.join(parts))
