"""活人基准扩充 第 2 轮：逐个 GSE 读样本字段（GEO acc.cgi targ=gsm view=brief form=text，只有描述，不含表达数据表），
提取年龄、个体编号、疾病/状态字段。已下载的原文会复用（可断点续跑）。
用法：python -I bx_fields.py <检索输出目录>"""
import sys, os, re, time, json, statistics, urllib.request, collections
d = sys.argv[1]; raw = os.path.join(d, 'fields_raw'); os.makedirs(raw, exist_ok=True)
U = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={}&targ={}&view=brief&form=text'
def get(url):
    for i in range(5):
        try:
            with urllib.request.urlopen(url, timeout=180) as r: return r.read().decode('utf-8', 'replace')
        except Exception as e:
            err = e; time.sleep(4 + 5 * i)
    raise err
AGE_KEY = re.compile(r'\bage\b|age[ _(]|_age|age$|donor age|age at', re.I)
AGE_BAD = re.compile(r'stage|passage|gestation|average|percentage|dosage|lineage|storage|age of onset|onset|diagnos|menarche|menopause|gestational|bone age|dna ?m ?age|epigenetic|predicted|delta', re.I)
ID_KEY = re.compile(r'subject|patient|donor|individual|participant|person|^id$|sample id|case', re.I)
STATUS_KEY = re.compile(r'disease|status|diagnos|condition|group|phenotype|health|tissue|cell type|treatment|smok|bmi|sex|gender', re.I)
def parse_age(v):
    s = v.lower().replace(',', '.')
    m = re.findall(r'\d+(?:\.\d+)?', s)
    if not m: return None
    if ('month' in s or 'mo' in s.split()) and 'year' not in s: return float(m[0]) / 12
    if 'week' in s or 'day' in s: return float(m[0]) / 52 if 'week' in s else float(m[0]) / 365
    if len(m) >= 2 and re.search(r'\d\s*(-|to|–)\s*\d', s): return (float(m[0]) + float(m[1])) / 2
    x = float(m[0])
    return x if 0 <= x <= 110 else None
gses = [g.strip() for g in open(os.path.join(d, 'keep_gse.txt')) if g.strip()]
summ = {}
done_path = os.path.join(d, 'fields_summary.json')
if os.path.exists(done_path): summ = json.load(open(done_path, encoding='utf-8'))
for n, g in enumerate(gses):
    if g in summ and 'error' not in summ[g]: continue
    fs = os.path.join(raw, g + '_gsm.txt')
    try:
        if not os.path.exists(fs): open(fs, 'w', encoding='utf-8').write(get(U.format(g, 'gsm'))); time.sleep(0.4)
    except Exception as e:
        print(g, 'FAIL', e, flush=True); summ[g] = dict(error=str(e)); continue
    t = open(fs, encoding='utf-8').read()
    assert '!Sample_table_begin' not in t  # 确认没有表达数据表
    samples = t.split('^SAMPLE = ')[1:]
    keys = collections.defaultdict(collections.Counter); per = []
    srcs = collections.Counter()
    for s in samples:
        ch = {}
        for line in s.splitlines():
            if line.startswith('!Sample_characteristics_ch1 = '):
                v = line.split(' = ', 1)[1]
                k, val = (v.split(':', 1) + [''])[:2] if ':' in v else ('(no key)', v)
                k = k.strip().lower(); val = val.strip(); ch[k] = val; keys[k][val] += 1
            elif line.startswith('!Sample_source_name_ch1'): srcs[line.split(' = ', 1)[1]] += 1
        per.append(ch)
    age_keys = [k for k in keys if AGE_KEY.search(k) and not AGE_BAD.search(k)]
    best = None
    for k in age_keys:
        vals = [parse_age(c[k]) for c in per if k in c]
        num = [x for x in vals if x is not None]
        cand = dict(key=k, n_num=len(num), n_present=sum(k in c for c in per))
        if num:
            cand.update(min=min(num), max=max(num), sd=round(statistics.pstdev(num), 2), n_distinct=len(set(num)))
        if best is None or cand['n_num'] > best['n_num']: best = cand
    id_keys = [k for k in keys if ID_KEY.search(k) and len(keys[k]) > 1]
    idinfo = {k: dict(n_unique=len(keys[k]), n_samples=sum(keys[k].values())) for k in id_keys}
    if best and best['n_num'] and id_keys:  # 有数值年龄的样本中，按个体编号去重后的人数（取去重后最少的编号字段，偏保守）
        best['n_indiv'] = min(len({c[k] for c in per if k in c and best['key'] in c and parse_age(c[best['key']]) is not None}) for k in id_keys)
    status = {k: dict(n_values=len(keys[k]), top=dict(keys[k].most_common(8))) for k in keys if STATUS_KEY.search(k) and k not in age_keys}
    summ[g] = dict(n=len(samples), age=best, age_keys=age_keys, ids=idinfo, status=status, sources=dict(srcs.most_common(6)),
                   other_keys=[k for k in keys if k not in age_keys and k not in status][:20])
    if n % 20 == 0:
        print(n, g, len(samples), best, flush=True)
        json.dump(summ, open(done_path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
json.dump(summ, open(done_path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('done', len(summ))
