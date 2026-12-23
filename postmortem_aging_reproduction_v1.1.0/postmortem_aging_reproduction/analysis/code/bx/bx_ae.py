"""活人基准扩充 ArrayExpress 补充（规则见 rules_benchmark_search.md）：BioStudies 检索 → 去掉 GEO 镜像（E-GEOD-）→ 读 SDRF 样本表（只有描述，不含表达值）
→ 提取年龄、个体、技术、疾病字段 → 按与 GEO 相同的数字条件分级。用法：python -I bx_ae.py <输出目录>"""
import sys, os, re, json, time, csv, statistics, urllib.request, urllib.parse, collections
out = sys.argv[1]; raw = os.path.join(out, 'ae_sdrf'); os.makedirs(raw, exist_ok=True)
def get(url, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r: return r.read().decode('utf-8', 'replace')
        except Exception as e:
            err = e; time.sleep(3 + 4 * i)
    raise err
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bx_fields.py'), encoding='utf-8').read()
ns = {'re': re}; exec(src[src.index('AGE_KEY ='):src.index('gses =')], ns)
parse_age, AGE_BAD = ns['parse_age'], ns['AGE_BAD']
TISSUES = {
    'blood': '"whole blood" OR "peripheral blood" OR PBMC OR monocytes', 'skin': 'skin OR epidermis OR dermis',
    'adipose': '"adipose tissue" OR "subcutaneous adipose" OR omental', 'lung': 'lung OR bronchial OR "airway epithelium"',
    'colon': 'colon OR colonic OR rectal', 'small_intestine': '"small intestine" OR ileum OR duodenum', 'stomach': 'stomach OR gastric',
    'esophagus': 'esophagus OR oesophagus', 'liver': 'liver', 'kidney': 'kidney OR renal', 'heart': 'heart OR cardiac OR myocardium',
    'artery': 'artery OR aorta', 'brain': 'brain OR cortex OR hippocampus', 'pituitary': 'pituitary', 'adrenal': 'adrenal',
    'thyroid': 'thyroid', 'pancreas': 'pancreas OR islets', 'spleen': 'spleen', 'prostate': 'prostate', 'testis': 'testis OR testicular',
    'ovary': 'ovary OR ovarian', 'uterus': 'endometrium OR uterus', 'cervix': 'cervix', 'vagina': 'vagina OR vaginal',
    'breast': 'breast OR mammary', 'bladder': 'bladder', 'nerve': '"tibial nerve" OR "peripheral nerve"', 'salivary': '"salivary gland"',
    'fallopian': '"fallopian tube"', 'fibroblast': '"dermal fibroblasts" OR "skin fibroblasts"'}
AGEQ = '(aging OR ageing OR "age-related" OR elderly OR age)'
API = 'https://www.ebi.ac.uk/biostudies/api/v1/arrayexpress/search?'
hits = {}
for t, tq in TISSUES.items():
    q = f'({tq}) AND {AGEQ}'; n = 0
    for page in range(1, 11):
        r = json.loads(get(API + urllib.parse.urlencode(dict(query=q, organism='homo sapiens', pageSize=100, page=page))))
        for h in r.get('hits', []):
            a = h['accession']
            if a.startswith('E-GEOD-'): continue
            hits.setdefault(a, dict(title=h.get('title', ''), groups=set()))['groups'].add(t); n += 1
        if len(r.get('hits', [])) < 100: break
        time.sleep(0.3)
    print(t, 'non-GEO hits', n, flush=True)
rows = []
for k, (a, h) in enumerate(sorted(hits.items())):
    fp = os.path.join(raw, a + '.sdrf.txt')
    try:
        if not os.path.exists(fp): open(fp, 'w', encoding='utf-8').write(get(f'https://www.ebi.ac.uk/biostudies/files/{a}/{a}.sdrf.txt', 3)); time.sleep(0.3)
    except Exception as e:
        rows.append(dict(acc=a, grade='error', groups=';'.join(sorted(h['groups'])), title=h['title'], note=str(e)[:80])); continue
    lines = [l.split('\t') for l in open(fp, encoding='utf-8').read().splitlines() if l.strip()]
    if len(lines) < 2:
        rows.append(dict(acc=a, grade='error', groups=';'.join(sorted(h['groups'])), title=h['title'], note='empty sdrf')); continue
    head, body = [c.strip() for c in lines[0]], lines[1:]
    col = lambda pat: [i for i, c in enumerate(head) if re.search(pat, c, re.I)]
    agec = [i for i in col(r'characteristics\s*\[[^]]*\bage\b[^]]*\]') if not AGE_BAD.search(head[i])]
    srcc = col(r'^source name$'); indc = col(r'characteristics\s*\[(individual|donor|subject|patient)')
    techc = col(r'comment\s*\[library_strategy\]|technology type|assay type'); disc = col(r'characteristics\s*\[(disease|organism part|cell type|disease state|individual status|clinical)')
    keyc = (indc or srcc or [0])[0]
    per = {}
    for row in body:
        row = row + [''] * (len(head) - len(row))
        ind = row[keyc]
        if ind not in per: per[ind] = row
    best = None
    for i in agec:
        num = [parse_age(r[i]) for r in per.values()]; num = [x for x in num if x is not None]
        c = dict(key=head[i], n=len(num))
        if num: c.update(min=min(num), max=max(num), sd=round(statistics.pstdev(num), 2), nd=len(set(num)))
        if best is None or c['n'] > best['n']: best = c
    b = best or dict(n=0)
    span = b.get('max', 0) - b.get('min', 0) if b['n'] else 0; sd = b.get('sd', 0)
    if b['n'] and b.get('nd', 0) <= 3: grade = 'group'
    elif b['n'] >= 100 and span >= 30 and sd >= 8: grade = 'big'
    elif b['n'] >= 40 and span >= 30 and sd >= 8: grade = 'small'
    elif agec and not b['n']: grade = 'group'
    else: grade = 'none'
    tech = collections.Counter(r[techc[0]] for r in body if techc and len(r) > techc[0]).most_common(2) if techc else []
    dis = {head[i]: [v for v, _ in collections.Counter(r[i] for r in body if len(r) > i).most_common(5)] for i in disc[:4]}
    rows.append(dict(acc=a, grade=grade, groups=';'.join(sorted(h['groups'])), n_rows=len(body), n_indiv=len(per), n_age=b['n'],
                     age_min=b.get('min', ''), age_max=b.get('max', ''), age_sd=sd, age_key=b.get('key', ''), tech=str(tech), status=str(dis), title=h['title']))
    if k % 25 == 0: print(k, a, grade, b, flush=True)
order = {'big': 0, 'small': 1, 'group': 2, 'none': 3, 'error': 4}
rows.sort(key=lambda r: (order[r['grade']], r['groups'], -int(r.get('n_age') or 0)))
fields = ['acc', 'grade', 'groups', 'n_rows', 'n_indiv', 'n_age', 'age_min', 'age_max', 'age_sd', 'age_key', 'tech', 'status', 'title', 'note']
with open(os.path.join(out, 'ae_graded.tsv'), 'w', encoding='utf-8', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore', restval=''); w.writeheader(); w.writerows(rows)
print(collections.Counter(r['grade'] for r in rows))
