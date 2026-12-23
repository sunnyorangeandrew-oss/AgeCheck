"""活人基准扩充 第 0 步：GEO 按组织检索（只用 esearch/esummary 系列级元数据，不下载表达数据）。
用法：python -I bx_search.py <输出目录>"""
import sys, os, json, time, csv, urllib.request, urllib.parse
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
E = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(url):
    for i in range(5):
        try:
            with urllib.request.urlopen(url, timeout=90) as r: return r.read().decode('utf-8')
        except Exception as e:
            err = e; time.sleep(3 + 4 * i)
    raise err
def any_of(*w): return '(' + ' OR '.join(f'"{x}"[All Fields]' for x in w) + ')'
TISSUES = {
    'blood': any_of('whole blood', 'peripheral blood', 'PBMC', 'peripheral blood mononuclear', 'monocytes', 'blood leukocytes', 'neutrophils', 'T cells'),
    'skin': any_of('skin', 'epidermis', 'dermis', 'skin biopsy'),
    'adipose': any_of('adipose tissue', 'subcutaneous fat', 'subcutaneous adipose', 'omental', 'visceral fat', 'visceral adipose'),
    'lung': any_of('lung', 'bronchial', 'airway epithelium', 'small airway', 'bronchial brushing'),
    'colon': any_of('colon', 'colonic', 'rectum', 'rectal', 'sigmoid', 'colonic mucosa'),
    'small_intestine': any_of('small intestine', 'ileum', 'ileal', 'duodenum', 'duodenal', 'jejunum'),
    'stomach': any_of('stomach', 'gastric mucosa', 'gastric'),
    'esophagus': any_of('esophagus', 'esophageal', 'oesophagus', 'oesophageal'),
    'liver': any_of('liver', 'hepatic'),
    'kidney': any_of('kidney', 'renal'),
    'heart': any_of('heart', 'cardiac', 'myocardium', 'atrial appendage', 'left ventricle', 'right atrium'),
    'artery': any_of('artery', 'aorta', 'aortic', 'coronary artery', 'arterial'),
    'brain': any_of('brain', 'cerebral cortex', 'hippocampus', 'prefrontal cortex', 'cerebellum', 'temporal lobe'),
    'pituitary': any_of('pituitary'),
    'adrenal': any_of('adrenal gland', 'adrenal'),
    'thyroid': any_of('thyroid'),
    'pancreas': any_of('pancreas', 'pancreatic', 'pancreatic islets', 'islets'),
    'spleen': any_of('spleen', 'splenic'),
    'prostate': any_of('prostate'),
    'testis': any_of('testis', 'testes', 'testicular'),
    'ovary': any_of('ovary', 'ovarian'),
    'uterus': any_of('uterus', 'endometrium', 'endometrial', 'myometrium'),
    'cervix': any_of('cervix', 'cervical epithelium', 'ectocervix', 'endocervix'),
    'vagina': any_of('vagina', 'vaginal'),
    'breast': any_of('breast tissue', 'mammary', 'breast'),
    'bladder': any_of('urinary bladder', 'bladder'),
    'nerve': any_of('tibial nerve', 'peripheral nerve', 'sural nerve'),
    'salivary': any_of('salivary gland', 'minor salivary'),
    'fallopian': any_of('fallopian tube'),
    'fibroblast': any_of('dermal fibroblasts', 'skin fibroblasts', 'dermal fibroblast'),
}
AGING = any_of('aging', 'ageing', 'age-related', 'chronological age', 'elderly', 'older adults', 'longevity', 'age effect')
FILT = ' AND "Homo sapiens"[Organism] AND gse[Entry Type] AND ("expression profiling by array"[DataSet Type] OR "expression profiling by high throughput sequencing"[DataSet Type])'
ids, log = {}, []
CACHE = os.path.join(out, 'esearch_ids.json')  # 修订 bx-1：缓存检索结果，esummary 失败时不必重跑检索
if os.path.exists(CACHE):
    c = json.load(open(CACHE, encoding='utf-8')); ids = {k: set(v) for k, v in c['ids'].items()}; log = c['log']; TISSUES = {}
for t, tq in TISSUES.items():
    for qk, q in (('A', tq + ' AND ' + AGING + ' AND 40:1000000[n_samples]'), ('B', tq + ' AND 100:1000000[n_samples]')):
        u = E + 'esearch.fcgi?' + urllib.parse.urlencode(dict(db='gds', term=q + FILT, retmax=5000, retmode='json'))
        r = json.loads(get(u))['esearchresult']
        log.append(dict(tissue=t, query=qk, count=r['count'], term=q + FILT)); print(t, qk, r['count'], flush=True)
        for i in r['idlist']: ids.setdefault(i, set()).add(t + ':' + qk)
        time.sleep(0.4)
json.dump(dict(ids={k: sorted(v) for k, v in ids.items()}, log=log), open(CACHE, 'w', encoding='utf-8'))
rows, L = [], list(ids)
for j in range(0, len(L), 100):
    u = E + 'esummary.fcgi?' + urllib.parse.urlencode(dict(db='gds', id=','.join(L[j:j + 100]), retmode='json'))
    for k in range(6):  # 修订 bx-1：返回体缺 result（限流或临时错误）时重试
        res = json.loads(get(u)).get('result')
        if res: break
        time.sleep(5 + 5 * k)
    else: raise RuntimeError('esummary failed at batch %d' % j)
    for i in res.get('uids', []):
        s = res[i]
        rows.append(dict(gse='GSE' + s.get('gse', ''), hits='+'.join(sorted(ids[i])), n=s.get('n_samples'),
                         gpl='GPL' + str(s.get('gpl', '')).replace(';', ';GPL'), type=s.get('gdstype', ''), date=s.get('pdat', ''),
                         title=s.get('title', '').replace('\t', ' '), summary=s.get('summary', '').replace('\t', ' ').replace('\n', ' ')[:1500]))
    time.sleep(0.4)
with open(os.path.join(out, 'search_log.tsv'), 'w', encoding='utf-8', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(log[0]), delimiter='\t'); w.writeheader(); w.writerows(log)
with open(os.path.join(out, 'geo_raw.tsv'), 'w', encoding='utf-8', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
print('total GSE', len(rows))
