"""活人基准扩充 第 3 轮辅助：把 big/small 候选按“样本来源 + 组织字段”归到 GTEx 组织，标出病人/肿瘤/死后线索，输出供人工审阅的紧凑表。
不改变分级，只辅助人工判断。用法：python -I bx_review.py <检索输出目录>"""
import sys, os, json, csv, re, collections
d = sys.argv[1]
summ = json.load(open(os.path.join(d, 'fields_summary.json'), encoding='utf-8'))
geo = [r for r in csv.DictReader(open(os.path.join(d, 'graded.tsv'), encoding='utf-8'), delimiter='\t') if r['grade'] in ('big', 'small')]
ae = [r for r in csv.DictReader(open(os.path.join(d, 'ae_graded.tsv'), encoding='utf-8'), delimiter='\t') if r['grade'] in ('big', 'small')]
TIS = [('blood', r'whole blood|peripheral blood|\bblood\b|pbmc|monocyte|leukocyte|lymphocyte|neutrophil|t cell|cd4|cd8|b cell|nk cell|platelet|buffy'),
       ('skin', r'skin|epiderm|dermis|keratinocyte'), ('adipose', r'adipose|fat\b|omental|omentum'), ('muscle', r'muscle|vastus|myo'),
       ('lung', r'lung|bronch|airway|alveol'), ('colon', r'colon|rect|sigmoid|cecum|caecum'), ('small_intestine', r'ileum|ileal|duoden|jejun|small intestin'),
       ('stomach', r'stomach|gastric|antrum|corpus'), ('esophagus', r'esophag|oesophag'), ('liver', r'liver|hepat'), ('kidney', r'kidney|renal|glomer|tubul'),
       ('heart', r'heart|cardiac|myocard|atri|ventric'), ('artery', r'artery|aort|arterial|carotid|vessel'), ('brain', r'brain|cortex|hippocamp|cerebell|neuron'),
       ('thyroid', r'thyroid'), ('pancreas', r'pancrea|islet'), ('spleen', r'spleen'), ('prostate', r'prostat'), ('testis', r'testis|testes|testic'),
       ('ovary', r'ovar'), ('uterus', r'endometri|uter|myometri'), ('cervix', r'cervi'), ('vagina', r'vagin'), ('breast', r'breast|mammar'),
       ('bladder', r'bladder|urothel'), ('nerve', r'nerve'), ('salivary', r'saliva'), ('fibroblast', r'fibroblast'), ('adrenal', r'adrenal'),
       ('nasal_oral', r'nasal|buccal|oral|gingiv|mouth'), ('bone_marrow', r'bone marrow|cd34'), ('placenta', r'placent|cord blood|umbilical')]
DIS = r'cancer|carcinoma|tumou?r|adenoma|leukemi|lymphoma|melanoma|sepsis|septic|covid|sars|hiv|tuberc|malaria|crohn|colitis|ibd|nafld|nash|cirrho|fibrosis|hepatitis|copd|asthma|diabet|obes|alzheimer|parkinson|schizo|depress|bipolar|lupus|arthritis|psoria|sclerosis|transplant|failure|infarct|stroke|kawasaki|dengue|influenza|trauma|burn|icu|critical'
HEALTHY = r'healthy|control|normal|non-diseased|volunteer'
def tissue(text):
    t = text.lower()
    for name, pat in TIS:
        if re.search(pat, t): return name
    return '?'
out = []
def add(src, acc, grade, n_eff, amin, amax, sd, groups, title, sources, status):
    stxt = ' '.join(sources)
    tis = tissue(stxt) if tissue(stxt) != '?' else tissue(title)
    alltxt = (title + ' ' + stxt + ' ' + status).lower()
    dis = sorted(set(m.group(0) for m in re.finditer(DIS, alltxt)))
    flags = []
    if dis: flags.append('dis:' + ','.join(dis[:4]))
    if re.search(HEALTHY, alltxt): flags.append('has_healthy')
    if re.search(r'postmortem|post-mortem|autopsy|deceased', alltxt): flags.append('POSTMORTEM?')
    out.append(dict(src=src, acc=acc, grade=grade, tissue=tis, n_eff=n_eff, age=f'{amin}-{amax}', sd=sd, groups=groups,
                    flags=' '.join(flags), title=title[:110], sources=' | '.join(sources)[:120], status=status[:300]))
for r in geo:
    s = summ.get(r['gse'], {})
    st = s.get('status', {})
    stat = '; '.join(f"{k}={list(v['top'])[:4]}" for k, v in st.items() if not re.search(r'sex|gender|bmi', k))[:300]
    add('GEO', r['gse'], r['grade'], r['n_eff'], r['age_min'], r['age_max'], r['age_sd'], r['groups'], r['title'], list(s.get('sources', {}))[:3], stat)
for r in ae:
    add('AE', r['acc'], r['grade'], r['n_age'], r['age_min'], r['age_max'], r['age_sd'], r['groups'], r['title'], [], r['status'])
out.sort(key=lambda x: (x['tissue'], x['grade'], -float(x['n_eff'] or 0)))
with open(os.path.join(d, 'review.tsv'), 'w', encoding='utf-8', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter='\t'); w.writeheader(); w.writerows(out)
with open(os.path.join(d, 'review_compact.txt'), 'w', encoding='utf-8') as f:
    for x in out:
        f.write(f"[{x['tissue']}] {x['acc']} {x['grade']} n={x['n_eff']} age={x['age']} sd={x['sd']} {x['flags']}\n   T: {x['title']}\n   S: {x['sources']}\n   K: {x['status'][:220]}\n")
print(collections.Counter(x['tissue'] for x in out))
