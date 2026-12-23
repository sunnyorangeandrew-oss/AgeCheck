"""活人基准扩充 第 1 轮：按标题与摘要机械初筛（规则见 rules_benchmark_search.md）。
用法：python -I bx_screen1.py <检索输出目录>"""
import sys, os, csv, re
d = sys.argv[1]
rows = list(csv.DictReader(open(os.path.join(d, 'geo_raw.tsv'), encoding='utf-8'), delimiter='\t'))
NONPRIMARY = ['cell line', 'cultured', 'culture', 'in vitro', 'ipsc', 'induced pluripotent', 'organoid', 'xenograft']
NONHUMAN = ['mouse', 'mice', ' rat ', ' rats ', 'single-cell', 'single cell', 'scrna']
POSTMORTEM = ['postmortem', 'post-mortem', 'autopsy', 'cadaver', 'deceased donor', 'brain bank']
TUMOR = ['cancer', 'carcinoma', 'tumor', 'tumour', 'adenoma', 'neoplasm', 'leukemia', 'leukaemia', 'lymphoma', 'melanoma']
NORMAL = ['normal', 'adjacent', 'healthy', 'control', 'non-tumor', 'non-tumour', 'non-malignant', 'benign']
def hit(txt, words): return [w for w in words if w in txt]
out = []
for r in rows:
    txt = ' ' + re.sub(r'\s+', ' ', (r['title'] + ' ' + r['summary']).lower()) + ' '
    groups = {h.split(':')[0] for h in r['hits'].split('+')}
    why = []
    np_ = hit(txt, NONPRIMARY)
    if np_ and groups != {'fibroblast'}: why.append('nonprimary:' + ','.join(np_))
    nh = hit(txt, NONHUMAN)
    if nh: why.append('nonhuman/sc:' + ','.join(w.strip() for w in nh))
    pm = hit(txt, POSTMORTEM)
    if pm: why.append('postmortem:' + ','.join(pm))
    tu = hit(txt, TUMOR)
    if tu and not hit(txt, NORMAL): why.append('tumor_only:' + ','.join(tu))
    r2 = dict(r); r2['groups'] = ';'.join(sorted(groups)); r2['screen1'] = 'exclude' if why else 'keep'; r2['why'] = ' | '.join(why)
    out.append(r2)
with open(os.path.join(d, 'screen1.tsv'), 'w', encoding='utf-8', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter='\t'); w.writeheader(); w.writerows(out)
k = [r for r in out if r['screen1'] == 'keep']
print('total', len(out), 'keep', len(k))
open(os.path.join(d, 'keep_gse.txt'), 'w').write('\n'.join(r['gse'] for r in k))
