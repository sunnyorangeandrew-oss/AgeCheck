"""活人基准扩充 第 3 轮：按 rules_benchmark_search.md的数字条件程序分级（健康与否另行人工判断）。
数字等级：big（有效人数 ≥100）、small（40–99）、group（只有分组年龄）、none（无年龄或条件不足）。
年龄条件：跨度 ≥30 岁且标准差 ≥8 岁。有效人数 = 有数值年龄的样本数；若有个体编号字段，取按编号去重后的人数。
用法：python -I bx_grade.py <检索输出目录>"""
import sys, os, json, csv
d = sys.argv[1]
summ = json.load(open(os.path.join(d, 'fields_summary.json'), encoding='utf-8'))
meta = {r['gse']: r for r in csv.DictReader(open(os.path.join(d, 'screen1.tsv'), encoding='utf-8'), delimiter='\t')}
rows = []
for g, s in summ.items():
    m = meta.get(g, {})
    a = (s.get('age') or {}) if 'error' not in s else {}
    n_num = a.get('n_num', 0); n_eff = a.get('n_indiv', n_num) if a.get('n_indiv') else n_num
    span = (a.get('max', 0) - a.get('min', 0)) if n_num else 0; sd = a.get('sd', 0) or 0
    ok_age = span >= 30 and sd >= 8
    if 'error' in s: grade = 'error'
    elif n_num and a.get('n_distinct', 0) <= 3: grade = 'group'
    elif n_num and ok_age and n_eff >= 100: grade = 'big'
    elif n_num and ok_age and n_eff >= 40: grade = 'small'
    elif a.get('n_present', 0) and not n_num: grade = 'group'
    else: grade = 'none'
    st = s.get('status', {}) if 'error' not in s else {}
    rows.append(dict(gse=g, grade=grade, groups=m.get('groups', ''), n_samples=s.get('n', ''), n_age=n_num, n_eff=n_eff,
                     age_min=a.get('min', ''), age_max=a.get('max', ''), age_sd=sd, age_key=a.get('key', ''),
                     platform=m.get('gpl', ''), type=m.get('type', ''), title=m.get('title', ''),
                     status='; '.join(f"{k}={list(v['top'])[:5]}" for k, v in list(st.items())[:6]),
                     sources='; '.join(list(s.get('sources', {}))[:3]) if 'error' not in s else s['error']))
order = {'big': 0, 'small': 1, 'group': 2, 'none': 3, 'error': 4}
rows.sort(key=lambda r: (order[r['grade']], r['groups'], -int(r['n_eff'] or 0)))
with open(os.path.join(d, 'graded.tsv'), 'w', encoding='utf-8', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
import collections
print(collections.Counter(r['grade'] for r in rows))
