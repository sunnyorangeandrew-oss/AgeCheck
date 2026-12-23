#!/usr/bin/env python3
"""冻结前检查读取规则（只用第 2 步保存的 GEO 样本描述，不接触表达值）：每个新队列纳入多少样本、主分析/临床各多少、
年龄与性别是否解析成功。用法：python -I a00_rulecheck.py <gsm_raw_dir>"""
import os, sys, re
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from aging_cohorts import NEW
RAW = sys.argv[1]
def meta_from_brief(g):
    t = open(os.path.join(RAW, f'{g}_gsm.txt'), encoding='utf-8').read(); rows = []
    for s in t.split('^SAMPLE = ')[1:]:
        acc = s.split('\n', 1)[0].strip(); r = dict(gsm=acc); chars = []; desc = []
        for l in s.splitlines():
            if ' = ' not in l: continue
            k, v = l.split(' = ', 1)
            if k == '!Sample_title': r['title'] = v
            elif k == '!Sample_description': desc.append(v); r.setdefault('description', v)
            elif k == '!Sample_platform_id': r['platform'] = v
            elif k == '!Sample_source_name_ch1': r['source'] = v
            elif k == '!Sample_characteristics_ch1':
                chars.append(v)
                if ': ' in v: a, b = v.split(': ', 1); r[a.strip()] = b.strip()
        r['char_raw'] = ' | '.join(chars); r['desc_all'] = ' | '.join(desc); rows.append(r)
    return pd.DataFrame(rows).set_index('gsm')
for g, (role, how, rule) in NEW.items():
    m = meta_from_brief(g)
    if how[0] == 'series' and how[1]: m = m[m.platform == how[1]]
    o = rule(m); inc = o[o.include.astype(bool)]
    desc = dict(n_gsm=len(m), n_inc=len(inc), n_main=int(inc.main.astype(bool).sum()), n_clin=int(inc.clin.astype(bool).sum()),
                age=f"{inc.age.notna().sum()} ({inc.age.min():.0f}-{inc.age.max():.0f}, sd {inc.age.std():.1f})" if inc.age.notna().any() else '-',
                old=f"old {int((inc.old == 1).sum())}/young {int((inc.old == 0).sum())}" if inc.old.notna().any() else '-',
                female=f"{int((inc.female == 1).sum())}F/{int((inc.female == 0).sum())}M/{int(inc.female.isna().sum())}NA",
                extra=';'.join(f'{c}:{inc[c].nunique()}' for c in ['batch', 'ethnicity', 'trained', 'fibre_type', 'group', 'site', 'pct_fast'] if inc[c].notna().any()))
    if g == 'GSE235781': desc['groups'] = inc.groupby(['group', 'time', 'fibre_type']).size().to_dict()
    if g == 'GSE28392': desc['groups'] = inc.groupby(['old', 'fibre_type']).size().to_dict()
    if g in ('GSE4667', 'GSE310878', 'GSE271607', 'GSE310858'): desc['sites'] = inc.site.value_counts().head(6).to_dict()
    print(g, role, desc)
