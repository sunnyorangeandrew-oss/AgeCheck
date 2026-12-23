#!/usr/bin/env python3
"""冻结前用 GEO 样本描述检查 v2 读取规则（不接触表达值）。用法：python -I v2_rulecheck.py <v2 gsm_raw_dir>"""
import os, sys
import pandas as pd
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
src = open(os.path.join(os.path.dirname(HERE), 'a00_rulecheck.py'), encoding='utf-8').read().split('\nfor g, (role')[0]
ns = {'__name__': 'rc', '__file__': os.path.join(os.path.dirname(HERE), 'a00_rulecheck.py')}
sys.argv = [sys.argv[0], sys.argv[1]]; exec(src, ns)
from v2_cohorts import V2
for g, (role, how, rule) in V2.items():
    m = ns['meta_from_brief'](g); o = rule(m); inc = o[o.include.astype(bool)]
    d = dict(n_gsm=len(m), n_inc=len(inc), unique_subjects=inc.subject.nunique(),
             age=f"{inc.age.notna().sum()} ({inc.age.min():.0f}-{inc.age.max():.0f})" if inc.age.notna().any() else '-',
             old_group=f"old {int((inc.old_group == 1).sum())}/young {int((inc.old_group == 0).sum())}" if inc.old_group.notna().any() else '-',
             female=f"{int((inc.female == 1).sum())}F/{int((inc.female == 0).sum())}M/{int(inc.female.isna().sum())}NA",
             sarc=int((inc.sarc == 1).sum()) if inc.sarc.notna().any() else '-',
             extra=';'.join(f'{c}:{inc[c].nunique()}' for c in ['batch', 'trained', 'group'] if inc[c].notna().any()))
    print(g, role, d)
