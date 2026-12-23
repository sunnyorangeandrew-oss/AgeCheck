#!/usr/bin/env python3
"""合成数据检查 v2_analysis.py：情形“脱钩”（年轻 β=0.5、老年 β=0.1）应判“支持 H-decouple”；情形“无脱钩”（均为 0.3）不应判支持。
不接触真实数据。用法：python -I v2_selftest.py <临时目录>"""
import os, sys, subprocess, shutil
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
tmp = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__))
def make(case, b_y, b_o):
    root = os.path.join(tmp, case); shutil.rmtree(root, ignore_errors=True)
    p2, p1, res = [os.path.join(root, x) for x in ('proc2', 'proc1', 'res')]
    for p in (p2, p1, res): os.makedirs(p)
    rng = np.random.default_rng(7); s2, s1 = [], []
    def bulk(n, b, extra=None):
        f = rng.normal(0, 1, n); d = pd.DataFrame(dict(fiber=f, fiber_myh=f + rng.normal(0, .4, n), OXPHOS=b * f + rng.normal(0, 1, n),
                                                       female=rng.integers(0, 2, n).astype(float), age=rng.uniform(65, 85, n), include=True, main=True,
                                                       old_group=np.nan, sarc=rng.integers(0, 2, n).astype(float), batch=np.nan, trained=np.nan),
                                                  index=[f'S{rng.integers(1e9)}_{i}' for i in range(n)])
        return d
    def save(name, role, d):
        d['role'] = role; d['cohort'] = name; d.to_csv(os.path.join(p2, f'{name}.tsv'), sep='\t'); s2.append(dict(cohort=name, role=role, read_ok=True))
    for i, n in enumerate([80, 44]):
        n_y = n // 2; y = bulk(n_y, b_y); y['old_group'] = 0.0; o = bulk(n - n_y, b_o); o['old_group'] = 1.0; save(f'W{i}', 'W', pd.concat([y, o]))
    for i in range(8): save(f'OLD{i}', 'OLD', bulk(40, b_o))
    for i in range(2): d = bulk(35, b_y); d['age'] = rng.uniform(18, 30, 35); save(f'YOUNG{i}', 'YOUNG', d)
    save('OARR', 'OLD_ARR', bulk(60, b_o)); d = bulk(22, b_y); d['age'] = rng.uniform(20, 40, 22); save('YARR', 'YOUNG_ARR', d)
    y = bulk(200, b_y); y['old_group'] = 0.0; o = bulk(100, b_o); o['old_group'] = 1.0; save('GSE104235', 'W_S2', pd.concat([y, o]))
    age = rng.uniform(20, 87, 58); f = rng.normal(0, 1, 58); slope = b_y + (b_o - b_y) * (age - 25) / 55
    g = pd.DataFrame(dict(donor=[f'Donor{i}' for i in range(58)], tmt=[f'TMT{i % 12}' for i in range(58)], age=age, female=rng.integers(0, 2, 58).astype(float),
                          fiber_prot=f, fiber_prot_myh=f + rng.normal(0, .4, 58), OXPHOS_prot=slope * f - 0.1 * age / 10 + rng.normal(0, 1, 58)))
    g.to_csv(os.path.join(p2, 'GESTALT_protein.tsv'), sep='\t'); s2.append(dict(cohort='GESTALT_protein', role='P2', read_ok=True))
    pd.DataFrame(s2).to_csv(os.path.join(p2, '_cohort_summary.tsv'), sep='\t', index=False)
    for i in range(5):
        n = 60; age = rng.uniform(20, 80, n); f = 0.15 * age / 10 + rng.normal(0, 1, n)
        d = pd.DataFrame(dict(age=age, fiber=f, OXPHOS=-0.1 * age / 10 + 0.3 * f + rng.normal(0, 1, n), female=rng.integers(0, 2, n).astype(float), main=True,
                              role='C_cont' if i < 3 else 'D', sampling='biopsy', cohort=f'V1_{i}'), index=[f'v{i}_{j}' for j in range(n)])
        d.to_csv(os.path.join(p1, f'V1_{i}.tsv'), sep='\t'); s1.append(dict(cohort=f'V1_{i}', role=d.role.iat[0], read_ok=True))
    pd.DataFrame(s1).to_csv(os.path.join(p1, '_cohort_summary.tsv'), sep='\t', index=False)
    env = dict(os.environ, AGING_V2_PROC=p2, AGING_V1_PROC=p1, AGING_V2_RES=res)
    o = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'v2_analysis.py')], env=env, capture_output=True, text=True, encoding='utf-8', errors='replace')
    print(f'===== {case}: rc={o.returncode}'); print(o.stdout[-2500:]); print(o.stderr[-2500:])
    return o.returncode, o.stdout
r1, t1 = make('decouple', 0.5, 0.1); r2, t2 = make('null', 0.3, 0.3)
assert r1 == 0 and r2 == 0
assert '标签：支持 H-decouple' in t1, t1
assert '标签：支持 H-decouple' not in t2, t2
print('V2_SELFTEST_OK')
