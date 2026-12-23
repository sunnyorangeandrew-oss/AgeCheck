#!/usr/bin/env python3
"""用合成数据检查 a03_analysis.py 的逻辑（不接触真实数据）。已知真值：纤维随年龄 +γ，OXPHOS 随年龄（纤维内）β，纤维对 OXPHOS +bf，
因此 Δ = β(A1) − β(A0) < 0。另造“无掩盖”情形（γ=0）检查标签。用法：python -I a00_selftest.py <临时目录>"""
import os, sys, subprocess, shutil
import numpy as np, pandas as pd
tmp = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__))
def make(case, gamma):
    proc, res = os.path.join(tmp, case, 'processed'), os.path.join(tmp, case, 'results')
    shutil.rmtree(os.path.join(tmp, case), ignore_errors=True); os.makedirs(proc); os.makedirs(res)
    rng = np.random.default_rng(1); summ = []
    def save(name, role, d, assay='array', sampling='biopsy'):
        d['cohort'] = name; d['role'] = role; d['assay'] = assay; d['sampling'] = sampling
        for c in ['main', 'clin']: d[c] = d.get(c, c == 'main')
        d.to_csv(os.path.join(proc, f'{name}.tsv'), sep='\t'); summ.append(dict(cohort=name, role=role, read_ok=True))
    def bulk(n, cont=True):
        age = rng.uniform(20, 80, n) if cont else np.where(rng.random(n) < .5, 25, 75)
        fib = gamma * age / 10 + rng.normal(0, 1, n)
        ox = -0.25 * age / 10 + 0.5 * fib + rng.normal(0, 1, n)
        d = pd.DataFrame(dict(OXPHOS=ox, TCA=ox + rng.normal(0, 1, n), MITORIBO=rng.normal(0, 1, n), FAO=ox, fiber=fib,
                              fiber_frt=fib + rng.normal(0, .3, n), fiber_myh=fib + rng.normal(0, .5, n), female=rng.integers(0, 2, n).astype(float),
                              bmi=rng.normal(26, 4, n)), index=[f'S{i}' for i in range(n)])
        if cont: d['age'] = age; d['old'] = np.nan
        else: d['old'] = (age > 50).astype(float); d['age'] = np.nan
        return d
    for i in range(8): save(f'GSEC{i}', 'C_cont', bulk(int(rng.integers(40, 200))), assay='array' if i % 2 else 'rnaseq')
    d = bulk(80); d['main'] = True; d['clin'] = False; d.loc[d.index[:20], ['main', 'clin']] = [False, True]; save('GSE117525', 'C_cont', d)
    save('GSE72462', 'C_cont', bulk(36))
    for i in range(3): save(f'GSEB{i}', 'C_bin', bulk(40, cont=False))
    for i in range(3): save(f'GSED{i}', 'D', bulk(100))
    g = bulk(300); g['hardy'] = rng.integers(0, 5, 300).astype(float); g['SMTSISCH'] = rng.normal(500, 200, 300); save('GTEx', 'D', g, 'rnaseq', 'postmortem')
    save('GSE28422', 'D', bulk(30, cont=False)); save('GSE25941', 'S9', bulk(36, cont=False))
    d = bulk(50); d['main'] = False; d['clin'] = True; save('GSE242202', 'S6', d, 'rnaseq')
    f = []
    for s in range(14):
        old = float(s >= 7)
        for ft in ['slow', 'fast']: f.append(dict(subject=f'p{s}', fibre_type=ft, old=old, OXPHOS=-0.8 * old + rng.normal(0, 1), fiber=0))
    save('GSE28392', 'FIB', pd.DataFrame(f, index=[f'F{i}' for i in range(len(f))]))
    t = []
    for grp, tm in [('LLE', 'PRE'), ('YE', 'PRE'), ('OH', 'POST'), ('YE', 'POST')]:
        for s in range(8):
            for ft in ['slow', 'fast']: t.append(dict(subject=f'{grp}{s}', group=grp, time=tm, fibre_type=ft, OXPHOS=(-0.5 if grp != 'YE' else 0) + rng.normal(0, 1), fiber=0))
    save('GSE235781', 'FIB', pd.DataFrame(t, index=[f'T{i}' for i in range(len(t))]), 'rnaseq')
    v = bulk(24); v['pct_fast'] = 50 - 15 * v.fiber + rng.normal(0, 5, 24); save('GSE200398', 'VAL', v, 'rnaseq')
    a = []
    for s in range(9):
        for site in ['quadriceps', 'gastrocnemius', 'deltoid']: a.append(dict(subject=f'Subject {s}', site=site, old=float(s >= 4), OXPHOS=rng.normal(0.3 if site == 'gastrocnemius' else 0, 1), fiber=rng.normal()))
    save('GSE4667', 'B', pd.DataFrame(a, index=[f'A{i}' for i in range(len(a))]), sampling='postmortem')
    r = bulk(60); r['site'] = 'rectus_abdominis'; save('GSE5086', 'B', r)
    pd.DataFrame(summ).to_csv(os.path.join(proc, '_cohort_summary.tsv'), sep='\t', index=False)
    env = dict(os.environ, AGING_PROC=proc, AGING_RES=res)
    o = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'a03_analysis.py')], env=env, capture_output=True, text=True, encoding='utf-8')
    print(f'===== 情形 {case}（γ={gamma}）返回码 {o.returncode}'); print(o.stdout[-3000:]); print(o.stderr[-3000:])
    return o.returncode, open(os.path.join(res, 'summary.txt'), encoding='utf-8').read() if o.returncode == 0 else ''
rc1, s1 = make('masking', 0.3); rc2, s2 = make('null', 0.0)
assert rc1 == 0 and rc2 == 0
assert '标签：支持掩盖' in s1.splitlines()[0], s1
assert '标签：支持掩盖' not in s2.splitlines()[0], s2
print('SELFTEST_OK')
