#!/usr/bin/env python3
"""v8 合成数据自检。情形 A：年轻者多为呼吸机死亡，呼吸机使中性粒升高、T 细胞降低；基因随组成变化，活体基准只含组成内的年龄效应
→ 主判定应为“支持”。情形 B：组成与年龄、死法无关 → 不应判“支持”。用法：python -I v8_selftest.py"""
import os, sys, pickle, subprocess, tempfile
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
NEU = ['FCGR3B', 'CSF3R', 'CXCR2', 'FPR1', 'FPR2', 'MNDA']; TC = ['CD3D', 'CD3E', 'CD3G', 'CD2', 'CD247', 'LCK']
def sim(kind, seed):
    rng = np.random.default_rng(seed); G, n = 3000, 700
    genes = np.array(NEU + TC + [f'G{i}' for i in range(G - 12)])
    age = rng.integers(2, 8, n) + 0.5; hardy = np.where(rng.random(n) < 0.05 + 0.12 * (age - 2), 2, 0); vent = (hardy == 0).astype(float)
    if kind == 'A': N = 1.2 * vent + rng.normal(0, 1, n); Tc = -1.2 * vent - 0.1 * age + rng.normal(0, 1, n)
    else: N = rng.normal(0, 1, n); Tc = rng.normal(0, 1, n)
    lN, lT = rng.normal(0, 0.5, G), rng.normal(0, 0.5, G); lN[:6] += 2; lT[6:12] += 2
    b = rng.normal(0, 0.06, G)
    Y = age[:, None] * b + N[:, None] * lN + Tc[:, None] * lT + rng.normal(0, 1, (n, G)); Y = (Y - Y.mean(0)) / Y.std(0, ddof=1)
    m = pd.DataFrame({'age10': age, 'female': (rng.random(n) < 0.4).astype(float), 'hardy': hardy, 'isch': rng.normal(0, 1, n), 'rin': rng.normal(0, 1, n)})
    return dict(Y=Y, genes=genes, m=m, bench=pd.Series(b * 60 + rng.normal(0, 1, G), index=genes))
sys.stdout.reconfigure(encoding='utf-8'); ok = True
for kind, want in (('A', True), ('B', False)):
    d = tempfile.mkdtemp(); pickle.dump(sim(kind, 20261029), open(os.path.join(d, 'synth.pkl'), 'wb'))
    out = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'v8_blood.py')], env=dict(os.environ, V8_SYNTH=d, V8_RES=os.path.join(d, 'res'), V8_NBOOT='30', PYTHONIOENCODING='utf-8'),
                         capture_output=True, text=True, encoding='utf-8', errors='replace')
    print(f'--- 情形 {kind}\n{out.stdout}{out.stderr[-800:]}')
    lab = [l for l in out.stdout.splitlines() if l.startswith('【v8 主判定】')]
    ok &= bool(lab) and (('支持：' in lab[0]) == want)
print('V8_SELFTEST_OK' if ok else 'V8_SELFTEST_FAIL')
