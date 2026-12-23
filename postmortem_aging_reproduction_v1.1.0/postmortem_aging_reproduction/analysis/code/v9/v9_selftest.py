#!/usr/bin/env python3
"""v9 合成数据自检：有死法混杂的组织（Lung）H3 应判“改善”，无混杂的组织不应判“改善”；
随机效应分类：伪影基因（真实年龄效应 0、只随纤维变化）在两种合并下应大体一致 → “伪影分类稳健”。用法：python -I v9_selftest.py"""
import os, sys, pickle, subprocess, tempfile
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
def tissue(rng, conf, G=1500, n=400):
    genes = np.array([f'G{i}' for i in range(G)]); b = rng.normal(0, 0.08, G)
    c = (rng.normal(0, 1, G) * 0.5 - 6 * b) if conf else np.zeros(G)
    age = rng.integers(2, 8, n) + 0.5; hardy = np.where(rng.random(n) < 0.05 + 0.12 * (age - 2), 2, 0)
    m = pd.DataFrame({'age10': age, 'female': (rng.random(n) < 0.4).astype(float), 'hardy': hardy, 'isch': rng.normal(0, 1, n), 'rin': rng.normal(0, 1, n)})
    Y = age[:, None] * b + (hardy == 2)[:, None] * c + rng.normal(0, 1, (n, G)); Y = (Y - Y.mean(0)) / Y.std(0, ddof=1)
    return (Y, genes, m), pd.Series(b * 40 + rng.normal(0, 1, G), index=genes)
rng = np.random.default_rng(20261029)
(gl, bl), (ga, ba) = tissue(rng, True), tissue(rng, False)
G = 3000; art = rng.random(G) < 0.1; real = (rng.random(G) < 0.4) & ~art
b0 = np.where(art, 0.08, 0) + np.where(real, rng.normal(0, 0.1, G), 0) + rng.normal(0, 0.01, G); b1 = np.where(art, 0.0, 0) + np.where(real, b0, 0) + rng.normal(0, 0.01, G)
se = np.full(G, 0.02); z0, z1 = b0 / se, b1 / se
from scipy import stats
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'v5')); from v5_lib import bh, classify
q0, q1 = bh(2 * stats.norm.sf(np.abs(z0 * 0.9))), bh(2 * stats.norm.sf(np.abs(z1 * 0.9)))
BT = pd.DataFrame({'z_A0': z0 * 0.9, 'z_A1': z1 * 0.9, 'q_A0': q0, 'q_A1': q1, 'beta_A0_per_decade': b0, 'se_A0': se, 'beta_A1_per_decade': b1, 'se_A1': se,
                   'is_marker': False, 'is_oxphos': False}, index=[f'M{i}' for i in range(G)])
BT['class'] = classify(BT.z_A0.values, BT.z_A1.values, BT.q_A0.values, BT.q_A1.values)
D = {'nsets': {'Lung': [('肺', bl)], 'Adipose - Subcutaneous': [('脂肪', ba)]}, 'gtex': {'Lung': gl, 'Adipose - Subcutaneous': ga}, 'btable': BT,
     'yam': {'Lung': pd.Series(np.sign(rng.normal(size=200)), index=gl[1][:200])}}
d = tempfile.mkdtemp(); pickle.dump(D, open(os.path.join(d, 'synth.pkl'), 'wb'))
out = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'v9_bench_muscle.py')], env=dict(os.environ, V9_SYNTH=d, V9_RES=os.path.join(d, 'res'), V9_NBOOT='40', PYTHONIOENCODING='utf-8'),
                     capture_output=True, text=True, encoding='utf-8', errors='replace')
sys.stdout.reconfigure(encoding='utf-8'); print(out.stdout, out.stderr[-1500:])
L = out.stdout.splitlines()
ok = any(l.startswith('【N 判定：肺 H3 对 H1】改善') for l in L) and any(('[Adipose - Subcutaneous × 脂肪]' in l) and ('H3' in l) and ('H3 ' in l and '改善' not in l.split('H3 ')[1].split('；')[0]) for l in L) \
     and any(l.startswith('【R 判定】伪影分类稳健') for l in L)
print('V9_SELFTEST_OK' if ok else 'V9_SELFTEST_FAIL')
