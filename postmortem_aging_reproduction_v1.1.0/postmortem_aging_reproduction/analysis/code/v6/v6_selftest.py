#!/usr/bin/env python3
"""v6 合成数据自检：有死法混杂时主判定应为“支持”，无混杂时不应为“支持”。用法：python -I v6_selftest.py"""
import os, sys, pickle, subprocess, tempfile
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'v5'))
from v5_lib import ols_t, bh
from scipy import stats

def sim(conf, seed):
    """conf：'oppose' = 死法效应部分与真实年龄效应方向相反（v6 要检测的情形，如 v5 血液 H1 与活体负相关）；
    'independent' = 死法效应与年龄效应无关（只制造假阳性，基准无法裁决，检验应保守地不判支持）；None = 无混杂"""
    rng = np.random.default_rng(seed); G, n = 3000, 700
    genes = np.array([f'G{i}' for i in range(G)])
    b = rng.normal(0, 1, G) * (rng.random(G) < 0.3) * 0.15          # 真实年龄效应（每 10 岁，SD）
    c = rng.normal(0, 1, G) * (rng.random(G) < 0.4) * 0.6 if conf else np.zeros(G)   # 死法效应
    if conf == 'oppose': c = c - 12 * b
    age = rng.integers(2, 8, n) + 0.5; female = (rng.random(n) < 0.35).astype(float)
    hardy = np.where(rng.random(n) < 0.05 + 0.12 * (age - 2), 2, 0)  # 越老越多“快速死亡”（2），越年轻越多呼吸机（0）；年龄–死法相关约 0.4，与 GTEx 相近
    isch = rng.normal(0, 1, n); rin = rng.normal(0, 1, n)
    Y = age[:, None] * b + (hardy == 2)[:, None] * c + rng.normal(0, 1, (n, G))
    Y = (Y - Y.mean(0)) / Y.std(0, ddof=1)
    one = np.ones(n); hd = (hardy == 2).astype(float)
    t1 = ols_t(Y, np.column_stack([one, age, female])); t3 = ols_t(Y, np.column_stack([one, age, female, hd, isch, rin]))
    sub = rng.choice(n, 180, replace=False)                           # “已发表”：早期版本的一部分捐献者，不处理死法
    tp = ols_t(Y[sub], np.column_stack([one[sub], age[sub], female[sub]]))
    q = bh(2 * stats.t.sf(np.abs(tp[2]), tp[3]))
    pub = pd.DataFrame({'coef': tp[0], 'fdr': q}, index=genes)
    bench = pd.Series(b * 8 + rng.normal(0, 1, G), index=genes)       # 活体基准：只含真实年龄效应
    return {'pub': {'Blood': pub}, 'bench': {'Blood': bench}, 'terms': pd.DataFrame(columns=['tissue', 'direction', 'term', 'benjamini', 'genes']),
            'gtex': {'Blood': ({'H1': t1[2], 'H3': t3[2], 'df1': t1[3], 'df3': t3[3]}, genes, n)}}
sys.stdout.reconfigure(encoding='utf-8')
ok = True
for conf, want in [('oppose', '支持'), ('independent', None), (None, None)]:
    d = tempfile.mkdtemp(); pickle.dump(sim(conf, 20261029), open(os.path.join(d, 'synth.pkl'), 'wb'))
    env = dict(os.environ, V6_SYNTH=d, V6_RES=os.path.join(d, 'res'), PYTHONIOENCODING='utf-8')
    out = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'v6_published.py')], env=env, capture_output=True, text=True, encoding='utf-8')
    lab = [l for l in out.stdout.splitlines() if '主判定' in l]
    print(conf, out.stdout, out.stderr[-500:])
    s = lab[0] if lab else ''
    ok &= (want in s) if want else ('支持' not in s.split('】')[-1])
print('V6_SELFTEST_OK' if ok else 'V6_SELFTEST_FAIL')
