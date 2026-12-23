#!/usr/bin/env python3
"""v7 合成数据自检。情形 A：长基因、线粒体、翻译基因的“年龄下降”全部来自死亡方式（越老越多快速死亡，快速死亡使它们降低）→ L、M 应判“主要来自死亡方式”；
情形 B：真实年龄效应与长度负相关、集合真实下降，无死亡方式效应 → L、M 应判“校正后稳健”。用法：python -I v7_selftest.py"""
import os, sys, pickle, subprocess, tempfile
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'v5'))
from v5_lib import ols_t
NAMES = ['Whole Blood', 'Muscle - Skeletal'] + [f'Tissue {i}' for i in range(8)]

def sim(kind, seed):
    rng = np.random.default_rng(seed); G = 2000; genes = np.array([f'G{i}' for i in range(G)])
    loglen = rng.normal(3.4, 0.35, G); lz = (loglen - loglen.mean()) / loglen.std()
    mito = set(genes[:150]); trans = set(genes[150:250]); inset = np.isin(genes, list(mito | trans))
    if kind == 'A': b = rng.normal(0, 0.03, G); c = -0.25 * lz - 0.6 * inset + rng.normal(0, 0.1, G)
    else: b = -0.04 * lz - 0.10 * inset + rng.normal(0, 0.03, G); c = np.zeros(G)
    tissues = {}
    for t in NAMES:
        n = 320; age = rng.integers(2, 8, n) + 0.5
        hardy = np.where(rng.random(n) < 0.05 + 0.12 * (age - 2), 2, 0)
        m = pd.DataFrame({'age10': age, 'female': (rng.random(n) < 0.4).astype(float), 'hardy': hardy, 'isch': rng.normal(0, 1, n), 'rin': rng.normal(0, 1, n)})
        Y = age[:, None] * b + (hardy == 2)[:, None] * c + rng.normal(0, 1, (n, G)); Y = (Y - Y.mean(0)) / Y.std(0, ddof=1)
        tissues[t] = (Y, genes, m)
    Yb, _, mb = tissues['Whole Blood']; sub = rng.choice(len(mb), 150, replace=False)
    co = ols_t(Yb[sub], np.column_stack([np.ones(150), mb.age10.values[sub], mb.female.values[sub]]))
    yam = {'Whole_Blood': pd.Series(np.where(np.abs(co[2]) > 2, co[0], 0.0), index=genes).replace(0, np.nan).dropna()}
    bench = {'Whole Blood': pd.Series(b * 300 + rng.normal(0, 1, G), index=genes), 'Muscle - Skeletal': pd.Series(b * 300 + rng.normal(0, 1, G), index=genes)}
    return dict(length=pd.Series(10 ** loglen, index=genes), mito=mito, trans=trans, bench=bench, yam=yam, tissues=tissues)
sys.stdout.reconfigure(encoding='utf-8'); ok = True
for kind, want in (('A', '主要来自死亡方式'), ('B', '校正后稳健')):
    d = tempfile.mkdtemp(); pickle.dump(sim(kind, 20261029), open(os.path.join(d, 'synth.pkl'), 'wb'))
    env = dict(os.environ, V7_SYNTH=d, V7_RES=os.path.join(d, 'res'), V7_NBOOT='20', PYTHONIOENCODING='utf-8')
    out = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'v7_published_studies.py')], env=env, capture_output=True, text=True, encoding='utf-8')
    print(f'--- 情形 {kind}\n{out.stdout}{out.stderr[-800:]}')
    labs = [l for l in out.stdout.splitlines() if l.startswith('【L') or l.startswith('【M')]
    ok &= len(labs) == 3 and all(want in l for l in labs)
print('V7_SELFTEST_OK' if ok else 'V7_SELFTEST_FAIL')
