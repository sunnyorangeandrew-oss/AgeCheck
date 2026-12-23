#!/usr/bin/env python3
"""合成数据检查 v3_analysis.py：按真实文件的结构造 YvO 与 Kurochkina 表。“掩盖”情形（γ>0、纤维升高 OXPHOS）应判“支持蛋白层面掩盖”；
“无掩盖”情形（γ=0）不应判支持。不接触真实数据。用法：python -I v3_selftest.py <临时目录>"""
import os, sys, subprocess, shutil
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
tmp = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import aging_config as C
sys.path.insert(0, C.COMMON); import scores as S
OX = ['NDUFA%d' % i for i in range(1, 13)] + ['NDUFB%d' % i for i in range(1, 9)] + ['ATP5F1A', 'ATP5F1B', 'COX5A', 'COX4I1', 'UQCRC1', 'UQCRC2', 'SDHA', 'SDHB', 'CYC1']
GENES = OX + S.SLOW + S.FAST + ['FILL%d' % i for i in range(150)]
def mat(n, old, gamma, rng, log=False):
    f = gamma * old + rng.normal(0, 1, n); lat = -0.4 * old + 0.7 * f + rng.normal(0, 1, n); rows = []
    for g in GENES:
        if g in OX: v = lat + rng.normal(0, .5, n)
        elif g in S.SLOW: v = f + rng.normal(0, .5, n)
        elif g in S.FAST: v = -f + rng.normal(0, .5, n)
        else: v = rng.normal(0, 1, n)
        rows.append(20 + v)
    M = np.array(rows); return 2 ** M if log else M
def make(case, gamma):
    root = os.path.join(tmp, case); shutil.rmtree(root, ignore_errors=True)
    yvo, kur, res = [os.path.join(root, x) for x in ('yvo', 'kur', 'res')]; os.makedirs(yvo); os.makedirs(os.path.join(kur, 'x')); os.makedirs(res)
    rng = np.random.default_rng(11)
    ids = [f'Y_S{i:02d}_Pre' for i in range(17)] + [f'OP_S{i:02d}_Pre' for i in range(15)] + [f'Y_S{i:02d}_Post' for i in range(17)]
    old = np.array([0] * 17 + [1] * 15 + [0] * 17, float)
    meta = pd.DataFrame(dict(Col_ID=ids, Group=['Young' if o == 0 else 'Old' for o in old], Timepoint=['Pre'] * 32 + ['Post'] * 17,
                             Age=np.where(old == 1, rng.uniform(42, 69, 49), rng.uniform(19, 26, 49)), parent_study=['EAA'] * 49))
    meta.to_excel(os.path.join(yvo, '00_input__YvO_meta.xlsx'), index=False)
    M = mat(49, old, gamma, rng)
    ann = pd.DataFrame(dict(uniprot_id=[f'P{i:05d}' for i in range(len(GENES))], protein=[g + '_HUMAN' for g in GENES], gene=GENES, description=GENES))
    norm = pd.concat([ann, pd.DataFrame(M, columns=ids)], axis=1).drop(columns=['Y_S05_Pre']); norm.to_csv(os.path.join(yvo, '01_normalization__c_data__02_normalized.csv'), index=False)
    raw = pd.concat([ann.assign(n_seq=3), pd.DataFrame(2 ** M, columns=ids)], axis=1); raw.to_excel(os.path.join(yvo, '00_input__YvO_raw.xlsx'), index=False)
    # Kurochkina：患者 45（有年龄 38）+ 年轻健康 15
    pl = [f'MMD{i:02d}_' + ('YP' if i < 8 else 'OP') for i in range(45)] + [f'IMBP{i:02d}_YH' for i in range(15)]
    ages = np.array([rng.uniform(26, 48) if i < 8 else rng.uniform(52, 83) for i in range(45)] + list(rng.uniform(25, 43, 15)))
    a10 = (ages - 50) / 10; K = mat(60, np.clip(a10 / 3, -1, 1), gamma, rng, log=True)
    hdr1 = ['T: Protein IDs', 'T: Majority protein IDs', 'T: Protein names', 'T: Gene names'] + [''] * len(pl)
    hdr2 = ['', '', '', ''] + pl
    body = [[f'P{i}', f'P{i}', g, g] + list(K[i]) for i, g in enumerate(GENES)]
    pd.DataFrame([hdr1, hdr2] + body).to_excel(os.path.join(kur, 'x', 'ACEL-23-e14098-s003.xlsx'), header=False, index=False)
    with open(os.path.join(kur, 'GSE343072_gsm_brief.txt'), 'w', encoding='utf-8') as f:
        for i in range(38): f.write(f"!Sample_title = MMD{i:02d}, old with osteoarthritis, {int(ages[i])}-year-old {'female' if i % 2 else 'male'}\n")
        for i in range(15): f.write(f"!Sample_title = IMBP{i:02d}, young and healthy, {int(ages[45 + i])}-year-old male\n")
    env = dict(os.environ, V3_YVO=yvo, V3_KUR=kur, V3_RES=res)
    o = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'v3_analysis.py')], env=env, capture_output=True, text=True, encoding='utf-8', errors='replace')
    print(f'===== {case} (γ={gamma}) rc={o.returncode}'); print(o.stdout[-3000:]); print(o.stderr[-2000:])
    return o.returncode, o.stdout
r1, t1 = make('mask', 1.0); r2, t2 = make('null', 0.0)
assert r1 == 0 and r2 == 0
p1 = [l for l in t1.splitlines() if l.startswith('【P1 主判定】')][0]; p2 = [l for l in t2.splitlines() if l.startswith('【P1 主判定】')][0]
assert p1.endswith('支持蛋白层面掩盖'), p1
assert not p2.endswith('支持蛋白层面掩盖'), p2
print('V3_SELFTEST_OK')
