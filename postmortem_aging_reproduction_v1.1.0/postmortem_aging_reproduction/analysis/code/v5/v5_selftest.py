#!/usr/bin/env python3
"""合成数据检查 v5：
(1) v5_lib 的 Stouffer / BH / 分类在已知情形下给出正确结果；
(2) v5_gtex.py：造“年龄与死亡方式相关、死亡方式影响表达”的 GTEx 式数据，活体基准 = 真实年龄效应 + 噪声，
    应得到 H3 相对 H1 “改善”；再造“死亡方式不影响表达”的对照情形，不应判“支持”。不接触真实数据。用法：python -I v5_selftest.py <临时目录>"""
import os, sys, subprocess, shutil, gzip
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
tmp = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
from v5_lib import stouffer, bh, classify
z, n = stouffer(np.array([[2.0, 2.0], [np.nan, 3.0]]), np.ones((2, 2))); assert abs(z[0] - 2 * np.sqrt(2)) < 1e-9 and abs(z[1] - 3) < 1e-9 and list(n) == [2, 1]
assert list(classify(np.array([3, 0.5, 3]), np.array([3, 3, 0.5]), np.array([.01, .5, .01]), np.array([.01, .01, .5]))) == ['robust', 'revealed_after_correction', 'composition_artefact']
assert np.allclose(bh([0.01, 0.04, 0.03]), [0.03, 0.04, 0.04])
TISSUES = ['Muscle - Skeletal', 'Adipose - Subcutaneous', 'Skin - Not Sun Exposed (Suprapubic)', 'Whole Blood', 'Skin - Sun Exposed (Lower leg)']
FN = ['muscle_skeletal', 'adipose_subcutaneous', 'skin_not_sun_exposed_suprapubic', 'whole_blood', 'skin_sun_exposed_lower_leg']
def make(case, hardy_effect):
    root = os.path.join(tmp, case); shutil.rmtree(root, ignore_errors=True)
    cnt, meta, ben, res = [os.path.join(root, x) for x in ('cnt', 'meta', 'ben', 'res')]
    for p in (cnt, meta, os.path.join(ben, 'glass', 'x'), os.path.join(ben, 'peters', 'x'), res): os.makedirs(p)
    rng = np.random.default_rng(3); nd, G = 400, 600; genes = [f'G{i}' for i in range(G)] + ['NDUFA%d' % i for i in range(1, 9)]; G = len(genes)
    subj = [f'GTEX-S{i:03d}' for i in range(nd)]; age = rng.choice([25, 35, 45, 55, 65, 75], nd)
    hardy = np.clip(np.round((age - 20) / 15 + rng.normal(0, 1.2, nd)), 0, 4).astype(int)   # 年龄越大，死亡越“慢”
    beta = rng.normal(0, 0.15, G); hfx = rng.normal(0, 0.6, G) * hardy_effect
    ph = pd.DataFrame(dict(SUBJID=subj, SEX=rng.integers(1, 3, nd), AGE=[f'{a - 5}-{a + 4}' for a in age], DTHHRDY=hardy.astype(float)))
    ph.to_csv(os.path.join(meta, 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt'), sep='\t', index=False)
    sa = []
    for ti, (tn, fn) in enumerate(zip(TISSUES, FN)):
        sid = [f'{s}-{ti:04d}-SM-X' for s in subj]
        L = 8 + np.outer(beta, age / 10) + np.outer(hfx, (hardy == 0).astype(float)) + rng.normal(0, 0.5, (G, nd))
        C_ = np.round(2 ** L); g = pd.DataFrame(C_, columns=sid); g.insert(0, 'Description', genes); g.insert(0, 'Name', [f'ENSG{i}' for i in range(G)])
        with gzip.open(os.path.join(cnt, f'gene_reads_v10_{fn}.gct.gz'), 'wt') as f: f.write('#1.3\n%d\t%d\n' % (G, nd)); g.to_csv(f, sep='\t', index=False)
        sa += [dict(SAMPID=s, SMTSD=tn, SMAFRZE='RNASEQ', SMTSISCH=rng.normal(600, 200), SMRIN=rng.normal(7, 1)) for s in sid]
    pd.DataFrame(sa).to_csv(os.path.join(meta, 'GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt'), sep='\t', index=False)
    bz = beta / 0.15 + rng.normal(0, 1, G)
    pd.DataFrame({'gene': genes, 'z': bz}).to_csv(os.path.join(res, 'muscle_benchmark_z.tsv'), sep='\t', index=False)
    from scipy import stats
    gl = pd.DataFrame(dict(Probe=[f'ILMN_{i}' for i in range(G)], Symbol=genes, HGNC_symbol=genes, Chis=1.0, Pr=2 * stats.norm.sf(np.abs(bz)), Beta=np.sign(bz) * 0.01, Bonferroni=1, BH=1))
    for fn in ('gb-2013-14-7-r75-S2.TXT', 'gb-2013-14-7-r75-S3.TXT'): gl.to_csv(os.path.join(ben, 'glass', 'x', fn), sep='\t', index=False)
    hdr = ['UniqueID', 'RANK', 'sign-DISC', 'sign-REPL', 'NEW-Entrez-ID', 'NEW-Gene-ID', 'DISC: WB', 'Weight', 'Zscore', 'P']
    rows = [['Supplementary.Data.1'] + [''] * 9, [''] * 10, hdr] + [[i, i, '+' if v > 0 else '-', '+', i, gname, '', 100, v, 0.1] for i, (gname, v) in enumerate(zip(genes, bz))]
    pd.DataFrame(rows).to_excel(os.path.join(ben, 'peters', 'x', 'ncomms9570-s2.xlsx'), sheet_name='Data.1', header=False, index=False)
    env = dict(os.environ, V5_GTEX_COUNTS=cnt, V5_GTEX_META=meta, V5_BENCH=ben, V5_RES=res, V5_NBOOT='40', V5_MIN_PAN='100')
    o = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'v5_gtex.py')], env=env, capture_output=True, text=True, encoding='utf-8', errors='replace')
    print(f'===== {case} rc={o.returncode}'); print(o.stdout[-3500:]); print(o.stderr[-2000:]); return o.returncode, o.stdout
r1, t1 = make('confounded', 1.0); r2, t2 = make('no_death_effect', 0.0)
assert r1 == 0 and r2 == 0
assert '→ 支持' in t1, t1
assert '→ 支持' not in t2, t2
print('V5_SELFTEST_OK')
