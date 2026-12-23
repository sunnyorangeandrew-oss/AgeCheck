#!/usr/bin/env python3
"""v2 附录 P3（只作描述）：Murgia 2017 单纤维蛋白组，老年人慢肌与快肌之间 OXPHOS 蛋白差距是否缩小。
规则见《rules_v2_appendix.md》。输入 external_data\\proteomics_raw\\murgia\\mmc4.xlsx、mmc5.xlsx；输出 results_v2/P3_*.tsv。
用法：python -I v2_p3.py [数据目录]"""
import os, sys, re
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE)
import aging_config as C
sys.path.insert(0, C.COMMON)
import scores as S
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'proteomics_raw', 'murgia')
RES = os.environ.get('AGING_V2_RES', os.path.join(C.PROJ, 'results_v2')); os.makedirs(RES, exist_ok=True)
AGE = {'OD': 1, 'OC': 1, 'O': 1, 'P': 1, 'C': 1, 'YA': 0, 'YB': 0, 'YE': 0, 'Y': 0, 'YC': 0}
CERTAIN = {'OD', 'OC', 'YA', 'YB', 'YE'}
pref = lambda f: re.match(r'^([A-Z]+)', str(f).strip().replace('HuF_', '').replace('PDA1_', '')).group(1)

def load(src):
    T = pd.read_excel(os.path.join(src, 'mmc4.xlsx'), header=1)
    lfq = [c for c in T.columns if str(c).startswith('LFQ intensity ')]
    X = T[lfq].apply(pd.to_numeric, errors='coerce'); X.columns = [re.sub(r'_\d{9,}$', '', c.replace('LFQ intensity ', '').strip()) for c in lfq]   # 3 根纤维的列名带时间戳后缀（如 HuF_O26_150914081435），S5 中没有
    X.index = T['Gene names'].astype(str).str.split(';').str[0].str.strip()
    X = X[~X.index.isin(['nan', ''])].groupby(level=0).mean()
    F = pd.read_excel(os.path.join(src, 'mmc5.xlsx'), header=1)
    F = F.rename(columns={'Fiber type': 'type', 'Raw file name': 'fiber'}).dropna(subset=['fiber'])
    F['fiber'] = F.fiber.astype(str).str.strip()
    F = F[F.type.isin(['slow', 'Fast, 2A'])].copy()
    F['cluster'] = F.fiber.map(pref); F['old'] = F.cluster.map(AGE); F['slow'] = (F.type == 'slow').astype(float)
    F = F[F.fiber.isin(X.columns)].set_index('fiber')
    return X[F.index], F

def oxphos_score(X):
    X = X[X.notna().mean(axis=1) >= 0.5]
    Z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
    g = [x for x in S.oxphos_genes(Z.index) if x in Z.index]
    s = Z.loc[g].mean(axis=0).where(Z.loc[g].notna().sum(axis=0) >= 3)
    return s, len(g)

def interaction(F):
    d = F.dropna(subset=['ox', 'old'])
    X = np.column_stack([np.ones(len(d)), d.slow, d.old, d.slow * d.old]); b = np.linalg.lstsq(X, d.ox.values, rcond=None)[0]
    return b[3], b

def boot(F, nb=1000):
    rng = np.random.default_rng(C.SEED); cl = F.cluster.unique(); out = []
    for _ in range(nb):
        pick = rng.choice(cl, len(cl), replace=True); Fb = pd.concat([F[F.cluster == c] for c in pick])
        if Fb.old.nunique() < 2 or Fb.slow.nunique() < 2: continue
        out.append(interaction(Fb)[0])
    return np.percentile(out, [2.5, 97.5]), len(out)

def run(src):
    X, F = load(src); F['ox'], ngene = oxphos_score(X)
    rows = []
    for lab, sub in [('P3a all pure fibres (inferred age groups)', F), ('S: certain-age prefixes only', F[F.cluster.isin(CERTAIN)])]:
        est, b = interaction(sub); (lo, hi), nb = boot(sub)
        rows.append(dict(analysis=lab, n_fibres=int(sub.ox.notna().sum()), n_clusters=sub.cluster.nunique(), n_oxphos_proteins=ngene,
                         slow_minus_fast_young=b[1], old_minus_young_fast=b[2], interaction=est, lo95=lo, hi95=hi, n_boot=nb))
    P = pd.DataFrame(rows); P.to_csv(os.path.join(RES, 'P3_single_fibre.tsv'), sep='\t', index=False)
    don = (F[F.cluster.isin(CERTAIN)].groupby(['cluster', 'slow']).ox.agg(['mean', 'count']).unstack('slow'))
    don.columns = [f'{a}_{"slow" if s == 1 else "fast"}' for a, s in don.columns]
    don['slow_minus_fast'] = don['mean_slow'] - don['mean_fast']; don['old'] = [AGE[c] for c in don.index]
    don.to_csv(os.path.join(RES, 'P3b_certain_donors.tsv'), sep='\t')
    return P, don

if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')
    P, don = run(SRC); print(P.round(3).to_string(index=False)); print(don.round(3).to_string())
