# GTEx v10 骨骼肌：各 Hardy 级别的人数、年龄、OXPHOS 得分（论文图 2 用，替换 PPT 中误用的 v8 表）
import sys, numpy as np, pandas as pd
import os
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, 'agecheck_tool')); sys.path.insert(0, os.path.join(REPO, 'analysis', 'frozen_code', 'common'))
COUNTS = os.environ.get('GTEX_COUNTS_DIR', os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_counts')); META = os.environ.get('GTEX_META_DIR', os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_meta'))
from agecheck import data
import scores as S
Y, genes, m = data.load_gtex('Muscle - Skeletal', COUNTS, META)
genes = list(map(str, genes)); ox = S.gene_sets(genes)['OXPHOS']; idx = [genes.index(g) for g in ox]
m = m.reset_index(drop=True); m['oxphos'] = Y[:, idx].mean(1); m['oxphos'] = (m.oxphos - m.oxphos.mean()) / m.oxphos.std(); m['age'] = m.age10 * 10
d = m.groupby('hardy').agg(n=('age', 'size'), age_median=('age', 'median'), pct60=('age', lambda a: (a >= 60).mean()), oxphos=('oxphos', 'mean'))
print('donors', len(m), 'genes', len(genes), 'oxphos genes', len(idx))
print(d.round(3).to_string())
print('spearman age~hardy', round(pd.Series(m.age).corr(m.hardy, method='spearman'), 3))
# OXPHOS 每 10 岁斜率：H1（性别）与 加 Hardy 哑变量
def slope(cols):
    X = np.column_stack([np.ones(len(m)), m.age10, m.female] + cols); b, *_ = np.linalg.lstsq(X, m.oxphos.values, rcond=None)
    r = m.oxphos.values - X @ b; df = len(m) - np.linalg.matrix_rank(X); se = np.sqrt(r @ r / df * np.linalg.pinv(X.T @ X)[1, 1]); return b[1], se
D = pd.get_dummies(m.hardy.astype(int).astype(str), drop_first=True).astype(float)
for name, cols in [('H1', []), ('H2', [D[c].values for c in D]), ('H3', [D[c].values for c in D] + [(m.isch - m.isch.mean()) / m.isch.std(), (m.rin - m.rin.mean()) / m.rin.std()])]:
    b, se = slope([np.asarray(c) for c in cols]); print(name, f'{b:+.3f} ({b-1.96*se:+.3f}, {b+1.96*se:+.3f}) per decade, z-scored score units')
m[['age', 'female', 'hardy', 'oxphos']].to_csv(sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, 'paper', 'figure_data', 'gtex_v10_muscle_donor_oxphos.tsv'), sep='\t', index=False)
