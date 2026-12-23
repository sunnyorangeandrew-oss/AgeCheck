"""自检：年龄解析与年龄字段识别。用法：python -I bx_selftest.py"""
import os, re
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bx_fields.py'), encoding='utf-8').read()
ns = {'re': re}
exec(src[src.index('AGE_KEY ='):src.index('gses =')], ns)
pa, AK, AB = ns['parse_age'], ns['AGE_KEY'], ns['AGE_BAD']
cases = {'45': 45, '45 years': 45, '45y': 45, '40-49': 44.5, '40 to 49 years': 44.5, '18 months': 1.5, '63.5': 63.5, 'NA': None, 'unknown': None, '250': None}
for v, e in cases.items():
    r = pa(v); assert (r is None and e is None) or abs(r - e) < 1e-9, (v, r, e)
good = ['age', 'age (years)', 'age_years', 'donor age', 'age at biopsy', 'subject_age']
bad = ['tumor stage', 'passage', 'gestational age', 'age of onset', 'average intensity', 'dnam age', 'lineage']
for k in good: assert AK.search(k) and not AB.search(k), k
for k in bad: assert not (AK.search(k) and not AB.search(k)), k
# bx_bench.zfit：合成数据，前 50 个基因随年龄上升、50 个下降、其余无效应
import sys, numpy as np, pandas as pd
from scipy import stats
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, '..', 'v5'))
from v5_lib import zcols, ols_t
b = open(os.path.join(here, 'bx_bench.py'), encoding='utf-8').read()
ns2 = {'np': np, 'pd': pd, 'stats': stats, 'zcols': zcols, 'ols_t': ols_t}
exec(b[b.index('def num(s)'):b.index('def seq_logcpm')], ns2)
rng = np.random.default_rng(3); n, p = 300, 400; age = rng.uniform(20, 80, n); sex = rng.integers(0, 2, n)
eff = np.r_[np.full(50, 0.03), np.full(50, -0.03), np.zeros(p - 100)]
X = pd.DataFrame((np.outer(age, eff) + 0.5 * sex[:, None] + rng.normal(0, 1, (n, p)) + 8).T, index=[f'g{i}' for i in range(p)])
z, nn = ns2['zfit'](X, age, [ns2['dummies'](sex)], drop_low=False)
assert nn == n and (z.iloc[:50] > 3).all() and (z.iloc[50:100] < -3).all() and abs(z.iloc[100:].mean()) < 0.3 and 0.7 < z.iloc[100:].std() < 1.3, z.describe()
assert ns2['num'](['12 yrs', '45', 'NA', '63.5'])[[0, 1, 3]].tolist() == [12, 45, 63.5]
print('BX_SELFTEST_OK')
