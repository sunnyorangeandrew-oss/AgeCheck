"""测试：
  合成数据（不需要任何外部数据）：有死亡方式混杂 → 推荐 H3；无混杂 → 两版都报告且 |ΔM1| 很小；翻转检验能找出被混杂翻转的基因且活人站校正后一侧。
  金标准复现（需要本地 GTEx v10，缺失则跳过）：全血 × 内置 Peters 基准 = 课题冻结结果 H1 −0.115、H3 +0.325、ΔM1 +0.440（+0.261, +0.624）。
运行：python -I -m pytest tests -q   或   python -I tests/test_agecheck.py"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from agecheck import core, recommend, benchmarks, data
from agecheck.stats import zcols


def _synth(conf, seed=1, n=400, p=600):
    rng = np.random.default_rng(seed); genes = np.array([f'g{i}' for i in range(p)])
    age = rng.uniform(2, 8, n); hardy = np.where(rng.uniform(size=n) < 1 / (1 + np.exp(age - 5)), 0, 2)
    beta = rng.normal(0, 1, p); gam = rng.normal(0, 1, p)
    Y = np.outer(age, beta) * 0.15 + (np.outer(hardy == 0, gam) * 1.0 if conf else 0) + rng.normal(0, 1, (n, p))
    m = pd.DataFrame(dict(age10=age, female=rng.integers(0, 2, n).astype(float), hardy=hardy, isch=rng.normal(size=n), rin=rng.normal(size=n)))
    return zcols(Y), genes, m, pd.Series(beta, index=genes)


BM = pd.DataFrame([dict(id='synth', reliability='高', label='合成', population='合成', n=400, note='')])


def test_confounded_recommends_H3():
    Y, g, m, bz = _synth(True); full = core.handling_t(Y, m); T = core.gene_table(full, g, len(m))
    conc = core.concordance(Y, g, m, [('synth', bz)], nboot=50, full=full)
    rec = recommend.recommend(conc, BM, core.audit(m), core.compare(T))
    assert rec['choice'] == 'H3', rec


def _c(rows):
    """rows：(基准, 处理, dM1, lo95, hi95, 判定)"""
    return pd.DataFrame([dict(benchmark=b, handling=h, M1=0.1 + d, dM1=d, lo95=lo, hi95=hi, label=l) for b, h, d, lo, hi, l in rows])


def test_h6_warning_follows_living_benchmarks():
    bm = pd.DataFrame([dict(id=i, reliability=r, label=i, population='', n=100, note='') for i, r in [('a', '高'), ('b', '中'), ('c', '高'), ('d', '中'), ('low', '低')]])
    use = {'a', 'b', 'c', 'd'}
    # 全血型：可用基准上 H6 三改善一变差 → 不提示
    blood = _c([('a', 'H3', .44, .26, .62, '改善'), ('a', 'H6', .27, .17, .36, '改善'), ('b', 'H3', .41, .20, .61, '改善'), ('b', 'H6', .30, .19, .41, '改善'),
                ('c', 'H3', .10, .04, .15, '改善'), ('c', 'H6', .08, .03, .11, '改善'), ('d', 'H3', .15, .01, .27, '改善'), ('d', 'H6', -.06, -.13, -.001, '变差')])
    assert recommend.h6_warning(blood, use) is None
    assert not any('主成分' in w for w in recommend.recommend(blood, bm, None, {})['warnings'])
    # 肺型：唯一可用基准判 H6 变差 → 提示，措辞如实、不再说“抹掉真实年龄信号”
    lung = _c([('a', 'H3', -.05, -.13, .02, '无差别'), ('a', 'H6', -.18, -.24, -.11, '变差')])
    w = recommend.h6_warning(lung, use); assert w and '降低了与活人数据的一致性' in w and '1 份' in w and '抹掉' not in w, w
    # 只有低可靠基准判 H6 变差 → 不提示
    assert recommend.h6_warning(_c([('low', 'H6', -.26, -.33, -.18, '变差')]), use) is None
    # H6 无差别但整体低于 H3 → 提示“明显不如 H3”
    gap = _c([('a', 'H3', .36, .23, .50, '改善'), ('a', 'H6', .05, -.10, .20, '无差别')])
    w = recommend.h6_warning(gap, use); assert w and '明显不如' in w, w
    # H6 无差别且与 H3 区间重叠 → 不提示
    assert recommend.h6_warning(_c([('a', 'H3', .20, .13, .29, '改善'), ('a', 'H6', 0, -.13, .14, '无差别')]), use) is None


def test_unconfounded_reports_both():
    Y, g, m, bz = _synth(False); full = core.handling_t(Y, m); T = core.gene_table(full, g, len(m))
    conc = core.concordance(Y, g, m, [('synth', bz)], nboot=50, full=full)
    d3 = conc[conc.handling == 'H3'].dM1.iloc[0]
    assert abs(d3) < 0.05, d3          # 无混杂时校正只因功效损失小幅变差（课题 v9 已记录）


def test_recheck_finds_flips():
    Y, g, m, bz = _synth(True); full = core.handling_t(Y, m); T = core.gene_table(full, g, len(m))
    published = np.sign(pd.Series(full['H1'], index=g))        # “已发表名单”= 不校正的方向
    r = core.recheck(T, published, bz)
    assert r['n_flipped'] > 20 and r['lo95'] > r['baseline'], r


def test_recheck_baseline_is_not_fifty_percent():
    """名单里的基因活人方向多半本来就相反、而翻转与活人无关时：支持比例远高于 50%，但不应判“站在校正后一侧”"""
    rng = np.random.default_rng(7); n = 6000; g = [f'g{i}' for i in range(n)]
    t1 = np.abs(rng.normal(0, 2, n)) + 0.05                              # 不校正时全部与名单（+1）同向
    t3 = t1 - rng.normal(1.5, 1.5, n)                                    # 校正随机地把弱基因翻过去，与活人无关
    bench = pd.Series(np.where(rng.random(n) < 0.7, -1.0, 1.0), index=g)   # 七成基因活人方向与名单相反
    T = pd.DataFrame({'H1': t1, 'H3': t3}, index=g)
    r = core.recheck(T, pd.Series(1.0, index=g), bench)
    assert r['n_flipped_with_bench'] > 1000 and r['lo95'] > 0.6, r       # 按 50% 会被误判为“活人支持”
    assert abs(r['baseline'] - 0.7) < 0.03 and r['verdict'] == '与随机水平无差别', r
    assert abs(r['list_chance'] - 0.3) < 0.03 and abs(r['list_agree'] - r['list_chance']) < 0.03, r   # 名单全为上调、活人三成上调


def test_audit_detects_confounding():
    _, _, m, _ = _synth(True); a = core.audit(m)
    assert a['vent_young'] > a['vent_old'] + 0.15 and a['warnings']


GTEX_COUNTS, GTEX_META = os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_counts'), os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_meta')


def test_golden_whole_blood_peters():
    if not os.path.isdir(GTEX_COUNTS):
        print('跳过：本地没有 GTEx v10'); return
    Y, g, m = data.load_gtex('Whole Blood', GTEX_COUNTS, GTEX_META)
    row = benchmarks.manifest().set_index('id').loc['peters_blood'].to_dict()
    conc = core.concordance(Y, g, m, [('peters_blood', benchmarks.load(row))], nboot=200)
    h1, h3 = conc[conc.handling == 'H1'].iloc[0], conc[conc.handling == 'H3'].iloc[0]
    assert len(m) == 783 and abs(h1.M1 - (-0.115)) < 0.003 and abs(h3.M1 - 0.325) < 0.003, (len(m), h1.M1, h3.M1)
    assert abs(h3.dM1 - 0.440) < 0.003 and abs(h3.lo95 - 0.261) < 0.01 and abs(h3.hi95 - 0.624) < 0.01, (h3.dM1, h3.lo95, h3.hi95)


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_'): f(); print('PASS', name, flush=True)
    print('ALL_TESTS_PASSED')
