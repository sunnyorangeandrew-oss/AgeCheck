"""核心计算：
  audit()        体检：死亡方式与年龄纠缠多少（只看样本信息）
  handling_t()   H1–H6 六种处理，逐基因年龄 t（与课题 v5 / v9 相同）
  compare()      H1 与 H3 两版结果差多少（相似度、显著基因数）
  concordance()  与活人基准的一致性 M1，按捐献者重抽求 ΔM1 区间（同组织多基准共用重抽样本）
  recheck()      已发表名单的翻转检验（活人站在校正前还是校正后一侧）"""
import numpy as np, pandas as pd
from scipy import stats
from .stats import ols_t, top_pcs, t_to_z, bh, wilson, agree_prob

HANDLINGS = {'H1': '年龄 + 性别（不处理死亡方式）', 'H2': 'H1 + 死亡方式', 'H3': 'H2 + 离体时间 + RNA 完整性（完整技术校正）',
             'H4': '只用呼吸机组', 'H5': '只用快速死亡组', 'H6': 'H1 + 前 15 个主成分（模拟隐变量校正）'}
HARDY = {0: '呼吸机', 1: '暴力或意外快速死亡', 2: '自然快速死亡', 3: '中速死亡', 4: '缓慢死亡'}


def zc(v): v = np.asarray(v, float); return (v - v.mean()) / v.std()


# 数据说明（spec）：告诉计算用哪些列。GTEx 用默认值，结果与课题 v5 / v9 逐位相同。
#   death：死亡方式列名（None 表示没有）；ordinal：死亡方式是否为有序数字（如 Hardy 0–4）；labels：类别的中文名
#   tech：技术变量列（如离体时间、RNA 完整性），有几个放几个；cat / num：其他分类 / 数值协变量
#   h4 / h5：“只用一类死亡方式”分析用的类别（GTEx：H4 = 呼吸机 0，H5 = 快速死亡 1、2）；h4_name / h5_name：报告里的叫法
GTEX_SPEC = dict(death='hardy', ordinal=True, labels=HARDY, tech=['isch', 'rin'], cat=[], num=[], h4=['0'], h5=['1', '2'],
                 h4_name='呼吸机组', h5_name='快速死亡组', source='GTEx')


def _cat(s):
    """死亡方式统一成字符串类别；数字型（如 0.0）转成整数字符串“0”"""
    v = pd.to_numeric(s, errors='coerce')
    return v.astype(int).astype(str) if v.notna().all() else s.astype(str)


def audit(m, spec=None):
    """返回体检结果字典（不需要表达数据）"""
    spec = spec or GTEX_SPEC; age = m.age10.values * 10; d = spec.get('death')
    out = dict(n=len(m), age_median=float(np.median(age)), has_death=bool(d), rho=np.nan, vent_young=np.nan, vent_old=np.nan, kw_p=np.nan, warnings=[])
    if not d:
        out['table'] = pd.DataFrame({'人数': [len(m)]}, index=['全部'])
        out['warnings'].append('样本表没有死亡方式信息：无法检查死亡方式的影响，H2、H4、H5 不可用；H3 只校正提供了的技术变量。')
        return out
    h = _cat(m[d]); labels = spec.get('labels') or {}
    tab = pd.DataFrame({'人数': h.value_counts()}); tab['年龄中位数'] = [np.median(age[(h == k).values]) for k in tab.index]
    if spec.get('ordinal'): tab = tab.loc[sorted(tab.index, key=lambda x: float(x))]
    groups = [age[(h == k).values] for k in tab.index if (h == k).sum() >= 5]
    if len(groups) >= 2: out['kw_p'] = stats.kruskal(*groups).pvalue
    if spec.get('ordinal'): out['rho'] = stats.spearmanr(age, pd.to_numeric(h).values)[0]
    tab.index = [f'{k} {labels.get(int(k) if str(k).isdigit() else k, "")}'.strip() for k in tab.index]
    out['table'] = tab
    young, old = age < np.median(age), age >= np.median(age); hv = h.values
    if spec.get('h4'):
        out['vent_young'], out['vent_old'] = np.isin(hv[young], spec['h4']).mean(), np.isin(hv[old], spec['h4']).mean()
    spread = tab['年龄中位数'].max() - tab['年龄中位数'].min() if len(tab) > 1 else 0
    tangled = (out['rho'] > 0.2) or (abs(out['vent_young'] - out['vent_old']) > 0.15) or (out['kw_p'] < 0.01 and spread >= 10)
    if tangled: out['warnings'].append('死亡方式与年龄明显纠缠：衰老分析必须检查死亡方式的影响。')
    for k, nm in (('h4', 'h4_name'), ('h5', 'h5_name')):
        if spec.get(k) and np.isin(hv, spec[k]).sum() < 30: out['warnings'].append(f'{spec.get(nm, k)}不足 30 人，{"H4" if k == "h4" else "H5"} 不可靠。')
    if out['rho'] > 0.35: out['warnings'].append('死亡分级与年龄相关较强：校正时会连带扣掉一部分真实年龄信号，校正后“衰老基因”变少不全是假信号被去掉。')
    return out


def _covs(mb, spec):
    """性别（有变异时）+ 其他分类协变量（哑变量）+ 数值协变量（标准化）"""
    cols = []
    if 'female' in mb and mb.female.notna().all() and mb.female.std() > 0: cols.append(mb.female.values)
    for c in spec.get('cat', []):
        dm = pd.get_dummies(mb[c].astype(str), drop_first=True).astype(float).values
        if dm.shape[1]: cols.append(dm)
    for c in spec.get('num', []):
        if mb[c].std() > 0: cols.append(zc(mb[c]))
    return cols


class TStats(dict):
    """各处理方式的逐基因年龄 t（键 H1–H6）；.df 记录每个模型的残差自由度（样本数 − 设计矩阵秩）"""
    def __init__(self, *a, **k):
        super().__init__(*a, **k); self.df = {}


def handling_t(Yb, mb, spec=None):
    spec = spec or GTEX_SPEC; one = np.ones(len(mb)); out = TStats(); nan = np.full(Yb.shape[1], np.nan)
    base = [one, mb.age10.values] + _covs(mb, spec); d = spec.get('death')
    hd = [pd.get_dummies(_cat(mb[d]), prefix='h', drop_first=True).astype(float).values] if d else []
    tech = [zc(mb[c]) for c in spec.get('tech', []) if c in mb and mb[c].std() > 0]

    def fit(k, Y, X):
        _, _, t, df = ols_t(Y, X); out[k] = t; out.df[k] = df

    fit('H1', Yb, np.column_stack(base))
    if not np.isfinite(out['H1']).any():
        raise ValueError('年龄效应无法与协变量分开估计（年龄与某个协变量完全对应，例如批次恰好按年龄组划分，或协变量重复了年龄），或样本数不足。请去掉该协变量或检查样本表后再分析。')
    if d: fit('H2', Yb, np.column_stack(base + hd))
    else: out['H2'] = nan
    if d or tech: fit('H3', Yb, np.column_stack(base + hd + tech))
    else: out['H3'] = nan
    for k in ('H4', 'H5'):
        lv = spec.get(k.lower())
        if not (d and lv): out[k] = nan; continue
        sel = np.isin(_cat(mb[d]).values, lv)
        if sel.sum() < 30: out[k] = nan; continue
        sub = mb[sel]; fit(k, Yb[sel], np.column_stack([np.ones(sel.sum()), sub.age10.values] + _covs(sub, spec)))
    fit('H6', Yb, np.column_stack(base + [top_pcs(Yb - Yb.mean(0), 15)]))
    return out


def gene_table(full, genes, n):
    """逐基因结果表：各处理的年龄 t、H1/H3 的 FDR、方向是否被校正翻转。
    p 值用各模型自己的残差自由度（handling_t 记录在 full.df）；旧版统一用 n − 3，H3 等含更多协变量的模型因此偏宽松。
    传入普通字典（没有 .df）时退回 n − 3，只为兼容旧调用。"""
    T = pd.DataFrame({k: v for k, v in full.items()}, index=genes); T = T[~T.index.duplicated()]
    dfs = getattr(full, 'df', {})
    for k in ('H1', 'H3'): T[f'q_{k}'] = bh(2 * stats.t.sf(np.abs(T[k].values), dfs.get(k, n - 3)))
    T['flipped_by_H3'] = (np.sign(T.H1) != np.sign(T.H3)) & ((T.q_H1 < 0.05) | (T.q_H3 < 0.05))
    return T


def compare(T):
    ok = T[['H1', 'H3']].notna().all(1)
    return dict(similarity=stats.spearmanr(T.H1[ok], T.H3[ok])[0] if ok.sum() > 2 else np.nan, sig_H1=int((T.q_H1 < 0.05).sum()), sig_H3=int((T.q_H3 < 0.05).sum()),
                flipped=int(T.flipped_by_H3.sum()))


def m1(t, genes, bz):
    s = pd.Series(t, index=genes); s = s[~s.index.duplicated()]; g = s.index.intersection(bz.index)
    ok = np.isfinite(s[g].values) & np.isfinite(bz[g].values)
    if ok.sum() < 50: return np.nan, int(ok.sum())
    return stats.spearmanr(s[g].values[ok], bz[g].values[ok])[0], int(ok.sum())


def concordance(Y, genes, m, benches, nboot=200, seed=20261028, full=None, progress=None, spec=None):
    """benches：[(名称, z Series)]。返回每基准×每处理一行：M1、ΔM1（相对 H1）、95% 区间、判定（数据缺字段而算不了的处理标“不可用”）"""
    full = full or handling_t(Y, m, spec); base = {lab: {k: m1(v, genes, bz) for k, v in full.items()} for lab, bz in benches}
    rng = np.random.default_rng(seed); boot = {lab: {k: [] for k in full} for lab, _ in benches}
    for i in range(nboot):
        idx = rng.integers(0, len(m), len(m)); bt = handling_t(Y[idx], m.iloc[idx].reset_index(drop=True), spec)
        for lab, bz in benches:
            for k, v in bt.items(): boot[lab][k].append(m1(v, genes, bz)[0])
        if progress and (i + 1) % 20 == 0: progress(i + 1, nboot)
    rows = []
    for lab, _ in benches:
        b1 = np.array(boot[lab]['H1'])
        for k in full:
            pt = base[lab][k][0] - base[lab]['H1'][0]; d = np.array(boot[lab][k]) - b1; d = d - np.nanmean(d) + pt if np.isfinite(d).any() else d
            lo, hi = (np.nanpercentile(d, [2.5, 97.5]) if (k != 'H1' and np.isfinite(d).sum() > 10) else (np.nan, np.nan))
            lab_ = '' if k == 'H1' else ('不可用' if not np.isfinite(base[lab][k][0]) else ('未重抽' if not np.isfinite(lo) else ('改善' if lo > 0 else ('变差' if hi < 0 else '无差别'))))
            rows.append(dict(benchmark=lab, handling=k, n_donors=len(m), n_genes=base[lab][k][1], M1=base[lab][k][0],
                             agree=agree_prob(base[lab][k][0]), dM1=pt, lo95=lo, hi95=hi, label=lab_))
    return pd.DataFrame(rows)


def living_z(X, age, covs=(), drop_low=True):
    """活人数据：X 为 基因×样本（已取对数）；按课题流程算逐基因年龄 z（表达 ~ 年龄/10 + 协变量，t 转 z）"""
    from .stats import zcols
    X = X[X.notna().all(1)]
    if drop_low: X = X[X.mean(1) >= X.mean(1).quantile(0.25)]
    cols = [np.ones(X.shape[1]), np.asarray(age, float) / 10] + [c for c in covs if np.asarray(c).size]
    Y = zcols(X.T.values); good = np.isfinite(Y).all(0)
    b, se, t, df = ols_t(Y[:, good], np.column_stack(cols))
    return pd.Series(t_to_z(t, df), index=X.index[good])


def bench_consistency(z, benches):
    """新活人基准与已有基准（[(名称, z)]）的逐基因斯皮尔曼相关"""
    rows = []
    for lab, bz in benches:
        g = z.index.intersection(bz.index)
        r = stats.spearmanr(z[g], bz[g])[0] if len(g) >= 50 else np.nan
        rows.append(dict(benchmark=lab, n_genes=len(g), rho=r, agree=agree_prob(r) if np.isfinite(r) else np.nan,
                         note='一致性低' if (np.isfinite(r) and r < 0.1) else ''))
    return pd.DataFrame(rows)


_UP = {'up', 'upregulated', 'up-regulated', 'increase', 'increased', 'increasing', 'higher', 'positive', 'pos', '+', '上调', '升高', '上升', '增加', '↑'}
_DOWN = {'down', 'downregulated', 'down-regulated', 'decrease', 'decreased', 'decreasing', 'lower', 'negative', 'neg', '-', '下调', '降低', '下降', '减少', '↓'}


def signed_direction(v):
    """名单方向列：带符号的数值（系数、logFC、相关系数、+1/−1）直接用；文字（up/down、上调/下调等）换成 +1/−1"""
    v = pd.Series(v); num = pd.to_numeric(v, errors='coerce'); s = v.astype(str).str.strip().str.lower()
    word = s.map(lambda x: 1.0 if x in _UP else (-1.0 if x in _DOWN else np.nan))
    return num.where(num.notna(), word)


def flip_baseline(t1_pool, opposite, t1_flipped, q=10):
    """随机翻转时，活人“站在校正后一侧”的期望比例。
    能被判为翻转的基因，前提是不校正时与名单同向；这些基因里活人方向常常本来就与名单相反，
    而且真正翻转的多是不校正时信号弱的基因，所以期望值一般不是 50%。
    做法：在“不校正时与名单同向、且有活人数据”的基因里按 |t1| 分 q 组，求各组中活人与名单相反的比例，
    再按翻转基因的 |t1| 取各组比例的平均。"""
    a = np.abs(np.asarray(t1_pool, float)); opp = np.asarray(opposite, float)
    if len(a) == 0 or len(t1_flipped) == 0: return np.nan
    edges = np.unique(np.quantile(a, np.linspace(0, 1, q + 1)))[1:-1]
    rate = pd.Series(opp).groupby(np.digitize(a, edges)).mean()
    return float(rate.reindex(np.digitize(np.abs(np.asarray(t1_flipped, float)), edges)).fillna(opp.mean()).mean())


def recheck(T, published, bench=None):
    """published：Series（索引基因、值为 +1/−1 或带符号的效应）。
    找出“已发表方向 = 不校正方向，但 ≠ 校正后方向”的基因；有活人基准时，数活人站在校正后一侧的比例（Wilson 区间），
    并与随机翻转的期望比例（flip_baseline）比较：区间整体高于它才判“活人站在校正后一侧”。"""
    pub = np.sign(signed_direction(published)).replace(0, np.nan).dropna()
    G = pub.index.intersection(T.index); s1, s3 = np.sign(T.loc[G, 'H1']), np.sign(T.loc[G, 'H3'])
    R = G[((s1 == pub[G]) & (s3 != pub[G])).values]
    out = dict(n_published=len(pub), n_matched=len(G), n_flipped=len(R), frac_flipped=len(R) / max(len(G), 1), genes=list(R))
    if bench is not None:
        # 整份名单与活人方向一致的比例；两者无关时的期望 = 名单上调占比 × 活人上调占比 + 两者下调占比之积（通常接近 50%）
        Gb = G.intersection(bench.index); sb, sp = np.sign(bench[Gb]), pub[Gb]
        if len(Gb):
            la, llo, lhi = wilson(int((sb == sp).sum()), len(Gb)); pu, lu = float((sp > 0).mean()), float((sb > 0).mean())
            out.update(n_list_with_bench=len(Gb), list_agree=la, list_lo95=llo, list_hi95=lhi, list_chance=pu * lu + (1 - pu) * (1 - lu))
        Rb = R.intersection(bench.index); k = int((np.sign(bench[Rb]) == np.sign(T.loc[Rb, 'H3'])).sum())
        p, lo, hi = wilson(k, len(Rb))
        P = G[(s1 == pub[G]).values].intersection(bench.index)
        base = flip_baseline(T.loc[P, 'H1'], np.sign(bench[P]) != pub[P], T.loc[Rb, 'H1'])
        lab = ('活人站在校正后一侧（高于随机水平）' if lo > base else ('活人站在已发表一侧（低于随机水平，可能是校正过头）' if hi < base else '与随机水平无差别')) if len(Rb) else '无数据'
        out.update(n_flipped_with_bench=len(Rb), p_bench_sides_H3=p, lo95=lo, hi95=hi, baseline=base, verdict=lab)
    return out
