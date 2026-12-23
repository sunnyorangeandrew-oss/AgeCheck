"""决定“这个组织推荐用哪一版”，并给出理由。
规则（来自课题 v5–v9 与新增基准的结果）：
  只用可靠程度为“高”或“中”的基准做判定（“低”的基准只展示，不参与）。
  有可用基准判 H3“改善”且没有判“变差” → 推荐 H3。
  有判“变差”且没有判“改善” → 推荐 H1，并提示可能校正过头。
  有改善也有变差 → 两版都报告。
  全部“无差别” → 两版都报告，以活人为准（校正没有明显好处）。
  没有可用基准 → 两版都报告，措辞保守；并附体检结果与两版差别。
另：H6（前 15 个主成分，模拟 PEER 一类隐变量校正）的提示也以可用活人基准为依据（2026-12-13 修正）：
  没有任何可用基准判 H6“改善”，并且（a）至少一份判 H6“变差”（相对 H1），或（b）至少一份上 H6 明显不如 H3
  （H6 相对 H1 提高的 95% 范围整体低于 H3 的 95% 范围）时，才提示“去主成分降低了与活人数据的一致性”。
  可用基准之间 H6 有改善也有变差（如全血）时不提示。
（死亡分级与年龄相关过强的提示由体检 core.audit 给出，这里不重复。）"""

def h6_warning(conc, usable):
    """按可用活人基准判断是否提示 H6（去主成分）；不提示时返回 None。"""
    h6 = conc[(conc.handling == 'H6') & conc.benchmark.isin(usable) & conc.label.isin(['改善', '变差', '无差别'])].set_index('benchmark')
    if not len(h6) or (h6.label == '改善').any(): return None
    worse = int((h6.label == '变差').sum())
    if worse: return f'去主成分（H6，模拟 PEER 一类隐变量校正）在本组织降低了与活人数据的一致性：{worse} 份可用活人基准判“变差”，没有基准判“改善”。不建议在本组织用隐变量校正。'
    h3 = conc[(conc.handling == 'H3') & conc.benchmark.isin(h6.index)].set_index('benchmark')
    below = int(sum(1 for b in h6.index if b in h3.index and h6.at[b, 'hi95'] < h3.at[b, 'lo95']))
    if below: return f'去主成分（H6，模拟 PEER 一类隐变量校正）在本组织与活人数据的一致性明显不如校正死亡方式（H3）：{below} 份可用活人基准上 H6 的 95% 范围整体低于 H3，没有基准判 H6“改善”。不建议在本组织用隐变量校正代替死亡方式校正。'
    return None


def recommend(conc, bench_meta, audit_res, cmp_res):
    reasons, warns = [], []
    usable = set(bench_meta[bench_meta.reliability.isin(['高', '中'])].id) if len(bench_meta) else set()
    if conc is not None and len(conc):
        h3 = conc[(conc.handling == 'H3') & conc.benchmark.isin(usable) & conc.label.isin(['改善', '变差', '无差别'])]
        imp, worse = (h3.label == '改善').sum(), (h3.label == '变差').sum()
        for r in h3.itertuples():
            reasons.append(f'对照“{r.benchmark}”：校正后一致性 {r.M1:+.3f}（不校正 {r.M1 - r.dM1:+.3f}），提高 {r.dM1:+.3f}，95% 范围 {r.lo95:+.3f} 到 {r.hi95:+.3f}，判定“{r.label}”。')
        w6 = h6_warning(conc, usable)
        if w6: warns.append(w6)
        low = sorted(set(conc.benchmark) - usable)
        if low: warns.append(f'以下基准可靠程度低，只作展示、不参与判定：{"、".join(low)}。')
        if (conc.handling.eq('H3') & conc.label.eq('不可用')).any() and len(h3) == 0:
            choice, why = 'both', '数据没有死亡方式和技术变量，无法做校正版本（H3），只能报告不校正的结果。'
        elif len(h3) == 0: choice, why = 'both', '本组织只有可靠程度低的活人基准，无法判断哪一版更对，两版都报告。'
        elif imp and not worse: choice, why = 'H3', f'{imp} 份可用活人基准显示校正死亡方式后更接近活人，没有基准显示变差。'
        elif worse and not imp: choice, why = 'H1', f'{worse} 份可用活人基准显示校正后反而更不像活人，可能校正过头（死亡方式与年龄相关时会连带扣掉真实年龄信号）。'
        elif imp and worse: choice, why = 'both', '可用活人基准之间结论不一致，两版都报告。'
        else: choice, why = 'both', '可用活人基准都显示“无差别”：校正死亡方式在本组织没有明显好处，两版都报告，以活人数据为准。'
    else:
        choice, why = 'both', '本组织没有活人基准，无法判断哪一版更对：两版都报告，结论措辞保守。'
        reasons.append(f'两版逐基因结果的相似度 {cmp_res["similarity"]:.2f}（1 = 完全一样）；随年龄明显变化的基因数：不校正 {cmp_res["sig_H1"]}，校正 {cmp_res["sig_H3"]}。')
    return dict(choice=choice, why=why, reasons=reasons, warnings=warns)
