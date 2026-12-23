"""白话体检报告（HTML，按“问题 + 结论”写），另存逐基因结果表。"""
import html, os, datetime
import pandas as pd
from .core import HANDLINGS

CSS = """body{font-family:'Noto Sans SC','Microsoft YaHei',Arial,sans-serif;max-width:980px;margin:32px auto;padding:0 16px;color:#2B3245;background:#F7F6F2;line-height:1.65}
h1{color:#1F2A44}h2{color:#1F2A44;border-top:1px solid #DDD6C8;padding-top:18px}.q{color:#C8553D;font-weight:700}
.scroll{overflow-x:auto}table{border-collapse:collapse;width:100%;margin:10px 0;font-size:16px}th,td{border:1px solid #DDD6C8;padding:5px 8px;text-align:left}th{background:#E8E3D6}
.box{background:#FFFDF8;border:1px solid #E2DED3;border-radius:10px;padding:14px 18px;margin:12px 0}.warn{color:#9A3B2A}.small{color:#5A6172;font-size:15px}"""
CHOICE = {'H3': '用校正死亡方式的版本（H3）', 'H1': '用不校正的版本（H1），并注意可能校正过头', 'both': '两版都报告'}


def _tab(df, fmt=None):
    return df.to_html(index=False, escape=True, float_format=(fmt or (lambda x: f'{x:+.3f}')), na_rep='—')


def write(outdir, tissue, aud, cmp_res, conc, bmeta, rec, gene_tab, rck=None, nboot=None):
    os.makedirs(outdir, exist_ok=True)
    gene_tab.to_csv(os.path.join(outdir, 'genes_age_t.tsv'), sep='\t')
    if conc is not None: conc.to_csv(os.path.join(outdir, 'concordance.tsv'), sep='\t', index=False)
    e = html.escape; S = []
    S.append(f'<h1>衰老信号体检报告：{e(tissue)}</h1><p class="small">AgeCheck 生成于 {datetime.datetime.now():%Y-%m-%d %H:%M}。方法来自“死亡方式如何扭曲人体组织的衰老信号”课题（v5–v9 与新增活人基准）。</p>')
    S.append(f'<div class="box"><b>结论：{e(CHOICE[rec["choice"]])}</b><br>{e(rec["why"])}</div>')
    for w in rec['warnings']: S.append(f'<p class="warn">⚠ {e(w)}</p>')
    # 1 体检
    S.append(f'<h2><span class="q">问 1：</span>这个组织里，死亡方式和年龄纠缠在一起吗？</h2>')
    import math
    txt = f'共 {aud["n"]} 位捐献者。'
    if not math.isnan(aud.get('rho', float('nan'))): txt += f'死亡分级与年龄的排名相关 ρ = {aud["rho"]:+.2f}（课题中 49 个 GTEx 组织的中位数为 0.33，全部为正）。'
    elif not math.isnan(aud.get('kw_p', float('nan'))): txt += f'不同死亡方式的人年龄分布是否不同：克鲁斯卡尔–沃利斯检验 p = {aud["kw_p"]:.2g}。'
    if not math.isnan(aud.get('vent_young', float('nan'))): txt += f'年龄低于中位数（{aud["age_median"]:.0f} 岁）的人中 {aud["vent_young"]:.0%} 属于 H4 那类死亡方式（GTEx 中为呼吸机），年长者中 {aud["vent_old"]:.0%}。'
    S.append(f'<p>{txt}</p>')
    S.append(aud['table'].reset_index().rename(columns={'index': '死亡分级'}).to_html(index=False, float_format=lambda x: f'{x:.0f}'))
    for w in aud['warnings']: S.append(f'<p class="warn">⚠ {e(w)}</p>')
    S.append('<p class="small">为什么重要：年轻人多死于呼吸机、老人多为自然死亡，而死亡方式本身会改变基因表达。不处理时，“死亡方式的差别”会被当成“年龄的差别”。</p>')
    # 2 两版差多少
    S.append(f'<h2><span class="q">问 2：</span>校正死亡方式前后，衰老结论差多少？</h2>')
    S.append(f'<p>两版逐基因年龄效应的相似度 <b>{cmp_res["similarity"]:.2f}</b>（1 = 完全一样；课题中 42 个组织的中位数为 0.77）。'
             f'随年龄明显变化的基因（错误发现率 &lt; 0.05）：不校正 <b>{cmp_res["sig_H1"]}</b> 个，校正后 <b>{cmp_res["sig_H3"]}</b> 个；'
             f'明显基因中校正前后方向相反的 <b>{cmp_res["flipped"]}</b> 个（列在 genes_age_t.tsv 的 flipped_by_H3）。</p>')
    S.append('<table><tr><th>代号</th><th>做法</th></tr>' + ''.join(f'<tr><td>{k}</td><td>{e(v)}</td></tr>' for k, v in HANDLINGS.items()) + '</table>')
    # 3 活人裁判
    S.append(f'<h2><span class="q">问 3：</span>哪一版更像活人？</h2>')
    if conc is None or not len(conc):
        S.append('<p>本组织没有内置活人基准。可以用 <code>--benchmark 文件</code> 加入自己的活人数据（gene、z 两列）。</p>')
    else:
        S.append('<p>把每个基因“随年龄变化”的结果和活人研究的结果逐个对照，算一个一致性分数（斯皮尔曼排名相关，+1 完全一致，0 无关，负数方向相反）。'
                 f'“同意概率”是随便挑两个基因，GTEx 与活人对“谁更随年龄上升”看法一致的近似概率（50% = 抛硬币）。区间来自按捐献者有放回重抽 {nboot} 次。</p>')
        bm = bmeta.set_index('id')
        S.append('<table><tr><th>活人基准</th><th>人群 / 人数</th><th>可靠程度</th><th>说明</th></tr>' + ''.join(
            f'<tr><td>{e(i)}<br><span class="small">{e(r.label)}</span></td><td>{e(str(r.population))} / {r.n}</td><td>{e(r.reliability)}</td><td>{e(str(r.note))}</td></tr>' for i, r in bm.iterrows()) + '</table>')
        show = conc.copy(); show['同意概率'] = show.agree.map(lambda x: f'{x:.0%}')
        show = show[['benchmark', 'handling', 'n_genes', 'M1', '同意概率', 'dM1', 'lo95', 'hi95', 'label']].rename(
            columns=dict(benchmark='基准', handling='处理', n_genes='共同基因', M1='一致性', dM1='比 H1 提高', lo95='下限', hi95='上限', label='判定'))
        S.append(_tab(show))
        for r in rec['reasons']: S.append(f'<p>· {e(r)}</p>')
    # 4 复查已发表名单
    if rck:
        S.append(f'<h2><span class="q">问 4：</span>你提供的已发表名单里，哪些基因的方向可能是错的？</h2>')
        S.append(f'<p>名单 {rck["n_published"]} 个基因，在本组织测到 {rck["n_matched"]} 个；其中 <b>{rck["n_flipped"]}</b> 个（{rck["frac_flipped"]:.0%}）“不校正时与名单方向一致、校正后方向相反”。</p>')
        if 'list_agree' in rck:
            S.append(f'<p>先看整份名单：有活人基准的 {rck["n_list_with_bench"]} 个基因里，名单方向与活人一致的占 {rck["list_agree"]:.1%}（95% 区间 {rck["list_lo95"]:.1%}–{rck["list_hi95"]:.1%}）；'
                     f'如果名单与活人无关，期望约 {rck["list_chance"]:.1%}。'
                     + ('区间整体低于期望：这份名单的方向整体上与活人相反。' if rck['list_hi95'] < rck['list_chance'] else
                        '区间整体高于期望：这份名单的方向整体上与活人一致。' if rck['list_lo95'] > rck['list_chance'] else '与期望无差别。') + '</p>')
        if 'verdict' in rck:
            S.append(f'<p>其中有活人基准的 {rck["n_flipped_with_bench"]} 个基因里，活人站在校正后一侧的比例 {rck["p_bench_sides_H3"]:.1%}（95% 区间 {rck["lo95"]:.1%}–{rck["hi95"]:.1%}）；随机挑同样多、同样“容易翻”的基因翻过来，期望比例为 {rck["baseline"]:.1%} → <b>{e(rck["verdict"])}</b>。'
                     '这个期望值一般不是 50%：能被判为翻转的基因本来就与名单同向，而它们里活人方向常常与名单相反。</p>')
        S.append(f'<p class="small">翻转的基因：{e("、".join(rck["genes"][:200]))}{" ……" if len(rck["genes"]) > 200 else ""}（完整名单见 recheck_flipped.tsv）</p>')
        pd.Series(rck['genes'], name='gene').to_csv(os.path.join(outdir, 'recheck_flipped.tsv'), sep='\t', index=False)
    S.append('<h2>局限</h2><ul><li>只针对课题发现的偏差（死亡方式、隐变量校正、过度校正），不能保证结果“完全正确”。</li>'
             '<li>活人基准与 GTEx 的人群、平台不同，只比较“哪一版更接近活人”，不把一致性分数当真值；可靠程度“低”的基准不参与判定。</li>'
             '<li>大多数 GTEx 组织（脑、心、肝等）没有活人基准，只能报告两版差别。</li><li>内置基准为原始研究的逐基因汇总统计量，已核实可注明出处后再分发；使用时请引用原始研究（见工具目录 ATTRIBUTION.md）。</li></ul>')
    S = [s.replace('<table', '<div class="scroll"><table').replace('</table>', '</table></div>') for s in S]
    path = os.path.join(outdir, 'report.html')
    open(path, 'w', encoding='utf-8').write(f'<!doctype html><html lang="zh"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>AgeCheck · {e(tissue)}</title><style>{CSS}</style></head><body>' + '\n'.join(S) + '</body></html>')
    return path
