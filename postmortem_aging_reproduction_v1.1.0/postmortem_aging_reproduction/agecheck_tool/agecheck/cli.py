"""命令行：
  python -m agecheck tissues --counts-dir D --meta-dir M                 列出本地可用的 GTEx 组织
  python -m agecheck audit   --tissue "Whole Blood" --counts-dir D --meta-dir M --out 报告目录 [--nboot 200] [--published 名单.tsv] [--benchmark 自备基准.tsv]
  python -m agecheck run     --counts 计数.tsv --samples 样本表.tsv --tissue-label 名称 --out 报告目录 [--gtex-tissue 对应的 GTEx 组织名] [...]
  python -m agecheck benchmarks                                          列出内置活人基准
  python -m agecheck batch   --papers papers.tsv --counts-dir D --meta-dir M --out 目录 [--nboot 200]
      批量复查已发表名单：papers.tsv 每行一篇文章 × 一个组织（列 paper_id, gtex_tissue, list_file），
      同一组织只读一次；输出 batch_summary.tsv（每行一篇×组织）与每篇的翻转基因表。--nboot>0 时每个组织另做一次活人裁判与推荐。
  python -m agecheck fetch-gtex --out D [--tissue "Whole Blood" ...] [--all] [--list]
      从 GTEx 官方公开存储下载 v10 文件（核对 MD5，可断点续传）到 D/counts 与 D/meta；之后用 --counts-dir D/counts --meta-dir D/meta"""
import argparse, sys, time
import pandas as pd
from . import data, core, benchmarks, recommend, report


def _analyse(Y, genes, m, tissue_for_bench, label, args, spec=None):
    t0 = time.time(); log = lambda s: print(f'[{time.time() - t0:6.0f}s] {s}', flush=True)
    aud = core.audit(m, spec); log(f'体检完成：{aud["n"]} 位捐献者')
    if args.benchmark: benchmarks.register(args.benchmark, tissue_for_bench or label, label=f'研究者基准：{args.benchmark}')
    bm = benchmarks.for_tissue(tissue_for_bench or label)
    full = core.handling_t(Y, m, spec); T = core.gene_table(full, genes, len(m)); cmp_res = core.compare(T); log('H1–H6 完成')
    conc = None
    if len(bm):
        benches = [(r.id, benchmarks.load(r._asdict())) for r in bm.itertuples()]
        log(f'活人裁判：{len(benches)} 份基准，重抽 {args.nboot} 次 ……')
        conc = core.concordance(Y, genes, m, benches, nboot=args.nboot, full=full, spec=spec, progress=lambda i, n: log(f'  重抽 {i}/{n}'))
    rck = None
    if args.published:
        P = data.read_table(args.published); pub = P.set_index(P.columns[0])[P.columns[1]]
        best = None
        if len(bm):
            rel = bm[bm.reliability.isin(['高', '中'])]
            if len(rel): best = benchmarks.load(rel.sort_values('reliability', key=lambda s: s.map({'高': 0, '中': 1})).iloc[0].to_dict())
        rck = core.recheck(T, pub, best)
    rec = recommend.recommend(conc, bm, aud, cmp_res)
    path = report.write(args.out, label, aud, cmp_res, conc, bm, rec, T, rck, args.nboot); log(f'报告：{path}')
    print(f'\n推荐：{report.CHOICE[rec["choice"]]}\n理由：{rec["why"]}')


def _living(args):
    """活人数据模式：算逐基因年龄 z → 与同组织内置基准比一致性 →（可选）当作基准检验 GTEx → 输出 z 表与报告"""
    import os, html
    X, age, covs, n, drop_low = data.load_living(args.expr, args.samples, args.expr_type, args.cat_covs, args.num_covs)
    z = core.living_z(X, age, covs, drop_low); os.makedirs(args.out, exist_ok=True)
    zf = os.path.join(args.out, 'my_benchmark_z.tsv'); z.rename('z').rename_axis('gene').to_csv(zf, sep='\t')
    print(f'{n} 人，{len(z)} 个基因的年龄 z 已存：{zf}')
    bm = benchmarks.for_tissue(args.gtex_tissue) if args.gtex_tissue else benchmarks.manifest().iloc[0:0]
    cons = core.bench_consistency(z, [(r.id, benchmarks.load(r._asdict())) for r in bm.itertuples()]) if len(bm) else None
    conc = None
    if args.gtex_tissue and args.counts_dir:
        Y, genes, m = data.load_gtex(args.gtex_tissue, args.counts_dir, args.meta_dir)
        conc = core.concordance(Y, genes, m, [('my_data', z)], nboot=args.nboot)
    e = html.escape; S = [f'<h1>活人数据体检：{e(args.label)}</h1><p>{n} 人，{len(z)} 个基因。逐基因年龄 z 已保存为 my_benchmark_z.tsv，可用 --benchmark 加入其他分析。</p>']
    if cons is not None and len(cons):
        S.append('<h2>问 1：你的结果和已有活人研究一致吗？</h2>' + cons.to_html(index=False, float_format=lambda x: f'{x:+.3f}'))
        S.append('<p>一致性为逐基因排名相关（+1 完全一致，0 无关）。低于 0.1 说明与该研究差别大：可能是人群、取材部位或方法不同，值得在文章中讨论。</p>')
    if conc is not None:
        S.append(f'<h2>问 2：用你的数据当裁判，GTEx“{e(args.gtex_tissue)}”校正死亡方式有好处吗？</h2>' + conc.to_html(index=False, float_format=lambda x: f'{x:+.3f}'))
    open(os.path.join(args.out, 'report.html'), 'w', encoding='utf-8').write(f'<!doctype html><meta charset="utf-8"><title>AgeCheck</title><body style="font-family:sans-serif;max-width:960px;margin:24px auto;padding:0 16px">' + ''.join(S))
    if cons is not None: cons.to_csv(os.path.join(args.out, 'consistency.tsv'), sep='\t', index=False)
    if conc is not None: conc.to_csv(os.path.join(args.out, 'gtex_concordance.tsv'), sep='\t', index=False)
    print('报告：' + os.path.join(args.out, 'report.html'))


def _batch(args):
    import os
    P = data.read_table(args.papers, sep='\t', dtype=str).fillna('')
    need = {'paper_id', 'gtex_tissue', 'list_file'}
    if need - set(P.columns): raise ValueError(f'papers.tsv 缺少列：{need - set(P.columns)}')
    base = os.path.dirname(os.path.abspath(args.papers)); os.makedirs(args.out, exist_ok=True); rows = []
    # 可选列 list_source：published（作者发表的名单，默认）/ candidate（作者候选或部分名单）/ reconstructed（按原文方法独立重建）
    if 'list_source' not in P.columns: P['list_source'] = 'published'
    P['list_source'] = P.list_source.replace('', 'published')
    for tissue, grp in P.groupby('gtex_tissue', sort=False):
        print(f'== {tissue}：{len(grp)} 篇', flush=True)
        try:
            Y, genes, m = data.load_gtex(tissue, args.counts_dir, args.meta_dir)
        except KeyError as e:
            for r in grp.itertuples(): rows.append(dict(paper_id=r.paper_id, gtex_tissue=tissue, list_source=r.list_source, status=f'组织不可用：{e}'))
            continue
        aud = core.audit(m); full = core.handling_t(Y, m); T = core.gene_table(full, genes, len(m)); cmp_res = core.compare(T)
        bm = benchmarks.for_tissue(tissue); rel = bm[bm.reliability.isin(['高', '中'])]
        best = rel.sort_values('reliability', key=lambda s: s.map({'高': 0, '中': 1})).iloc[0] if len(rel) else None
        bz = benchmarks.load(best.to_dict()) if best is not None else None
        choice = ''
        if args.nboot > 0 and len(bm):
            conc = core.concordance(Y, genes, m, [(b.id, benchmarks.load(b._asdict())) for b in bm.itertuples()], nboot=args.nboot, full=full)
            conc.to_csv(os.path.join(args.out, f'concordance__{tissue.replace(" ", "_").replace("/", "_")}.tsv'), sep='\t', index=False)
            choice = recommend.recommend(conc, bm, aud, cmp_res)['choice']
        for r in grp.itertuples():
            f = r.list_file if os.path.isabs(r.list_file) else os.path.join(base, r.list_file)
            try:
                L = data.read_table(f); pub = L.set_index(L.columns[0])[L.columns[1]]
                rc = core.recheck(T, pub, bz)
                pd.Series(rc['genes'], name='gene').to_csv(os.path.join(args.out, f'flipped__{r.paper_id}__{tissue.replace(" ", "_")}.tsv'), sep='\t', index=False)
                rows.append(dict(paper_id=r.paper_id, gtex_tissue=tissue, list_source=r.list_source, status='ok', n_donors=len(m), rho_hardy_age=aud['rho'],
                                 similarity_H1_H3=cmp_res['similarity'], sig_H1=cmp_res['sig_H1'], sig_H3=cmp_res['sig_H3'], tissue_recommendation=choice,
                                 n_list=rc['n_published'], n_published=rc['n_published'] if r.list_source == 'published' else '', n_matched=rc['n_matched'], n_flipped=rc['n_flipped'], frac_flipped=rc['frac_flipped'],
                                 benchmark=best.id if best is not None else '', n_list_with_bench=rc.get('n_list_with_bench', ''), list_agree=rc.get('list_agree', ''),
                                 list_lo95=rc.get('list_lo95', ''), list_hi95=rc.get('list_hi95', ''), list_chance=rc.get('list_chance', ''), n_flipped_with_bench=rc.get('n_flipped_with_bench', ''),
                                 p_bench_sides_H3=rc.get('p_bench_sides_H3', ''), lo95=rc.get('lo95', ''), hi95=rc.get('hi95', ''), baseline=rc.get('baseline', ''), verdict=rc.get('verdict', '无活人基准')))
            except Exception as e:
                rows.append(dict(paper_id=r.paper_id, gtex_tissue=tissue, list_source=r.list_source, status=f'名单读取失败：{e}'))
        pd.DataFrame(rows).to_csv(os.path.join(args.out, 'batch_summary.tsv'), sep='\t', index=False)
    print(f'完成：{os.path.join(args.out, "batch_summary.tsv")}')


def _fetch_gtex(args):
    import os
    from . import gtex_fetch as G
    cd, md = os.path.join(args.out, 'counts'), os.path.join(args.out, 'meta'); T = G.tissue_rows()
    if args.list:
        for t, r in sorted(T.items()): print(f'{r["bytes"] / 1048576:7.1f} MB  {"已下载" if os.path.exists(G.dest(r, cd, md)) else "      "}  {t}')
        return
    want = sorted(T) if args.all else args.tissue
    bad = [t for t in want if t not in T]
    if bad: raise SystemExit(f'GTEx v10 没有这些组织：{bad}。用 --list 查看可下载的组织名')
    rows = ([] if G.meta_present(md) else G.meta_rows()) + [T[t] for t in want]
    rows = [r for r in rows if not os.path.exists(G.dest(r, cd, md))]
    print(f'来源：{G.base_url()}（GTEx v10 公开数据）\n需下载 {len(rows)} 个文件，共 {sum(r["bytes"] for r in rows) / 1048576:.1f} MB', flush=True)
    for i, r in enumerate(rows, 1):
        last = [0]
        def prog(d, n):
            if time.time() - last[0] > 2 or d == n: last[0] = time.time(); print(f'\r  [{i}/{len(rows)}] {r["file"]}：{d / 1048576:.1f} / {n / 1048576:.1f} MB', end='', flush=True)
        try: G.download(r, cd, md, progress=prog); print(' ✓', flush=True)
        except G.DownloadError as e:
            raise SystemExit(f'\n{e}\n可以用浏览器手动下载，放到对应文件夹：\n{G.manual_hint(rows[i - 1:], cd, md)}')
    print(f'完成。之后运行时加：--counts-dir "{cd}" --meta-dir "{md}"')


def main(argv=None):
    p = argparse.ArgumentParser(prog='agecheck', description='衰老信号体检：检查死亡方式等偏差，给出校正前后两版结果与推荐')
    sub = p.add_subparsers(dest='cmd', required=True)
    for name in ('tissues', 'audit'):
        s = sub.add_parser(name); s.add_argument('--counts-dir', required=True); s.add_argument('--meta-dir', required=True)
        if name == 'audit': s.add_argument('--tissue', required=True)
    r = sub.add_parser('run'); r.add_argument('--counts', required=True); r.add_argument('--samples', required=True)
    r.add_argument('--tissue-label', required=True); r.add_argument('--gtex-tissue', default=None)
    r.add_argument('--death-col', default='death_class', help='样本表中死亡方式的列名（没有就不校正死亡方式）')
    r.add_argument('--tech-cols', nargs='*', default=['ischemic_time', 'rin'], help='技术变量列（有几个用几个）')
    r.add_argument('--cat-covs', nargs='*', default=[], help='其他分类协变量列（如 batch）')
    r.add_argument('--num-covs', nargs='*', default=[], help='其他数值协变量列')
    r.add_argument('--h4', nargs='*', default=[], help='H4 只用这些死亡方式类别（如 0 或 呼吸机）')
    r.add_argument('--h5', nargs='*', default=[], help='H5 只用这些死亡方式类别')
    r.add_argument('--expr-type', default='counts', choices=['counts', 'log', 'tpm'])
    lv = sub.add_parser('living', help='活人数据：算年龄 z、与已有活人研究比一致性、可当基准检验 GTEx')
    lv.add_argument('--expr', required=True); lv.add_argument('--samples', required=True); lv.add_argument('--label', required=True)
    lv.add_argument('--out', required=True); lv.add_argument('--expr-type', default='counts', choices=['counts', 'log', 'tpm'])
    lv.add_argument('--gtex-tissue', default=None); lv.add_argument('--counts-dir', default=None); lv.add_argument('--meta-dir', default=None)
    lv.add_argument('--cat-covs', nargs='*', default=[]); lv.add_argument('--num-covs', nargs='*', default=[]); lv.add_argument('--nboot', type=int, default=200)
    for s in (sub.choices['audit'], r):
        s.add_argument('--out', required=True); s.add_argument('--nboot', type=int, default=200)
        s.add_argument('--published', default=None, help='已发表名单 TSV：第一列基因，第二列方向（+1/−1 或带符号效应）')
        s.add_argument('--benchmark', default=None, help='自备活人基准 TSV：gene、z 两列')
    sub.add_parser('benchmarks')
    b = sub.add_parser('batch'); b.add_argument('--papers', required=True); b.add_argument('--counts-dir', required=True)
    b.add_argument('--meta-dir', required=True); b.add_argument('--out', required=True); b.add_argument('--nboot', type=int, default=0)
    v = sub.add_parser('view', help='打开图形查看器（浏览器）；给出 GTEx 目录时可看原始表达散点')
    v.add_argument('--port', type=int, default=8765); v.add_argument('--counts-dir', default=None); v.add_argument('--meta-dir', default=None)
    v.add_argument('--no-browser', action='store_true')
    fg = sub.add_parser('fetch-gtex', help='从 GTEx 官方下载 v10 表型文件和所选组织的计数文件（核对 MD5，可断点续传）')
    fg.add_argument('--out', required=True, help='保存位置：计数文件放 OUT/counts，表型文件放 OUT/meta')
    fg.add_argument('--tissue', nargs='*', default=[], help='组织名（与 tissues 子命令列出的一致），可写多个')
    fg.add_argument('--all', action='store_true', help='下载全部 54 个组织（约 1.1 GB）'); fg.add_argument('--list', action='store_true', help='只列出可下载的组织和大小')
    args = p.parse_args(argv)
    if args.cmd == 'fetch-gtex': return _fetch_gtex(args)
    if args.cmd == 'view':
        from . import viewer_server
        return viewer_server.serve(args.port, args.counts_dir, args.meta_dir, open_browser=not args.no_browser)
    if args.cmd == 'batch': return _batch(args)
    if args.cmd == 'living': return _living(args)
    if args.cmd == 'benchmarks':
        M = benchmarks.manifest(); print(M[['id', 'gtex_tissue', 'label', 'n', 'n_genes', 'reliability']].to_string(index=False)); return
    if args.cmd == 'tissues':
        for t in sorted(data.gtex_tissues(args.counts_dir, args.meta_dir)): print(t)
        return
    if args.cmd == 'audit':
        Y, genes, m = data.load_gtex(args.tissue, args.counts_dir, args.meta_dir); _analyse(Y, genes, m, args.tissue, args.tissue, args)
    else:
        Y, genes, m, spec = data.load_user(args.counts, args.samples, args.death_col, args.tech_cols, args.cat_covs, args.num_covs,
                                           args.h4, args.h5, args.expr_type)
        _analyse(Y, genes, m, args.gtex_tissue, args.tissue_label, args, spec)


if __name__ == '__main__':
    sys.exit(main())
