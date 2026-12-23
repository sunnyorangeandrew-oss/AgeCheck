"""预计算图形查看器的结果库：GTEx 全部组织逐个体检、H1–H6、有活人基准的组织做活人裁判（重抽 200 次），存成 viewer/data/ 下的 JSON。
可断点续跑（已算好的组织跳过）。用法：python -I build_viewer_db.py --counts-dir D --meta-dir M [--nboot 200] [--only 组织名 ...]"""
import os, sys, json, re, argparse, time, glob
import numpy as np, pandas as pd
TOOL = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, TOOL)
from agecheck import data, core, benchmarks, recommend
OUT = os.path.join(TOOL, 'viewer', 'data'); os.makedirs(os.path.join(OUT, 'tissue'), exist_ok=True)
slug = lambda t: re.sub(r'[^A-Za-z0-9]+', '_', t).strip('_').lower()
def clean(o):
    """NaN / 无穷 → None，保证写出的是标准 JSON"""
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (float, np.floating)): return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer): return int(o)
    return o
r2 = lambda a, d=2:[None if (x is None or not np.isfinite(x)) else round(float(x), d) for x in a]


def tissue_json(tissue, Y, genes, m, nboot):
    aud = core.audit(m); full = core.handling_t(Y, m); T = core.gene_table(full, genes, len(m)); cmp_res = core.compare(T)
    bm = benchmarks.for_tissue(tissue); conc = None
    benches = [(r.id, benchmarks.load(r._asdict())) for r in bm.itertuples()]
    if benches and nboot: conc = core.concordance(Y, genes, m, benches, nboot=nboot, full=full)
    rec = recommend.recommend(conc, bm, aud, cmp_res)
    age = m.age10.values * 10; dec = (np.floor(age / 10) * 10).astype(int); h = m.hardy.astype(int).values
    by_age = [dict(decade=int(d), **{str(k): int(((dec == d) & (h == k)).sum()) for k in range(5)}) for d in sorted(set(dec))]
    G = T.index.tolist(); bz = {i: r2(z.reindex(G).values) for i, z in benches}
    return dict(name=tissue, slug=slug(tissue), n=int(len(m)), rho=float(aud['rho']), vent_young=float(aud['vent_young']), vent_old=float(aud['vent_old']),
                age_median=aud['age_median'], warnings=aud['warnings'], by_age=by_age,
                death_table=[dict(cat=str(k), n=int(v['人数']), age_median=float(v['年龄中位数'])) for k, v in aud['table'].iterrows()],
                similarity=float(cmp_res['similarity']), sig_H1=cmp_res['sig_H1'], sig_H3=cmp_res['sig_H3'], flipped=cmp_res['flipped'],
                choice=rec['choice'], why=rec['why'], rec_warnings=rec['warnings'], reasons=rec['reasons'],
                benchmarks=[dict(id=r.id, label=r.label, reliability=r.reliability, n=int(r.n), population=r.population, note=str(r.note)) for r in bm.itertuples()],
                conc=([{k: (None if (isinstance(v, float) and not np.isfinite(v)) else v) for k, v in row.items()} for row in conc.to_dict('records')] if conc is not None else []),
                genes=G, t={k: r2(T[k].values) for k in ('H1', 'H2', 'H3', 'H4', 'H5', 'H6')},
                q={k: r2(T[f'q_{k}'].values, 4) for k in ('H1', 'H3')}, flip=[int(x) for x in T.flipped_by_H3.values], bench_z=bz)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--counts-dir', required=True); ap.add_argument('--meta-dir', required=True)
    ap.add_argument('--nboot', type=int, default=200); ap.add_argument('--only', nargs='*', default=None); a = ap.parse_args()
    tissues = sorted(data.gtex_tissues(a.counts_dir, a.meta_dir)); tissues = [t for t in tissues if not a.only or t in a.only]
    for i, t in enumerate(tissues):
        f = os.path.join(OUT, 'tissue', slug(t) + '.json')
        if os.path.exists(f): print('skip', t, flush=True); continue
        t0 = time.time(); Y, genes, m = data.load_gtex(t, a.counts_dir, a.meta_dir)
        J = tissue_json(t, Y, genes, m, a.nboot)
        json.dump(clean(J), open(f + '.part', 'w', encoding='utf-8'), ensure_ascii=False, separators=(',', ':'), allow_nan=False); os.replace(f + '.part', f)
        print(f'[{i + 1}/{len(tissues)}] {t}: n={J["n"]} {J["choice"]} {time.time() - t0:.0f}s', flush=True)
    build_index()


def build_index():
    """汇总：组织概要、基因 × 组织矩阵、基准清单与一致性、文献复查"""
    files = sorted(glob.glob(os.path.join(OUT, 'tissue', '*.json'))); summ = []; allg = {}; mats = {}
    for f in files:
        J = json.load(open(f, encoding='utf-8'))
        summ.append({k: J[k] for k in ('name', 'slug', 'n', 'rho', 'vent_young', 'vent_old', 'age_median', 'similarity', 'sig_H1', 'sig_H3', 'flipped', 'choice')}
                    | dict(n_bench=len(J['benchmarks']), h3=[dict(id=c['benchmark'], label=c['label'], dM1=c['dM1'], M1=c['M1'], lo=c['lo95'], hi=c['hi95'])
                                                              for c in J['conc'] if c['handling'] == 'H3']))
        mats[J['slug']] = (J['genes'], J['t']['H1'], J['t']['H3'], J['flip'])
        for g in J['genes']: allg[g] = allg.get(g, 0) + 1
    genes = sorted(g for g, c in allg.items() if c >= 3); gi = {g: i for i, g in enumerate(genes)}; slugs = [s['slug'] for s in summ]
    H1 = [[None] * len(slugs) for _ in genes]; H3 = [[None] * len(slugs) for _ in genes]; FL = [[0] * len(slugs) for _ in genes]
    for j, s in enumerate(slugs):
        G, a1, a3, fl = mats[s]
        for g, x1, x3, f_ in zip(G, a1, a3, fl):
            if g in gi: H1[gi[g]][j] = x1; H3[gi[g]][j] = x3; FL[gi[g]][j] = f_
    M = benchmarks.manifest(); bl = M.to_dict('records')
    zs = {r['id']: benchmarks.load(r) for r in bl}; cons = []
    BZ = {i: r2(z.groupby(level=0).mean().reindex(genes).values) for i, z in zs.items()}
    json.dump(dict(tissues=slugs, genes=genes, H1=H1, H3=H3, flip=FL, bench_z=BZ), open(os.path.join(OUT, 'genes.json'), 'w', encoding='utf-8'), separators=(',', ':'))
    for i, a in enumerate(bl):
        for b in bl[i + 1:]:
            if set(a['gtex_tissue'].split(';')) & set(b['gtex_tissue'].split(';')):
                g = zs[a['id']].index.intersection(zs[b['id']].index)
                from scipy import stats
                cons.append(dict(a=a['id'], b=b['id'], n=len(g), rho=round(float(stats.spearmanr(zs[a['id']][g], zs[b['id']][g])[0]), 3)))
    papers = []
    for f in glob.glob(os.path.join(TOOL, 'examples', '*', 'out', 'batch_summary.tsv')) + glob.glob(os.path.join(TOOL, 'viewer', 'papers', '*', 'batch_summary.tsv')):
        P = pd.read_csv(f, sep='\t'); d = os.path.dirname(f)
        for r in P.to_dict('records'):
            ff = os.path.join(d, f'flipped__{r["paper_id"]}__{str(r["gtex_tissue"]).replace(" ", "_")}.tsv')
            r['flipped_genes'] = pd.read_csv(ff, sep='\t').gene.tolist()[:5000] if os.path.exists(ff) else []
            papers.append({k: (None if (isinstance(v, float) and not np.isfinite(v)) else v) for k, v in r.items()})
    json.dump(clean(dict(built=time.strftime('%Y-%m-%d %H:%M'), tissues=summ, benchmarks=bl, consistency=cons, papers=papers)),
              open(os.path.join(OUT, 'index.json'), 'w', encoding='utf-8'), ensure_ascii=False, separators=(',', ':'), default=str)
    print(f'index: {len(summ)} tissues, {len(genes)} genes, {len(papers)} paper rows')


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--index-only': build_index()
    else: main()
