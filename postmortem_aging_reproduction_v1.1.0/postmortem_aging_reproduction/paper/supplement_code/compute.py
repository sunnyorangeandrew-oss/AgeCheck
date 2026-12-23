"""Fit models H1, H2 and H3 to every gene and compute the tables in data/.
Usage: compute.py genes   gene-level results for the ten tissues, needs the GTEx v10 files
       compute.py lists   published gene lists and strong reversals, also needs the lists collected from the publications
Set OUT_DIR to write somewhere else."""
import os, sys, json, glob
for v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(v, '2')
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from concurrent.futures import ProcessPoolExecutor
HERE = Path(__file__).resolve().parent; PROJ = HERE.parents[1]; OUT = Path(os.environ.get('OUT_DIR', HERE / 'data')); OUT.mkdir(exist_ok=True, parents=True)
sys.path.insert(0, str(PROJ / 'analysis/code/v10')); sys.path.insert(0, str(PROJ / 'agecheck_tool'))
import v10_placebo as V
from agecheck import data, benchmarks
from agecheck.stats import ols_t
TEN = ['Whole Blood', 'Muscle - Skeletal', 'Breast - Mammary Tissue', 'Colon - Sigmoid', 'Colon - Transverse', 'Skin - Not Sun Exposed (Suprapubic)', 'Skin - Sun Exposed (Lower leg)', 'Lung', 'Small Intestine - Terminal Ileum', 'Adipose - Subcutaneous']
save = lambda d, n: d.to_csv(OUT / n, sep='\t', index=False)


def load(t, cohort='standard_all_sexes_all_age_bins'):
    Y, g, m = data.load_gtex(t, V.CNT, V.META); m = m.reset_index(drop=True); s = np.ones(len(m), bool)
    if cohort == 'female_all_age_bins': s = (m.female == 1).values
    elif cohort == 'male_all_age_bins': s = (m.female == 0).values
    return Y[s], np.array(g), m[s].reset_index(drop=True)
def models(Y, m): return {'H1': ols_t(Y, V.design(m)), 'H2': ols_t(Y, V.design(m, m.hardy.values)), 'H3': ols_t(Y, V.design(m, m.hardy.values, True))}


def gene_level(t):
    Y, g, m = load(t); R = models(Y, m); D = pd.DataFrame({'gene': g})
    for h, (b, se, tt, df) in R.items(): D[f'{h}_beta'], D[f'{h}_se'], D[f'{h}_t'], D[f'{h}_p'] = b, se, tt, 2 * stats.t.sf(np.abs(tt), df)
    D = D.drop_duplicates('gene'); M = benchmarks.manifest(); rho = []
    for r in M[M.gtex_tissue.astype(str).str.split(';').apply(lambda L: t in L)].itertuples():
        z = benchmarks.load(r._asdict()); D[f'z_{r.id}'] = D.gene.map(z); k = D[f'z_{r.id}'].notna()
        rho.append(dict(tissue=t, reference=r.id, reliability=r.reliability, genes=int(k.sum()), **{h: stats.spearmanr(D.loc[k, f'{h}_t'], D.loc[k, f'z_{r.id}'])[0] for h in R}))
    c = m.hardy.value_counts(); yo, ol = m.age10 < 4, m.age10 >= 6
    q = dict(tissue=t, donors=len(m), genes=len(D), female=int((m.female == 1).sum()), **{f'hardy{k}': int(c.get(k, 0)) for k in range(5)}, young=int(yo.sum()), young_vent=int((yo & (m.hardy == 0)).sum()), old=int(ol.sum()), old_vent=int((ol & (m.hardy == 0)).sum()), df_H1=R['H1'][3], df_H2=R['H2'][3], df_H3=R['H3'][3])
    save(D, f'genes_{TEN.index(t):02d}.tsv.gz'); return rho, q


def lists(job):
    t, cohort, G = job; Y, g, m = load(t, cohort); T = {h: V.tser(r[2], g) for h, r in models(Y, m).items()}; rows, rec = [], []
    for q in G:
        L = np.sign(q['list']); n0 = len(L); L = L[L.index.isin(T['H1'].index) & (L != 0)]; d = pd.DataFrame(dict(gene=L.index, published=L.values, **{f't_{h}': T[h][L.index].values for h in T})).dropna()
        a, b = np.sign(d.t_H1), np.sign(d.t_H2); rows.append(dict(list_id=q['gid'], pmid=q['key'], tissue=t, donors=cohort, n_donors=len(m), n_list=n0, matched=q['stored_matched'], reversed=q['stored_lost'], gained=q['stored_gained'], recalc_matched=len(d), recalc_reversed=int(((a == d.published) & (b != d.published)).sum()), recalc_gained=int(((a != d.published) & (b == d.published)).sum())))
        if q['tier'] == '第一层': k = (a == d.published); rec.append(d[k].assign(list_id=q['gid'], pmid=q['key'], tissue=t, donors=cohort))
    return rows, (pd.concat(rec) if rec else None)


def main(parts):
    with ProcessPoolExecutor(5) as ex:
        if 'genes' in parts: R = list(ex.map(gene_level, TEN)); save(pd.DataFrame([x for r, _ in R for x in r]), 'concordance.tsv'); save(pd.DataFrame([q for _, q in R]), 'tissues.tsv')
        if 'lists' not in parts: return print('done')
        C = {}
        for q in V.o4_groups(): C.setdefault((q['tissue'], q['cohort']), []).append(q)
        S = list(ex.map(lists, [(t, c, G) for (t, c), G in sorted(C.items(), key=lambda k: -len(k[1]))]))
    save(pd.DataFrame([x for r, _ in S for x in r]), 'lists_standard.tsv'); P = pd.concat([p for _, p in S if p is not None], ignore_index=True); st = P[(np.sign(P.t_H2) == -P.published) & (P.t_H2.abs() >= 3)].reset_index(drop=True); save(st, 'strong_records.tsv')
    M = benchmarks.manifest(); M = M[M.reliability.isin(['高', '中'])]; cmpr = []; ch = []
    for r in M.itertuples():
        z = benchmarks.load(r._asdict())
        for t in str(r.gtex_tissue).split(';'):
            x = st[(st.tissue == t) & st.gene.isin(z.index)].copy()
            if not len(x): continue
            x['reference'] = r.id; x['z'] = z[x.gene].values; x['agrees_H2'] = np.sign(x.z) == np.sign(x.t_H2); cmpr.append(x)
            pool = P[(P.tissue == t) & P.gene.isin(z.index)]; opp = np.sign(z[pool.gene].values) != pool.published.values; a = pool.t_H1.abs().values; e = np.unique(np.quantile(a, np.linspace(0, 1, 11))); e[0], e[-1] = -np.inf, np.inf; rate = pd.Series(opp.astype(float)).groupby(np.digitize(a, e[1:-1])).mean()
            u = x.groupby('gene').agg(t1=('t_H1', lambda v: v.abs().median()), ok=('agrees_H2', 'first')); f = lambda v: float(rate.reindex(np.digitize(np.abs(v), e[1:-1])).fillna(opp.mean()).sum())
            ch.append(dict(tissue=t, reference=r.id, records=len(x), records_agree=int(x.agrees_H2.sum()), records_chance=f(x.t_H1), unique=len(u), unique_agree=int(u.ok.sum()), unique_chance=f(u.t1)))
    save(pd.concat(cmpr, ignore_index=True), 'strong_comparisons.tsv'); save(pd.DataFrame(ch), 'strong_support.tsv'); print('done', len(st), len(P))
if __name__ == '__main__': main(sys.argv[1:] or ['genes', 'lists'])
