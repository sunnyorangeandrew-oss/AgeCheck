"""Names, labels and shared readers for the submission files."""
import json
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; PROJ = HERE.parents[1]; DATA = HERE / 'data'; PAIRED = HERE / 'data' / 'paired_bootstrap'
TIS = {'Whole Blood': 'Whole blood', 'Muscle - Skeletal': 'Skeletal muscle', 'Breast - Mammary Tissue': 'Breast', 'Colon - Sigmoid': 'Sigmoid colon', 'Colon - Transverse': 'Transverse colon', 'Skin - Not Sun Exposed (Suprapubic)': 'Sun-protected skin', 'Skin - Sun Exposed (Lower leg)': 'Sun-exposed skin', 'Lung': 'Lung', 'Small Intestine - Terminal Ileum': 'Terminal ileum', 'Adipose - Subcutaneous': 'Subcutaneous adipose tissue'}
REF = {'peters_blood': 'Peters et al.', 'blood_GSE53195': 'GSE53195', 'blood_GSE58137': 'GSE58137', 'mono_GSE56045': 'GSE56045', 'pbmc_GSE65907': 'GSE65907', 'muscle_meta28': '28 biopsy cohorts', 'breast_GSE164641': 'GSE164641', 'breast_GSE205725': 'GSE205725', 'colon_GSE193677': 'GSE193677', 'colon_GSE161023': 'GSE161023', 'skin_EMTAB8995': 'E-MTAB-8995', 'twinsuk_skin': 'TwinsUK', 'lung_GSE71181': 'GSE71181', 'ileum_GSE193677': 'GSE193677', 'twinsuk_adipose': 'TwinsUK', 'metsim_adipose': 'GSE70353', 'adipose_GSE95674': 'GSE95674'}
REL = {'高': 'High', '中': 'Moderate', '低': 'Low'}
ORD = [(t, r) for t, L in (('Whole Blood', ('peters_blood', 'blood_GSE53195', 'blood_GSE58137', 'mono_GSE56045', 'pbmc_GSE65907')), ('Muscle - Skeletal', ('muscle_meta28',)), ('Breast - Mammary Tissue', ('breast_GSE164641', 'breast_GSE205725')), ('Colon - Sigmoid', ('colon_GSE193677', 'colon_GSE161023')), ('Colon - Transverse', ('colon_GSE193677', 'colon_GSE161023')), ('Skin - Not Sun Exposed (Suprapubic)', ('skin_EMTAB8995', 'twinsuk_skin')), ('Skin - Sun Exposed (Lower leg)', ('skin_EMTAB8995', 'twinsuk_skin')), ('Lung', ('lung_GSE71181',)), ('Small Intestine - Terminal Ileum', ('ileum_GSE193677',)), ('Adipose - Subcutaneous', ('twinsuk_adipose', 'metsim_adipose', 'adipose_GSE95674'))) for r in L]
TEN = list(TIS); T = lambda p: pd.read_csv(p, sep='\t', encoding='utf-8-sig')
f = lambda v, d=3, plus=False: '–' if v is None or not np.isfinite(v) else (f'{v:+.{d}f}' if plus else f'{v:.{d}f}').replace('-', '−')


def comparisons():
    """The 21 comparisons: correlations (recomputed at full precision), recentred intervals (archived), percentile intervals (second set of 200 paired resamples), permutations and the other models"""
    C = T(DATA / 'concordance.tsv').set_index(['tissue', 'reference']); A = {}
    for p in (PROJ / 'agecheck_tool/viewer/data/tissue').glob('*.json'):
        t = json.load(open(p, encoding='utf-8'))
        for c in t.get('conc') or []: A[(t['name'], c['benchmark'], c['handling'])] = c
    O = T(PROJ / 'analysis/results_v10/o1_summary.tsv').set_index(['tissue', 'benchmark']); D = T(PAIRED / 'draws.tsv').set_index(['tissue', 'reference']); R = []
    for t, r in ORD:
        c, o, a, d = C.loc[(t, r)], O.loc[(t, r)], A[(t, r, 'H3')], D.loc[(t, r)]; q = lambda x: np.quantile(x, [0.025, 0.975])
        assert abs(c.H1 - A[(t, r, 'H1')]['M1']) < 6e-4 and abs(c.H3 - a['M1']) < 6e-4 and len(d) == 200, (t, r)
        R.append(dict(tissue=t, reference=r, reliability=REL[c.reliability], genes=int(c.genes), H1=c.H1, H2=c.H2, H3=c.H3, d_joint=c.H3 - c.H1, lo=a['lo95'], hi=a['hi95'], d_circ=c.H2 - c.H1, d_qual=c.H3 - c.H2, perm_med=o.P2B_med, perm_lo=o.P2B_lo, perm_hi=o.P2B_hi, plo=q(d.rho_H3 - d.rho_H1)[0], phi=q(d.rho_H3 - d.rho_H1)[1],
                      clo=q(d.rho_H2 - d.rho_H1)[0], chi=q(d.rho_H2 - d.rho_H1)[1], qlo=q(d.rho_H3 - d.rho_H2)[0], qhi=q(d.rho_H3 - d.rho_H2)[1], **{h: (A[(t, r, h)]['M1'] if A.get((t, r, h)) and A[(t, r, h)].get('M1') is not None else np.nan) for h in ('H4', 'H5', 'H6')}, **{f'{h}_lo': A.get((t, r, h), {}).get('lo95') for h in ('H4', 'H5', 'H6')}, **{f'{h}_hi': A.get((t, r, h), {}).get('hi95') for h in ('H4', 'H5', 'H6')}, n4=A.get((t, r, 'H4'), {}).get('n_donors'), n5=A.get((t, r, 'H5'), {}).get('n_donors')))
    return pd.DataFrame(R)


def studies():
    """The 34 studies with counts, in the order used in the article"""
    L = T(PROJ / 'literature_recheck/literature_tiers.tsv'); L = L[L['层'].isin(['第一层', '第二层'])].copy(); L['pmid'] = L['PMID或DOI'].astype(str).str.replace('.0', '', regex=False); B = pd.read_csv(DATA / 'studies_pubmed.tsv', sep='\t', dtype=str).set_index('pmid')
    S = pd.DataFrame(dict(pmid=L.pmid, group=L['层'].map({'第一层': 'Not reported', '第二层': 'Adjusted'}), lists=L['高覆盖组'].astype(int), matched=L['匹配基因'].astype(int), reversed=L['与作者一致变不一致'].fillna(0).astype(int), gained=L['不一致变一致'], strong=pd.to_numeric(L['明显反转t3'], errors='coerce').fillna(0).astype(int), agree=L['活人基准同新方向'], hardy=L['原模型Hardy']))
    for c in ('first_author', 'n_authors', 'journal', 'year', 'title', 'doi', 'volume', 'pages'): S[c] = S.pmid.map(B[c])
    S['rate'] = 100 * S.reversed / S.matched; S['gain_rate'] = 100 * S.gained / S.matched; S['name'] = S.first_author.str.replace(r' [A-Z]+$', '', regex=True) + S.n_authors.astype(int).map(lambda n: '' if n == 1 else ' et al.')
    return S.sort_values(['group', 'rate'], ascending=[False, False]).reset_index(drop=True)


# titles and legends of Supplementary Data 1–5
SD = [('Gene-level age associations in ten GTEx tissues and living references', 'One sheet per tissue. For each gene, the file gives the age coefficient, standard error, t statistic and P value in models H1, H2 and H3, followed by the signed Z score in each living reference paired with that tissue. Coefficients are standard deviations of expression per decade of age. P values are two-sided and unadjusted.'),
      ('Concordance estimates, bootstrap samples and permutations for the 21 comparisons', 'The file gives correlations under every model with confidence intervals, the correlations from each of the 200 paired bootstrap samples used for the percentile intervals, and the correlation gain from each of the 200 permutations.'),
      ('Literature screening and reanalysis of published gene lists', 'The file gives the classification of all 224 studies examined in full text, the study-level counts for the 34 included studies, and the counts for each of the 300 gene lists.'),
      ('Strong reversals and their agreement with living cohorts', 'The file lists the 199 strong reversals with their t statistics in H1, H2 and H3, the 231 comparisons with living references, the 130 unique comparisons and the 93 tissue–gene pairs.'),
      ('Source data for the main figures', 'The file gives the values plotted in Figs 2–5. Donor-level sheets contain age band, sex and Hardy category, which are open-access GTEx variables, and no donor identifiers. Figures 1 and 6 are schematic.')]
