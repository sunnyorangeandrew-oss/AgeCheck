#!/usr/bin/env python3
"""v10：安慰剂阴性对照（打乱死亡方式）。规则见 rules_v10.md。
用法：python -I v10_placebo.py [o1 o2 o3 o4]（默认全部；o3 与 o1 的全血共用置换，单独给 o3 时也会算全血）
环境变量：V10_K1、V10_K2、V10_K4 改置换次数（自检用小值）；V10_RES 改输出目录；V10_WORKERS 并行进程数。"""
import os, sys
for _v in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(_v, '2')
import ast, glob, json, time, hashlib
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor, as_completed

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(os.path.dirname(PROJ), 'agecheck_tool')); sys.path.append(os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'pydeps'))   # 修订 v10-1：读 Yang 2015 的 .xls 需要 xlrd（同 v6 / v7）
from agecheck import data, benchmarks
from agecheck.stats import ols_t
from agecheck.core import m1, zc, _cat

E = os.environ.get
CNT, META = os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_counts'), os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_meta')
DATA = os.environ.get('AGING_DATA', 'external_data')
RES = E('V10_RES', os.path.join(PROJ, 'results_v10')); os.makedirs(RES, exist_ok=True)
SEED = 20261117; K1 = int(E('V10_K1', '200')); K2 = int(E('V10_K2', '1000')); K4 = int(E('V10_K4', '100')); WORKERS = int(E('V10_WORKERS', '8'))
ROOT = os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'literature_recheck_package')
PK = os.path.join(ROOT, r'batch09_20261113_gene_lists\files')
TIERS = os.path.join(os.path.dirname(PROJ), 'literature_recheck', 'literature_tiers.tsv')   # 论文所用的最终分层（含 2026-11-15 改层）
OWN = {'31637571', '39988718'}                                   # 复核者流程外补充复核的两篇，不纳入 O4
KIND = {'A': 1, 'B': 2}


# ---------------- 模型与安慰剂 ----------------
def design(m, hardy=None, tech=False):
    """与 AgeCheck handling_t 相同的设计矩阵：截距、年龄、性别（有变异时）、Hardy 哑变量、标准化缺血时间与 RIN"""
    cols = [np.ones(len(m)), m.age10.values]
    if m.female.std() > 0: cols.append(m.female.values)
    if hardy is not None: cols.append(pd.get_dummies(_cat(pd.Series(np.asarray(hardy))), prefix='h', drop_first=True).astype(float).values)
    if tech: cols += [zc(m.isch), zc(m.rin)]
    return np.column_stack(cols)


def placebo(h, age10, kind, rng):
    """A：全体置换；B：每个 10 岁年龄段内置换（保留分级与年龄段的关联）"""
    h = np.asarray(h); out = h.copy()
    if kind == 'A': return h[rng.permutation(len(h))]
    for a in np.unique(age10):
        i = np.where(age10 == a)[0]; out[i] = h[i[rng.permutation(len(i))]]
    return out


def rng_for(kind, i, tag):
    return np.random.default_rng([SEED, KIND[kind], i, int(hashlib.md5(tag.encode()).hexdigest()[:8], 16)])


def tser(t, genes):
    s = pd.Series(t, index=genes); return s[~s.index.duplicated()]


# ---------------- 冻结代码里的名单读取函数（只取函数定义，不运行其主体） ----------------
def frozen_funcs(path, names, g):
    tree = ast.parse(open(path, encoding='utf-8').read()); ns = dict(g)
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in names:
            exec(compile(ast.Module([node], []), path, 'exec'), ns)
    return ns


def two_studies():
    g = dict(pd=pd, np=np, os=os, PUB=os.path.join(DATA, 'published_lists'), BEN=os.path.join(DATA, 'benchmarks'), DATA=DATA)
    v6 = frozen_funcs(os.path.join(PROJ, 'code', 'v6', 'v6_published.py'), {'yang_s1', 'peters'}, g)
    v7 = frozen_funcs(os.path.join(PROJ, 'code', 'v7', 'v7_published_studies.py'), {'yamamoto'}, g)
    y = v6['yang_s1']()['Blood']; y = np.sign(y[y.fdr < 0.05].coef)
    ya = np.sign(v7['yamamoto']()['Whole_Blood'])
    return {'Yang2015_blood': y, 'Yamamoto2022_blood': ya}, v6['peters']()


def flips(pub, s1, s3, bz):
    """v6 / v7 规则：H1 与作者同向、H3 反向；活人支持 = 基准方向与 H3 相同"""
    G = pub.index.intersection(s1.index); sp = pub[G]; a, b = np.sign(s1[G]), np.sign(s3[G])
    R = G[((a == sp) & (b != sp)).values]; Rb = R.intersection(bz.index)
    k = int((np.sign(bz[Rb]) == np.sign(s3[Rb])).sum())
    return dict(n_compared=len(G), n_flipped=len(R), frac_flipped=len(R) / len(G) if len(G) else np.nan, n_flipped_bench=len(Rb),
                frac_support=k / len(Rb) if len(Rb) else np.nan)


# ---------------- O1（及 O3）：每个组织一个任务 ----------------
def o1_tissue(tissue, K, with_o3):
    t0 = time.time()
    Y, genes, m = data.load_gtex(tissue, CNT, META); m = m.reset_index(drop=True); genes = np.array(genes)
    M = benchmarks.manifest(); bm = M[M.gtex_tissue.astype(str).str.split(';').apply(lambda L: tissue in L)]
    benches = [(r.id, benchmarks.load(r._asdict()), r.reliability) for r in bm.itertuples()]
    t = {'H1': ols_t(Y, design(m))[2], 'H2': ols_t(Y, design(m, m.hardy.values))[2], 'H3': ols_t(Y, design(m, m.hardy.values, True))[2]}
    real = [dict(tissue=tissue, benchmark=lab, reliability=rel, n_donors=len(m), **{f'M1_{k}': m1(v, genes, bz)[0] for k, v in t.items()}) for lab, bz, rel in benches]
    o3 = None
    if with_o3:
        lists, peters = two_studies(); s1, s3 = tser(t['H1'], genes), tser(t['H3'], genes)
        o3 = [dict(study=k, kind='real', i=-1, **flips(v, s1, s3, peters)) for k, v in lists.items()]
    rows = []; rho = []
    from scipy import stats
    for kind in 'AB':
        for i in range(K):
            hp = placebo(m.hardy.values, m.age10.values, kind, rng_for(kind, i, tissue))
            p2 = ols_t(Y, design(m, hp))[2]; p3 = ols_t(Y, design(m, hp, True))[2]
            for lab, bz, rel in benches: rows.append(dict(tissue=tissue, benchmark=lab, kind=kind, i=i, M1_P2=m1(p2, genes, bz)[0], M1_P3=m1(p3, genes, bz)[0]))
            rho.append(dict(tissue=tissue, kind=kind, i=i, rho_hardy_age=stats.spearmanr(hp, m.age10.values)[0]))
            if with_o3: o3 += [dict(study=k, kind=kind, i=i, **flips(v, s1, tser(p3, genes), peters)) for k, v in lists.items()]
    print(f'[O1] {tissue}: {len(m)} donors, {len(benches)} benchmarks, {time.time() - t0:.0f}s', flush=True)
    return real, rows, rho, o3, dict(tissue=tissue, rho_real=stats.spearmanr(m.hardy.values, m.age10.values)[0])


# ---------------- O4：每个（组织，供者集合）一个任务 ----------------
def o4_combo(tissue, cohort, groups, K):
    t0 = time.time()
    Y, genes, m = data.load_gtex(tissue, CNT, META); m = m.reset_index(drop=True)
    sel = np.ones(len(m), bool)
    if cohort == 'female_all_age_bins': sel = (m.female == 1).values
    elif cohort == 'male_all_age_bins': sel = (m.female == 0).values
    elif cohort != 'standard_all_sexes_all_age_bins': raise ValueError(cohort)
    Y, m = Y[sel], m[sel].reset_index(drop=True)
    gi = pd.Series(np.arange(len(genes)), index=genes); gi = gi[~gi.index.duplicated()]
    t1 = ols_t(Y, design(m))[2]; t2 = ols_t(Y, design(m, m.hardy.values))[2]
    G = []
    for g in groups:
        L = g['list']; L = L[L.index.isin(gi.index)]; idx = gi[L.index].values; d = np.sign(L.values)
        ok = np.isfinite(t1[idx]) & np.isfinite(t2[idx]); G.append((g, idx[ok], d[ok]))
    def count(tA, tB):
        out = []
        for g, idx, d in G:
            a, b = np.sign(tA[idx]), np.sign(tB[idx])
            out.append((int(((a == d) & (b != d)).sum()), int(((a != d) & (b == d)).sum())))
        return out
    real = count(t1, t2)
    res = [dict(gid=g['gid'], key=g['key'], tier=g['tier'], tissue=tissue, cohort=cohort, n_donors=len(m), n_matched=len(idx),
                lost=real[j][0], gained=real[j][1], stored_matched=g['stored_matched'], stored_lost=g['stored_lost'], stored_gained=g['stored_gained'])
           for j, (g, idx, d) in enumerate(G)]
    perm = []
    for kind in 'AB':
        for i in range(K):
            hp = placebo(m.hardy.values, m.age10.values, kind, rng_for(kind, i, tissue + '|' + cohort))
            c = count(t1, ols_t(Y, design(m, hp))[2])
            perm += [dict(gid=g['gid'], key=g['key'], tier=g['tier'], kind=kind, i=i, lost=c[j][0], gained=c[j][1]) for j, (g, _, _) in enumerate(G)]
    print(f'[O4] {tissue} | {cohort}: {len(m)} donors, {len(G)} groups, {time.time() - t0:.0f}s', flush=True)
    return res, perm


def o4_groups():
    """第一层 / 第二层论文在复核者流程中的组（与 literature_recheck/layer.py 的选组规则相同）"""
    P = lambda s: s.astype(str).str.replace(r'\.0$', '', regex=True).str.split('.').str[0]
    T = pd.read_csv(TIERS, sep='\t', dtype=str); tier = dict(zip(T['PMID或DOI'], T['层']))
    keys = {k for k, v in tier.items() if v in ('第一层', '第二层')} - OWN
    H = pd.read_csv(glob.glob(ROOT + r'\batch10_*\files\*\03_作者来源已核且高覆盖_初筛组_最终.tsv')[0], sep='\t', low_memory=False); H['key'] = P(H.pmid)
    FZ = {g['group_id']: g for g in json.load(open(os.path.join(PK, r'round283_作者名单_Hardy_覆盖_20261113\02_旧545组H2任务冻结.json'), encoding='utf-8'))['groups']}
    B = pd.read_csv(os.path.join(PK, r'round283_作者名单_Hardy_覆盖_20261113\18_BC1814组_H1H2覆盖与方向.tsv'), sep='\t', low_memory=False); B['key'] = P(B.record_key)
    AUTH = ['作者原始有向统计或原规则调用；核对具体范围', '作者原统计量，独立筛选或解释规则', '作者报告候选或面板；非自动视为完整名单']
    BA = B[B.source_category.isin(AUTH)]
    BAq = BA[(BA.matching_fraction >= .7) & (BA.n_matched >= 50) & (BA.n_current_donors.astype(float) >= 30) & (BA.H2_status == '已核验')]
    def read(path):
        L = pd.read_csv(path, sep='\t'); L = L[['gene', 'direction']].dropna(); L['gene'] = L.gene.astype(str).str.strip()
        L = L[pd.to_numeric(L.direction, errors='coerce').fillna(0) != 0]
        return pd.to_numeric(L.drop_duplicates('gene').set_index('gene').direction)
    out = []
    for r in H[H.key.isin(keys)].itertuples():
        f = FZ[r.group_id]
        out.append(dict(gid=r.group_id, key=r.key, tier=tier[r.key], tissue=r.tissue, cohort=r.cohort, list=read(os.path.join(PK, f['input_list'])),
                        stored_matched=int(r.n_matched), stored_lost=int(r.n_H1_author_agreement_lost), stored_gained=int(r.n_H1_author_disagreement_gained)))
    hk = set(H[H.key.isin(keys)].key)
    for r in BAq[BAq.key.isin(keys) & ~BAq.key.isin(hk)].itertuples():
        out.append(dict(gid=r.job, key=r.key, tier=tier[r.key], tissue=r.tissue, cohort='standard_all_sexes_all_age_bins', list=read(os.path.join(PK, r.input_list)),
                        stored_matched=int(r.n_matched), stored_lost=int(r.n_H1_input_agreement_lost), stored_gained=int(r.n_H1_input_disagreement_gained)))
    return out


# ---------------- 汇总 ----------------
def q(v): v = np.asarray(v, float); return np.nanmedian(v), *np.nanpercentile(v, [2.5, 97.5])


def summarize_o1(real, perm):
    R = pd.DataFrame(real); P = pd.DataFrame(perm); rows = []
    for r in R.itertuples():
        x = P[(P.tissue == r.tissue) & (P.benchmark == r.benchmark)]
        row = dict(tissue=r.tissue, benchmark=r.benchmark, reliability=r.reliability, M1_H1=r.M1_H1, dM1_H2=r.M1_H2 - r.M1_H1, dM1_H3=r.M1_H3 - r.M1_H1)
        for kind in 'AB':
            for mod in ('2', '3'):
                d = x[x.kind == kind][f'M1_P{mod}'].values - r.M1_H1; real_d = row[f'dM1_H{mod}']
                med, lo, hi = q(d); n = np.isfinite(d).sum()
                row.update({f'P{mod}{kind}_med': med, f'P{mod}{kind}_lo': lo, f'P{mod}{kind}_hi': hi,
                            f'P{mod}{kind}_p': (1 + int((d >= real_d).sum())) / (n + 1) if n else np.nan})
        rows.append(row)
    return pd.DataFrame(rows)


def o2():
    D = pd.read_csv(os.path.join(os.path.dirname(PROJ), 'paper', 'figure_data', 'gtex_v10_muscle_donor_oxphos.tsv'), sep='\t')
    m = pd.DataFrame(dict(age10=D.age.values / 10, female=D.female.values, hardy=D.hardy.values)); y = D.oxphos.values
    slope = lambda X: np.linalg.lstsq(X, y, rcond=None)[0][1]
    real = dict(H1=slope(design(m)), H2=slope(design(m, m.hardy.values)))
    rows = [dict(kind=k, i=i, P2=slope(design(m, placebo(m.hardy.values, m.age10.values, k, rng_for(k, i, 'oxphos'))))) for k in 'AB' for i in range(K2)]
    P = pd.DataFrame(rows); P.to_csv(os.path.join(RES, 'o2_oxphos_placebo.tsv'), sep='\t', index=False)
    out = dict(n_donors=len(m), slope_H1=real['H1'], slope_H2=real['H2'])
    for k in 'AB':
        v = P[P.kind == k].P2.values; med, lo, hi = q(v)
        out.update({f'P2{k}_med': med, f'P2{k}_lo': lo, f'P2{k}_hi': hi, f'P2{k}_p_low': (1 + int((v <= real['H2']).sum())) / (len(v) + 1)})
    return out


def main(parts):
    TXT = [f'v10 安慰剂阴性对照 {time.strftime("%Y-%m-%d %H:%M")}；K1={K1} K2={K2} K4={K4}']
    if 'o2' in parts:
        r = o2(); pd.DataFrame([r]).to_csv(os.path.join(RES, 'o2_oxphos_summary.tsv'), sep='\t', index=False)
        TXT.append(f"[O2] 肌肉 OXPHOS 斜率：H1 {r['slope_H1']:+.4f}，H2 {r['slope_H2']:+.4f}；安慰剂 A 中位 {r['P2A_med']:+.4f}（{r['P2A_lo']:+.4f} 至 {r['P2A_hi']:+.4f}），"
                   f"B 中位 {r['P2B_med']:+.4f}（{r['P2B_lo']:+.4f} 至 {r['P2B_hi']:+.4f}）；B 型单侧 P = {r['P2B_p_low']:.4f}")
    jobs = []
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        if 'o1' in parts or 'o3' in parts:
            M = benchmarks.manifest(); tissues = sorted({t for s in M.gtex_tissue.astype(str) for t in s.split(';')})
            if 'o1' not in parts: tissues = ['Whole Blood']
            for t in tissues: jobs.append(('o1', ex.submit(o1_tissue, t, K1, t == 'Whole Blood' and ('o3' in parts or 'o1' in parts))))
        if 'o4' in parts:
            groups = o4_groups(); combos = {}
            for g in groups: combos.setdefault((g['tissue'], g['cohort']), []).append(g)
            TXT.append(f'[O4] 组 {len(groups)}（论文 {len({g["key"] for g in groups})}），组织×供者集合 {len(combos)}')
            for (t, c), gs in sorted(combos.items(), key=lambda kv: -len(kv[1])): jobs.append(('o4', ex.submit(o4_combo, t, c, gs, K4)))
        O1R, O1P, RHO, O3, RR, O4R, O4P = [], [], [], [], [], [], []
        for kind, f in jobs:
            r = f.result()
            if kind == 'o1':
                O1R += r[0]; O1P += r[1]; RHO += r[2]; RR.append(r[4])
                if r[3]: O3 += r[3]
            else: O4R += r[0]; O4P += r[1]
    if O1R:
        pd.DataFrame(O1R).to_csv(os.path.join(RES, 'o1_real.tsv'), sep='\t', index=False); pd.DataFrame(O1P).to_csv(os.path.join(RES, 'o1_placebo.tsv'), sep='\t', index=False)
        RH = pd.DataFrame(RHO); RH.to_csv(os.path.join(RES, 'o1_placebo_rho.tsv'), sep='\t', index=False)
        S = summarize_o1(O1R, O1P); S.to_csv(os.path.join(RES, 'o1_summary.tsv'), sep='\t', index=False)
        b = S[(S.tissue == 'Whole Blood') & S.benchmark.astype(str).str.contains('peters', case=False)]
        TXT.append('[O1] 核对 全血×Peters：M1(H1) %s，ΔM1(H3) %s' % (b.M1_H1.round(3).tolist(), b.dM1_H3.round(3).tolist()))
        rr = pd.DataFrame(RR).set_index('tissue').rho_real; g = RH.groupby(['tissue', 'kind']).rho_hardy_age.mean().unstack()
        TXT.append('[O1] Hardy–年龄 Spearman：真实 / A 均值 / B 均值\n' + pd.concat([rr, g], axis=1).round(3).to_string())
        for r in S.itertuples():
            TXT.append(f'  {r.tissue} | {r.benchmark}（{r.reliability}）：ΔM1 H3 {r.dM1_H3:+.3f}；安慰剂 A 中位 {r.P3A_med:+.3f}（{r.P3A_lo:+.3f}, {r.P3A_hi:+.3f}）P={r.P3A_p:.3f}；'
                       f'B 中位 {r.P3B_med:+.3f}（{r.P3B_lo:+.3f}, {r.P3B_hi:+.3f}）P={r.P3B_p:.3f}')
    if O3:
        D = pd.DataFrame(O3); D.to_csv(os.path.join(RES, 'o3_two_studies_placebo.tsv'), sep='\t', index=False)
        for st, x in D.groupby('study'):
            r = x[x.kind == 'real'].iloc[0]; line = f'[O3] {st}：可比 {r.n_compared}，真实翻转 {r.n_flipped}（{r.frac_flipped:.1%}），有活人数据 {r.n_flipped_bench}，支持新方向 {r.frac_support:.1%}'
            for k in 'AB':
                y = x[x.kind == k]; a = q(y.frac_flipped); b = q(y.frac_support)
                line += f'；安慰剂 {k} 翻转中位 {a[0]:.1%}（{a[1]:.1%}–{a[2]:.1%}），支持中位 {b[0]:.1%}（{b[1]:.1%}–{b[2]:.1%}）'
            TXT.append(line)
    if O4R:
        R = pd.DataFrame(O4R); R.to_csv(os.path.join(RES, 'o4_groups_real.tsv'), sep='\t', index=False)
        P = pd.DataFrame(O4P); P.to_csv(os.path.join(RES, 'o4_groups_placebo.tsv.gz'), sep='\t', index=False, compression='gzip')
        bad = R[(R.n_matched != R.stored_matched) | (R.lost != R.stored_lost) | (R.gained != R.stored_gained)]
        TXT.append(f'[O4] 核对：{len(R)} 组中与复核者存档不一致的 {len(bad)} 组')
        if len(bad): bad.to_csv(os.path.join(RES, 'o4_check_mismatch.tsv'), sep='\t', index=False)
        tot = P.groupby(['tier', 'kind', 'i'])[['lost', 'gained']].sum().reset_index(); tot.to_csv(os.path.join(RES, 'o4_placebo_totals.tsv'), sep='\t', index=False)
        rows = []
        for tier, x in R.groupby('tier'):
            row = dict(tier=tier, n_papers=x.key.nunique(), n_groups=len(x), lost=int(x.lost.sum()), gained=int(x.gained.sum()),
                       stored_lost=int(x.stored_lost.sum()), stored_gained=int(x.stored_gained.sum()))
            for k in 'AB':
                y = tot[(tot.tier == tier) & (tot.kind == k)]; ratio = y.lost / y.gained.replace(0, np.nan)
                for c, v in (('lost', y.lost), ('gained', y.gained), ('ratio', ratio)):
                    med, lo, hi = q(v); row.update({f'{k}_{c}_mean': float(np.nanmean(v)), f'{k}_{c}_med': med, f'{k}_{c}_lo': lo, f'{k}_{c}_hi': hi})
            rows.append(row)
        S = pd.DataFrame(rows); S.to_csv(os.path.join(RES, 'o4_summary.tsv'), sep='\t', index=False)
        for r in S.itertuples():
            TXT.append(f'[O4] {r.tier}：{r.n_papers} 篇 {r.n_groups} 组；真实 背离 {r.lost} / 靠拢 {r.gained}（存档 {r.stored_lost} / {r.stored_gained}）；'
                       f'安慰剂 A 背离 {r.A_lost_mean:.0f}（{r.A_lost_lo:.0f}–{r.A_lost_hi:.0f}）靠拢 {r.A_gained_mean:.0f}（{r.A_gained_lo:.0f}–{r.A_gained_hi:.0f}）比值中位 {r.A_ratio_med:.2f}（{r.A_ratio_lo:.2f}–{r.A_ratio_hi:.2f}）；'
                       f'B 背离 {r.B_lost_mean:.0f}（{r.B_lost_lo:.0f}–{r.B_lost_hi:.0f}）靠拢 {r.B_gained_mean:.0f}（{r.B_gained_lo:.0f}–{r.B_gained_hi:.0f}）比值中位 {r.B_ratio_med:.2f}（{r.B_ratio_lo:.2f}–{r.B_ratio_hi:.2f}）')
    open(os.path.join(RES, 'v10_summary.txt'), 'a', encoding='utf-8').write('\n'.join(TXT) + '\n\n')
    with open(os.path.join(RES, '_sha256.txt'), 'w', encoding='utf-8') as h:
        for f in sorted(glob.glob(os.path.join(RES, '*'))):
            if os.path.basename(f) != '_sha256.txt': h.write(f'{hashlib.sha256(open(f, "rb").read()).hexdigest()}  {os.path.basename(f)}\n')
    print('\n'.join(TXT))


if __name__ == '__main__':
    main(set(sys.argv[1:]) or {'o1', 'o2', 'o3', 'o4'})
