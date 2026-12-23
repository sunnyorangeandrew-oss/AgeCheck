"""生成 AgeCheck 体验数据（全部为模拟数据，不是任何真实研究或真实 GTEx 的数据）。
文件格式与研究者常拿到的数据一致：计数矩阵、GEO 式已标准化表达表、论文补充表式名单、GTEx v10 官方下载格式的目录。
模拟时按本课题发现的机制设置：年轻捐献者多为呼吸机死亡（Hardy 0），呼吸机组的血液表达偏向“老化方向”，
因此不考虑死亡方式时血液衰老信号会被拉反，肌肉中则被削弱。基因的真实年龄方向取自内置活人基准，所以选对应 GTEx 组织时能看到活人裁判。
用法：python -I tools/make_demo_data.py --out 输出目录"""
import os, sys, gzip, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from agecheck import benchmarks

HARDY_TXT = {0: '0 呼吸机', 1: '1 意外快速死亡', 2: '2 自然快速死亡', 3: '3 中速死亡', 4: '4 缓慢死亡'}


def _bench(bid):
    M = benchmarks.manifest(); return benchmarks.load(M[M.id == bid].iloc[0].to_dict())


def _donors(rng, n):
    """GTEx 式捐献者：年龄 20–79；年轻人多为呼吸机死亡，老人多为自然快速或缓慢死亡"""
    age = rng.integers(20, 80, n)
    p0 = 1 / (1 + np.exp((age - 52) / 8)) * 0.8 + 0.08
    u = rng.uniform(size=n); old = (age - 20) / 60
    hardy = np.where(u < p0, 0, np.where(u < p0 + 0.06 * (1 - old), 1, np.where(u < p0 + (1 - p0) * 0.62, 2, np.where(u < p0 + (1 - p0) * 0.75, 3, 4))))
    sex = rng.choice(['F', 'M'], n, p=[0.34, 0.66])
    return age, hardy, sex


def _expr(rng, genes, z, age, hardy, death_strength, age_strength=0.09, sd=0.35):
    """逐基因自然对数尺度的表达：基线 + 年龄效应（方向取活人基准 z）+ 呼吸机效应（与老化方向一致，强度可调）+ 噪声"""
    G = len(genes); zz = np.clip((z - z.mean()) / z.std(), -3, 3)
    beta = age_strength * (0.5 * zz + rng.normal(0, 0.9, G)) * sd     # 每 10 岁；只与活人方向部分相关，接近真实数据
    gam = (death_strength * 0.5 * zz + rng.normal(0, 0.7, G)) * sd     # 呼吸机组的偏移
    base = rng.normal(np.log(40), 1.4, G)
    L = base + np.outer((age - 50) / 10, beta) + np.outer(hardy == 0, gam) + rng.normal(0, sd, (len(age), G))
    return L


def _counts(rng, L):
    lib = np.exp(rng.normal(0, 0.25, L.shape[0]))[:, None]
    return rng.poisson(np.exp(L) * lib).astype(np.int64)


def _pick(rng, z, k):
    g = z.index[z.index.str.match(r'^[A-Z][A-Z0-9-]+$')]
    return pd.Index(rng.choice(g, min(k, len(g)), replace=False)).sort_values()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--out', required=True); a = ap.parse_args()
    out = os.path.abspath(a.out); rng = np.random.default_rng(20261113)
    zb = _bench('peters_blood').combine_first(_bench('blood_GSE58137')); zm = _bench('muscle_meta28')
    gb = _pick(rng, zb, 4000); gm = _pick(rng, zm, 4000)

    # ---------- 01 自带死后组织数据（全血）：计数矩阵 + 样本表 ----------
    d1 = os.path.join(out, '01_死后组织_全血'); os.makedirs(d1, exist_ok=True)
    n = 320; age, hardy, sex = _donors(rng, n)
    L = _expr(rng, gb, zb[gb].values, age, hardy, death_strength=1.6)
    C = _counts(rng, L); samp = [f'D{i + 1:03d}_blood' for i in range(n)]
    pd.DataFrame(C.T, index=gb, columns=samp).rename_axis('gene').to_csv(os.path.join(d1, 'counts_全血计数.tsv'), sep='\t')
    rin = np.clip(rng.normal(7.2, 0.8, n) - 0.4 * (hardy == 4), 4, 10).round(1)
    isch = np.clip(rng.normal(300, 120, n) + 200 * (hardy == 0), 30, 1400).round(0).astype(int)
    S1 = pd.DataFrame(dict(sample=samp, age=age, sex=sex, hardy=hardy, rin=rin, ischemic_time=isch))
    S1.to_csv(os.path.join(d1, 'samples_样本信息.tsv'), sep='\t', index=False)

    # ---------- 03 已发表名单（模拟一篇“没考虑死亡方式”的论文的补充表） ----------
    d3 = os.path.join(out, '03_已发表名单'); os.makedirs(d3, exist_ok=True)
    Y = np.log2(C / C.sum(1, keepdims=True) * 1e6 + 1); keep = (Y > 1).mean(0) > 0.5
    X = np.column_stack([np.ones(n), age / 10, (sex == 'F').astype(float)])
    B, *_ = np.linalg.lstsq(X, Y[:, keep], rcond=None); R = Y[:, keep] - X @ B
    se = np.sqrt((R ** 2).sum(0) / (n - 3) * np.linalg.inv(X.T @ X)[1, 1]); t = B[1] / se
    T = pd.DataFrame(dict(gene=gb[keep], logFC=(B[1] * 10 / 10).round(4), t=t.round(2))).assign(a=lambda d: d.t.abs()).sort_values('a', ascending=False).head(400)
    from scipy import stats
    T['P.Value'] = 2 * stats.t.sf(T.t.abs(), n - 3); T['adj.P.Val'] = np.minimum(1, T['P.Value'] * keep.sum() / np.arange(1, len(T) + 1))
    T[['gene', 'logFC', 'adj.P.Val']].to_csv(os.path.join(d3, '论文A_补充表S3_血液衰老基因.csv'), index=False, float_format='%.4g')
    T.assign(direction=np.where(T.t > 0, 'up', 'down'))[['gene', 'direction']].head(200).to_csv(os.path.join(d3, '论文A_简版名单_up_down.tsv'), sep='\t', index=False)

    # ---------- 02 活人数据（肌肉活检，GEO 式已标准化的 log2 表达，CSV） ----------
    d2 = os.path.join(out, '02_活人数据_肌肉活检'); os.makedirs(d2, exist_ok=True)
    n2 = 140; age2 = rng.integers(20, 86, n2); sex2 = rng.choice(['female', 'male'], n2); batch = rng.choice(['batch1', 'batch2'], n2)
    L2 = _expr(rng, gm, zm[gm].values, age2, np.ones(n2), death_strength=0, age_strength=0.11) + np.outer(batch == 'batch2', rng.normal(0, 0.2, len(gm)))
    E = pd.DataFrame((L2 / np.log(2) + 2).T.round(3), index=gm, columns=[f'GSM90{i:04d}' for i in range(n2)]).rename_axis('gene')
    E.to_csv(os.path.join(d2, 'expression_log2_肌肉表达.csv'))
    pd.DataFrame(dict(sample=E.columns, age=age2, sex=sex2, batch=batch)).to_csv(os.path.join(d2, 'samples_样本信息.csv'), index=False)

    # ---------- 04 批量复查：GTEx v10 官方格式的迷你目录 + 两篇论文的名单 ----------
    d4 = os.path.join(out, '04_批量复查'); cd = os.path.join(d4, 'mini_GTEx', 'counts'); md = os.path.join(d4, 'mini_GTEx', 'meta')
    os.makedirs(cd, exist_ok=True); os.makedirs(md, exist_ok=True)
    nd = 360; age4, hardy4, sex4 = _donors(rng, nd); subj = [f'GTEX-DEMO{i:03d}' for i in range(nd)]
    bins = [f'{(x // 10) * 10}-{(x // 10) * 10 + 9}' for x in age4]
    pd.DataFrame(dict(SUBJID=subj, SEX=np.where(sex4 == 'F', 2, 1), AGE=bins, DTHHRDY=hardy4)).to_csv(
        os.path.join(md, 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt'), sep='\t', index=False)
    SA = []
    for tissue, fname, genes, z, strength, code in (('Whole Blood', 'whole_blood', gb, zb, 1.6, '0005'), ('Muscle - Skeletal', 'muscle_skeletal', gm, zm, 0.7, '2126')):
        sel = rng.uniform(size=nd) < 0.85; ids = [f'{s}-{code}-SM-{k:05d}' for k, s in zip(range(nd), subj) if True]
        ids = [i for i, s in zip(ids, sel) if s]; a_ = (np.array(bins)[sel].astype('U2').astype(int) + 5)
        Lt = _expr(rng, genes, z[genes].values, a_, hardy4[sel], death_strength=strength); Ct = _counts(rng, Lt)
        with gzip.open(os.path.join(cd, f'gene_reads_v10_{fname}.gct.gz'), 'wt', encoding='utf-8') as h:
            h.write('#1.2\n'); h.write(f'{len(genes)}\t{len(ids)}\n'); h.write('Name\tDescription\t' + '\t'.join(ids) + '\n')
            for j, g in enumerate(genes): h.write(f'ENSGDEMO{j:07d}.1\t{g}\t' + '\t'.join(map(str, Ct[:, j])) + '\n')
        SA.append(pd.DataFrame(dict(SAMPID=ids, SMTSD=tissue, SMAFRZE='RNASEQ',
                                    SMTSISCH=np.clip(rng.normal(400, 150, len(ids)) + 250 * (hardy4[sel] == 0), 20, 1500).round(0).astype(int),
                                    SMRIN=np.clip(rng.normal(7.0, 0.8, len(ids)), 4, 10).round(1))))
    pd.concat(SA).to_csv(os.path.join(md, 'GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt'), sep='\t', index=False)
    lists = os.path.join(d4, '名单'); os.makedirs(lists, exist_ok=True)
    T[['gene', 'logFC']].head(300).to_csv(os.path.join(lists, '论文A_血液.csv'), index=False)
    up = zm[gm].sort_values(); mus = pd.concat([up.head(120), up.tail(120)])
    pd.DataFrame(dict(gene=mus.index, direction=np.where(mus > 0, '上调', '下调'))).to_csv(os.path.join(lists, '论文B_肌肉.tsv'), sep='\t', index=False)
    pd.DataFrame(dict(paper_id=['PaperA_blood', 'PaperB_muscle'], gtex_tissue=['Whole Blood', 'Muscle - Skeletal'],
                      list_file=['名单/论文A_血液.csv', '名单/论文B_肌肉.tsv'], list_source=['published', 'published'])).to_csv(
        os.path.join(d4, 'papers_文章列表.tsv'), sep='\t', index=False)
    print('体验数据已生成：', out)


if __name__ == '__main__':
    main()
