"""预先固定的基因集合、得分与统计函数（两个课题共用；用于预注册时冻结）。"""
import re
import numpy as np, pandas as pd
from scipy import stats

# ---- 核编码 OXPHOS 亚基（复合体 I–V），兼容新旧基因名 ----
OX_PREFIX = ('NDUFA', 'NDUFB', 'NDUFS', 'NDUFV', 'NDUFC', 'UQCR', 'ATP5')
OX_EXACT = {'SDHA', 'SDHB', 'SDHC', 'SDHD', 'CYC1', 'COX4I1', 'COX5A', 'COX5B', 'COX6A1', 'COX6A2', 'COX6B1', 'COX6C',
            'COX7A1', 'COX7A2', 'COX7B', 'COX7C', 'COX8A'}
OX_EXCLUDE = re.compile(r'^(NDUFAF|NDUFAB1$|ATP5MGL|UQCRHL|ATP5IF1|NDUFA4L2)')
# ---- 其他线粒体与对照基因集 ----
MITORIBO = re.compile(r'^MRP[LS]\d')
TCA = {'CS', 'ACO2', 'IDH3A', 'IDH3B', 'IDH3G', 'OGDH', 'DLST', 'SUCLA2', 'SUCLG1', 'FH', 'MDH2', 'DLD'}
FAO = {'CPT1B', 'CPT2', 'ACADM', 'ACADL', 'ACADVL', 'HADHA', 'HADHB', 'ETFA', 'ETFB', 'ETFDH', 'ACAA2', 'ECHS1'}
# ---- 纤维类型标志（慢 vs 快），用多个基因降低单一 MYH 探针饱和的影响 ----
SLOW = ['MYH7', 'TNNT1', 'TNNI1', 'TNNC1', 'MYL3', 'MYL2', 'ATP2A2', 'TPM3', 'MYOZ2', 'MYH7B']
FAST = ['MYH2', 'MYH1', 'TNNT3', 'TNNI2', 'TNNC2', 'MYL1', 'MYLPF', 'ATP2A1', 'ACTN3', 'MYOZ1']
# ---- 课题 2 训练反应用的通路 ----
ECM = ['COL1A1', 'COL1A2', 'COL3A1', 'COL4A1', 'COL4A2', 'COL5A1', 'COL5A2', 'COL6A1', 'COL6A2', 'COL6A3', 'COL15A1',
       'LAMB1', 'LAMC1', 'SPARC', 'FN1', 'NID1', 'LUM', 'POSTN', 'TNC', 'LOX']
RIBO = re.compile(r'^RP[LS]\d+[A-Z]?\d*$')
IMMUNE = ['CD68', 'CD14', 'C1QA', 'C1QB', 'C1QC', 'TYROBP', 'FCER1G', 'LYZ', 'CD163', 'MRC1', 'CSF1R', 'LAPTM5', 'PTPRC', 'AIF1']

PSEUDO = re.compile(r'\dP\d+$|-AS\d|^LOC|^ENSG')   # 假基因、反义转录本等

def oxphos_genes(index):
    return [g for g in index if (g.startswith(OX_PREFIX) or g in OX_EXACT) and not OX_EXCLUDE.match(g) and not PSEUDO.search(g)]

def gene_sets(index):
    idx = [g for g in map(str, index) if not PSEUDO.search(g)]
    return {'OXPHOS': oxphos_genes(idx), 'MITORIBO': [g for g in idx if MITORIBO.match(g)],
            'TCA': [g for g in idx if g in TCA], 'FAO': [g for g in idx if g in FAO],
            'ECM': [g for g in idx if g in ECM], 'RIBOSOME': [g for g in idx if RIBO.match(g)],
            'IMMUNE': [g for g in idx if g in IMMUNE]}

def expressed(X, q=0.25):
    """表达过滤：平均表达高于该队列全部基因平均表达的第 25 百分位"""
    m = X.mean(axis=1); return X.index[m > m.quantile(q)]

def set_score(X, genes, ref_cols=None):
    """每个基因在队列内标准化（以 ref_cols 样本的均值/SD 为基准，默认全部样本），再取平均。返回 (得分, 使用基因数)"""
    expr_ok = set(expressed(X))
    g = [x for x in genes if x in expr_ok]
    if len(g) < 3: return pd.Series(np.nan, index=X.columns), len(g)
    Z = X.loc[g]; R = Z[ref_cols] if ref_cols is not None else Z
    Z = Z.sub(R.mean(axis=1), axis=0).div(R.std(axis=1).replace(0, np.nan), axis=0)
    return Z.mean(axis=0), len(g)

def fiber_index(X, ref_cols=None):
    """慢肌倾向指数 = 慢肌标志平均 z − 快肌标志平均 z（相对指标，越大越偏慢肌）"""
    s, ns = set_score(X, SLOW, ref_cols); f, nf = set_score(X, FAST, ref_cols)
    return s - f, (ns, nf)

def myh_slow_fraction(lin):
    """线性尺度（CPM）下 MYH7/(MYH7+MYH2+MYH1)，仅测序数据使用"""
    m = lin.loc[[g for g in ['MYH7', 'MYH2', 'MYH1'] if g in lin.index]]
    return m.loc['MYH7'] / m.sum() if 'MYH7' in m.index else pd.Series(np.nan, index=lin.columns)

def ols(df, y, xs):
    """普通最小二乘，返回每个自变量的 (估计, SE, p, n)。自动删除缺失。"""
    d = df[[y] + xs].apply(pd.to_numeric, errors='coerce').dropna()
    d = d.loc[:, d.std() > 0] if len(d) else d
    xs = [x for x in xs if x in d.columns]
    if len(d) < len(xs) + 3 or y not in d.columns: return {x: (np.nan, np.nan, np.nan, len(d)) for x in xs}
    X = np.column_stack([np.ones(len(d))] + [d[x].values for x in xs]); Y = d[y].values
    b, *_ = np.linalg.lstsq(X, Y, rcond=None); r = Y - X @ b; df_ = len(Y) - X.shape[1]
    cov = (r @ r / df_) * np.linalg.pinv(X.T @ X); se = np.sqrt(np.diag(cov))
    return {x: (b[i + 1], se[i + 1], 2 * stats.t.sf(abs(b[i + 1] / se[i + 1]), df_), len(d)) for i, x in enumerate(xs)}

def meta_dl(est, se):
    """DerSimonian–Laird 随机效应合并；返回合并估计、95%CI、p、I²、Q 的 p"""
    est, se = np.asarray(est, float), np.asarray(se, float); ok = np.isfinite(est) & np.isfinite(se) & (se > 0)
    est, se = est[ok], se[ok]; k = len(est)
    if k == 0: return dict(k=0)
    w = 1 / se ** 2; fe = np.sum(w * est) / np.sum(w); Q = np.sum(w * (est - fe) ** 2)
    tau2 = max(0, (Q - (k - 1)) / (np.sum(w) - np.sum(w ** 2) / np.sum(w))) if k > 1 else 0
    wr = 1 / (se ** 2 + tau2); re_ = np.sum(wr * est) / np.sum(wr); sre = np.sqrt(1 / np.sum(wr))
    I2 = max(0, (Q - (k - 1)) / Q) if Q > 0 and k > 1 else 0
    return dict(k=k, est=re_, lo=re_ - 1.96 * sre, hi=re_ + 1.96 * sre, p=2 * stats.norm.sf(abs(re_ / sre)),
                tau2=tau2, I2=I2, Q_p=stats.chi2.sf(Q, k - 1) if k > 1 else np.nan,
                n_sign_pos=int(np.sum(est > 0)), n_sign_neg=int(np.sum(est < 0)))
