"""统计基础：与课题 v5 共用函数逐字相同（zcols、ols_t、top_pcs），另加 t→z、Wilson 区间、BH、logCPM。"""
import numpy as np, pandas as pd
from scipy import stats


def zcols(Y):
    """按列（基因）z 标准化；Y 为 样本×基因"""
    Y = np.asarray(Y, float); m = np.nanmean(Y, 0); s = np.nanstd(Y, 0, ddof=1); s[s == 0] = np.nan
    return (Y - m) / s


def ols_t(Y, X, j=1):
    """Y：样本×基因（无缺失）；X：样本×p（含截距）。返回第 j 列系数的 (beta, se, t, df)，每个基因一个值"""
    X = np.asarray(X, float); n, p = X.shape; r = np.linalg.matrix_rank(X); df = n - r
    # 第 j 列能被其余列线性表示（如批次与年龄组完全对应、重复的年龄列）时，年龄效应不可识别；df ≤ 0 时无法估计误差。两种情况都返回 NaN，不给可用于检验的 t
    if df <= 0 or np.linalg.matrix_rank(np.delete(X, j, 1)) == r:
        nan = np.full(Y.shape[1], np.nan); return nan, nan, nan, max(df, 0)
    XtX_inv = np.linalg.pinv(X.T @ X); B = XtX_inv @ X.T @ Y; R = Y - X @ B   # 其余协变量冗余时，伪逆对可识别的年龄系数仍给出唯一估计
    s2 = (R ** 2).sum(0) / df
    se = np.sqrt(s2 * XtX_inv[j, j]); return B[j], se, B[j] / se, df


def top_pcs(Yz, k=15):
    """Yz：样本×基因（已 z 标准化，无缺失）。用样本间格拉姆矩阵取前 k 个主成分得分"""
    G = Yz @ Yz.T; w, v = np.linalg.eigh(G); idx = np.argsort(w)[::-1][:k]; return v[:, idx] * np.sqrt(np.maximum(w[idx], 0))


def t_to_z(t, df):
    """双侧 p 值换回带方向的 z"""
    return np.sign(t) * stats.norm.isf(np.clip(2 * stats.t.sf(np.abs(t), df), 1e-300, 1) / 2)


def bh(p):
    p = np.asarray(p, float); out = np.full_like(p, np.nan); ok = np.isfinite(p); q = p[ok]; n = q.size
    if n == 0: return out
    o = np.argsort(q); r = q[o] * n / np.arange(1, n + 1); r = np.minimum.accumulate(r[::-1])[::-1]
    tmp = np.empty(n); tmp[o] = np.minimum(r, 1); out[ok] = tmp
    return out


def wilson(k, n, z=1.959964):
    if n == 0: return np.nan, np.nan, np.nan
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, c - h, c + h


def counts_to_logcpm(C):
    C = C.astype(float); return np.log2(C.div(C.sum()) * 1e6 + 1)


def agree_prob(rho):
    """排名相关换算成“随便挑两个基因，两边同意谁更随年龄上升”的近似概率（假设近似正态）"""
    return 0.5 + np.arcsin(np.clip(rho, -1, 1)) / np.pi
