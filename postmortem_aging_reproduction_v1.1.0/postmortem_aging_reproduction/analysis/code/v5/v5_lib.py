"""v5 共用函数：逐基因最小二乘 t 值（向量化）、t→z、Stouffer 合并、逐基因 DL 合并、主成分、分类。"""
import numpy as np, pandas as pd
from scipy import stats

def zcols(Y):
    """按列（基因）z 标准化；Y 为 样本×基因"""
    Y = np.asarray(Y, float); m = np.nanmean(Y, 0); s = np.nanstd(Y, 0, ddof=1); s[s == 0] = np.nan
    return (Y - m) / s

def ols_t(Y, X, j=1):
    """Y：样本×基因（无缺失）；X：样本×p（含截距）。返回第 j 列系数的 (beta, se, t, df)，每个基因一个值"""
    X = np.asarray(X, float); n, p = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X); B = XtX_inv @ X.T @ Y; R = Y - X @ B
    df = n - np.linalg.matrix_rank(X); s2 = (R ** 2).sum(0) / df
    se = np.sqrt(s2 * XtX_inv[j, j]); return B[j], se, B[j] / se, df

def t_to_z(t, df):
    p = stats.t.sf(np.abs(t), df); z = stats.norm.isf(np.clip(p, 1e-300, 1)); return np.sign(t) * z

def stouffer(Z, W):
    """Z、W：基因×队列（缺失为 NaN）。返回合并 z 与参与队列数"""
    Z = np.asarray(Z, float); W = np.where(np.isfinite(Z), np.asarray(W, float), 0.0); Zf = np.nan_to_num(Z)
    num = (W * Zf).sum(1); den = np.sqrt((W ** 2).sum(1)); return np.where(den > 0, num / den, np.nan), np.isfinite(Z).sum(1)

def dl_vec(B, S):
    """逐基因 DerSimonian–Laird；B、S：基因×队列（缺失为 NaN）。返回合并估计与标准误"""
    B = np.asarray(B, float); V = np.asarray(S, float) ** 2; ok = np.isfinite(B) & np.isfinite(V) & (V > 0)
    W = np.where(ok, 1 / np.where(ok, V, 1), 0); Bz = np.where(ok, B, 0); k = ok.sum(1)
    sw = W.sum(1); fe = np.where(sw > 0, (W * Bz).sum(1) / np.where(sw > 0, sw, 1), np.nan)
    Q = (W * (Bz - fe[:, None]) ** 2 * ok).sum(1); c = sw - np.where(sw > 0, (W ** 2).sum(1) / np.where(sw > 0, sw, 1), 0)
    t2 = np.where((k > 1) & (c > 0), np.maximum(0, (Q - (k - 1)) / np.where(c > 0, c, 1)), 0)
    Wr = np.where(ok, 1 / (np.where(ok, V, 1) + t2[:, None]), 0); swr = Wr.sum(1)
    est = np.where(swr > 0, (Wr * Bz).sum(1) / np.where(swr > 0, swr, 1), np.nan); se = np.where(swr > 0, 1 / np.sqrt(np.where(swr > 0, swr, 1)), np.nan)
    return est, se

def top_pcs(Yz, k=15):
    """Yz：样本×基因（已 z 标准化，无缺失）。用样本间格拉姆矩阵取前 k 个主成分得分"""
    G = Yz @ Yz.T; w, v = np.linalg.eigh(G); idx = np.argsort(w)[::-1][:k]; return v[:, idx] * np.sqrt(np.maximum(w[idx], 0))

def bh(p):
    p = np.asarray(p, float); out = np.full_like(p, np.nan); ok = np.isfinite(p); q = p[ok]; n = q.size
    if n == 0: return out
    o = np.argsort(q); r = q[o] * n / np.arange(1, n + 1); r = np.minimum.accumulate(r[::-1])[::-1]; tmp = np.empty(n); tmp[o] = np.minimum(r, 1); out[ok] = tmp
    return out

def classify(z0, z1, q0, q1):
    s = np.full(len(z0), 'other', dtype=object)
    s[(q0 < 0.05) & (q1 < 0.05) & (np.sign(z0) == np.sign(z1))] = 'robust'
    s[(q0 >= 0.05) & (q1 < 0.05)] = 'revealed_after_correction'
    s[(q0 < 0.05) & (q1 >= 0.05)] = 'composition_artefact'
    return s
