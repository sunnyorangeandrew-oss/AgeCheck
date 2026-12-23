"""内置活人基准：每份是一张逐基因“随年龄变化的 z 值”表，加 manifest.tsv 说明（组织、人群、人数、出处、可靠程度）。
也可用 register() 加入研究者自己的基准（gene, z 两列的 TSV）。"""
import os
import pandas as pd

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'benchmarks')
_EXTRA = []


def manifest():
    M = pd.read_csv(os.path.join(HERE, 'manifest.tsv'), sep='\t')
    if _EXTRA: M = pd.concat([M, pd.DataFrame(_EXTRA)], ignore_index=True)
    return M


def for_tissue(tissue):
    M = manifest(); return M[M.gtex_tissue.str.split(';').apply(lambda L: tissue in L)]


def _read_user(path):
    from .data import read_table
    return read_table(path)


def load(row):
    path = row['file'] if os.path.isabs(str(row['file'])) else os.path.join(HERE, row['file'])
    user = os.path.isabs(str(row['file']))   # 研究者基准可能是 CSV，自动识别分隔符；第一列当基因名
    D = _read_user(path) if user else pd.read_csv(path, sep='\t', encoding='utf-8-sig')
    z = pd.to_numeric(D.set_index(D.columns[0]).iloc[:, 0], errors='coerce'); z.index = z.index.astype(str)
    return z[~z.index.duplicated()].dropna()


def register(path, tissue, label, reliability='中', population='研究者提供', n=None, note=''):
    """加入一份研究者基准：path 为 gene、z 两列的表（TSV 或 CSV）"""
    z = _read_user(path)
    _EXTRA.append(dict(id=os.path.splitext(os.path.basename(path))[0], gtex_tissue=tissue, label=label, population=population, n=n,
                       n_genes=len(z), file=os.path.abspath(path), source='研究者提供', reliability=reliability, note=note, license='研究者自负'))
