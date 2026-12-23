"""公共下载与解析工具（两个课题共用）。只依赖 Python 3.9+、pandas、numpy。
所有下载走 HTTPS：GEO FTP（ftp.ncbi.nlm.nih.gov）、GTEx（storage.googleapis.com）。"""
import gzip, io, os, re, time, urllib.request
import numpy as np, pandas as pd

UA = {'User-Agent': 'Mozilla/5.0 (research script)'}

def fetch(url, dest, tries=4, timeout=300):
    """下载到 dest；已存在且非空则跳过。失败重试。"""
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return dest
    os.makedirs(os.path.dirname(dest) or '.', exist_ok=True)
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r, open(dest + '.part', 'wb') as f:
                while True:
                    b = r.read(1 << 20)
                    if not b: break
                    f.write(b)
            os.replace(dest + '.part', dest)
            return dest
        except Exception as e:
            last = e; time.sleep(5 * (k + 1))
    raise RuntimeError(f'下载失败 {url}: {last}')

def listdir(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=120) as r:
        html = r.read().decode('utf-8', 'replace')
    return sorted(set(re.findall(r'href="([^"?/][^"]*)"', html)))

def _stub(acc):
    """GEO 目录名：GSE18732→GSE18nnn；不足 4 位数字的编号（如 GPL91）→GPLnnn"""
    pre, num = re.match(r'([A-Z]+)(\d+)$', acc).groups()
    return pre + (num[:-3] if len(num) > 3 else '') + 'nnn'

def gse_base(gse):
    return f'https://ftp.ncbi.nlm.nih.gov/geo/series/{_stub(gse)}/{gse}'

def download_series(gse, outdir):
    """下载该 GSE 的全部 series matrix（多平台时有多个文件），返回本地路径列表。"""
    files = [f for f in listdir(gse_base(gse) + '/matrix/') if f.endswith('_series_matrix.txt.gz')]
    if not files: raise RuntimeError(f'{gse} 没有 series matrix')
    return [fetch(f'{gse_base(gse)}/matrix/{f}', os.path.join(outdir, gse, f)) for f in files]

def download_suppl(gse, pattern, outdir):
    files = [f for f in listdir(gse_base(gse) + '/suppl/') if re.search(pattern, f)]
    if not files: raise RuntimeError(f'{gse} 补充文件中没有匹配 {pattern} 的文件')
    return [fetch(f'{gse_base(gse)}/suppl/{f}', os.path.join(outdir, gse, f)) for f in files]

def _open(path):
    with open(path, 'rb') as f: magic = f.read(2)
    return gzip.open(path, 'rt', errors='replace') if magic == b'\x1f\x8b' else open(path, 'rt', errors='replace')

def parse_series_matrix(path):
    """返回 (meta, expr)。meta：每个 GSM 一行，含 title、description、platform 及全部 characteristics 键值；
    expr：探针 × GSM 的数值表（若该系列不含表达值则为空表）。"""
    rows = {}; char_rows = []; expr_lines = []; in_table = False
    with _open(path) as f:
        for l in f:
            l = l.rstrip('\n').rstrip('\r')
            if in_table:
                if l.startswith('!series_matrix_table_end'): break
                expr_lines.append(l); continue
            if l.startswith('!series_matrix_table_begin'): in_table = True; continue
            if not l.startswith('!Sample_'): continue
            k, *v = l.split('\t'); v = [x.strip('"') for x in v]
            if k == '!Sample_characteristics_ch1': char_rows.append(v)
            elif k not in rows: rows[k] = v
    gsm = rows['!Sample_geo_accession']
    meta = pd.DataFrame({'gsm': gsm, 'title': rows.get('!Sample_title', [''] * len(gsm)),
                         'description': rows.get('!Sample_description', [''] * len(gsm)),
                         'platform': rows.get('!Sample_platform_id', [''] * len(gsm)),
                         'source': rows.get('!Sample_source_name_ch1', [''] * len(gsm))})
    for v in char_rows:
        for i, x in enumerate(v):
            if ': ' in x:
                k, val = x.split(': ', 1)
                meta.loc[i, k.strip()] = val.strip()
    meta = meta.set_index('gsm')
    if len(expr_lines) > 1:
        expr = pd.read_csv(io.StringIO('\n'.join(expr_lines)), sep='\t', index_col=0, low_memory=False)
        expr.columns = [c.strip('"') for c in expr.columns]
        expr.index = expr.index.astype(str).str.strip('"')
        expr = expr.apply(pd.to_numeric, errors='coerce')
    else:
        expr = pd.DataFrame()
    return meta, expr

# ---------------- 平台注释：探针 → 基因符号 ----------------
def _stream_table(url, tries=3):
    """边下载边解压，只读取平台表（读到 !platform_table_end 即停止），避免下载巨大的 family soft 全文。"""
    import zlib
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=300) as r:
                d = zlib.decompressobj(16 + zlib.MAX_WBITS); buf = ''; out = []; inside = False
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk: break
                    buf += d.decompress(chunk).decode('utf-8', 'replace')
                    *full, buf = buf.split('\n')
                    for l in full:
                        l = l.rstrip('\r')
                        if l.startswith('!platform_table_begin'): inside = True; continue
                        if l.startswith('!platform_table_end'): return out
                        if inside: out.append(l)
            if out: return out
            raise RuntimeError('未找到平台表')
        except Exception as e:
            last = e; time.sleep(5 * (k + 1))
    raise RuntimeError(f'{url}: {last}')

SYMBOL_COLS = ['Gene symbol', 'Gene Symbol', 'GENE_SYMBOL', 'Symbol', 'ILMN_Gene', 'gene_symbol', 'SYMBOL', 'ORF']

def enst_symbols(gtf, outdir):
    """Ensembl GTF 中 transcript 行：转录本 ID（去版本号）→ gene_name；缓存到 platforms/enst2symbol.tsv"""
    cache = os.path.join(outdir, 'platforms', 'enst2symbol.tsv')
    if not (os.path.exists(cache) and os.path.getsize(cache) > 0):
        mp = {}
        with _open(gtf) as f:
            for l in f:
                if l.startswith('#'): continue
                p = l.split('\t', 9)
                if len(p) < 9 or p[2] != 'transcript': continue
                t = re.search(r'transcript_id "(ENST\d+)', p[8]); g = re.search(r'gene_name "([^"]+)"', p[8])
                if t and g: mp[t.group(1)] = g.group(1)
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        pd.Series(mp).rename_axis('enst').rename('symbol').to_csv(cache, sep='\t')
    s = pd.read_csv(cache, sep='\t', dtype=str)
    return dict(zip(s.enst, s.symbol))

def platform_map(gpl, outdir, gtf=None):
    """优先 annot.gz（GEO 统一注释），否则读取 family soft 中的平台表（只读到表尾即停）。
    若平台为 Entrez 型探针（如 10000_at），用 NCBI gene_info 转为基因符号；
    若为 Ensembl 转录本型探针（如 ENST00000000233_at，GSE18732 的 GPL9486），用 gtf 指定的 Ensembl GTF 转换
    （旧版本中已撤销的转录本无法对应，被丢弃；对应率见返回值长度）。"""
    base = f'https://ftp.ncbi.nlm.nih.gov/geo/platforms/{_stub(gpl)}/{gpl}'
    cache = os.path.join(outdir, 'platforms', f'{gpl}_table.tsv')
    if not (os.path.exists(cache) and os.path.getsize(cache) > 0):
        lines = None
        for url in [f'{base}/annot/{gpl}.annot.gz', f'{base}/soft/{gpl}_family.soft.gz']:
            try:
                lines = _stream_table(url); break
            except Exception as e:
                last = e
        if not lines: raise RuntimeError(f'{gpl} 平台注释获取失败：{last}')
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        open(cache, 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
    lines = open(cache, encoding='utf-8').read().splitlines()
    table = pd.read_csv(io.StringIO('\n'.join(lines)), sep='\t', dtype=str, low_memory=False).fillna('')
    table['ID'] = table['ID'].astype(str)
    col = next((c for c in SYMBOL_COLS if c in table.columns), None)
    enst = table['ID'].str.extract(r'^(ENST\d+)_at$')[0]
    if enst.notna().mean() > 0.5:
        if not gtf: raise RuntimeError(f'{gpl} 为 Ensembl 转录本型探针，需要在 config.py 的 ENSEMBL_GTF 中给出 GTF')
        sym = enst.map(enst_symbols(gtf, outdir)).fillna('')
    elif col is not None and (table[col] != '').mean() > 0.3:
        sym = table[col].str.split(r'\s*///\s*|\s*//\s*').str[0].str.strip()
    elif 'gene_assignment' in table.columns and (table['gene_assignment'] != '').mean() > 0.3:
        # Affymetrix HTA/Clariom（如 GPL17586）：'NM_xxx // SYMBOL // 描述 // ...'，取第一个基因符号（2026-10-23 新增）
        sym = table['gene_assignment'].str.split(' // ').str[1].fillna('').str.strip()
    else:
        ent = table['ID'].str.extract(r'^(\d+)_at$')[0]
        if ent.notna().mean() < 0.5 and 'ENTREZ_GENE_ID' in table.columns:
            ent = table['ENTREZ_GENE_ID']
        gi = fetch('https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz',
                   os.path.join(outdir, 'platforms', 'Homo_sapiens.gene_info.gz'))
        G = pd.read_csv(gi, sep='\t', usecols=['GeneID', 'Symbol'], dtype=str)
        sym = ent.map(dict(zip(G.GeneID, G.Symbol))).fillna('')
    m = pd.Series(sym.values, index=table['ID'].values)
    return m[(m != '') & (m != '---')]

def to_log2(X):
    X = X.astype(float)
    if np.nanmax(X.values) > 50:
        X = np.log2(X.clip(lower=0) + 1)
    return X

def collapse(expr, pmap):
    """探针合并到基因：同一基因保留平均表达最高的探针。"""
    e = expr.loc[expr.index.intersection(pmap.index)].copy()
    e['__sym'] = pmap.loc[e.index].values
    e['__mean'] = e.drop(columns='__sym').mean(axis=1)
    e = e.sort_values('__mean', ascending=False).drop_duplicates('__sym')
    return e.set_index('__sym').drop(columns='__mean')

def counts_to_logcpm(C):
    C = C.astype(float); lib = C.sum()
    return np.log2(C.div(lib) * 1e6 + 1)

def ids_to_symbols(index, outdir):
    """计数表行名若为 Ensembl ID（ENSG…），用 NCBI gene_info 转为基因符号；否则原样返回。"""
    idx = pd.Index(pd.Index(index).astype(str)).str.replace(r'\.\d+$', '', regex=True)
    if idx.str.startswith('ENSG').mean() < 0.5: return pd.Series(idx, index=index)
    gi = fetch('https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz',
               os.path.join(outdir, 'platforms', 'Homo_sapiens.gene_info.gz'))
    G = pd.read_csv(gi, sep='\t', usecols=['Symbol', 'dbXrefs'], dtype=str)
    G['ens'] = G.dbXrefs.str.extract(r'Ensembl:(ENSG\d+)')[0]
    mp = dict(zip(G.ens.dropna(), G.Symbol[G.ens.notna()]))
    return pd.Series([mp.get(i, '') for i in idx], index=index)

def counts_by_symbol(C_, outdir):
    sym = ids_to_symbols(C_.index, outdir); keep = (sym != '').values
    C_ = C_[keep]; C_.index = sym[keep].values
    return C_.groupby(level=0).sum()
