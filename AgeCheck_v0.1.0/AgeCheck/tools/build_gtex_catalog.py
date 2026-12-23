"""生成 agecheck/gtex_v10_files.py：GTEx v10 公开文件清单（组织名、文件名、大小、MD5），供“按需下载”使用。
清单固定在 v10，MD5 取自 GTEx 官方存储，下载后逐个核对，保证用户拿到的文件与课题分析用的完全相同。
组织名与文件名的对应从本地已有的 GTEx v10 文件读出（读每个计数文件第一个样本的组织），并核对本地文件的 MD5 与官方一致。
用法：python -I tools/build_gtex_catalog.py --counts-dir external_data\\gtex_v10_counts --meta-dir external_data\\gtex_v10_meta"""
import os, sys, json, argparse, hashlib, base64, urllib.request
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from agecheck import data
from agecheck.gtex_fetch import BUCKET, COUNTS_PREFIX, META_PREFIX, META_FILES

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'agecheck', 'gtex_v10_files.py')
LIST = 'https://storage.googleapis.com/storage/v1/b/{b}/o?prefix={p}&fields=items(name,size,md5Hash)'


def listing(prefix):
    with urllib.request.urlopen(LIST.format(b=BUCKET, p=prefix), timeout=60) as r: items = json.load(r).get('items', [])
    return {os.path.basename(x['name']): x for x in items if not x['name'].endswith('/')}


def md5_b64(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return base64.b64encode(h.digest()).decode()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--counts-dir', required=True); ap.add_argument('--meta-dir', required=True); a = ap.parse_args()
    cnt, meta = listing(COUNTS_PREFIX), listing(META_PREFIX)
    local = data.gtex_tissues(a.counts_dir, a.meta_dir); rows = []
    for name in META_FILES:
        o = meta[name]; p = os.path.join(a.meta_dir, name)
        if os.path.exists(p) and md5_b64(p) != o['md5Hash']: raise SystemExit(f'本地文件与官方不一致：{p}')
        rows.append(dict(kind='meta', tissue='', file=name, bytes=int(o['size']), md5=o['md5Hash']))
    for tissue, p in sorted(local.items()):
        name = os.path.basename(p); o = cnt[name]
        if md5_b64(p) != o['md5Hash']: raise SystemExit(f'本地文件与官方不一致：{p}')
        rows.append(dict(kind='counts', tissue=tissue, file=name, bytes=int(o['size']), md5=o['md5Hash']))
    extra = sorted(n for n in cnt if n.endswith('.gct.gz') and n not in {r['file'] for r in rows})
    if extra: raise SystemExit(f'官方有、本地没有的计数文件（无法确定组织名）：{extra}')
    with open(OUT, 'w', encoding='utf-8', newline='\r\n') as f:
        f.write('"""GTEx v10 公开文件清单（tools/build_gtex_catalog.py 生成，勿手改）：类别、组织、文件名、字节数、MD5（base64，与 GTEx 官方存储一致）"""\n')
        f.write('FILES = [\n' + ''.join(f'    {(r["kind"], r["tissue"], r["file"], r["bytes"], r["md5"])!r},\n' for r in rows) + ']\n')
    print(f'{os.path.abspath(OUT)}：{len(rows) - len(META_FILES)} 个组织 + {len(META_FILES)} 个表型文件，'
          f'共 {sum(r["bytes"] for r in rows) / 1e9:.2f} GB；本地文件 MD5 全部与官方一致')


if __name__ == '__main__':
    main()
