"""核对下载：按 download_manifest.tsv 重算 SHA256 与字节数；.gz 完整解压一遍（只校验，不解析数值）；.tar 列出成员；文本文件检查开头不是 HTML。
用法：python -I bx_verify.py [目录]"""
import os, sys, csv, gzip, hashlib, tarfile
d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'benchmarks', 'geo3')
rows = list(csv.DictReader(open(os.path.join(d, 'download_manifest.tsv'), encoding='utf-8-sig'), delimiter='\t'))
bad = 0
for r in rows:
    p = os.path.join(d, r['编号'], r['文件名']); h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    ok = [h.hexdigest() == r['SHA256'], os.path.getsize(p) == int(r['字节数'])]
    head = open(p, 'rb').read(15).lower(); ok.append(not head.startswith((b'<!doctype', b'<html')))
    extra = ''
    if p.endswith('.gz'):
        with gzip.open(p, 'rb') as g:
            n = sum(len(b) for b in iter(lambda: g.read(1 << 22), b''))
        extra = f'gunzip {n / 1e6:.0f} MB'
    elif p.endswith('.tar'):
        with tarfile.open(p) as t: m = t.getnames()
        extra = f'tar {len(m)} members, e.g. {m[0]}'
    good = all(ok); bad += not good
    print('OK ' if good else 'BAD', r['编号'], r['文件名'], extra)
print('ALL_OK' if bad == 0 else f'{bad} BAD')
