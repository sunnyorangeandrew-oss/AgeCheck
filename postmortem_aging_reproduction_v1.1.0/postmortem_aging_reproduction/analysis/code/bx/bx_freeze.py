"""冻结 27 号规则与 code/bx 脚本：写 SHA256 到 freeze_bx_sha256.txt（追加）。用法：python -I bx_freeze.py <项目目录>"""
import sys, os, hashlib, datetime
p = sys.argv[1]
files = ['rules_benchmark_search.md'] + [os.path.join('code', 'bx', f) for f in sorted(os.listdir(os.path.join(p, 'code', 'bx'))) if f.endswith('.py')]
with open(os.path.join(p, 'freeze_bx_sha256.txt'), 'a', encoding='utf-8') as out:
    out.write('# frozen ' + datetime.datetime.now().isoformat(timespec='seconds') + '\n')
    for f in files:
        h = hashlib.sha256(open(os.path.join(p, f), 'rb').read()).hexdigest()
        out.write(f'{h}  {f}\n'); print(h[:12], f)
