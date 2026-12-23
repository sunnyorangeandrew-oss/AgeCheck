"""按需下载 GTEx 文件的测试：本机起一个支持断点续传的小服务器冒充 GTEx 官方存储，不连外网。
运行：python -I tests/test_fetch.py"""
import os, sys, json, gzip, base64, hashlib, tempfile, threading
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
os.environ['NO_PROXY'] = os.environ['no_proxy'] = '127.0.0.1,localhost'   # 测试服务器在本机，不走系统代理
from agecheck import gtex_fetch as G


class _H(BaseHTTPRequestHandler):
    root, ranges, hits, no_range = None, [], [], False
    def log_message(self, *a): pass
    def do_GET(self):
        _H.hits.append(self.path); p = os.path.join(_H.root, self.path.lstrip('/'))
        if not os.path.isfile(p): self.send_response(404); self.end_headers(); return
        b = open(p, 'rb').read(); rg = self.headers.get('Range'); _H.ranges.append(rg)
        if rg and not _H.no_range:
            a = int(rg.split('=')[1].split('-')[0]); body = b[a:]
            self.send_response(206); self.send_header('Content-Range', f'bytes {a}-{len(b) - 1}/{len(b)}')
        else:
            body = b; self.send_response(200)
        self.send_header('Content-Length', str(len(body))); self.end_headers(); self.wfile.write(body)


class _Server:
    """把 root 当作存储根目录；进入时把下载地址指向它"""
    def __init__(self, root): self.root = root
    def __enter__(self):
        _H.root, _H.ranges, _H.no_range = self.root, [], False
        self.httpd = ThreadingHTTPServer(('127.0.0.1', 0), _H); threading.Thread(target=self.httpd.serve_forever, daemon=True).start()
        self.old = os.environ.get('AGECHECK_GTEX_URL'); os.environ['AGECHECK_GTEX_URL'] = f'http://127.0.0.1:{self.httpd.server_address[1]}/'
        return self
    def __exit__(self, *a):
        self.httpd.shutdown(); self.httpd.server_close()
        if self.old is None: os.environ.pop('AGECHECK_GTEX_URL', None)
        else: os.environ['AGECHECK_GTEX_URL'] = self.old


def _put(root, kind, name, payload):
    """把文件放到与官方相同的路径下，返回清单行"""
    p = os.path.join(root, G.META_PREFIX if kind == 'meta' else G.COUNTS_PREFIX, name); os.makedirs(os.path.dirname(p), exist_ok=True)
    open(p, 'wb').write(payload)
    return dict(kind=kind, tissue='Whole Blood' if kind == 'counts' else '', file=name, bytes=len(payload), md5=base64.b64encode(hashlib.md5(payload).digest()).decode())


def _mini_gtex(root, n=60, p=40):
    """GTEx v10 格式的迷你全血数据：两个表型文件 + 一个计数文件"""
    rng = np.random.default_rng(3); subj = [f'GTEX-{1000 + i:X}' for i in range(n)]; samp = [s + '-0005-SM-A' for s in subj]
    SA = pd.DataFrame(dict(SAMPID=samp, SMTSD='Whole Blood', SMAFRZE='RNASEQ', SMTSISCH=rng.integers(100, 900, n), SMRIN=rng.normal(7, 0.5, n).round(1)))
    PH = pd.DataFrame(dict(SUBJID=subj, SEX=rng.integers(1, 3, n), AGE=rng.choice(['20-29', '40-49', '60-69'], n), DTHHRDY=rng.integers(0, 5, n).astype(float)))
    C = pd.DataFrame(rng.poisson(200, (p, n)), columns=samp); C.insert(0, 'Description', [f'G{i}' for i in range(p)]); C.insert(0, 'Name', [f'ENSG{i:011d}.1' for i in range(p)])
    gct = gzip.compress(f'#1.2\n{p}\t{n}\n'.encode() + C.to_csv(sep='\t', index=False).encode())
    return [_put(root, 'meta', G.META_FILES[0], SA.to_csv(sep='\t', index=False).encode()),
            _put(root, 'meta', G.META_FILES[1], PH.to_csv(sep='\t', index=False).encode()),
            _put(root, 'counts', 'gene_reads_v10_whole_blood.gct.gz', gct)]


def test_catalog_matches_viewer_tissues():
    """清单：54 个组织 + 2 个表型文件，组织名与查看器结果库一致，文件名不重复"""
    C = G.catalog(); T = G.tissue_rows()
    idx = json.load(open(os.path.join(os.path.dirname(G.__file__), '..', 'viewer', 'data', 'index.json'), encoding='utf-8'))
    assert len(G.meta_rows()) == 2 and len(T) == 54 and set(T) == {x['name'] for x in idx['tissues']}
    assert len({r['file'] for r in C}) == len(C) and all(len(r['md5']) == 24 and r['bytes'] > 0 for r in C)
    assert G.url(T['Whole Blood']) == G.OFFICIAL + G.COUNTS_PREFIX + 'gene_reads_v10_whole_blood.gct.gz'


def test_download_resume_md5_cancel():
    """断点续传、服务器不支持续传时从头下、MD5 不符删掉报错、404 不重试、取消保留 .part、已有不一致的文件不覆盖"""
    with tempfile.TemporaryDirectory() as tmp:
        srv = os.path.join(tmp, 'srv'); cd, md = os.path.join(tmp, 'c'), os.path.join(tmp, 'm')
        row = _put(srv, 'counts', 'gene_reads_v10_x.gct.gz', os.urandom(3 * 1048576 + 123))
        with _Server(srv):
            part = G.dest(row, cd, md) + '.part'; os.makedirs(cd); open(part, 'wb').write(open(os.path.join(srv, G.COUNTS_PREFIX, row['file']), 'rb').read()[:1500000])
            assert G.download(row, cd, md) == G.dest(row, cd, md) and _H.ranges[-1] == 'bytes=1500000-' and not os.path.exists(part)
            assert G.md5_b64(G.dest(row, cd, md)) == row['md5']
            assert G.download(row, cd, md) and _H.ranges[-1] == 'bytes=1500000-'   # 已下好且 MD5 正确：不再请求
            os.remove(G.dest(row, cd, md)); open(part, 'wb').write(b'x' * 1000); _H.no_range = True
            G.download(row, cd, md); assert G.md5_b64(G.dest(row, cd, md)) == row['md5']; _H.no_range = False
            os.remove(G.dest(row, cd, md))
            try: G.download(dict(row, md5='A' * 22 + '=='), cd, md, retries=2); assert False
            except G.DownloadError as e: assert 'MD5' in str(e) and not os.path.exists(part) and not os.path.exists(G.dest(row, cd, md))
            n = len(_H.hits)
            try: G.download(dict(row, file='missing.gct.gz'), cd, md); assert False
            except G.DownloadError as e: assert '404' in str(e) and len(_H.hits) == n + 1
            seen = []
            try: G.download(row, cd, md, progress=lambda d, n: seen.append(d), cancel=lambda: bool(seen)); assert False
            except G.Cancelled: assert os.path.getsize(part) >= 1048576 and not os.path.exists(G.dest(row, cd, md))
            G.download(row, cd, md); open(G.dest(row, cd, md), 'ab').write(b'!')
            try: G.download(row, cd, md); assert False
            except G.DownloadError as e: assert '不一致' in str(e)
            hint = G.manual_hint([row], cd, md); assert row['file'] in hint and cd in hint


def test_viewer_on_demand_flow():
    """查看器：没设 GTEx 目录时散点返回要下载的文件；下载后自动记为 GTEx 目录、组织可用、散点有数据；批量复查可选本机没有的组织"""
    import threading as th
    from agecheck import viewer_server as vs
    with tempfile.TemporaryDirectory() as tmp:
        srv = os.path.join(tmp, 'srv'); rows = _mini_gtex(srv); old = (vs.HOME, vs.JOBS, G.catalog)
        try:
            vs.HOME = os.path.join(tmp, 'ws'); vs.JOBS = os.path.join(vs.HOME, 'jobs'); G.catalog = lambda: [dict(r) for r in rows]
            with _Server(srv):
                S = vs.Settings(); store = vs.ExprStore(S); assert not S.gtex
                # 先把 GTEx 目录设成“体验数据”那样的模拟版（官方文件名、内容不同）：下载不能往那里补
                sim = os.path.join(tmp, 'mini_GTEx'); os.makedirs(os.path.join(sim, 'meta')); os.makedirs(os.path.join(sim, 'counts'))
                for f in G.META_FILES: open(os.path.join(sim, 'meta', f), 'w').write('simulated')
                S.save(os.path.join(sim, 'counts'), os.path.join(sim, 'meta'))
                r = store.expr('Whole Blood', 'G1')
                assert r['error'] == 'need_download' and [f['file'] for f in r['files']] == [x['file'] for x in rows]
                assert r['counts_dir'] == os.path.join(vs.HOME, 'gtex_v10', 'counts') and r['files'][2]['dir'] == r['counts_dir']
                assert store.expr('Brain - Cortex', 'G1')['error'].startswith('tissue not found')
                # 批量复查：组织不在本机但在清单里 → 提交时记下要下载的组织，参数里用下载位置
                J = vs.Jobs.__new__(vs.Jobs); J.s, J.fetcher, J.q, J.cv, J.wlock = S, object(), [], th.Condition(), th.Lock()
                os.makedirs(os.path.join(vs.JOBS, 'job123456', 'in')); open(os.path.join(vs.JOBS, 'job123456', 'in', 'p0__a.tsv'), 'w').write('gene\tdir\nG1\t1\n')
                j = J.submit('job123456', 'batch', dict(papers=[dict(paper_id='A', gtex_tissue='Whole Blood', list_file='p0__a.tsv')]))
                assert j['fetch'] == ['Whole Blood'] and S.counts_dir == r['counts_dir'] and os.path.exists(os.path.join(vs.HOME, 'settings.json'))
                try: J.build_argv('job123456', 'batch', dict(papers=[dict(paper_id='A', gtex_tissue='Nope', list_file='p0__a.tsv')])); assert False
                except ValueError: pass
                FX = G.Fetcher(S.target, after=S.after_download); FX.ensure(['Whole Blood'], log=lambda *a, **k: None)
                assert S.gtex and S.tissues == ['Whole Blood'] and set(FX.state()['done']) == {x['file'] for x in rows}
                assert G.official_meta(S.meta_dir) and S.target() == (S.counts_dir, S.meta_dir)   # 官方表型文件所在的目录：以后补进这里
                e = store.expr('Whole Blood', 'G1'); assert len(e['age']) == 60 and len(e['expr']) == 60 and set(e['hardy']) <= {0, 1, 2, 3, 4}
                assert FX.request(['Whole Blood']) == []   # 已下好：不再下载
        finally:
            vs.HOME, vs.JOBS, G.catalog = old


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_'): f(); print('PASS', name, flush=True)
    print('ALL_FETCH_TESTS_PASSED')
