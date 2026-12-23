r"""图形查看器的本地服务：只监听本机（127.0.0.1）。
- 静态文件：viewer/ 下的页面与预计算结果库；工作区（上传的数据与分析结果）挂在 /jobs/。
- /api/expr：某组织某基因的原始表达 × 年龄 × 死亡方式（需要本地 GTEx 文件；本机没有时返回 need_download 和要下载的文件大小）。
- /api/gtex/*：按需从 GTEx 官方下载 v10 文件（清单、开始、进度、取消），见 gtex_fetch.py。
- 界面内分析：上传文件 → 排队运行 run / living / batch（与命令行完全相同的代码）→ 报告与结果出现在“分析”页，批量复查结果自动进入“文献复查”页。
  一次只跑一个任务，日志逐行写入任务目录。
工作区（结果保存位置）按顺序取第一个能写入的：环境变量 AGECHECK_HOME；研究者在“分析”页指定的文件夹（记在 %APPDATA%\AgeCheck\workspace_location.txt）；
exe 旁边的 AgeCheck_workspace（打包版）或工具目录下的 workspace（源码版）；最后是 %LOCALAPPDATA%\AgeCheck\workspace（程序放在只读位置时）。"""
import os, sys, re, json, glob, time, threading, traceback, webbrowser, shutil
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler
from urllib.parse import urlparse, parse_qs, unquote
from collections import OrderedDict
import numpy as np, pandas as pd
from . import data, benchmarks, gtex_fetch
from .stats import counts_to_logcpm

FROZEN = getattr(sys, 'frozen', False)
BASE = sys._MEIPASS if FROZEN else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.join(BASE, 'viewer')
DEFAULT_HOME = os.path.join(os.path.dirname(sys.executable), 'AgeCheck_workspace') if FROZEN else os.path.join(BASE, 'workspace')
LOCATION_FILE = os.path.join(os.environ.get('APPDATA') or os.path.expanduser('~'), 'AgeCheck', 'workspace_location.txt')
FALLBACK_HOME = os.path.join(os.environ.get('LOCALAPPDATA') or os.path.expanduser('~'), 'AgeCheck', 'workspace')


def writable(d):
    """文件夹能否创建并写入（只读目录、未插入的移动硬盘、没有权限的位置都返回 False）"""
    try:
        os.makedirs(d, exist_ok=True); t = os.path.join(d, f'.agecheck_write_test_{os.getpid()}')
        with open(t, 'w') as f: f.write('ok')
        os.remove(t); return True
    except OSError:
        return False


def chosen_home():
    try:
        with open(LOCATION_FILE, encoding='utf-8') as f: return f.read().strip() or None
    except OSError:
        return None


def pick_home():
    """返回 (工作区, 说明)。说明不为空时表示没有用上首选位置，界面会提示"""
    env, chosen = os.environ.get('AGECHECK_HOME'), chosen_home()
    for d, src in ((env, 'env'), (chosen, 'chosen'), (DEFAULT_HOME, 'default'), (FALLBACK_HOME, 'fallback')):
        if d and writable(d):
            note = ''
            if src == 'fallback': note = 'default_readonly'
            if src in ('default', 'fallback') and chosen: note = 'chosen_unavailable'
            return os.path.abspath(d), note
    raise OSError(f'没有可写入的结果文件夹：{DEFAULT_HOME}、{FALLBACK_HOME} 都无法写入')


HOME, HOME_NOTE = pick_home()
JOBS = os.path.join(HOME, 'jobs')


def set_home(path, copy_existing=True):
    """把结果保存位置改到 path（重启后生效）。copy_existing 时把现有分析记录和 GTEx 设置复制过去，原文件不删除"""
    path = os.path.expandvars(os.path.expanduser((path or '').strip().strip('"')))
    if not path or not os.path.isabs(path): raise ValueError('请填写完整的文件夹路径，例如 D:\\AgeCheck结果')   # 空路径或相对路径会落到程序的当前目录，不接受
    path = os.path.abspath(path)
    if len(path) <= 3: raise ValueError('请选择一个具体的文件夹，不要直接用磁盘根目录')
    if not writable(path): raise ValueError(f'这个文件夹无法写入：{path}')
    copied = 0
    if copy_existing and os.path.normcase(path) != os.path.normcase(HOME):
        src_jobs = os.path.join(HOME, 'jobs')
        if os.path.isdir(src_jobs):
            for name in os.listdir(src_jobs):
                dst = os.path.join(path, 'jobs', name)
                if SAFE_ID.match(name) and not os.path.exists(dst): shutil.copytree(os.path.join(src_jobs, name), dst); copied += 1
        if os.path.exists(os.path.join(HOME, 'settings.json')) and not os.path.exists(os.path.join(path, 'settings.json')):
            shutil.copy2(os.path.join(HOME, 'settings.json'), path)
    os.makedirs(os.path.dirname(LOCATION_FILE), exist_ok=True)
    with open(LOCATION_FILE, 'w', encoding='utf-8') as f: f.write(path)
    return dict(ok=True, path=path, copied=copied, restart=os.path.normcase(path) != os.path.normcase(HOME))


def reset_home():
    try: os.remove(LOCATION_FILE)
    except OSError: pass
    return dict(ok=True, path=DEFAULT_HOME, restart=os.path.normcase(os.path.abspath(DEFAULT_HOME)) != os.path.normcase(HOME))
SAFE_ID = re.compile(r'^[A-Za-z0-9_-]{6,48}$')


def _clean(o):
    if isinstance(o, dict): return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [_clean(v) for v in o]
    if isinstance(o, (float, np.floating)): return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer): return int(o)
    return o


def _safe_name(n):
    n = os.path.basename(unquote(n)).strip().replace('\x00', '')
    n = re.sub(r'[<>:"/\\|?*]', '_', n)
    return n[:120] or 'file'


# ---------------- 设置（GTEx 目录） ----------------
class Settings:
    def __init__(self, counts_dir=None, meta_dir=None):
        os.makedirs(JOBS, exist_ok=True); self.f = os.path.join(HOME, 'settings.json')
        s = json.load(open(self.f, encoding='utf-8')) if os.path.exists(self.f) else {}
        self.counts_dir = counts_dir or s.get('counts_dir'); self.meta_dir = meta_dir or s.get('meta_dir'); self.tissues = []; self.files = {}; self.error = None
        self.check()

    def check(self):
        files, err = {}, None
        if self.counts_dir and self.meta_dir:
            try: files = data.gtex_tissues(self.counts_dir, self.meta_dir)
            except Exception as e: err = str(e)
            if not files and not err: err = 'no gene_reads_*.gct.gz files found'
        self.files, self.tissues, self.error = files, sorted(files), err
        return not self.error

    def target(self):
        """下载的文件放哪：研究者设的 GTEx 目录里是官方 v10 表型文件时，补进那里；
        没设，或那里是其他版本 / 体验数据的模拟版时，放工作区下的 gtex_v10/counts 与 gtex_v10/meta"""
        if self.counts_dir and self.meta_dir and gtex_fetch.official_meta(self.meta_dir): return self.counts_dir, self.meta_dir
        return os.path.join(HOME, 'gtex_v10', 'counts'), os.path.join(HOME, 'gtex_v10', 'meta')

    def adopt_target(self):
        """开始下载前：下载位置不是当前 GTEx 目录时，把它记为 GTEx 目录"""
        cd, md = self.target()
        if (cd, md) != (self.counts_dir, self.meta_dir): self.save(cd, md)

    def after_download(self, row):
        """每个文件下完：刷新可用组织；下的组织仍认不出来就报错（不让界面反复提示下载）"""
        self.check()
        if row['kind'] == 'counts' and row['tissue'] not in self.tissues:
            raise RuntimeError(f'{row["file"]} 已下载，但与样本信息目录 {self.meta_dir} 里的文件对不上（可能是其他版本）。请在“分析”页把 GTEx 目录清空后重试')

    def save(self, counts_dir, meta_dir):
        self.counts_dir, self.meta_dir = (counts_dir or '').strip().strip('"') or None, (meta_dir or '').strip().strip('"') or None
        ok = self.check()
        json.dump(dict(counts_dir=self.counts_dir, meta_dir=self.meta_dir), open(self.f, 'w', encoding='utf-8'), ensure_ascii=False)
        return ok

    @property
    def gtex(self): return bool(self.tissues)


# ---------------- 原始表达 ----------------
class ExprStore:
    """按组织缓存 log2 CPM（最多 2 个组织）"""
    def __init__(self, settings):
        self.s, self.cache, self.lock, self.key = settings, OrderedDict(), threading.Lock(), None

    def tissue(self, name):
        with self.lock:
            key = (self.s.counts_dir, self.s.meta_dir)
            if key != self.key: self.cache.clear(); self.meta = data.gtex_meta(self.s.meta_dir); self.key = key
            if name in self.cache: self.cache.move_to_end(name); return self.cache[name]
            SA, PH = self.meta
            X = pd.read_csv(self.s.files[name], sep='\t', skiprows=2); sym = X['Description'].astype(str)
            X = X.drop(columns=[c for c in ['id', 'Name', 'Description'] if c in X.columns]); X.index = sym
            sa = SA.reindex(X.columns); X = X.loc[:, (sa.SMAFRZE == 'RNASEQ').values]
            subj = pd.Series(['-'.join(c.split('-')[:2]) for c in X.columns], index=X.columns); X = X.loc[:, (~subj.duplicated()).values]
            subj = subj[X.columns]; ph = PH.reindex(subj.values)
            age = ph.AGE.astype(str).str[:2]; hardy = ph.DTHHRDY
            ok = (age.str.isdigit() & hardy.notna()).values; X = X.loc[:, ok]
            L = counts_to_logcpm(X.groupby(level=0).sum()); rng = np.random.default_rng(0)
            ent = dict(L=L, age=(age[ok].astype(int).values + 5 + rng.uniform(-4, 4, ok.sum())).round(1), hardy=hardy[ok].astype(int).values)
            self.cache[name] = ent
            while len(self.cache) > 2: self.cache.popitem(last=False)
            return ent

    def expr(self, name, gene):
        if name not in self.s.tissues:
            T = gtex_fetch.tissue_rows()
            if name not in T: return dict(error=f'tissue not found: {name}')
            cd, md = self.s.target(); rows = ([] if gtex_fetch.meta_present(md) else gtex_fetch.meta_rows()) + [T[name]]
            return dict(error='need_download', tissue=name, counts_dir=cd, meta_dir=md, source=gtex_fetch.base_url(),
                        files=[gtex_fetch.describe(r, cd, md) for r in rows])
        e = self.tissue(name)
        if gene not in e['L'].index: return dict(error=f'{gene}: not expressed / not found in {name}')
        return dict(tissue=name, gene=gene, age=e['age'].tolist(), hardy=e['hardy'].tolist(), expr=np.round(e['L'].loc[gene].values.astype(float), 3).tolist())


# ---------------- 任务队列 ----------------
class _ThreadOut:
    """按线程分流的 stdout：工作线程写入任务日志，其他线程照常输出"""
    def __init__(self, orig): self.orig, self.local = orig, threading.local()
    def write(self, s):
        f = getattr(self.local, 'f', None)
        if f: f.write(s); f.flush()
        elif self.orig: self.orig.write(s)
        return len(s)
    def flush(self):
        if self.orig: self.orig.flush()
    def isatty(self): return False


def _flag(argv, name, val):
    if val is None or val == '' or val == []: return
    argv.append(name)
    argv.extend(str(v) for v in val) if isinstance(val, list) else argv.append(str(val))


class Jobs:
    def __init__(self, settings, fetcher=None):
        self.s, self.fetcher, self.q, self.cv, self.wlock = settings, fetcher, [], threading.Condition(), threading.Lock()
        for f in glob.glob(os.path.join(JOBS, '*', 'job.json')):   # 上次退出时未完成的任务标为中断
            j = json.load(open(f, encoding='utf-8'))
            if j.get('status') in ('queued', 'running'): j['status'] = 'error'; j['error'] = 'interrupted (program closed)'; self._write(j)
        if not isinstance(sys.stdout, _ThreadOut): sys.stdout = _ThreadOut(sys.stdout); sys.stderr = _ThreadOut(sys.stderr)
        threading.Thread(target=self._worker, daemon=True).start()

    def dir(self, jid): return os.path.join(JOBS, jid)
    def _write(self, j):
        # Windows 上文件正被读时替换会被拒绝（PermissionError）。本程序内的读写共用一把锁；杀毒软件等外部程序占用时稍等重试
        p = os.path.join(self.dir(j['id']), 'job.json')
        with self.wlock:
            with open(p + '.tmp', 'w', encoding='utf-8') as f: json.dump(j, f, ensure_ascii=False)
            for k in range(50):
                try: os.replace(p + '.tmp', p); return
                except PermissionError:
                    if k == 49: raise
                    time.sleep(0.05)
    def _read(self, p):
        for k in range(20):
            try:
                with self.wlock, open(p, encoding='utf-8') as f: return json.load(f)   # 与写入共用一把锁，本程序内读写不会互相冲突
            except (PermissionError, ValueError):   # 正在被替换或刚写到一半，稍等再读
                if k == 19: raise
                time.sleep(0.05)
    def get(self, jid):
        p = os.path.join(self.dir(jid), 'job.json'); return self._read(p) if os.path.exists(p) else None
    def list(self):
        out = []
        for f in glob.glob(os.path.join(JOBS, '*', 'job.json')):
            try: out.append(self._read(f))
            except Exception: pass
        return sorted(out, key=lambda j: j.get('created', 0), reverse=True)

    def build_argv(self, jid, mode, o):
        """只接受白名单参数；文件参数必须是本任务 in/ 目录里已上传的文件"""
        d = self.dir(jid); ind = os.path.join(d, 'in'); out = os.path.join(d, 'out')
        def F(name, required=False):
            v = o.get(name)
            if not v:
                if required: raise ValueError(f'missing file: {name}')
                return None
            p = os.path.join(ind, _safe_name(v))
            if not os.path.exists(p): raise ValueError(f'file not uploaded: {v}')
            return p
        txt = lambda k: (str(o.get(k) or '').strip() or None)
        lst = lambda k: [str(x) for x in (o.get(k) or []) if str(x).strip()]
        raw = o.get('nboot'); nboot = None if raw in (None, '') else max(0, min(1000, int(raw)))   # 显式的 0 保留为 0（不重抽），缺省时 run/living 用 200、batch 用 0
        a = []
        if mode == 'run':
            a = ['run', '--counts', F('counts', True), '--samples', F('samples', True), '--tissue-label', txt('label') or 'my data', '--out', out, '--nboot', str(200 if nboot is None else nboot)]
            _flag(a, '--gtex-tissue', txt('gtex_tissue')); _flag(a, '--death-col', txt('death_col') or 'none')
            a += ['--tech-cols'] + lst('tech_cols')
            _flag(a, '--cat-covs', lst('cat_covs')); _flag(a, '--num-covs', lst('num_covs')); _flag(a, '--h4', lst('h4')); _flag(a, '--h5', lst('h5'))
            _flag(a, '--expr-type', txt('expr_type') if txt('expr_type') in ('counts', 'log', 'tpm') else None)
            _flag(a, '--published', F('published')); _flag(a, '--benchmark', F('benchmark'))
        elif mode == 'living':
            a = ['living', '--expr', F('expr', True), '--samples', F('samples', True), '--label', txt('label') or 'my living data', '--out', out, '--nboot', str(200 if nboot is None else nboot)]
            _flag(a, '--expr-type', txt('expr_type') if txt('expr_type') in ('counts', 'log', 'tpm') else None)
            _flag(a, '--cat-covs', lst('cat_covs')); _flag(a, '--num-covs', lst('num_covs'))
            if txt('gtex_tissue'):
                _flag(a, '--gtex-tissue', txt('gtex_tissue'))
                if self.s.gtex: a += ['--counts-dir', self.s.counts_dir, '--meta-dir', self.s.meta_dir]
        elif mode == 'batch':   # 本机没有的组织在任务开始时先从 GTEx 官方下载（界面上已列出要下载的文件和大小）
            rows = o.get('papers') or []
            if not rows: raise ValueError('no papers')
            P = []
            for r in rows:
                pid = re.sub(r'[^\w.\-]', '_', str(r.get('paper_id') or '').strip())[:60]
                if not pid or (r.get('gtex_tissue') not in self.s.tissues and r.get('gtex_tissue') not in gtex_fetch.tissue_rows()): raise ValueError(f'bad row: {r}')
                F_ = F_name = _safe_name(r.get('list_file') or '')
                if not os.path.exists(os.path.join(ind, F_)): raise ValueError(f'file not uploaded: {F_name}')
                P.append(dict(paper_id=pid, gtex_tissue=r['gtex_tissue'], list_file=F_))
            pf = os.path.join(ind, '_papers.tsv'); pd.DataFrame(P).to_csv(pf, sep='\t', index=False)
            cd, md = self.s.target()
            a = ['batch', '--papers', pf, '--counts-dir', cd, '--meta-dir', md, '--out', out, '--nboot', str(nboot or 0)]
        else: raise ValueError(f'unknown mode {mode}')
        return a

    def submit(self, jid, mode, opts):
        if not SAFE_ID.match(jid or ''): raise ValueError('bad job id')
        os.makedirs(os.path.join(self.dir(jid), 'in'), exist_ok=True)
        fetch = sorted({r['gtex_tissue'] for r in opts.get('papers') or [] if r.get('gtex_tissue') not in self.s.tissues}) if mode == 'batch' else []
        if fetch:
            if not self.fetcher: raise ValueError(f'no local GTEx files for: {fetch}')
            self.s.adopt_target()
        argv = self.build_argv(jid, mode, opts)
        j = dict(id=jid, mode=mode, label=opts.get('label') or (f'{len(opts.get("papers") or [])} papers' if mode == 'batch' else mode),
                 status='queued', created=time.time(), opts=opts, fetch=fetch, argv=[os.path.basename(x) if os.path.isabs(x) else x for x in argv])
        self._write(j)
        with self.cv: self.q.append((jid, argv)); self.cv.notify()
        return j

    def delete(self, jid):
        j = self.get(jid)
        if not j or j['status'] in ('queued', 'running'): return False
        shutil.rmtree(self.dir(jid), ignore_errors=True); return True

    def _worker(self):
        while True:
            with self.cv:
                while not self.q: self.cv.wait()
                jid, argv = self.q.pop(0)
            try: self._run(jid, argv)
            except Exception:   # 单个任务出任何意外都不能让后台线程退出，否则之后的任务会一直“排队中”
                traceback.print_exc()
                try:
                    j = self.get(jid) or dict(id=jid)
                    j.update(status='error', error='internal error, see agecheck.log', finished=time.time()); self._write(j)
                except Exception: traceback.print_exc()

    def _run(self, jid, argv):
        from . import cli
        j = self.get(jid)
        if not j: return
        j['status'] = 'running'; j['started'] = time.time(); self._write(j)
        logf = open(os.path.join(self.dir(jid), 'log.txt'), 'w', encoding='utf-8')
        sys.stdout.local.f = logf; sys.stderr.local.f = logf
        try:
            benchmarks._EXTRA.clear()
            print('agecheck ' + ' '.join(j['argv']) + '\n', flush=True)
            if j.get('fetch'): self.fetcher.ensure(j['fetch']); print(flush=True)
            cli.main(argv); j['status'] = 'done'
        except SystemExit as e:
            j['status'] = 'done' if not e.code else 'error'; j['error'] = None if not e.code else f'argument error ({e.code})'
        except Exception as e:
            traceback.print_exc(file=logf); j['status'] = 'error'; j['error'] = str(e)
        finally:
            sys.stdout.local.f = None; sys.stderr.local.f = None; logf.close(); benchmarks._EXTRA.clear()
        j['finished'] = time.time(); od = os.path.join(self.dir(jid), 'out')
        j['outputs'] = sorted(os.path.relpath(p, od).replace('\\', '/') for p in glob.glob(os.path.join(od, '**', '*'), recursive=True) if os.path.isfile(p)) if os.path.isdir(od) else []
        self._write(j)


def papers_from(dirs):
    """读批量复查结果（batch_summary.tsv + flipped__*.tsv）"""
    out = []
    for d, src in dirs:
        f = os.path.join(d, 'batch_summary.tsv')
        if not os.path.exists(f): continue
        P = pd.read_csv(f, sep='\t')
        for r in P.to_dict('records'):
            ff = os.path.join(d, f'flipped__{r["paper_id"]}__{str(r["gtex_tissue"]).replace(" ", "_")}.tsv')
            r['flipped_genes'] = pd.read_csv(ff, sep='\t').gene.tolist()[:5000] if os.path.exists(ff) else []
            r['source'] = src; out.append(_clean(r))
    return out


# ---------------- HTTP ----------------
def serve(port=8765, counts_dir=None, meta_dir=None, open_browser=True, block=True):
    """启动本地服务。block=False 时在后台线程中服务并立即返回网址（桌面窗口版用）"""
    S = Settings(counts_dir, meta_dir); store = ExprStore(S); FX = gtex_fetch.Fetcher(S.target, after=S.after_download); J = Jobs(S, FX)

    def gtex_catalog():
        cd, md = S.target(); have = set(S.tissues)
        return dict(source=gtex_fetch.base_url(), counts_dir=cd, meta_dir=md, meta_present=gtex_fetch.meta_present(md),
                    meta=[gtex_fetch.describe(r, cd, md) for r in gtex_fetch.meta_rows()],
                    tissues=[dict(gtex_fetch.describe(r, cd, md), local=t in have) for t, r in sorted(gtex_fetch.tissue_rows().items())],
                    state=FX.state())

    class H(SimpleHTTPRequestHandler):
        def __init__(self, *a, **k): super().__init__(*a, directory=ROOT, **k)
        def log_message(self, *a): pass
        def end_headers(self): self.send_header('Cache-Control', 'no-cache'); super().end_headers()

        def _json(self, body, code=200):
            b = json.dumps(_clean(body), ensure_ascii=False).encode('utf-8')
            self.send_response(code); self.send_header('Content-Type', 'application/json; charset=utf-8'); self.send_header('Content-Length', str(len(b))); self.end_headers(); self.wfile.write(b)

        def _local_only(self):
            # 只接受本机页面发来的写请求，防止其他网站借浏览器向本服务提交
            host = (self.headers.get('Host') or '').split(':')[0]; orig = self.headers.get('Origin')
            ok = host in ('127.0.0.1', 'localhost') and (not orig or re.match(r'^https?://(127\.0\.0\.1|localhost)(:\d+)?$', orig))
            if not ok: self._json(dict(error='forbidden'), 403)
            return ok

        def translate_path(self, path):
            p = urlparse(path).path
            if p.startswith('/jobs/'):
                rel = os.path.normpath(unquote(p[len('/jobs/'):])).lstrip('\\/')
                full = os.path.abspath(os.path.join(JOBS, rel))
                return full if full.startswith(os.path.abspath(JOBS)) else os.path.join(JOBS, '__nope__')
            return super().translate_path(path)

        def do_GET(self):
            u = urlparse(self.path); q = parse_qs(u.query); g = lambda k: q.get(k, [''])[0]
            try:
                if u.path == '/api/expr':
                    body = store.expr(g('tissue'), g('gene')); return self._json(body, 404 if body.get('error') == 'no_data' else 200)
                if u.path == '/api/status':
                    return self._json(dict(gtex=S.gtex, counts_dir=S.counts_dir, meta_dir=S.meta_dir, error=S.error, tissues=S.tissues, home=HOME, home_note=HOME_NOTE, home_default=os.path.abspath(DEFAULT_HOME), home_chosen=chosen_home(), env_home=bool(os.environ.get('AGECHECK_HOME')), frozen=FROZEN))
                if u.path == '/api/jobs': return self._json(J.list())
                if u.path == '/api/gtex/catalog': return self._json(gtex_catalog())
                if u.path == '/api/gtex/progress': return self._json(dict(FX.state(), tissues=S.tissues))
                if u.path == '/api/job':
                    j = J.get(g('id'))
                    if not j: return self._json(dict(error='not found'), 404)
                    lf = os.path.join(J.dir(j['id']), 'log.txt')
                    j['log'] = open(lf, encoding='utf-8', errors='replace').read()[-20000:] if os.path.exists(lf) else ''
                    return self._json(j)
                if u.path == '/api/papers':
                    dirs = [(os.path.join(J.dir(j['id']), 'out'), j.get('label') or j['id']) for j in J.list() if j['mode'] == 'batch' and j['status'] == 'done']
                    dirs += [(d, os.path.basename(d)) for d in glob.glob(os.path.join(ROOT, 'papers', '*'))]
                    return self._json(papers_from(dirs))
            except Exception as e:
                return self._json(dict(error=str(e)), 500)
            return super().do_GET()

        def do_POST(self):
            if not self._local_only(): return
            u = urlparse(self.path); q = parse_qs(u.query); g = lambda k: q.get(k, [''])[0]
            n = int(self.headers.get('Content-Length') or 0)
            try:
                if u.path == '/api/upload':
                    jid = g('job')
                    if not SAFE_ID.match(jid): return self._json(dict(error='bad job id'), 400)
                    d = os.path.join(J.dir(jid), 'in'); os.makedirs(d, exist_ok=True); name = _safe_name(g('name'))
                    if os.path.exists(os.path.join(d, name)): return self._json(dict(error=f'file already uploaded in this job: {name}'), 409)   # 同一任务内不覆盖，防止两份同名文件静默串用
                    with open(os.path.join(d, name), 'wb') as f:
                        left = n
                        while left > 0:
                            b = self.rfile.read(min(1 << 20, left))
                            if not b: break
                            f.write(b); left -= len(b)
                    return self._json(dict(ok=True, name=name, bytes=n))
                body = json.loads(self.rfile.read(n).decode('utf-8') or '{}')
                if u.path == '/api/run': return self._json(J.submit(body.get('job'), body.get('mode'), body.get('opts') or {}))
                if u.path == '/api/settings':
                    ok = S.save(body.get('counts_dir'), body.get('meta_dir'))
                    return self._json(dict(ok=ok, gtex=S.gtex, error=S.error, tissues=S.tissues))
                if u.path == '/api/gtex/fetch':
                    tissues = [t for t in body.get('tissues') or [] if t not in S.tissues]
                    S.adopt_target(); rows = FX.request(tissues)
                    return self._json(dict(ok=True, files=[r['file'] for r in rows], state=FX.state()))
                if u.path == '/api/gtex/cancel': FX.cancel(); return self._json(dict(ok=True, state=FX.state()))
                if u.path == '/api/home':
                    return self._json(reset_home() if body.get('reset') else set_home(body.get('path'), bool(body.get('copy', True))))
                if u.path == '/api/job/delete': return self._json(dict(ok=J.delete(body.get('id', ''))))
                if u.path == '/api/open':   # 在资源管理器中打开任务的结果目录
                    jid = body.get('id', '')
                    if body.get('home') and os.name == 'nt': os.startfile(HOME); return self._json(dict(ok=True))
                    if SAFE_ID.match(jid) and os.path.isdir(J.dir(jid)) and os.name == 'nt': os.startfile(J.dir(jid))
                    return self._json(dict(ok=True))
            except ValueError as e:
                return self._json(dict(error=str(e)), 400)
            except Exception as e:
                return self._json(dict(error=str(e)), 500)
            return self._json(dict(error='not found'), 404)

    if not os.path.exists(os.path.join(ROOT, 'data', 'index.json')):
        print('还没有预计算结果：先运行 python -I tools/build_viewer_db.py --counts-dir ... --meta-dir ...')
    httpd = None
    for p in range(port, port + 20):   # 端口被占用时顺延
        try: httpd = ThreadingHTTPServer(('127.0.0.1', p), H); port = p; break
        except OSError: continue
    if httpd is None: raise OSError('no free port')
    url = f'http://127.0.0.1:{port}/'
    print(f'AgeCheck 查看器：{url}（关闭本窗口或按 Ctrl+C 退出）', flush=True)
    print(f'工作区：{HOME}' + ('' if S.gtex else '；未设置 GTEx 目录，可在“分析”页设置'), flush=True)
    if open_browser: threading.Timer(0.8, lambda: webbrowser.open(url)).start()
    if not block:
        threading.Thread(target=httpd.serve_forever, daemon=True).start(); return url
    try: httpd.serve_forever()
    except KeyboardInterrupt: pass
