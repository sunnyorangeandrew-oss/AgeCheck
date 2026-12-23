"""按需从 GTEx 官方公开存储下载 v10 文件（不用登录）：两个表型文件 + 各组织的计数文件。
- 清单 gtex_v10_files.py 固定了每个文件的大小和 MD5（取自官方存储，与课题分析用的文件逐一核对过）；
  下载先写到 .part，断了下次接着下，下完核对 MD5 再改名，核对不过就删掉重下。
- 只下载、不上传；走系统代理设置（urllib 自动读取 Windows 的代理设置和 HTTPS_PROXY 环境变量）。
- 环境变量 AGECHECK_GTEX_URL 可换成镜像地址（目录结构须与官方相同：<地址>/bulk-gex/v10/... 与 <地址>/annotations/v10/...）。"""
import os, glob, time, base64, hashlib, threading, urllib.request, urllib.error, http.client

BUCKET = 'adult-gtex'
COUNTS_PREFIX = 'bulk-gex/v10/rna-seq/counts-by-tissue/'
META_PREFIX = 'annotations/v10/metadata-files/'
META_FILES = ('GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt', 'GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt')
OFFICIAL = f'https://storage.googleapis.com/{BUCKET}/'
UA = 'AgeCheck/0.1 (GTEx v10 public files)'


class Cancelled(Exception):
    pass


class DownloadError(Exception):
    pass


def base_url():
    return (os.environ.get('AGECHECK_GTEX_URL') or OFFICIAL).rstrip('/') + '/'


def catalog():
    """[{kind, tissue, file, bytes, md5}]；kind 为 meta 或 counts"""
    from .gtex_v10_files import FILES
    return [dict(kind=k, tissue=t, file=f, bytes=b, md5=m) for k, t, f, b, m in FILES]


def meta_rows(): return [r for r in catalog() if r['kind'] == 'meta']
def tissue_rows(): return {r['tissue']: r for r in catalog() if r['kind'] == 'counts'}


def url(row):
    return base_url() + (META_PREFIX if row['kind'] == 'meta' else COUNTS_PREFIX) + row['file']


def dest(row, counts_dir, meta_dir):
    return os.path.join(meta_dir if row['kind'] == 'meta' else counts_dir, row['file'])


def describe(row, counts_dir, meta_dir):
    """给界面看的一行：文件、大小、下载地址、保存到哪个文件夹"""
    return dict(row, url=url(row), dir=os.path.dirname(dest(row, counts_dir, meta_dir)))


def meta_present(meta_dir):
    """表型目录里两个文件都在（文件名与 data.gtex_meta 的查找规则一致，不限版本）"""
    return bool(meta_dir) and all(glob.glob(os.path.join(meta_dir, f'*{k}*.txt')) for k in ('SampleAttributesDS', 'SubjectPhenotypesDS'))


def official_meta(meta_dir):
    """表型目录里放的是 GTEx 官方 v10 的两个文件（按文件名和大小判断）。
    不是时（其他版本、体验数据里的模拟版）下载的 v10 计数文件和它对不上，不能往那里补"""
    return bool(meta_dir) and all(os.path.isfile(p) and os.path.getsize(p) == r['bytes'] for r in meta_rows() for p in [os.path.join(meta_dir, r['file'])])


def md5_b64(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return base64.b64encode(h.digest()).decode()


def manual_hint(rows, counts_dir, meta_dir):
    """下载失败时告诉研究者怎么手动下：每个文件的地址和该放的文件夹"""
    return '\n'.join(f'{url(r)}  →  {os.path.dirname(dest(r, counts_dir, meta_dir))}' for r in rows)


def download(row, counts_dir, meta_dir, progress=None, cancel=None, timeout=60, retries=4):
    """下载一个文件到目标文件夹。已存在且 MD5 正确就跳过。progress(已下字节, 总字节)；cancel() 返回 True 时中止（保留 .part 以便续传）"""
    target = dest(row, counts_dir, meta_dir); part = target + '.part'; size = row['bytes']
    os.makedirs(os.path.dirname(target), exist_ok=True)
    if os.path.exists(target):
        if md5_b64(target) == row['md5']: return target
        raise DownloadError(f'{target} 已存在但与 GTEx 官方文件不一致，请先移走或删除它')
    err = None
    for k in range(retries):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if have > size: os.remove(part); have = 0
        if have < size:
            req = urllib.request.Request(url(row), headers={'User-Agent': UA, **({'Range': f'bytes={have}-'} if have else {})})
            try:
                with urllib.request.urlopen(req, timeout=timeout) as r:
                    if have and r.status != 206: have = 0   # 服务器不支持续传，从头下
                    with open(part, 'ab' if have else 'wb') as f:
                        while True:
                            if cancel and cancel(): raise Cancelled()
                            b = r.read(1 << 20)
                            if not b: break
                            f.write(b); have += len(b)
                            if progress: progress(have, size)
            except Cancelled:
                raise
            except urllib.error.HTTPError as e:
                if e.code in (403, 404): raise DownloadError(f'HTTP {e.code}')
                err = e; time.sleep(min(2 ** k, 8)); continue
            except (urllib.error.URLError, http.client.HTTPException, OSError) as e:
                err = e; time.sleep(min(2 ** k, 8)); continue
            if have < size: err = DownloadError(f'连接中断（{have}/{size} 字节）'); continue
        if md5_b64(part) == row['md5']:
            os.replace(part, target); return target
        os.remove(part); err = DownloadError('MD5 与 GTEx 官方不一致')
    raise DownloadError(f'{row["file"]} 下载失败：{getattr(err, "reason", None) or err}')


class Fetcher:
    """后台下载队列（界面用）：一次下一个文件，界面轮询 state()；分析任务用 ensure() 等待所需文件下完。
    target() 返回 (计数目录, 表型目录)；after(row) 在每个文件下完后调用（刷新可用组织）。"""
    def __init__(self, target, after=None):
        self.target, self.after = target, after
        self.cv = threading.Condition(); self.queue = []; self.cur = None; self.status = {}; self.errors = {}; self._cancel = False
        threading.Thread(target=self._worker, daemon=True).start()

    def plan(self, tissues):
        """要下载的文件：缺表型文件时先下表型，再下各组织；已在本机的组织由调用方排除"""
        cd, md = self.target(); T = tissue_rows(); rows = [] if meta_present(md) else meta_rows()
        for t in tissues:
            if t not in T: raise ValueError(f'GTEx v10 没有这个组织：{t}')
            if not os.path.exists(dest(T[t], cd, md)): rows.append(T[t])
        return rows

    def request(self, tissues):
        rows = self.plan(tissues)
        with self.cv:
            self._cancel = False
            for r in rows:
                if self.status.get(r['file']) in ('queued', 'running'): continue
                self.status[r['file']] = 'queued'; self.errors.pop(r['file'], None); self.queue.append(r)
            self.cv.notify_all()
        return rows

    def ensure(self, tissues, log=print):
        """下载并等待；任何一个失败就报错（附手动下载地址）"""
        rows = self.request(tissues)
        if not rows: return
        cd, md = self.target()
        log(f'从 GTEx 官方下载 {len(rows)} 个文件，共 {sum(r["bytes"] for r in rows) / 1048576:.1f} MB → {os.path.dirname(cd)}', flush=True)
        last = 0
        with self.cv:
            while any(self.status.get(r['file']) in ('queued', 'running') for r in rows):
                self.cv.wait(2)
                if self.cur and time.time() - last > 5:
                    last = time.time(); log(f'  {self.cur["file"]}：{self.cur["done"] / 1048576:.1f} / {self.cur["bytes"] / 1048576:.1f} MB', flush=True)
            bad = {r['file']: self.errors.get(r['file'], self.status.get(r['file'])) for r in rows if self.status.get(r['file']) != 'done'}
        if bad:
            raise DownloadError('GTEx 文件下载失败：' + '；'.join(f'{k}：{v}' for k, v in bad.items()) +
                                '\n可以用浏览器手动下载，放到对应文件夹后重新运行：\n' + manual_hint(rows, cd, md))
        log('下载完成，MD5 全部核对无误', flush=True)

    def cancel(self):
        with self.cv:
            self._cancel = True
            for r in self.queue: self.status[r['file']] = 'cancelled'
            self.queue.clear(); self.cv.notify_all()

    def state(self):
        with self.cv:
            return dict(active=bool(self.cur or self.queue), current=dict(self.cur) if self.cur else None,
                        queue=[dict(file=r['file'], tissue=r['tissue'], bytes=r['bytes']) for r in self.queue],
                        errors=dict(self.errors), done=[f for f, s in self.status.items() if s == 'done'], source=base_url())

    def _worker(self):
        while True:
            with self.cv:
                while not self.queue: self.cv.wait()
                row = self.queue.pop(0); self.cur = dict(row, done=0); self.status[row['file']] = 'running'
            cd, md = self.target()
            def prog(d, n):
                with self.cv: self.cur['done'] = d
            try:
                download(row, cd, md, progress=prog, cancel=lambda: self._cancel)
                st, msg = 'done', None
            except Cancelled:
                st, msg = 'cancelled', 'cancelled'
            except Exception as e:
                st, msg = 'error', f'{e}'
            if st == 'done' and self.after:
                try: self.after(row)
                except Exception as e: st, msg = 'error', f'{e}'
            with self.cv:
                self.status[row['file']] = st; self.cur = None
                if msg and st != 'cancelled': self.errors[row['file']] = msg
                if st == 'error' and row['kind'] == 'meta':   # 表型文件下不来，后面的组织也用不了
                    for r in self.queue: self.status[r['file']] = 'error'; self.errors[r['file']] = '表型文件下载失败'
                    self.queue.clear()
                self.cv.notify_all()
