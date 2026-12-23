"""活人基准扩充 第 4 步（修订 bx-8）：血液 4 份改从 EBI ArrayExpress 的 GEO 镜像（E-GEOD-）下载逐样本数据表与 SDRF。
逐样本表（GSMxxx_sample_table.txt）即 GEO 中作者提交的标准化值，与 series matrix 相同，符合 rules_benchmark_addition.md。
3 个并行；已完成的文件跳过；失败重试 6 次。用法：python -I bx_dl_ebi.py [输出目录]"""
import os, re, sys, json, time, threading, queue, urllib.request
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'benchmarks', 'geo3')
SETS = ['GSE58137', 'GSE53195', 'GSE56045', 'GSE65907']   # 全血两份优先（带宽受限时先拿到最关键的），细胞类型两份其后
UA = {'User-Agent': 'Mozilla/5.0 (research script)'}
lock = threading.Lock()
def log(*a):
    with lock: print(time.strftime('%H:%M:%S'), *a, flush=True)
def get(url, timeout=120):
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout).read()
Q = queue.Queue(); total = 0
for g in SETS:
    a = 'E-GEOD-' + g[3:]
    for k in range(5):
        try:
            base = json.loads(get(f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{a}/info'))['httpLink'] + '/Files/'
            files = sorted(set(re.findall(r'href="([^"?/][^"]*\.txt)"', get(base).decode('utf-8', 'replace'))))
            break
        except Exception as e:
            log('list retry', a, str(e)[:60]); time.sleep(10 * (k + 1))
    else: raise RuntimeError('cannot list ' + a)
    log(a, len(files), 'files')
    for f in files: Q.put((base + f, os.path.join(OUT, a, f))); total += 1
done = [0]; failed = []
def fetch(url, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 0: return True
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    for k in range(6):
        try:
            b = get(url, 300)
            if not b or b[:15].lower().startswith((b'<!doctype', b'<html')): raise RuntimeError('empty or html')
            open(dest + '.part', 'wb').write(b); os.replace(dest + '.part', dest); return True
        except Exception as e:
            time.sleep(10 * (k + 1)); err = e
    log('FAILED', os.path.basename(dest), str(err)[:60]); return False
def worker():
    while True:
        try: u, d = Q.get_nowait()
        except queue.Empty: return
        ok = fetch(u, d)
        with lock:
            done[0] += 1
            if not ok: failed.append(d)
            if done[0] % 200 == 0: print(time.strftime('%H:%M:%S'), 'progress', done[0], '/', total, flush=True)
T = [threading.Thread(target=worker) for _ in range(3)]
[t.start() for t in T]; [t.join() for t in T]
if not failed: open(os.path.join(OUT, 'EBI_DONE.txt'), 'w').write('done\n'); log('EBI_DONE', total)
else: log('FAILED files', len(failed), 'rerun to retry')
