"""活人基准扩充 第 4 步（修订 bx-7）：不走 FTP，改用 GEO 网页下载接口（www.ncbi.nlm.nih.gov/geo/download）与 EBI HTTPS，3 个文件并行。
series matrix 只在 FTP 提供，故改用作者上传的补充文件（标准化或非标准化矩阵、逐样本计数包）；样本信息用已下载的样本描述（fields_raw）。
可断点续跑：已完成的文件跳过；失败重试 6 次。用法：python -I bx_dl2.py [输出目录]"""
import os, sys, time, urllib.request, urllib.parse, threading, queue
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'benchmarks', 'geo3')
UA = {'User-Agent': 'Mozilla/5.0 (research script)'}
W = 'https://www.ncbi.nlm.nih.gov/geo/download/?'
def gfile(gse, f): return (W + urllib.parse.urlencode(dict(acc=gse, format='file', file=f)), os.path.join(OUT, gse, f))
JOBS = [gfile('GSE161023', 'GSE161023_matrix_non_normalised.csv.gz'),
        (W + 'acc=GSE164641&format=file', os.path.join(OUT, 'GSE164641', 'GSE164641_RAW.tar')),
        (W + 'acc=GSE205725&format=file', os.path.join(OUT, 'GSE205725', 'GSE205725_RAW.tar')),
        gfile('GSE65907', 'GSE65907_non_normalized_28277probes.txt.gz'),
        gfile('GSE56045', 'GSE56045_non_normalized.txt.gz'),
        gfile('GSE53195', 'GSE53195_bsgs_non_norm.txt.gz'),
        gfile('GSE58137', 'GSE58137_Raw_279_samplesremoved.csv.gz'),
        gfile('GSE58137', 'GSE58137_Raw_119_samplesremoved.csv.gz'),
        gfile('GSE95674', 'GSE95674_normalized_matrix_adipose.txt.gz'),
        ('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6947&targ=self&view=data&form=text', os.path.join(OUT, 'platforms', 'GPL6947_full.txt')),
        ('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL10904&targ=self&view=data&form=text', os.path.join(OUT, 'platforms', 'GPL10904_full.txt')),
        ('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL10558&targ=self&view=data&form=text', os.path.join(OUT, 'platforms', 'GPL10558_full.txt')),
        ('https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/995/E-MTAB-8995/Files/E-MTAB-8995.sdrf.txt', os.path.join(OUT, 'E-MTAB-8995', 'E-MTAB-8995.sdrf.txt')),
        ('https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/995/E-MTAB-8995/Files/SIT_gene_TPMs.tsv', os.path.join(OUT, 'E-MTAB-8995', 'SIT_gene_TPMs.tsv'))]
lock = threading.Lock()
def log(*a):
    with lock: print(time.strftime('%H:%M:%S'), *a, flush=True)
def fetch(url, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 0: log('skip', os.path.basename(dest)); return True
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    for k in range(6):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r, open(dest + '.part', 'wb') as f:
                n = 0
                while True:
                    b = r.read(1 << 20)
                    if not b: break
                    f.write(b); n += len(b)
            if n == 0: raise RuntimeError('empty')
            os.replace(dest + '.part', dest); log('done', os.path.basename(dest), f'{n / 1e6:.1f} MB'); return True
        except Exception as e:
            log('retry', k + 1, os.path.basename(dest), str(e)[:80]); time.sleep(10 * (k + 1))
    log('FAILED', os.path.basename(dest)); return False
Q = queue.Queue()
for j in JOBS: Q.put(j)
res = []
def worker():
    while True:
        try: u, d = Q.get_nowait()
        except queue.Empty: return
        res.append(fetch(u, d))
T = [threading.Thread(target=worker) for _ in range(3)]
[t.start() for t in T]; [t.join() for t in T]
if all(res): open(os.path.join(OUT, 'DL2_DONE.txt'), 'w').write('done\n'); log('DL2_DONE')
else: log('SOME FAILED', res.count(False))
