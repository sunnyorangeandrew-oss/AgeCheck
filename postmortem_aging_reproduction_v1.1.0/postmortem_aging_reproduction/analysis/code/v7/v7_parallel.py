#!/usr/bin/env python3
"""v7 并行运行：每个组织一个进程（V7_ONLY），最多 V7_PROCS 个同时运行，全部完成后以 V7_MERGE=1 合并判定。
计算与 v7_published_studies.py 单进程完全相同（每个组织的自助法种子在组织内单独设定）。用法：python -I v7_parallel.py"""
import os, sys, glob, gzip, subprocess, time
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); META = os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_meta'); CNT = os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'gtex_v10_counts')
SA = pd.read_csv(os.path.join(META, 'GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt'), sep='\t', low_memory=False, usecols=['SAMPID', 'SMTSD']).drop_duplicates('SAMPID').set_index('SAMPID')
tis = []
for f in sorted(glob.glob(os.path.join(CNT, 'gene_reads_v10_*.gct.gz'))):
    with gzip.open(f, 'rt') as h: h.readline(); h.readline(); hdr = h.readline().rstrip('\n').split('\t')
    sid = [c for c in hdr if c.startswith('GTEX-')][:1]
    if sid and sid[0] in SA.index: tis.append(SA.at[sid[0], 'SMTSD'])
order = sorted(tis, key=lambda t: t not in ('Whole Blood', 'Muscle - Skeletal', 'Adipose - Subcutaneous', 'Skin - Not Sun Exposed (Suprapubic)'))   # 自助法组织先开始
NP = int(os.environ.get('V7_PROCS', '6')); run, logs = [], []
script = os.path.join(HERE, 'v7_published_studies.py')
# 修订 v7-1（冻结后，只改运行方式）：子进程输出按 utf-8 解码时容错（首轮因子进程的 GBK 报错信息使启动器崩溃，最后 6 个组织未启动）；
# V7_SKIP_DONE=1 时跳过已有非空结果的组织（计算是确定的，重算结果相同）。
RES = os.environ.get('V7_RES', os.path.join(os.path.dirname(os.path.dirname(HERE)), 'results_v7'))
slug = lambda s: s.replace(' - ', '_').replace(' (', '_').replace(')', '').replace(' ', '_')
if os.environ.get('V7_SKIP_DONE') == '1':
    order = [t for t in order if not (os.path.exists(os.path.join(RES, f'v7_pantissue__{slug(t)}.tsv')) and os.path.getsize(os.path.join(RES, f'v7_pantissue__{slug(t)}.tsv')) > 2)]
    print('待算组织：', order)
while order or run:
    while order and len(run) < NP:
        t = order.pop(0); env = dict(os.environ, V7_ONLY=t, PYTHONIOENCODING='utf-8')
        run.append((t, subprocess.Popen([sys.executable, '-I', script], env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, encoding='utf-8', errors='replace')))
    for t, p in list(run):
        if p.poll() is not None:
            out, err = p.communicate(); logs.append(f'{t}: rc={p.returncode} {(err or "")[-300:]}'); run.remove((t, p))
    time.sleep(2)
sys.stdout.reconfigure(encoding='utf-8'); print('\n'.join(l for l in logs if 'rc=0' not in l) or '全部组织 rc=0')
out = subprocess.run([sys.executable, '-I', script], env=dict(os.environ, V7_MERGE='1', PYTHONIOENCODING='utf-8'), capture_output=True, text=True, encoding='utf-8', errors='replace')
print(out.stdout, out.stderr[-1000:])

