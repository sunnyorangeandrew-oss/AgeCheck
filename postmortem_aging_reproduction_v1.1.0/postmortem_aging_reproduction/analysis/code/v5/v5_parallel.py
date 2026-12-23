#!/usr/bin/env python3
"""v5 A 部分并行运行（运行方式补充，2026-10-29）：同时启动 5 个组织的 v5_gtex.py（V5_ONLY）和 1 个泛组织进程（V5_PAN_ONLY），
每个进程限 4 个线程；全部结束后运行 v5_merge.py。计算与冻结版相同（各组织随机种子本来就单独设定）。用法：python -I v5_parallel.py"""
import os, sys, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__))
TIS = ['Muscle - Skeletal', 'Adipose - Subcutaneous', 'Skin - Not Sun Exposed (Suprapubic)', 'Whole Blood', 'Skin - Sun Exposed (Lower leg)']
base = dict(os.environ, OMP_NUM_THREADS='4', OPENBLAS_NUM_THREADS='4', MKL_NUM_THREADS='4')
procs = []
for i, t in enumerate(TIS + ['__PAN__']):
    env = dict(base); env.pop('V5_ONLY', None); env.pop('V5_PAN_ONLY', None)
    if t == '__PAN__': env['V5_PAN_ONLY'] = '1'
    else: env['V5_ONLY'] = t
    log = open(os.path.join(os.environ.get('V5_RES', os.path.join(os.path.dirname(os.path.dirname(HERE)), 'results_v5')), f'_log_{i}.txt'), 'w', encoding='utf-8')
    procs.append((t, subprocess.Popen([sys.executable, '-I', os.path.join(HERE, 'v5_gtex.py')], env=env, stdout=log, stderr=subprocess.STDOUT), log))
t0 = time.time()
for t, p, log in procs:
    rc = p.wait(); log.close(); print(f'{t}: rc={rc} ({(time.time() - t0) / 60:.1f} min)', flush=True)
    if rc != 0: sys.exit(f'{t} 失败，见日志')
sys.exit(subprocess.call([sys.executable, '-I', os.path.join(HERE, 'v5_merge.py')], env=base))
