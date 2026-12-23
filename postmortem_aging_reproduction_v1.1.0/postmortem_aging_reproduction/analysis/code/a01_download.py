#!/usr/bin/env python3
"""衰老分析 a01：下载全部数据（冻结之后才运行）。新队列 → data/<GSE>/；发现队列 → data/discovery/<GSE>/。
只下载，不解析表达值。已存在的文件跳过。用法：python -I a01_download.py"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import aging_config as C
sys.path.insert(0, C.COMMON)
import geo
from aging_cohorts import NEW, DISCOVERY
log = []
def note(s): log.append(s); print(s, flush=True)

for name, (role, how, _) in NEW.items():
    try:
        paths = geo.download_series(name, C.DATA)                       # 系列矩阵（芯片含表达值；RNA-seq 只有样本信息）
        if how[0] == 'counts':
            for fn in how[1].split('|'): geo.download_suppl(name, '^' + fn.replace('.', r'\.') + '$', C.DATA)
        elif how[0] == 'tarcounts':
            geo.download_suppl(name, r'_RAW\.tar$', C.DATA)
        note(f'{name}: 完成 ({len(paths)} 个系列矩阵)')
    except Exception as e:
        note(f'{name}: 失败 {e}')
# 发现队列：与配套项目 的 01_download.py 相同的文件
T1KIND = {'GSE202295': 'counts:GSE202295_gene_counts', 'GSE164471': 'gestalt', 'GTEx': 'gtex'}
for name in DISCOVERY:
    try:
        k = T1KIND.get(name, 'series')
        if k == 'gtex':
            miss = [p for p in C.GTEX.values() if not os.path.exists(p)]
            if miss: raise RuntimeError(f'本机 GTEx 文件缺失 {miss}')
        elif k == 'gestalt':
            geo.download_series('GSE164471', C.DISC_DATA); geo.download_suppl('GSE164471', r'ENSG_counts_annotated', C.DISC_DATA)
        else:
            geo.download_series(name, C.DISC_DATA)
            if k.startswith('counts:'): geo.download_suppl(name, k.split(':', 1)[1], C.DISC_DATA)
        note(f'{name} (发现集): 完成')
    except Exception as e:
        note(f'{name} (发现集): 失败 {e}')
try:
    geo.fetch(C.GTF_URL, C.GTF); note('Ensembl 112 GTF: 完成')
except Exception as e:
    note(f'Ensembl 112 GTF: 失败 {e}')
os.makedirs(C.RES, exist_ok=True)
open(os.path.join(C.RES, 'a01_download_log.txt'), 'w', encoding='utf-8').write('\n'.join(log) + '\n')
