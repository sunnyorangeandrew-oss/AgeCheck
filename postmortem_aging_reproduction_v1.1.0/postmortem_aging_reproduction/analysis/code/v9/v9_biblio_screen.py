#!/usr/bin/env python3
"""v9 S2：按题目与摘要的纳入判断（人工，2026-10-29，规则 S2）写入 v9_biblio_records.tsv。行号为 fetch 时的顺序（0 起）。"""
import os, sys
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import aging_config as C
F = os.path.join(C.PROJ, 'results_v9', 'v9_biblio_records.tsv')
ELIG = [0, 2, 3, 7, 12, 13, 15, 16, 19, 21, 25, 28, 29, 33, 35, 36, 39, 41, 42, 43, 45, 46, 48, 49, 51, 54, 56, 57, 58, 59, 65, 66, 67, 72, 74, 77, 79, 80, 81,
        83, 84, 87, 91, 93, 95, 98, 99, 101, 103, 104, 105, 106, 111, 113, 114, 115, 119, 120, 121, 122, 124, 125, 126, 127, 129, 130, 131, 133, 135, 138, 139]
WHY = {9: '组织学图像，非表达', 24: '端粒/组织学', 30: 'DNA 甲基化', 31: 'RNA 编辑', 123: 'RNA 编辑', 55: 'DNA 甲基化', 62: 'DNA 甲基化', 73: '嵌合染色体改变',
       118: '端粒长度', 109: 'eQTL × 年龄（遗传为主）', 63: '与 42 重复（预印本/期刊）', 68: '与 46 重复', 117: '与 105 重复', 22: '与 4 重复',
       71: '主数据为小鼠', 132: '主数据为小鼠', 128: 'GTEx 非主数据', 134: 'GTEx 只作对照', 112: 'DNA 甲基化', 52: '肿瘤', 75: '肿瘤', 34: 'GTEx 分析不涉及年龄', 8: '变异/eQTL',
       11: '血浆蛋白，GTEx 只用于定义器官富集蛋白', 10: '非 GTEx 数据', 20: '综述', 78: '不涉及年龄'}
R = pd.read_csv(F, sep='\t', dtype=str).fillna('')
R['eligible'] = ['1' if i in ELIG else '0' for i in range(len(R))]
R['reason'] = [('' if i in ELIG else WHY.get(i, '只用 GTEx 查表达 / eQTL / 肿瘤 / 年龄非分析对象')) for i in range(len(R))]
R.to_csv(F, sep='\t', index=False)
sys.stdout.reconfigure(encoding='utf-8'); print('纳入', (R.eligible == '1').sum(), '/', len(R), '；纳入且有 PMCID', ((R.eligible == '1') & (R.pmcid != '')).sum())
