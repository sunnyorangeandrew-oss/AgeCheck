#!/usr/bin/env python3
"""v5 A 部分并行运行后的合并：读入各组织的 A_concordance__*.tsv 与泛组织结果，按冻结规则（与 v5_gtex.py 中 verdict 相同）判定，
写出 A_concordance.tsv、A_summary.txt、_sha256.txt。用法：python -I v5_merge.py"""
import os, sys, glob, hashlib
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import aging_config as C
RES = os.environ.get('V5_RES', os.path.join(C.PROJ, 'results_v5'))
MAIN4 = ['Muscle - Skeletal', 'Adipose - Subcutaneous', 'Skin - Not Sun Exposed (Suprapubic)', 'Whole Blood']
ORDER = MAIN4 + ['Skin - Sun Exposed (Lower leg)']
R = pd.concat([pd.read_csv(f, sep='\t') for f in glob.glob(os.path.join(RES, 'A_concordance__*.tsv'))], ignore_index=True)
R['_o'] = R.tissue.map({t: i for i, t in enumerate(ORDER)}); R['_h'] = R.handling.str[1:].astype(int)
R = R.sort_values(['_o', '_h'], kind='stable').drop(columns=['_o', '_h']).reset_index(drop=True)
R.to_csv(os.path.join(RES, 'A_concordance.tsv'), sep='\t', index=False)
slug = lambda s: ''.join(ch if ch.isalnum() else '_' for ch in s)
TXT = []
for t in ORDER:
    fs = [f for f in glob.glob(os.path.join(RES, 'A_summary__*.txt')) if not f.endswith('pantissue.txt')]
    for f in fs:
        for l in open(f, encoding='utf-8').read().splitlines():
            if l.startswith(f'[A] {t}（'): TXT.append(l)
lab3 = {t: R[(R.tissue == t) & (R.handling == 'H3')].label.iat[0] for t in MAIN4 if ((R.tissue == t) & (R.handling == 'H3')).any()}
nimp, nwor = sum(v == '改善' for v in lab3.values()), sum(v == '变差' for v in lab3.values())
overall = '支持' if (nimp >= 3 and nwor == 0) else ('不支持' if (nimp <= 1 or nwor >= 2) else '部分支持')
TXT += [f"【A-1 总判定】H3 对 H1：{lab3} → {overall}", '【A-2】H6 对 H1：' + str({t: R[(R.tissue == t) & (R.handling == 'H6')].label.iat[0] for t in lab3})]
pf = os.path.join(RES, 'A_summary__pantissue.txt')
if os.path.exists(pf): TXT += [l for l in open(pf, encoding='utf-8').read().splitlines() if l.startswith('[泛组织]')]
open(os.path.join(RES, 'A_summary.txt'), 'w', encoding='utf-8').write('\n'.join(TXT) + '\n')
sha = [f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {os.path.basename(f)}" for f in sorted(glob.glob(os.path.join(RES, '*'))) if not f.endswith('_sha256.txt')]
open(os.path.join(RES, '_sha256.txt'), 'w', encoding='utf-8').write('\n'.join(sha) + '\n')
sys.stdout.reconfigure(encoding='utf-8', errors='replace'); print('\n'.join(TXT))
