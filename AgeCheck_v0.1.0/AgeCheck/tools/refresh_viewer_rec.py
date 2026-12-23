"""推荐规则或提示措辞修改后，只重算查看器结果库中的推荐字段：choice、why、rec_warnings、reasons。
这些字段只依赖已存的活人一致性（conc，重抽 200 次）、基准清单与两版比较，不必重读 GTEx 数据、不必重跑重抽。
写出修改前后对照表 viewer/data/rec_fix_changes.tsv，并重建 index.json。
用法：python -I tools/refresh_viewer_rec.py"""
import os, sys, json, glob
import numpy as np, pandas as pd
TOOL = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, TOOL); sys.path.insert(0, os.path.join(TOOL, 'tools'))
from agecheck import recommend
from build_viewer_db import clean, OUT, build_index

KEYS = ('choice', 'why', 'rec_warnings', 'reasons')


def main():
    rows = []
    for f in sorted(glob.glob(os.path.join(OUT, 'tissue', '*.json'))):
        J = json.load(open(f, encoding='utf-8'))
        conc = pd.DataFrame(J['conc']).astype({'lo95': float, 'hi95': float}) if J['conc'] else None
        bm = pd.DataFrame(J['benchmarks'], columns=['id', 'label', 'reliability', 'n', 'population', 'note'])
        cmp_res = dict(similarity=J['similarity'], sig_H1=J['sig_H1'], sig_H3=J['sig_H3'])
        rec = recommend.recommend(conc, bm, None, cmp_res)
        old = {k: J[k] for k in KEYS}
        J['choice'], J['why'], J['rec_warnings'], J['reasons'] = rec['choice'], rec['why'], rec['warnings'], rec['reasons']
        rows.append(dict(tissue=J['slug'], n_bench=len(J['benchmarks']), choice_old=old['choice'], choice_new=J['choice'],
                         why_same=old['why'] == J['why'], reasons_same=old['reasons'] == J['reasons'],
                         warn_old=' | '.join(old['rec_warnings']), warn_new=' | '.join(J['rec_warnings'])))
        json.dump(clean(J), open(f + '.part', 'w', encoding='utf-8'), ensure_ascii=False, separators=(',', ':'), allow_nan=False); os.replace(f + '.part', f)
    D = pd.DataFrame(rows); D.to_csv(os.path.join(OUT, 'rec_fix_changes.tsv'), sep='\t', index=False)
    ch = D[(D.choice_old != D.choice_new) | ~D.why_same | ~D.reasons_same | (D.warn_old != D.warn_new)]
    print(f'{len(D)} 个组织，推荐字段有变化的 {len(ch)} 个：', ', '.join(ch.tissue))
    build_index()


if __name__ == '__main__':
    main()
