"""自由度修正后，只更新查看器结果库中依赖 p 值的字段：q（H1/H3 的 FDR）、flip、sig_H1、sig_H3、flipped。
年龄 t、活人一致性（重抽 200 次）不依赖自由度，原样保留，不必重跑约 1 小时的重抽。
同时写出修正前后对照表 viewer/data/df_fix_changes.tsv。
用法：python -I tools/refresh_viewer_q.py --counts-dir D --meta-dir M"""
import os, sys, json, glob, argparse, time
import numpy as np, pandas as pd
TOOL = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, TOOL); sys.path.insert(0, os.path.join(TOOL, 'tools'))
from agecheck import data, core
from build_viewer_db import clean, r2, slug, OUT


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--counts-dir', required=True); ap.add_argument('--meta-dir', required=True); a = ap.parse_args()
    tissues = sorted(data.gtex_tissues(a.counts_dir, a.meta_dir)); rows = []; t0 = time.time()
    for i, t in enumerate(tissues):
        f = os.path.join(OUT, 'tissue', slug(t) + '.json')
        if not os.path.exists(f): print('skip (no json)', t, flush=True); continue
        J = json.load(open(f, encoding='utf-8'))
        # 读盘偶有不完整（曾出现两组织空结果）：不一致时重读，最多 3 次；仍不一致则跳过并记录，不覆盖结果库
        for attempt in range(3):
            Y, genes, m = data.load_gtex(t, a.counts_dir, a.meta_dir)
            full = core.handling_t(Y, m); T = core.gene_table(full, genes, len(m)); c = core.compare(T)
            if T.index.tolist() == J['genes'] and len(m) == J['n']: break
            print(f'  {t}: 第 {attempt + 1} 次读取不一致（基因 {len(T)} vs {len(J["genes"])}，供者 {len(m)} vs {J["n"]}），重读', flush=True)
        else:
            rows.append(dict(tissue=t, n=J['n'], note='三次读取均与结果库不一致，未更新')); continue
        rows.append(dict(tissue=t, n=len(m), df_H1=full.df['H1'], df_H3=full.df['H3'], sig_H1_old=J['sig_H1'], sig_H1_new=c['sig_H1'],
                         sig_H3_old=J['sig_H3'], sig_H3_new=c['sig_H3'], flipped_old=J['flipped'], flipped_new=c['flipped']))
        J['q'] = {k: r2(T[f'q_{k}'].values, 4) for k in ('H1', 'H3')}; J['flip'] = [int(x) for x in T.flipped_by_H3.values]
        J['sig_H1'], J['sig_H3'], J['flipped'] = c['sig_H1'], c['sig_H3'], c['flipped']
        J['df'] = {k: int(v) for k, v in full.df.items()}
        json.dump(clean(J), open(f + '.part', 'w', encoding='utf-8'), ensure_ascii=False, separators=(',', ':'), allow_nan=False); os.replace(f + '.part', f)
        print(f'[{i + 1}/{len(tissues)}] {t}: H3 {rows[-1]["sig_H3_old"]}→{c["sig_H3"]}  flipped {rows[-1]["flipped_old"]}→{c["flipped"]}  {time.time() - t0:.0f}s', flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, 'df_fix_changes.tsv'), sep='\t', index=False)
    print('done', len(rows))


if __name__ == '__main__':
    main()
