import pandas as pd, numpy as np, glob, sys, os
root, tool = sys.argv[1], sys.argv[2]
sys.path.insert(0, tool)
from agecheck import benchmarks
G = pd.read_csv(glob.glob(root + '/batch09_*/files/*/11_旧545组_H1H2全部方向变化.tsv.gz')[0], sep='\t', compression='gzip', low_memory=False)
H = pd.read_csv(glob.glob(root + '/batch10_*/files/*/03_作者来源已核且高覆盖_初筛组_最终.tsv')[0], sep='\t', low_memory=False)
ADJ = {'36777183', '37884865', '31560156', '34732773', '42056282', '41460210', '37211563', '33397975'}
H['p'] = H.pmid.astype(str).str.split('.').str[0]
keep = set(H[~H.p.isin(ADJ)].group_id)                     # 高覆盖组，且原作者模型未校正 Hardy
G = G[G.group_id.isin(keep)].copy(); G['p'] = G.pmid.astype(str).str.split('.').str[0]; G['author_direction'] = np.sign(G.author_direction)
lost = G[np.sign(G.H1_t) == G.author_direction]
lost = lost[np.sign(lost.H2_t) == -lost.author_direction]   # 原 H1 同作者，加入 Hardy 后反向
print('高覆盖且原模型未校正 Hardy 的组：', len(keep), '组', H[~H.p.isin(ADJ)].p.nunique(), '篇')
print('加入死亡方式后与作者方向相反的（基因×组织 记录）：', len(lost))
for th in (2, 3, 4, 5):
    s = lost[lost.H2_t.abs() >= th]
    print(f'  其中反向后 |t|≥{th}：{len(s)} 条，涉及 {s.p.nunique()} 篇、{s.gene.nunique()} 个不同基因')
s3 = lost[lost.H2_t.abs() >= 3]
print('\n按论文（反向后 |t|≥3）：'); print(s3.groupby('p').agg(记录=('gene', 'size'), 基因=('gene', 'nunique'), 组织=('tissue', 'nunique')).sort_values('记录', ascending=False).to_string())
# 活人裁判：有活人基准的组织
M = benchmarks.manifest(); rel = M[M.reliability.isin(['高', '中'])]
rows = []
for r in rel.itertuples():
    z = benchmarks.load(r._asdict())
    for t in str(r.gtex_tissue).split(';'):
        x = s3[s3.tissue == t]
        g = x[x.gene.isin(z.index)]
        if len(g) == 0: continue
        side_new = (np.sign(z[g.gene].values) == np.sign(g.H2_t.values)).sum()
        rows.append(dict(组织=t, 活人基准=r.id, 可比较=len(g), 活人同新方向=int(side_new), 活人同作者方向=int(len(g) - side_new)))
L = pd.DataFrame(rows)
print('\n活人数据站哪边（反向后 |t|≥3，且该组织有可靠活人基准）：'); print(L.to_string(index=False) if len(L) else '无')
if len(L): print('合计：活人同“加入死亡方式后”方向 %d / %d = %.1f%%' % (L['活人同新方向'].sum(), L['可比较'].sum(), 100 * L['活人同新方向'].sum() / L['可比较'].sum()))
ex = s3.assign(a=s3.H2_t.abs()).sort_values('a', ascending=False).head(12)[['p', 'tissue', 'gene', 'author_direction', 'H1_t', 'H2_t']]
print('\n反得最明显的例子：'); print(ex.to_string(index=False))
