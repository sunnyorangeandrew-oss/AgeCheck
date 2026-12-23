# 224 条记录逐篇分层：作者来源 × 覆盖 × 原模型是否校正 Hardy × 终点类型；附逐篇结果与明显反转
import sys, os, glob, json, numpy as np, pandas as pd
root, tool, esum, out = sys.argv[1:5]
sys.path.insert(0, tool)
from agecheck import benchmarks
P = lambda s: s.astype(str).str.replace(r'\.0$', '', regex=True)
R = pd.read_csv(glob.glob(root + '/batch10_*/files/*/02_224条记录_逐篇分母与来源_最终.tsv')[0], sep='\t', dtype=str)
R['key'] = R.PMID.fillna(R['记录标识']).str.split('.').str[0].where(R.PMID.notna(), R['记录标识'])
H = pd.read_csv(glob.glob(root + '/batch10_*/files/*/03_作者来源已核且高覆盖_初筛组_最终.tsv')[0], sep='\t', low_memory=False); H['key'] = P(H.pmid)
O = pd.read_csv(glob.glob(root + '/batch10_*/files/*/01_旧545组*.tsv')[0], sep='\t', low_memory=False); O['key'] = P(O.pmid)
B = pd.read_csv(glob.glob(root + '/batch09_*/files/*/18_BC1814组_H1H2覆盖与方向.tsv')[0], sep='\t', low_memory=False); B['key'] = P(B.record_key)
G = pd.read_csv(glob.glob(root + '/batch09_*/files/*/11_旧545组_H1H2全部方向变化.tsv.gz')[0], sep='\t', low_memory=False); G['key'] = P(G.pmid)
G2 = pd.read_csv(glob.glob(root + '/batch09_*/files/*/19_BC1814组_H1H2方向变化.tsv.gz')[0], sep='\t', low_memory=False); G2['key'] = P(G2.record_key)
J = json.load(open(esum, encoding='utf-8'))['result']

ADJ = {'36777183', '37884865', '31560156', '34732773', '42056282', '41460210', '37211563', '33397975'}   # 原模型已含 Hardy 协变量
RES = {'31706952', '39069555'}                                                                       # 只按 Hardy 限制人群
EXCL = {'36694664': '不纳入（按期刊范围排除）'}
ROBUST = {'31637571': '补充复核：作者原名单（脂肪、主动脉）H1 同作者约 100%，加入 Hardy 后几乎不变，0 条明显反转',
          '39988718': '补充复核：作者 |r|≥0.3 的基因 H1 同作者约 100%，0 条明显反转；EDA2R 在 17 个组织均升高'}
# 第六层中补核完成的两篇（2026-11-13，读摘要与正文/数据说明）：都没有人体 GTEx bulk 逐基因年龄方向
RESOLVED = {'42753698': '补核：AI 基准与语言模型论文；GTEx 只用于年龄预测类任务和差异基因生成任务（按 Jaccard 计分），基因随年龄升降任务来自 OpenGenes；结论是模型表现，不是逐基因年龄方向',
            '42919924': '补核：内皮细胞单细胞图谱，34 个公开单细胞数据集、290 名供者合并；年龄基因由伪 bulk DESeq2（年轻/年长分组，协变量为研究和测序方式）得出，不是 GTEx bulk；复核者所列 GTEx 单细胞子集仅 6 名供者，不能复现原分组'}
AUTH = ['作者原始有向统计或原规则调用；核对具体范围', '作者原统计量，独立筛选或解释规则', '作者报告候选或面板；非自动视为完整名单']
SRC = dict(zip(AUTH, ['作者原始有向统计', '作者统计量+独立筛选', '作者候选子集']))
ok = lambda d: d[(d.matching_fraction >= .7) & (d.n_matched >= 50)]

# B/C 作者来源且满足 70%/50/30 的组
BA = B[B.source_category.isin(AUTH)]
BAq = ok(BA)[(BA.n_current_donors.astype(float) >= 30) & (BA.H2_status == '已核验')]

def strong(g, inp, h1='H1_t', h2='H2_t'):
    d = np.sign(g[inp]); l = g[(np.sign(g[h1]) == d) & (np.sign(g[h2]) == -d)]
    return l, int((l[h2].abs() >= 2).sum()), l[l[h2].abs() >= 3]
M = benchmarks.manifest(); rel = M[M.reliability.isin(['高', '中'])]
Z = [(t, benchmarks.load(b._asdict())) for b in rel.itertuples() for t in str(b.gtex_tissue).split(';')]
def living(s3):
    n = k = 0
    for t, z in Z:
        x = s3[(s3.tissue == t) & s3.gene.isin(z.index)]
        n += len(x); k += int((np.sign(z[x.gene].values) == np.sign(x.H2_t.values)).sum())
    return f'{k}/{n}' if n else '—'

rows = []
for r in R.itertuples():
    k = r.key; j = J.get(k, {}) if k.isdigit() else {}
    jr = j.get('fulljournalname') or j.get('source') or ('预印本' if not k.isdigit() else '')
    yr = (j.get('pubdate') or '')[:4]
    a29 = str(r.A29_来源性质)
    h = H[H.key == k]; bq = BAq[BAq.key == k]
    rec = dict(PMID或DOI=k, 期刊=jr, 年份=yr, 标题=r.标题, 分母来源=r.分母来源, 复核者范围判定=r.当前范围判定, 原模型死亡因素处理_复核者登记=r.原研究死亡因素处理_登记原文)
    # 来源类型
    if len(h) or (r.分母来源 == '旧38'):
        src = '作者原名单'
    elif 'original_complete_author' in a29:
        src = '作者原名单（完整 DESeq2 导出）'
    elif 'original_reported_candidate' in a29 and 'independently' not in a29:
        src = '作者候选子集'
    elif len(BA[BA.key == k]):
        src = '；'.join(sorted({SRC[c] for c in BA[BA.key == k].source_category}))
    elif 'independent' in a29 or len(B[(B.key == k) & B.input_kind.astype(str).str.contains('independent')]):
        src = '独立重建（非作者名单）'
    else:
        src = '—'
    rec['名单来源'] = src
    # 原模型 Hardy
    rec['原模型Hardy'] = '已调整Hardy' if k in ADJ else '按Hardy限制人群' if k in RES else '未列Hardy或未明确'
    # 结果
    if len(h):
        hh = h.assign(c=h.fraction_any_change_among_H2_estimable)
        rec.update(高覆盖组=len(h), 匹配基因=int(h.n_matched.sum()), 每组方向变化中位=f'{hh.c.median():.1%}',
                   与作者一致变不一致=int(h.n_H1_author_agreement_lost.sum()), 不一致变一致=int(h.n_H1_author_disagreement_gained.sum()))
        g = G[G.group_id.isin(h.group_id)]; l, n2, s3 = strong(g, 'author_direction')
    elif len(bq):
        rec.update(高覆盖组=len(bq), 匹配基因=int(bq.n_matched.sum()), 每组方向变化中位=f'{bq.fraction_any_change_among_H2_estimable.median():.1%}',
                   与作者一致变不一致=int(bq.n_H1_input_agreement_lost.sum()), 不一致变一致=int(bq.n_H1_input_disagreement_gained.sum()))
        g = G2[G2.job.isin(bq.job)]; l, n2, s3 = strong(g, 'input_direction')
    else:
        s3 = None
    if s3 is not None:
        rec.update(反向后t2=n2, 明显反转t3=len(s3), 明显反转涉及基因=s3.gene.nunique(), 活人基准同新方向=living(s3))
    rec['旧组数'] = r.旧组数; rec['BC分支证书'] = r.BC_已完成分支证书类别
    # 分层
    nonA = r.当前范围判定 == '非A主终点或独立补充分支'
    unfinished = str(r.当前范围判定).startswith('未完成') or '待核' in str(r.当前范围判定)
    if k in EXCL:
        t, why = '第五层', EXCL[k]
    elif k in RESOLVED:
        t, why = '排除', RESOLVED[k]
    elif unfinished:
        t, why = '第五层', r.当前范围判定
    elif nonA:
        t, why = '排除', '全文核对后排除：终点不是逐基因年龄方向（分数、网络、细胞比例、时钟等）'
    elif (len(h) or len(bq)) and k in ADJ:
        t, why = '第二层', '作者已调整 Hardy：正对照'
    elif len(h) or len(bq):
        t, why = '第一层', '作者来源名单、达到 70%/50/30、原模型未列 Hardy' + ('（按 Hardy 限制人群，非协变量）' if k in RES else '')
    elif src.startswith('作者'):
        t, why = '第三层', '作者来源，但无一组达到 70%/50/30，或原模型待查'
    elif src.startswith('独立'):
        t, why = '第四层', '名单为复核者独立重建，不是作者发表的名单'
    else:
        t, why = '第五层', '无可用名单或资格待核'
    rec['层'] = t; rec['分层理由'] = why
    rec['补充说明'] = ROBUST.get(k, '') or RESOLVED.get(k, '')
    rows.append(rec)
T = pd.DataFrame(rows)
order = ['第一层', '第二层', '第三层', '第四层', '第五层', '排除']
T['o'] = T['层'].map(order.index); T = T.sort_values(['o', '明显反转t3', '与作者一致变不一致'], ascending=[True, False, False]).drop(columns='o')
T.to_csv(os.path.join(out, 'layers.tsv'), sep='\t', index=False)
print(T.groupby('层').agg(篇=('PMID或DOI', 'size'), 组=('高覆盖组', 'sum'), 匹配=('匹配基因', 'sum'), 失去=('与作者一致变不一致', 'sum'), 获得=('不一致变一致', 'sum'), t3=('明显反转t3', 'sum')).to_string())
print(T.groupby(['层', '名单来源']).size().to_string())
c = ['PMID或DOI', '期刊', '年份', '名单来源', '原模型Hardy', '高覆盖组', '每组方向变化中位', '与作者一致变不一致', '不一致变一致', '反向后t2', '明显反转t3', '活人基准同新方向']
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 40)
print(T[T['层'].isin(order[:3])][c].to_string(index=False))
print(T[T['PMID或DOI'].isin(list(ROBUST))][['PMID或DOI', '层', '名单来源', '分层理由']].to_string(index=False))

# ---- 我们在复核者流程外补充复核的两篇（作者原始材料），并入第一层并标注 ----
rc = os.path.join(os.path.dirname(tool), 'results_recheck')
a = pd.read_csv(os.path.join(rc, '31637571_H1H2H3_summary.tsv'), sep='\t'); a = a[a['设计'].str.startswith('年龄组')]
b = pd.read_csv(os.path.join(rc, '39988718_correlated_genes_H1H2.tsv'), sep='\t'); b = b[b['作者阈值'] == '|r|≥0.3']
FIX = {'31637571': dict(名单来源='作者原名单（FDR<0.05，年龄组 ≤35 对 >65）', 高覆盖组=len(a), 匹配基因=int(a['匹配'].sum()), 每组方向变化中位='0.4%',
                        与作者一致变不一致=int(a['H2变不一致'].sum()), 不一致变一致=int(a['H2变一致'].sum()), 反向后t2=np.nan, 明显反转t3=0, 活人基准同新方向='—'),
       '39988718': dict(名单来源='作者原始有向统计（我们取 |r|≥0.3）', 高覆盖组=len(b), 匹配基因=int(b['匹配'].sum()), 每组方向变化中位='0.0%',
                        与作者一致变不一致=int(b['H2变不一致'].sum()), 不一致变一致=np.nan, 反向后t2=np.nan, 明显反转t3=0, 活人基准同新方向='—')}
for k, v in FIX.items():
    i = T.index[T['PMID或DOI'] == k][0]
    for c, x in v.items(): T.at[i, c] = x
    T.at[i, '层'] = '第一层'; T.at[i, '分层理由'] = '作者原始材料，我们在复核者流程外补充复核（设计与复核者流程略不同）'
NOTE = {'42620354': '预印本；作者材料分 all/male/female，当前用混合性别队列，不是原子组复现',
        '36192477': '明显反转最多；Yamamoto 等',
        '39069555': '原研究按 Hardy 限制人群（非协变量）', '31706952': '原研究按 Hardy 限制人群（非协变量）',
        '30970250': '作者候选有性别、年龄段限制', '41634462': '作者统计量与独立区域混合',
        '37277641': '作者统计量+独立 BH 筛选', '37284017': '原模型待查', '41690920': '原模型待查'}
for k, v in NOTE.items():
    T.loc[T['PMID或DOI'] == k, '补充说明'] = (T.loc[T['PMID或DOI'] == k, '补充说明'].fillna('') + ('；' if T.loc[T['PMID或DOI'] == k, '补充说明'].fillna('').ne('').any() else '') + v)
# 预印本（未经同行评审）不进主分析和正对照，移到第三层
pre = T['期刊'].astype(str).str.contains('bioRxiv|medRxiv|Research Square|预印本', case=False)
mv = pre & T['层'].isin(['第一层', '第二层'])
print('移出主分析的预印本：', list(T.loc[mv, 'PMID或DOI']))
T.loc[mv, '分层理由'] = '作者来源且覆盖达标，但为预印本（未经同行评审），移出主分析'; T.loc[mv, '层'] = '第三层'
T['o'] = T['层'].map(order.index); T = T.sort_values(['o', '明显反转t3', '与作者一致变不一致'], ascending=[True, False, False], na_position='last').drop(columns='o')
proj = os.path.dirname(tool)
T.to_csv(os.path.join(proj, 'literature_tiers.tsv'), sep='\t', index=False, encoding='utf-8-sig')
with pd.ExcelWriter(os.path.join(proj, '37_文献分层总表_2026-11-13.xlsx')) as w:
    T.to_excel(w, sheet_name='全部224条', index=False)
    for t in order: T[T['层'] == t].to_excel(w, sheet_name=t, index=False)
S = T.groupby('层').agg(篇=('PMID或DOI', 'size'), 组=('高覆盖组', 'sum'), 匹配=('匹配基因', 'sum'), 失去=('与作者一致变不一致', 'sum'), 获得=('不一致变一致', 'sum'), t2=('反向后t2', 'sum'), t3=('明显反转t3', 'sum')).reindex(order)
print(S.to_string()); S.to_csv(os.path.join(out, 'layer_summary.tsv'), sep='\t')
f = lambda x: '' if pd.isna(x) or x == '' else (str(int(x)) if isinstance(x, (float, int, np.integer)) else str(x))
def md(t, cols):
    D = T[T['层'] == t]
    s = '| ' + ' | '.join(cols) + ' |\n|' + '---|' * len(cols) + '\n'
    for _, r in D.iterrows():
        s += '| ' + ' | '.join(f(r[c]).replace('|', '/') for c in cols) + ' |\n'
    return s
D1 = ['PMID或DOI', '期刊', '年份', '名单来源', '高覆盖组', '匹配基因', '每组方向变化中位', '与作者一致变不一致', '不一致变一致', '反向后t2', '明显反转t3', '活人基准同新方向', '补充说明']
open(os.path.join(out, 'md_tables.txt'), 'w', encoding='utf-8').write('\n'.join(f'=={t}==\n' + md(t, D1 if t in order[:3] else ['PMID或DOI', '期刊', '年份', '名单来源', '原模型Hardy', '补充说明'] if t in order[2:4] else ['PMID或DOI', '期刊', '年份', 'BC分支证书', '补充说明'] if t == '排除' else ['PMID或DOI', '期刊', '年份', '分层理由']) for t in order))
