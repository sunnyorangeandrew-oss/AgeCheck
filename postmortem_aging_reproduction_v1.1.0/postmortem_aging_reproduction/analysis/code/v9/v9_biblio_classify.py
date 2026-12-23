#!/usr/bin/env python3
"""v9 S4：逐篇人工分类（2026-10-29，依据 v9_biblio_sentences.tsv 中抽取的句子，规则 S4），写出 v9_biblio_table.tsv。"""
import os, sys, re
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import aging_config as C
RES = os.path.join(C.PROJ, 'results_v9')
HANDLED = {  # pmid: 依据
    '42182191': 'Hardy 作为组成模型协变量', '41766649': 'Hardy 1 级全部放入测试集（限定训练集）', '41013779': '按 Hardy 分健康 / 不健康两组分层',
    '40457411': 'Hardy 作为协变量', '39849236': '分析中考虑死因与缺血时间', '38604248': 'Hardy 作为协变量', '38546191': 'Hardy（DTHHRDY）在校正变量中',
    '37884865': 'Hardy 作为协变量', '37284017': 'DTHHRDY 作为协变量', '33073064': 'ComBat-seq 以 Hardy 为批次', '31706952': '只用 Hardy 0（呼吸机）',
}
MENTIONED = {'41689119': '只在局限中提到有 Hardy 元数据'}
EXCLUDE_FT = {'35694164': '全文核查：主数据非 GTEx（只批评既往 GTEx 分析未校正 Hardy）'}
R = pd.read_csv(os.path.join(RES, 'v9_biblio_records.tsv'), sep='\t', dtype=str).fillna(''); R = R[R.eligible == '1']
S = pd.read_csv(os.path.join(RES, 'v9_biblio_sentences.tsv'), sep='\t', dtype=str).fillna('')
LAT = r'PEER|surrogate variable|\bSVA\b'; rows = []
for _, r in R.iterrows():
    g = S[S.pmid == r.pmid]; full = (not g.empty) and g.full_text.iloc[0] == 'True'
    latent = '是' if g.sentence.str.contains(LAT, regex=True).any() else '否'
    if r.pmid in EXCLUDE_FT: cat, why = '排除', EXCLUDE_FT[r.pmid]
    elif not full: cat, why = '无全文', ('无 PMC 全文' if r.pmcid == '' else 'PMC 只有摘要或全文不完整')
    elif r.pmid in HANDLED: cat, why = '处理了死亡方式', HANDLED[r.pmid]
    elif r.pmid in MENTIONED: cat, why = '提及但未处理', MENTIONED[r.pmid]
    else: cat, why = '未提及', '全文中无涉及 GTEx 死亡方式的句子（匹配到的句子均与 GTEx 死亡方式无关或无匹配）'
    rows.append(dict(pmid=r.pmid, pmcid=r.pmcid, year=r.year, journal=r.journal, title=r.title, category=cat, basis=why, latent=latent))
T = pd.DataFrame(rows); T.to_csv(os.path.join(RES, 'v9_biblio_table.tsv'), sep='\t', index=False)
sys.stdout.reconfigure(encoding='utf-8'); print(T.category.value_counts().to_string())
