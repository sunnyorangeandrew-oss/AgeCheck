#!/usr/bin/env python3
"""v9 S：系统文献计量。
  步骤 1（V9_STEP=fetch）：按冻结检索式取 PubMed 全部记录（题目、摘要、PMCID），存 v9_biblio_records.tsv（eligible 列待人工填写）。
  步骤 2（V9_STEP=sentences）：对 eligible=1 且有 PMCID 的文章下载 PMC 全文 XML，抽取含死亡方式等关键词的句子，存 v9_biblio_sentences.tsv。
  步骤 3（V9_STEP=summary）：读取人工分类 v9_biblio_table.tsv，计算比例与 Wilson 区间。
用法：python -I v9_biblio.py（配合环境变量 V9_STEP）"""
import os, sys, re, json, time, urllib.request, urllib.parse
import xml.etree.ElementTree as ET
import pandas as pd, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import aging_config as C
RES = os.path.join(C.PROJ, 'results_v9'); os.makedirs(RES, exist_ok=True); STEP = os.environ.get('V9_STEP')
EU = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
QUERY = ('("GTEx"[tiab] OR "Genotype-Tissue Expression"[tiab]) AND (aging[ti] OR ageing[ti] OR "age-related"[ti] OR "age-associated"[ti] OR "chronological age"[tiab] '
         'OR "aging clock"[tiab] OR "transcriptomic age"[tiab] OR "age-associated genes"[tiab] OR "age-related genes"[tiab] OR "with age"[tiab] OR "across ages"[tiab] OR "age-dependent"[ti])')
KEYS = r'Hardy|DTHHRDY|death classification|death circumstance|manner of death|cause of death|ventilat|agonal|ischemic time|ischaemic time|SMTSISCH|PEER|surrogate variable|\bSVA\b'
def get(url):
    for k in range(4):
        try: return urllib.request.urlopen(url, timeout=300).read()
        except Exception as e: last = e; time.sleep(3 * (k + 1))
    raise last
sys.stdout.reconfigure(encoding='utf-8')
if STEP == 'fetch':
    ids = json.loads(get(EU + 'esearch.fcgi?db=pubmed&retmode=json&retmax=1000&term=' + urllib.parse.quote(QUERY)))['esearchresult']['idlist']
    X = ET.fromstring(get(EU + 'efetch.fcgi?db=pubmed&retmode=xml&id=' + ','.join(ids))); rows = []
    for a in X.findall('.//PubmedArticle'):
        pmid = a.findtext('.//PMID'); ti = ''.join(a.find('.//ArticleTitle').itertext()) if a.find('.//ArticleTitle') is not None else ''
        ab = ' '.join(''.join(x.itertext()) for x in a.findall('.//AbstractText')); yr = a.findtext('.//PubDate/Year') or a.findtext('.//PubDate/MedlineDate') or ''
        jn = a.findtext('.//Journal/Title') or ''; pmc = next((i.text for i in a.findall('.//ArticleId') if i.get('IdType') == 'pmc'), '')
        pt = ';'.join(p.text for p in a.findall('.//PublicationType'))
        rows.append(dict(pmid=pmid, year=yr[:4], journal=jn, title=ti, pubtype=pt, pmcid=pmc, abstract=ab, eligible='', reason=''))
    pd.DataFrame(rows).to_csv(os.path.join(RES, 'v9_biblio_records.tsv'), sep='\t', index=False); print('记录', len(rows), '有 PMCID', sum(bool(r['pmcid']) for r in rows))
elif STEP == 'sentences':
    R = pd.read_csv(os.path.join(RES, 'v9_biblio_records.tsv'), sep='\t', dtype=str).fillna(''); out = []
    for _, r in R[(R.eligible == '1') & (R.pmcid != '')].iterrows():
        try:
            x = get(EU + 'efetch.fcgi?db=pmc&id=' + r.pmcid.replace('PMC', '')).decode('utf-8', 'replace')
            body = re.sub(r'<[^>]+>', ' ', x); body = re.sub(r'\s+', ' ', body)
            sents = [s.strip() for s in re.split(r'(?<=[.;])\s+(?=[A-Z])', body) if re.search(KEYS, s)]
            full = len(body) > 15000
            for s in sents[:40]: out.append(dict(pmid=r.pmid, pmcid=r.pmcid, full_text=full, sentence=s[:600]))
            if not sents: out.append(dict(pmid=r.pmid, pmcid=r.pmcid, full_text=full, sentence='（无匹配句子）'))
        except Exception as e: out.append(dict(pmid=r.pmid, pmcid=r.pmcid, full_text=False, sentence=f'（下载失败：{e}）'))
        time.sleep(0.4)
    pd.DataFrame(out).to_csv(os.path.join(RES, 'v9_biblio_sentences.tsv'), sep='\t', index=False); print('句子', len(out))
elif STEP == 'summary':
    T = pd.read_csv(os.path.join(RES, 'v9_biblio_table.tsv'), sep='\t', dtype=str).fillna('')
    A = T[T.category.isin(['处理了死亡方式', '提及但未处理', '未提及'])]; n = len(A)
    def wilson(k, n):
        p = k / n; z = 1.959964; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d; return p, c - h, c + h
    lines = [f'纳入 {len(T)} 篇，可评估 {n} 篇（其余无全文或全文不完整）']
    for c in ['处理了死亡方式', '提及但未处理', '未提及']:
        k = int((A.category == c).sum()); p, lo, hi = wilson(k, n); lines.append(f'{c}：{k}/{n} = {p:.1%}（{lo:.1%}–{hi:.1%}）')
    k = int((A.category != '处理了死亡方式').sum()); p, lo, hi = wilson(k, n); lines.append(f'【S 结果】未处理死亡方式（提及但未处理 + 未提及）：{k}/{n} = {p:.1%}（{lo:.1%}–{hi:.1%}）')
    if 'latent' in T: lines.append(f"其中使用 PEER/SVA/表达主成分的：{int((A.latent == '是').sum())}/{n}")
    open(os.path.join(RES, 'v9_biblio_summary.txt'), 'w', encoding='utf-8').write('\n'.join(lines) + '\n'); print('\n'.join(lines))
