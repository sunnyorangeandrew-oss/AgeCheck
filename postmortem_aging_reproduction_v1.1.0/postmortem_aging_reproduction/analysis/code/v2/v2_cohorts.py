"""v2 新队列的读取规则（冻结前写定，2026-10-28）。统一列同 v1（aging_cohorts.py），另加：
  old_group  个体所属年龄组（同一数据集内比较用；1 老 / 0 年轻）    sarc  肌少症/衰弱标记（1/0，用于 S3）
角色：W（同一数据集内年轻对老年）、OLD / YOUNG（来源 ii，RNA-seq）、OLD_ARR / YOUNG_ARR（S1 芯片）、W_S2（GSE104235，S2）"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from aging_cohorts import col, blank, sexmap, num

def v2blank(m):
    o = blank(m); o['old_group'] = np.nan; o['sarc'] = np.nan; return o

# ---- 来源 (i) ----
def gse249921(m):
    o = v2blank(m); o['include'] = col(m, 'training time_point').eq('rest')
    o['old_group'] = col(m, 'age').map({'young': 0.0, 'older': 1.0}); o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex')
    o['subject'] = m['title'].str.split('-').str[0]; return o

def gse42507(m):
    o = v2blank(m); o['old_group'] = col(m, 'age').map({'young': 0.0, 'old': 1.0})
    o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex'); return o

# ---- 来源 (ii)：只有老年人 ----
def migliavacca(m):                                   # GSE111016 / GSE111010 / GSE111006
    o = v2blank(m); o['age'] = num(col(m, 'age (yr)')); o['female'] = 0.0
    o['sarc'] = col(m, 'sarcopenia status').map({'yes': 1.0, 'no': 0.0}); return o

def gse174106(m):
    o = v2blank(m); o['age'] = num(col(m, 'age (years)')); o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex')
    o['sarc'] = col(m, 'appendicular lean mass (alm)').str.contains('sarcopenic', na=False).astype(float); return o

def gse226151(m):
    o = v2blank(m); ds = col(m, 'disease state')
    o['age'] = num(col(m, 'age')); o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex'); o['bmi'] = num(col(m, 'bmi'))
    o['sarc'] = (~ds.eq('healthy aged')).astype(float); o['group'] = ds; return o

def gse224900(m):
    o = v2blank(m); o['include'] = col(m, 'time').eq('Pre bed rest')
    o['age'] = num(col(m, 'age')); o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex'); return o

def gse277819(m):
    o = v2blank(m); o['include'] = col(m, 'condition').eq('Baseline'); o['subject'] = col(m, 'participant id'); return o

def gse151066(m):
    o = v2blank(m); o['include'] = col(m, 'time.point').eq('Pre'); o['trained'] = col(m, 'cohort').map({'Active': 1.0, 'Sedentary': 0.0})
    o['female'] = sexmap(col(m, 'gender')); o['sex_recorded'] = col(m, 'gender'); o['subject'] = col(m, 'subject.id'); return o

# ---- 来源 (ii)：只有年轻人 ----
def gse209880(m):
    o = v2blank(m)
    o['include'] = m['title'].str.startswith('muscle_longRNA_', na=False) & col(m, 'timepoint').eq('w0pre')
    o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex'); o['batch'] = col(m, 'cohort'); return o

def gse267512(m):
    o = v2blank(m); o['include'] = col(m, 'treatment').eq('PRE'); o['age'] = num(col(m, 'age of_donor')); o['female'] = 1.0; return o

# ---- S1：芯片队列 ----
def gse48264(m):
    o = v2blank(m); o['female'] = 0.0; return o           # 全部 70 岁男性；年龄无个体差异，不放年龄

def gse123993(m):
    o = v2blank(m); o['include'] = col(m, 'time of sampling').str.startswith('before', na=False)
    o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex'); o['subject'] = col(m, 'subject id'); o['sarc'] = 1.0; return o   # 衰弱老人

def gse136395(m):
    o = v2blank(m); o['include'] = col(m, 'moment of sampling (pre/post intervention)').str.startswith('pre', na=False)
    o['age'] = num(col(m, 'age (yrs)')).where(lambda a: a >= 18)          # 有一例记录为 5 岁（老年营养干预研究，录入错误）→ 缺失
    o['female'] = num(col(m, 'sex (female=1, male=0)')); o['subject'] = col(m, 'subjectid'); return o

def gse226973(m):
    o = v2blank(m); o['age'] = num(col(m, 'age (y)'))
    o['include'] = m['title'].str.contains('baseline', case=False, na=False) & (o.age <= 40)   # 只取 ≤40 岁，符合“只有年轻人”的定义
    o['female'] = 0.0; return o

# ---- S2：GSE104235（可能含重复样本） ----
def gse104235(m):
    o = v2blank(m); s = col(m, 'developmental stage'); o['include'] = s.isin(['young adult', 'older adult'])
    o['old_group'] = s.map({'young adult': 0.0, 'older adult': 1.0}); return o

# 名称: (角色, 读取方式, 规则)。读取方式同 v1；('series', 平台) 中平台为 None 表示唯一平台
V2 = {
    'GSE249921': ('W', ('counts', 'GSE249921_20231208-For-GEO-Raw-Counts.tsv.gz', 'generic'), gse249921),
    'GSE42507':  ('W', ('series', None), gse42507),
    'GSE111016': ('OLD', ('counts', 'GSE111016_allSamplesCounts_htseqcov1_sss_forGEO.csv.gz', 'generic'), migliavacca),
    'GSE111010': ('OLD', ('counts', 'GSE111010_allSamplesCounts_htseqcov1_jss_forGEO.csv.gz', 'generic'), migliavacca),
    'GSE111006': ('OLD', ('counts', 'GSE111006_allSamplesCounts_htseqcov1_hss_forGEO.csv.gz', 'generic'), migliavacca),
    'GSE174106': ('OLD', ('counts', 'GSE174106_Bechet_Raw_Counts.txt.gz', 'gse174106'), gse174106),
    'GSE226151': ('OLD', ('counts', 'GSE226151_SKELETAL_MUSCLE_READ_COUNT.txt.gz', 'gse226151'), gse226151),
    'GSE224900': ('OLD', ('counts', 'GSE224900_19565R_counts.txt.gz|GSE224900_20063R_counts.txt.gz', 'generic'), gse224900),
    'GSE277819': ('OLD', ('counts', 'GSE277819_raw_counts.txt.gz', 'gse277819'), gse277819),
    'GSE151066': ('OLD', ('counts', 'GSE151066_rsem_genes_count.txt.gz', 'generic'), gse151066),
    'GSE209880': ('YOUNG', ('counts', 'GSE209880_muscle_long_counts.txt.gz', 'gse209880'), gse209880),
    'GSE267512': ('YOUNG', ('counts', 'GSE267512_GeneCounts_RAW_DATA.csv.gz', 'generic'), gse267512),
    'GSE48264':  ('OLD_ARR', ('series', None), gse48264),
    'GSE123993': ('OLD_ARR', ('series', None), gse123993),
    'GSE136395': ('OLD_ARR', ('series', None), gse136395),
    'GSE226973': ('YOUNG_ARR', ('series', None), gse226973),
    'GSE104235': ('W_S2', ('series', None), gse104235),
}
WT_ARRAY = {'GSE48264', 'GSE123993', 'GSE136395', 'GSE104235'}      # 全转录本芯片（HuEx / HuGene 2.1 ST / HTA）
