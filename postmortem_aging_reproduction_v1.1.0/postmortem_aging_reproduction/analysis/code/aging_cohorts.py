"""新队列的读取规则（读表达值之前写定，2026-10-28）。每条规则把 GEO 样本信息转为统一列：
  include  可用的基线样本（主分析或敏感性分析会用到的全部样本；得分在这些样本上计算）
  main     主分析人群（健康/一般人群）    clin  临床亚组（只进敏感性 S6）
  age（岁） old（1 老年 / 0 年轻）  female（1/0，缺失则由表达推断）  sex_recorded  bmi
  设计协变量：batch、ethnicity、trained   subject（同一人）
  A′/B/校验用：fibre_type（slow/fast）、group、site、pct_fast
字段名按 GEO 原样（大小写不敏感查找）。"""
import re
import numpy as np, pandas as pd
num = lambda s: pd.to_numeric(s, errors='coerce')

def col(m, name):
    """大小写不敏感取字段；找不到返回全缺失"""
    for c in m.columns:
        if c.strip().lower() == name.lower(): return m[c].astype(str).str.strip()
    return pd.Series(np.nan, index=m.index, dtype=object)

def blank(m):
    o = pd.DataFrame(index=m.index)
    for c in ['age', 'old', 'female', 'bmi', 'batch', 'ethnicity', 'trained', 'fibre_type', 'group', 'site', 'pct_fast']: o[c] = np.nan
    o['include'] = True; o['main'] = True; o['clin'] = False; o['subject'] = o.index; o['sex_recorded'] = np.nan
    return o

def sexmap(s, f=('female', 'f'), mm=('male', 'm')):
    s = s.astype(str).str.strip().str.lower()
    return s.map(lambda v: 1.0 if v in f else (0.0 if v in mm else np.nan))

# ---------------- 确证集：连续年龄 ----------------
def gse117525(m):
    o = blank(m); g = col(m, 'group')
    o['include'] = g.str.contains(r'\(baseline\)', na=False)
    o['main'] = g.isin(['Young (baseline)', 'Healthy older (baseline)']); o['clin'] = g.eq('Frail (baseline)')
    o['group'] = g; o['age'] = num(col(m, 'age (yrs)')); o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex')
    o['bmi'] = num(col(m, 'bmi (kg/m2)')); o['subject'] = col(m, 'subjectid'); return o

def gse48278(m):
    o = blank(m); o['include'] = m['source'].str.contains('PRE', na=False)
    o['age'] = num(col(m, 'age')); o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex')
    o['ethnicity'] = col(m, 'ethnicity'); o['subject'] = col(m, 'subject id'); return o

def gse83352(m):
    o = blank(m); o['include'] = m['source'].str.contains('Pre Training', na=False)
    o['age'] = num(col(m, 'age')); o['female'] = sexmap(col(m, 'gender')); o['sex_recorded'] = col(m, 'gender')
    o['ethnicity'] = col(m, 'race'); o['subject'] = col(m, 'subject'); return o

def gse47874(m):
    o = blank(m); o['age'] = num(col(m, 'age')); return o          # 无性别字段 → 表达推断

def gse71614(m):
    o = blank(m); o['include'] = col(m, 'time point').eq('before intervention')
    o['age'] = num(col(m, 'age')); o['female'] = sexmap(col(m, 'gender')); o['sex_recorded'] = col(m, 'gender')
    o['bmi'] = num(col(m, 'bmi')); return o

def gse72462(m):
    o = blank(m); o['include'] = m['source'].str.contains('before', case=False, na=False)
    o['age'] = num(col(m, 'age')); o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex'); return o

def gse40645(m):
    o = blank(m); o['age'] = num(col(m, 'age').str.extract(r'(\d+(?:\.\d+)?)')[0])
    o['female'] = sexmap(col(m, 'gender')); o['sex_recorded'] = col(m, 'gender'); return o

def gse59880(m):
    o = blank(m); o['age'] = num(col(m, 'age')); o['female'] = 0.0; return o

def gse136344(m):
    o = blank(m); ds = col(m, 'disease state')
    o['main'] = ds.eq('healthy'); o['clin'] = ds.eq('metabolic syndrome'); o['group'] = ds
    o['age'] = num(col(m, 'age (y)')); o['female'] = 0.0; return o

def gse303107(m):
    o = blank(m); o['age'] = num(col(m, 'age')); o['female'] = 1.0; o['batch'] = col(m, 'batch'); return o

def gse144304(m):
    o = blank(m); g = col(m, 'group')
    o['main'] = g.isin(['Young', 'Fit']); o['clin'] = g.eq('Frail'); o['group'] = g
    o['age'] = num(col(m, 'age')); o['female'] = sexmap(col(m, 'gender')); o['sex_recorded'] = col(m, 'gender')
    o['bmi'] = num(col(m, 'bmi')); return o

def gse167186(m):
    o = blank(m); g = col(m, 'group')
    o['include'] = m['platform'].eq('GPL20301')                     # 常规 bulk；GPL24676 为单核数据，不用
    o['main'] = g.isin(['Young Healthy', 'Old Healthy']); o['clin'] = g.isin(['Sarcopenia', 'UNCLASSIFIED']); o['group'] = g
    o['age'] = num(col(m, 'age')); return o

# ---------------- 确证集：二分 ----------------
def gse9676(m):
    o = blank(m); c = m['char_raw'].str.lower()
    o['old'] = c.str.contains('older').astype(float); o['female'] = c.str.contains('female').astype(float); o['sex_recorded'] = c; return o

def gse159217(m):
    o = blank(m); o['old'] = col(m, 'age group').map({'Young': 0.0, 'Older': 1.0}); o['female'] = 0.0; return o

def gse175495(m):
    o = blank(m); o['include'] = col(m, 'tissue').str.contains('skeletal', case=False, na=False)
    o['old'] = col(m, 'age').map({'Young': 0.0, 'Old': 1.0}); return o

def gse97084(m):
    o = blank(m); o['include'] = col(m, 'biopsy timepoint').eq('PreTraining')
    o['old'] = col(m, 'age').map({'Young': 0.0, 'Old': 1.0}); o['group'] = col(m, 'exercise type'); return o   # batch 由读取时的计数文件给出

def gse113165(m):
    o = blank(m); o['include'] = col(m, 'time').eq('pre bed rest')
    o['old'] = col(m, 'age').map({'young': 0.0, 'old': 1.0}); o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex')
    o['subject'] = col(m, 'subject'); return o

def gse157585(m):
    o = blank(m); arm = col(m, 'study arm'); b = col(m, 'biopsy')
    o['include'] = (arm.eq('Young') & b.eq('0')) | (arm.isin(['plaPRT', 'metPRT']) & b.eq('1'))   # 老年组 biopsy 1 = 训练前（预设假定）
    o['old'] = (~arm.eq('Young')).astype(float); o['batch'] = col(m, 'batch'); o['group'] = arm; return o

def gse9103(m):
    o = blank(m); s = m['source'].str.lower()
    o['old'] = s.str.contains('old').astype(float); o['trained'] = s.str.contains('trained').astype(float); return o

def gse98613(m):
    o = blank(m); a = col(m, 'age'); o['include'] = a.isin(['Old', 'Young'])
    o['old'] = a.map({'Young': 0.0, 'Old': 1.0}); o['female'] = sexmap(col(m, 'gender')); o['sex_recorded'] = col(m, 'gender'); return o

def gse87105(m):
    o = blank(m); a = col(m, 'age'); o['include'] = a.isin(['Old', 'Young'])
    o['old'] = a.map({'Young': 0.0, 'Old': 1.0}); o['female'] = 0.0; return o

# ---------------- A′：分纤维类型 ----------------
def gse28392(m):
    o = blank(m); src = m['source']
    o['include'] = src.str.startswith('T1_', na=False)                 # 未训练、基线
    o['fibre_type'] = np.where(src.str.contains('SF1', na=False), 'slow', np.where(src.str.contains('SF2a', na=False), 'fast', None))
    o['old'] = col(m, 'age').str.startswith('Old').astype(float); o['female'] = 1.0; o['subject'] = col(m, 'subject'); return o

def gse235781(m):
    o = blank(m); t = m['title'].str.split(',')
    o['fibre_type'] = t.str[1].str.lower(); o['group'] = t.str[2]; o['time'] = t.str[6]
    o['subject'] = t.str[2] + '_' + t.str[4]; o['female'] = 0.0
    o['include'] = (o.group.isin(['LLE', 'YE']) & o.time.eq('PRE')) | (o.group.isin(['OH', 'YE']) & o.time.eq('POST'))
    return o

# ---------------- 纤维指数校验 ----------------
def gse200398(m):
    o = blank(m); o['age'] = num(col(m, 'age')); o['pct_fast'] = num(col(m, 'percent of fast fibers')); return o

# ---------------- B：取样方式与部位 ----------------
def gse4667(m):
    o = blank(m); c = m['char_raw'].str.lower()
    o['old'] = c.map(lambda v: 1.0 if 'geriatric' in v else (0.0 if 'pediatric' in v else np.nan))
    o['subject'] = m['title'].str.extract(r'^(Subject \d+)')[0]
    o['site'] = m['title'].str.extract(r'^Subject \d+ (.+?) U133[AB]$')[0].str.lower().replace({'tibilialis anterior': 'tibialis anterior'})
    return o

def gse310878(m):
    o = blank(m); o['site'] = col(m, 'muscle short_id'); o['subject'] = col(m, 'person id')
    o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex'); return o

def gse271607(m):
    o = blank(m); o['include'] = col(m, 'time point').eq('before treatment')
    o['site'] = col(m, 'tissue').map({'musculus soleus': 'soleus', 'musculus vastus lateralis': 'vastus_lat'})
    o['subject'] = col(m, 'individual'); o['age'] = num(col(m, 'age')); o['female'] = 0.0; return o

gse310858 = gse271607

def gse5086(m):
    o = blank(m); o['include'] = m['source'].str.contains('from rectus abdominis', na=False); o['site'] = 'rectus_abdominis'   # 另 19 例为 “NON-rectus abdominis”
    o['age'] = num(col(m, 'age(yrs.)')); o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex'); return o

def gse38718(m):
    o = blank(m); o['site'] = 'biceps_brachii'
    o['old'] = col(m, 'age group').map({'Young': 0.0, 'Older': 1.0}); o['female'] = sexmap(col(m, 'gender')); o['sex_recorded'] = col(m, 'gender'); return o

# ---------------- 敏感性用的额外队列 ----------------
def gse242202(m):
    o = blank(m); o['main'] = False; o['clin'] = True; o['group'] = col(m, 'healthy/patient')
    o['age'] = num(col(m, 'age')); o['female'] = sexmap(col(m, 'sex')); o['sex_recorded'] = col(m, 'sex'); return o

def gse25941(m):
    o = blank(m); o['old'] = col(m, 'age').map({'Young': 0.0, 'Old': 1.0})
    o['female'] = sexmap(col(m, 'gender')); o['sex_recorded'] = col(m, 'gender'); return o

# 名称: (角色, 读取方式, 规则)。读取方式：('series', 平台或 None) / ('counts', 补充文件名, 列名对应方式) / ('tarcounts',)
NEW = {
    'GSE117525': ('C_cont', ('series', None), gse117525),
    'GSE48278':  ('C_cont', ('series', None), gse48278),
    'GSE83352':  ('C_cont', ('series', None), gse83352),
    'GSE47874':  ('C_cont', ('series', None), gse47874),
    'GSE71614':  ('C_cont', ('series', None), gse71614),
    'GSE72462':  ('C_cont', ('series', None), gse72462),
    'GSE40645':  ('C_cont', ('series', None), gse40645),
    'GSE59880':  ('C_cont', ('series', None), gse59880),
    'GSE136344': ('C_cont', ('series', None), gse136344),
    'GSE303107': ('C_cont', ('counts', 'GSE303107_counts.csv.gz', 'generic'), gse303107),
    'GSE144304': ('C_cont', ('counts', 'GSE144304_JoinedCounts.txt.gz', 'generic'), gse144304),
    'GSE167186': ('C_cont', ('counts', 'GSE167186_counts.csv.gz', 'generic'), gse167186),
    'GSE9676':   ('C_bin', ('series', 'GPL96'), gse9676),
    'GSE159217': ('C_bin', ('tarcounts',), gse159217),
    'GSE175495': ('C_bin', ('counts', 'GSE175495_Muscle_simple_counts.txt.gz', 'generic'), gse175495),
    'GSE97084':  ('C_bin', ('counts', 'GSE97084_GeneCount_raw.tsv.gz|GSE97084_GeneCount_raw_2.tsv.gz', 'gse97084'), gse97084),
    'GSE113165': ('C_bin', ('counts', 'GSE113165_counts.txt.gz', 'generic'), gse113165),
    'GSE157585': ('C_bin', ('counts', 'GSE157585_Kulkarni_Peck_et_al_MASTERS_raw_counts.txt.gz', 'generic'), gse157585),
    'GSE9103':   ('C_bin', ('series', None), gse9103),
    'GSE98613':  ('C_bin', ('series', None), gse98613),
    'GSE87105':  ('C_bin', ('series', None), gse87105),
    'GSE28392':  ('FIB', ('series', None), gse28392),
    'GSE235781': ('FIB', ('counts', 'GSE235781_counts_geo.txt.gz', 'trappe'), gse235781),
    'GSE200398': ('VAL', ('counts', 'GSE200398_Kallisto_raw_counts.csv.gz', 'generic'), gse200398),
    'GSE4667':   ('B', ('series', 'GPL96'), gse4667),
    'GSE310878': ('B', ('counts', 'GSE310878_GeneCounts.tsv.gz', 'generic'), gse310878),
    'GSE271607': ('B', ('counts', 'GSE271607_Read_counts.txt.gz', 'generic'), gse271607),
    'GSE310858': ('B', ('counts', 'GSE310858_Read_counts.txt.gz', 'gse310858'), gse310858),
    'GSE5086':   ('B', ('series', None), gse5086),
    'GSE38718':  ('B', ('series', None), gse38718),
    'GSE242202': ('S6', ('counts', 'GSE242202_Read_counts.txt.gz', 'generic'), gse242202),
    'GSE25941':  ('S9', ('series', None), gse25941),
}
# 发现集：配套项目 的 11 个衰老队列（用配套项目 的 cohorts.py 规则与 02_build.py 的读取函数，只读引用）
DISCOVERY = ['GSE95675', 'GSE47881', 'GSE28422', 'GSE8479', 'GSE164471', 'GTEx', 'GSE18732', 'GSE25462', 'GSE19420', 'GSE117339', 'GSE202295']
