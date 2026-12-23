"""活人基准扩充 第 4 步：下载 A 级候选的表达数据（只下载，不读取表达值）。可断点续跑（已存在的文件跳过）。
用法：python -I bx_dl.py [输出目录] [只下载这些编号 ...]（修订：可只下指定编号，便于并行；不指定则全部）"""
import os, sys, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', '..', 'common'))
import geo
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.environ.get('AGING_DATA', 'external_data'), 'benchmarks', 'geo3')
os.makedirs(OUT, exist_ok=True)
# 数据集：(编号, 需要的补充文件正则；None 表示只要 series matrix)
SETS = [('GSE193677', r'MSCCR_Biopsy_counts\.txt\.gz$'),   # 结肠/直肠活检，测序原始计数
        ('GSE161023', None),                                  # 大肠正常黏膜，芯片
        ('GSE164641', r'_RAW\.tar$'),                         # 正常乳腺，测序，逐样本计数
        ('GSE205725', r'_RAW\.tar$'),                         # 正常乳腺，测序，逐样本计数
        ('GSE65907', None), ('GSE56045', None), ('GSE53195', None), ('GSE58137', None),   # 血液
        ('GSE95674', None)]                                   # 皮下脂肪
ONLY = set(sys.argv[2:])
want = lambda k: not ONLY or k in ONLY
for gse, pat in SETS:
    if not want(gse): continue
    print(gse, 'series matrix ...', flush=True); geo.download_series(gse, OUT)
    if pat: print(gse, 'suppl ...', flush=True); geo.download_suppl(gse, pat, OUT)
for gpl in ('GPL10558', 'GPL10904', 'GPL6947'):                # 芯片探针注释（只下载注释表）
    if want(gpl): print(gpl, 'platform ...', flush=True); geo.platform_map(gpl, OUT)
AE = 'https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/995/E-MTAB-8995/Files/'
if want('E-MTAB-8995'):
    for f in ('E-MTAB-8995.sdrf.txt', 'SIT_gene_TPMs.tsv'):      # 健康人表皮，测序 TPM
        print('E-MTAB-8995', f, flush=True); geo.fetch(AE + f, os.path.join(OUT, 'E-MTAB-8995', f))
tag = '_'.join(sorted(ONLY)) if ONLY else 'ALL'
open(os.path.join(OUT, f'DL_DONE_{tag}.txt'), 'w').write('done\n'); print('DL_DONE', tag)
