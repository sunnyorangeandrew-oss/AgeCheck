"""本项目配置。本机运行。"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(HERE)                                   # analysis/
ROOT04 = os.path.dirname(PROJ)                                 # project_root/
COMMON = os.path.join(HERE, 'common')                        # 配套项目 共用模块（只读引用，不修改）
TOPIC1 = os.environ.get('MUSCLE_HELPERS', os.path.join(HERE, 'muscle_helpers'))   # 发现队列的读取规则（只读引用）
DATA = os.path.join(PROJ, 'data')                              # 下载数据（与代码分开）
DISC_DATA = os.path.join(DATA, 'discovery')                    # 发现队列（配套项目 的 11 个衰老队列）
PROC = os.environ.get('AGING_PROC', os.path.join(PROJ, 'processed'))   # 环境变量只供 a00_selftest.py 用合成数据测试
RES = os.environ.get('AGING_RES', os.path.join(PROJ, 'results'))
GTEX_LOCAL = os.path.join(DATA, 'gtex_v8')
GTEX = {'counts': os.path.join(GTEX_LOCAL, 'gene_reads_2017-06-05_v8_muscle_skeletal.gct.gz'),
        'samples': os.path.join(GTEX_LOCAL, 'GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt'),
        'subjects': os.path.join(GTEX_LOCAL, 'GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt')}
# GSE18732（GPL9486，Ensembl 转录本探针）需要 GTF；配套项目 在服务器上用的是 Ensembl 112，这里用同一版本
GTF_URL = 'https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz'
GTF = os.path.join(DATA, 'ref', 'Homo_sapiens.GRCh38.112.gtf.gz')
SEED = 20261028
NBOOT = 2000
EQ_BOUND = 0.03          # “无实质掩盖”的等效界值（SD/10 岁）
