"""只做下载加速：按 起点/步长 预先下载样本字段原文到 fields_raw（与 bx_fields.py 同一 URL、同一文件名），不做任何解析。
bx_fields.py 遇到已存在的原文会直接复用，所以结果与串行下载相同。用法：python -I bx_prefetch.py <检索输出目录> <起点> <步长>"""
import sys, os, time, urllib.request
d, start, step = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
raw = os.path.join(d, 'fields_raw'); os.makedirs(raw, exist_ok=True)
U = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={}&targ=gsm&view=brief&form=text'
gses = [g.strip() for g in open(os.path.join(d, 'keep_gse.txt')) if g.strip()]
for g in gses[start::step]:
    fs = os.path.join(raw, g + '_gsm.txt')
    if os.path.exists(fs): continue
    for i in range(5):
        try:
            with urllib.request.urlopen(U.format(g), timeout=180) as r: t = r.read().decode('utf-8', 'replace')
            tmp = fs + '.part'; open(tmp, 'w', encoding='utf-8').write(t)
            if not os.path.exists(fs): os.replace(tmp, fs)
            else: os.remove(tmp)
            break
        except Exception as e:
            time.sleep(4 + 5 * i)
    time.sleep(0.5)
print('prefetch done', start, step)
