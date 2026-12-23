"""打包源码版 agecheck_tool.zip，Windows、Linux、macOS 通用：
压缩包内路径一律用正斜杠；start_viewer.sh 标为可执行；不打包本机工作区、构建目录、缓存与日志。
用法：python -I tools/make_source_zip.py [--out 输出路径]"""
import os, sys, zipfile, argparse, time
TOOL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SKIP_DIRS = {'__pycache__', 'workspace', 'build_exe', '.git', '.ipynb_checkpoints', '.pytest_cache'}
SKIP_EXT = ('.log', '.part', '.pyc')
EXEC = {'start_viewer.sh'}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--out', default=os.path.join(os.path.dirname(TOOL), '文献重算_交接包', 'agecheck_tool.zip')); a = ap.parse_args()
    tmp = a.out + '.part'; n = 0
    with zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as Z:
        for root, dirs, files in os.walk(TOOL):
            dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS)
            for f in sorted(files):
                if f.endswith(SKIP_EXT): continue
                p = os.path.join(root, f); arc = 'agecheck_tool/' + os.path.relpath(p, TOOL).replace(os.sep, '/')
                zi = zipfile.ZipInfo(arc, time.localtime(os.path.getmtime(p))[:6]); zi.compress_type = zipfile.ZIP_DEFLATED
                zi.create_system = 3   # 按 Unix 记录权限，Linux / macOS 解压后保留可执行位
                zi.external_attr = ((0o100755 if f in EXEC else 0o100644) & 0xFFFF) << 16
                with open(p, 'rb') as h: Z.writestr(zi, h.read())
                n += 1
    os.replace(tmp, a.out)
    print(f'{a.out}：{n} 个文件，{os.path.getsize(a.out) / 1048576:.1f} MB')


if __name__ == '__main__':
    main()
