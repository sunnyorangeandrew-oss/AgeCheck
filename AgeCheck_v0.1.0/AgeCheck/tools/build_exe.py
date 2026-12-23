"""打包 Windows 免安装版：dist/AgeCheck/AgeCheck.exe（文件夹形式，启动快），再压成 AgeCheck_Windows.zip。
需要 PyInstaller（pip install pyinstaller）。用法：python -I tools/build_exe.py [--out 输出目录]"""
import os, sys, shutil, argparse, subprocess, zipfile
TOOL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# 只需要 numpy、pandas、scipy；在装了很多包的环境（如 Anaconda）里打包时，排除 pandas 等的可选依赖，避免体积膨胀
EXCLUDE = ('matplotlib', 'tkinter', 'IPython', 'ipykernel', 'jupyter', 'jupyter_client', 'notebook', 'nbformat', 'traitlets', 'PyQt5', 'PyQt6', 'PySide2', 'PySide6',
           'sklearn', 'numba', 'llvmlite', 'sympy', 'pytest', 'bokeh', 'panel', 'holoviews', 'hvplot', 'param', 'pyviz_comms', 'datashader', 'grpc', 'google',
           'pyarrow', 'cryptography', 'OpenSSL', 'PIL', 'dask', 'distributed', 'sqlalchemy', 'openpyxl', 'xlrd', 'xlsxwriter', 'lxml', 'bs4', 'botocore',
           'boto3', 's3fs', 'fsspec', 'tables', 'h5py', 'zmq', 'tornado', 'jinja2', 'babel', 'docutils', 'sphinx', 'nltk', 'skimage', 'cv2', 'torch',
           'tensorflow', 'plotly', 'altair', 'statsmodels', 'xarray', 'numexpr', 'bottleneck', 'pygments', 'jedi', 'parso', 'psutil', 'networkx',
           'astropy', 'erfa', 'gevent', 'requests', 'urllib3', 'yaml', 'toolz', 'cloudpickle', 'msgpack', 'lz4', 'zstandard', 'brotli', 'fastparquet',
           'pyodbc', 'MySQLdb', 'psycopg2', 'black', 'jsonschema', 'win32com', 'pythonwin', 'nacl', 'bcrypt', 'paramiko', 'zope', 'twisted')   # pycparser / cffi 不能排除：桌面窗口组件 pythonnet 依赖它们


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--out', default=os.path.join(TOOL, 'build_exe')); a = ap.parse_args()
    work = os.path.abspath(a.out); stage = os.path.join(work, 'stage')
    shutil.rmtree(stage, ignore_errors=True); os.makedirs(stage)
    # 查看器页面与结果库（不带日志）
    shutil.copytree(os.path.join(TOOL, 'viewer'), os.path.join(stage, 'viewer'), ignore=shutil.ignore_patterns('*.log', '*.part'))
    shutil.copytree(os.path.join(TOOL, 'agecheck', 'benchmarks'), os.path.join(stage, 'benchmarks'))
    sep = ';' if os.name == 'nt' else ':'
    cmd = [sys.executable, '-m', 'PyInstaller', '--noconfirm', '--clean', '--onedir', '--windowed', '--name', 'AgeCheck', '--icon', os.path.join(TOOL, 'agecheck.ico'),
           '--distpath', os.path.join(work, 'dist'), '--workpath', os.path.join(work, 'build'), '--specpath', work,
           '--paths', TOOL,
           '--add-data', f'{os.path.join(stage, "viewer")}{sep}viewer',
           '--add-data', f'{os.path.join(stage, "benchmarks")}{sep}agecheck/benchmarks',
           '--hidden-import', 'agecheck.cli', '--hidden-import', 'agecheck.gtex_v10_files', '--hidden-import', 'webview.platforms.winforms', '--hidden-import', 'webview.platforms.edgechromium', '--hidden-import', 'clr',
           *sum([['--exclude-module', m] for m in EXCLUDE], []),
           os.path.join(TOOL, 'agecheck_app.py')]
    print(' '.join(cmd), flush=True); subprocess.check_call(cmd)
    app = os.path.join(work, 'dist', 'AgeCheck')
    for f in ('README.md', 'ATTRIBUTION.md'): shutil.copy(os.path.join(TOOL, f), app)
    # 快速上手指南（含截图）与体验数据，放在 exe 旁边
    shutil.copytree(os.path.join(TOOL, 'docs', 'quickstart'), os.path.join(app, '快速上手指南'), dirs_exist_ok=True)
    shutil.copytree(os.path.join(TOOL, 'docs', 'manual'), os.path.join(app, '操作手册 User Guide'), dirs_exist_ok=True)
    subprocess.check_call([sys.executable, '-I', os.path.join(TOOL, 'tools', 'make_demo_data.py'), '--out', os.path.join(app, '体验数据')])
    open(os.path.join(app, '体验数据', '说明.txt'), 'w', encoding='utf-8-sig').write(
        '本文件夹全部是模拟数据，不是任何真实研究或真实 GTEx 的数据，只用于练习 AgeCheck 的操作。\n'
        '用法见“快速上手指南\\AgeCheck_Quick_Start_zh.html”第 4–7 节。\n')
    open(os.path.join(app, '使用说明.txt'), 'w', encoding='utf-8-sig').write(
        'AgeCheck（衰老信号体检）Windows 免安装版\n\n'
        '1. 先把压缩包完整解压到自己的文件夹（不要在压缩包里直接双击，也不建议放进 C:\\Program Files），再双击 AgeCheck.exe；关闭窗口即退出。\n'
        '   第一次运行时 Windows 可能提示“已保护你的电脑”（程序没有数字签名），点“更多信息”→“仍要运行”。\n'
        '2. 需要 Windows 10/11 自带的 Microsoft Edge WebView2 组件（一般已内置）；缺少时程序会提示并改用浏览器打开。\n'
        '3. 看结果：点顶部各页。分析自己的数据：点“分析”，选文件，点“开始分析”。快速上手见《AgeCheck 快速上手指南》和“体验数据”文件夹。\n'
        '4. 结果默认保存在本文件夹下的 AgeCheck_workspace；可在“分析”页底部“结果保存位置”改到别的文件夹。程序出错时查看工作区里的 agecheck.log。\n'
        '5. 批量复查文献、看原始表达散点要用 GTEx v10 原始文件（没有打包，54 个组织共约 1 GB）：用到时软件会列出要下载的文件和大小，点了才从 GTEx 官方下载（不用登录，核对 MD5，可断点续传）；\n'
        '   也可以在“分析”页底部“GTEx 数据”里勾选下载，或填写已经下载好的文件夹。网络连不上 GTEx 时，界面会给出手动下载地址。\n'
        '6. 你的数据只在本机处理，不会上传；联网只用于上面第 5 条从 GTEx 官方下载公开数据。内置活人基准的出处与许可见 ATTRIBUTION.md。\n')
    z = os.path.join(work, 'AgeCheck_Windows.zip')
    with zipfile.ZipFile(z, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as Z:
        for root, _, files in os.walk(app):
            for f in files:
                p = os.path.join(root, f); Z.write(p, os.path.join('AgeCheck', os.path.relpath(p, app)))
    print(f'完成：{app}\n压缩包：{z}（{os.path.getsize(z) / 1048576:.0f} MB）')


if __name__ == '__main__':
    main()
