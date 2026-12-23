"""AgeCheck 桌面版入口（打包成 AgeCheck.exe）：在独立的程序窗口中打开界面，关闭窗口即退出。
窗口由系统自带的 WebView2 组件显示（Windows 10/11 已内置）；电脑上没有该组件时，自动改用默认浏览器打开。
源码运行：python -I agecheck_app.py [--port 8765] [--browser]"""
import os, sys, argparse, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from agecheck import viewer_server


def _log_to_file():
    """无控制台的窗口版没有 stdout，把输出写到工作区的 agecheck.log，便于报错时查看"""
    if sys.stdout is None or sys.stderr is None:
        os.makedirs(viewer_server.HOME, exist_ok=True)
        f = open(os.path.join(viewer_server.HOME, 'agecheck.log'), 'a', encoding='utf-8', buffering=1)
        sys.stdout = sys.stdout or f; sys.stderr = sys.stderr or f


class Api:
    """给界面用的少量本机功能（只在独立窗口版里有）"""
    def pick_folder(self, start=''):
        import webview
        kind = getattr(getattr(webview, 'FileDialog', None), 'FOLDER', None) or webview.FOLDER_DIALOG
        r = webview.windows[0].create_file_dialog(kind, directory=start if start and os.path.isdir(start) else '')
        return (r[0] if isinstance(r, (list, tuple)) else r) if r else ''


def _message(text):
    try:
        import ctypes; ctypes.windll.user32.MessageBoxW(None, text, 'AgeCheck', 0x10)
    except Exception:
        print(text)


if __name__ == '__main__':
    _log_to_file()
    ap = argparse.ArgumentParser(prog='AgeCheck'); ap.add_argument('--port', type=int, default=8765)
    ap.add_argument('--counts-dir', default=None); ap.add_argument('--meta-dir', default=None)
    ap.add_argument('--browser', action='store_true', help='用浏览器打开（旧方式），不开独立窗口')
    ap.add_argument('--no-browser', action='store_true', help='只启动服务，不开任何窗口（测试用）')
    a = ap.parse_args()
    try:
        if a.browser or a.no_browser:
            viewer_server.serve(a.port, a.counts_dir, a.meta_dir, open_browser=a.browser); sys.exit(0)
        try:
            import webview
        except ImportError:   # 源码运行且没装 pywebview：用浏览器打开（与旧版相同）
            viewer_server.serve(a.port, a.counts_dir, a.meta_dir, open_browser=True); sys.exit(0)
        url = viewer_server.serve(a.port, a.counts_dir, a.meta_dir, open_browser=False, block=False)
        try:
            webview.settings['ALLOW_DOWNLOADS'] = True                  # 图表 PNG/SVG、表格 TSV 的导出
            webview.settings['OPEN_EXTERNAL_LINKS_IN_BROWSER'] = True   # 外部链接（如 PubMed）用默认浏览器打开
            webview.create_window('AgeCheck 衰老信号体检', url, width=1360, height=880, min_size=(960, 640), text_select=True, js_api=Api())
            webview.start(private_mode=False, storage_path=os.path.join(viewer_server.HOME, 'webview'))
        except Exception:
            print(traceback.format_exc())
            import webbrowser; webbrowser.open(url)
            _message('未能打开独立窗口（可能缺少 Microsoft Edge WebView2 组件），已改用浏览器打开。\n关闭本提示后程序会继续运行，结束时请在任务管理器中关闭 AgeCheck。')
            import threading; threading.Event().wait()
        os._exit(0)   # 窗口关闭即结束全部后台线程
    except Exception as e:
        print(traceback.format_exc()); _message(f'启动失败：{e}\n详细信息见 {os.path.join(viewer_server.HOME, "agecheck.log")}'); sys.exit(1)
