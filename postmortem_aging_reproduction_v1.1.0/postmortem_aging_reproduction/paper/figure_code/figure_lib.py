"""衰老稿新图的公用部件：组内风格画布 + 结论标题 + 底部图例条；颜色含义全文固定：红 = 未校正 / 被死亡方式扭曲，深蓝 = 校正后。"""
import json
import numpy as np
import pandas as pd
from canvas import *
from matplotlib.patches import Ellipse, Rectangle

HERE = Path(__file__).resolve().parents[1]; PROJ = HERE.parent
W, X0 = 180.0, 6.0


def tissue(s): return json.load(open(PROJ / "agecheck_tool" / "viewer" / "data" / "tissue" / f"{s}.json", encoding="utf-8"))
def arr(v): return np.array([np.nan if x is None else x for x in v], float)
def tsv(p): return pd.read_csv(PROJ / p, sep="\t")
def num(v, d=2, plus=True): return (f"{v:+.{d}f}" if plus else f"{v:.{d}f}").replace("-", "−")


def concord():
    """21 组比较：每个组织和活体数据集，校正前后的一致性、差值和区间"""
    R = []
    for f in sorted((PROJ / "agecheck_tool" / "viewer" / "data" / "tissue").glob("*.json")):
        t = json.load(open(f, encoding="utf-8"))
        for b in t.get("benchmarks", []):
            c = {x["handling"]: x for x in t["conc"] if x["benchmark"] == b["id"]}
            if "H3" in c: R.append(dict(tissue=t["name"], bench=b["id"], n=b["n"], rel=b["reliability"], donors=c["H1"]["n_donors"], genes=c["H1"]["n_genes"], h1=c["H1"]["M1"], h2=c["H2"]["M1"],
                                        h3=c["H3"]["M1"], d=c["H3"]["dM1"], lo=c["H3"]["lo95"], hi=c["H3"]["hi95"], better=c["H3"]["label"] == "改善"))
    return pd.DataFrame(R)


TN = {"Whole Blood": "Blood", "Muscle - Skeletal": "Muscle", "Breast - Mammary Tissue": "Breast", "Colon - Sigmoid": "Colon, sigmoid", "Colon - Transverse": "Colon, transverse", "Lung": "Lung",
      "Skin - Not Sun Exposed (Suprapubic)": "Skin, not sun-exposed", "Skin - Sun Exposed (Lower leg)": "Skin, sun-exposed", "Small Intestine - Terminal Ileum": "Small intestine", "Adipose - Subcutaneous": "Adipose tissue"}


def base(title, H):
    C = Canvas(W, H); C.frame(); assert tw(title, True) < W - 12, title
    C.txt(W / 2, 6.0, title, bold=True, ha="center"); return C


def dot(fc, ec, r=1.0, lw=0.8): return (lambda C, x, y: C.ov.add_patch(Circle((x + r, y), r, fc=fc, ec=ec, lw=lw, zorder=6)), 2 * r)
def swatch(fc, ec=None, lw=0.7): return (lambda C, x, y: C.box(x, y - 1.4, 5.0, 2.8, ec=ec or fc, fc=fc, lw=lw, r=0.4, z=5), 5.0)
def bar_(col=BLK, lw=0.9, cap=0.8):
    def d(C, x, y):
        C.line([x, x + 6.0], [y, y], color=col, lw=lw, z=5)
        if cap: [C.line([u, u], [y - cap, y + cap], color=col, lw=lw, z=5) for u in (x, x + 6.0)]
    return d, 6.0
def line_(col, lw=1.8, ls="-"): return (lambda C, x, y: C.line([x, x + 6.0], [y, y], color=col, lw=lw, ls=ls, z=5), 6.0)
def tick_(col=BLK, lw=1.4): return (lambda C, x, y: C.line([x + 0.6] * 2, [y - 1.7, y + 1.7], color=col, lw=lw, z=5), 1.2)
def arrow_(col=BLK, lw=1.1): return (lambda C, x, y: C.seg([(x, y), (x + 6.4, y)], color=col, lw=lw), 6.4)


def divider(C, p, q): C.line([p[0], q[0]], [p[1], q[1]], color="#8A8A8A", lw=0.6, ls=(0, (4.0, 2.6)), z=1.2)


def openkey(C, xc, y, items, gap=5.0):
    """无框图例：一行，以 xc 居中，放在图的上方"""
    x = xc - (sum(g[1] + 1.3 + tw(l) for g, l in items) + gap * (len(items) - 1)) / 2
    for (draw, gw), l in items: draw(C, x, y); C.txt(x + gw + 1.3, y, l); x += gw + 1.3 + tw(l) + gap


def legend(C, y, rows):
    """rows = [[(图元, 标签), ...], ...]；返回图例条的高度"""
    h = 5.6 * len(rows) + 2.8; C.box(X0, y, W - 2 * X0, h, ec=S3, fc=tint(S0, 0.25), lw=LW, r=1.0, z=3)
    for i, row in enumerate(rows):
        need = sum(g[1] + 1.6 + tw(l) for g, l in row); free = W - 2 * X0 - 9.0 - need; assert free > 0, need
        gap = min(free / max(len(row) - 1, 1), 22.0); x = X0 + 4.5 + (free - gap * (len(row) - 1)) / 2; yk = y + 4.2 + i * 5.6
        for (draw, gw), l in row: draw(C, x, yk); C.txt(x + gw + 1.6, yk, l); x += gw + 1.6 + tw(l) + gap
    return h


def ylabels(C, ax_x, ax_y, ax_h, labs, ylim, bold=(), cols=None):
    """左侧类别标签：按数据坐标换算到画布，右对齐"""
    for i, l in enumerate(labs):
        yy = ax_y + (i - ylim[1]) / (ylim[0] - ylim[1]) * ax_h
        C.txt(ax_x - 2.0, yy, l, ha="right", bold=i in bold, color=(cols[i] if cols else BLK))
