"""Shared drawing helpers for the v4 figures.

Group style (figure-style skill): slate palette, one red focal accent, boxed plots, elbow connectors, one font size,
panel letters under the panels, black-outlined text boxes, dashed outer frame, no titles.
Pure matplotlib. The canvas is in millimetres with the y axis pointing down.
"""
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
from PIL import ImageFont, Image

OUT = Path(__file__).resolve().parents[1] / "figures"; OUT.mkdir(exist_ok=True)   # 

S0, S1, S2, S3, S4, S5 = "#DDE3E9", "#BDC7CF", "#9DABB5", "#7D8E9C", "#5D7282", "#3D5568"
DARK = "#2C3E50"         # this study
OLD = "#B07A3A"          # earlier reading (muted amber; outlines and small marks only)
RED = "#B64342"          # focal accent
BLK = "#191919"
MITO = "#B8656E"         # mitochondria
FS, LW = 6.5, 0.7

mpl.rcParams.update({
    "font.family": "Arial", "font.size": FS, "axes.labelsize": FS, "xtick.labelsize": FS, "ytick.labelsize": FS,
    "mathtext.default": "regular", "axes.edgecolor": BLK, "axes.labelcolor": BLK, "text.color": BLK,
    "xtick.color": BLK, "ytick.color": BLK, "axes.linewidth": LW, "xtick.major.width": LW, "ytick.major.width": LW,
    "xtick.major.size": 2.2, "ytick.major.size": 2.2, "xtick.major.pad": 1.8, "ytick.major.pad": 1.8, "axes.labelpad": 2.0,
    "axes.spines.top": True, "axes.spines.right": True, "pdf.fonttype": 42, "svg.fonttype": "none",
})
_f = ImageFont.truetype("arial.ttf", 100); _fb = ImageFont.truetype("arialbd.ttf", 100)


def mix(c1, c2, a):
    """c1 moved a fraction `a` of the way to c2."""
    p, q = np.array(mpl.colors.to_rgb(c1)), np.array(mpl.colors.to_rgb(c2))
    return tuple(p + (q - p) * a)


def tint(c, a):
    """Colour c at strength a over white."""
    return mix("#ffffff", c, a)


def shade(c, a):
    return mix(c, "#000000", a)


def tw(s_, bold=False):
    """Width of a string in mm at the figure font size."""
    return (_fb if bold else _f).getlength(s_) / 100 * FS * 0.3528


def rrect(x, y, w, h, r, n=10):
    """Rounded rectangle as polygon points."""
    r = min(r, w / 2, h / 2); t = np.linspace(0, np.pi / 2, n); pts = []
    for cx, cy, a0 in ((x + w - r, y + r, -np.pi / 2), (x + w - r, y + h - r, 0), (x + r, y + h - r, np.pi / 2), (x + r, y + r, np.pi)):
        pts += [(cx + r * np.cos(a0 + u), cy + r * np.sin(a0 + u)) for u in t]
    return np.array(pts)


def rot(pts, deg, cx, cy):
    a = np.radians(deg); p = np.asarray(pts, float) - (cx, cy)
    return np.column_stack([p[:, 0] * np.cos(a) - p[:, 1] * np.sin(a), p[:, 0] * np.sin(a) + p[:, 1] * np.cos(a)]) + (cx, cy)


class Canvas:
    def __init__(self, W, H):
        self.W, self.H = W, H
        self.fig = plt.figure(figsize=(W / 25.4, H / 25.4))
        self.ov = self.fig.add_axes([0, 0, 1, 1]); self.ov.set_xlim(0, W); self.ov.set_ylim(H, 0); self.ov.axis("off")
        self.ov.set_autoscale_on(False)

    # ---- primitives -----------------------------------------------------------------
    def poly(self, pts, fc="none", ec="none", lw=0.0, z=3, ls="-", alpha=None, closed=True):
        p = Polygon(np.asarray(pts), closed=closed, fc=fc, ec=ec, lw=lw, ls=ls, zorder=z, alpha=alpha, joinstyle="round", capstyle="round")
        self.ov.add_patch(p); return p

    def gpoly(self, pts, cols, z=3, ec="none", lw=0.0, horizontal=False, stops=None):
        """Polygon with a linear gradient (top to bottom, or left to right)."""
        pts = np.asarray(pts, float)
        clip = self.poly(pts, fc="none", ec="none", z=z)
        rgba = np.array([mpl.colors.to_rgba(c) for c in cols]); stops = np.linspace(0, 1, len(cols)) if stops is None else np.asarray(stops)
        t = np.linspace(0, 1, 160); arr = np.column_stack([np.interp(t, stops, rgba[:, k]) for k in range(4)])
        arr = arr[None, :, :] if horizontal else arr[:, None, :]
        x0, y0 = pts.min(0) - 0.15; x1, y1 = pts.max(0) + 0.15
        im = self.ov.imshow(arr, extent=(x0, x1, y1, y0), origin="upper", aspect="auto", zorder=z, interpolation="bilinear")
        im.set_clip_path(clip)
        if lw:
            self.poly(pts, fc="none", ec=ec, lw=lw, z=z + 0.05)

    def line(self, xs, ys, color=BLK, lw=LW, z=6, ls="-", cap="butt", alpha=None):
        self.ov.plot(xs, ys, color=color, lw=lw, ls=ls, zorder=z, solid_capstyle=cap, dash_capstyle="butt", solid_joinstyle="round", alpha=alpha)

    def shadow(self, cx, cy, rx, ry, alpha=0.22, z=1.5, color="#1D2A36"):
        """Soft elliptical shadow."""
        g = np.linspace(-1, 1, 81); X, Y = np.meshgrid(g, g); a = np.clip(1 - (X ** 2 + Y ** 2), 0, 1) ** 1.6 * alpha
        arr = np.zeros((81, 81, 4)); arr[..., :3] = mpl.colors.to_rgb(color); arr[..., 3] = a
        self.ov.imshow(arr, extent=(cx - rx, cx + rx, cy + ry, cy - ry), origin="upper", aspect="auto", zorder=z, interpolation="bilinear")

    def bead(self, x, y, r, col, z=6, ec=None, lw=0.3):
        """Small sphere: body, soft lower shade, highlight."""
        self.ov.add_patch(Circle((x, y), r, fc=col, ec=shade(col, 0.30) if ec is None else ec, lw=lw, zorder=z))
        self.ov.add_patch(Circle((x - r * 0.30, y - r * 0.32), r * 0.34, fc="white", ec="none", alpha=0.55, zorder=z + 0.01))

    def txt(self, x, y, s_, bold=False, color=BLK, ha="left", va="center", z=10, **kw):
        self.ov.text(x, y, s_, ha=ha, va=va, fontsize=FS, fontweight="bold" if bold else "normal", color=color, zorder=z, **kw)

    def box(self, x, y, w, h, ec=BLK, fc="white", lw=LW, r=0.9, ls="-", z=2):
        return self.poly(rrect(x, y, w, h, r), fc=fc, ec=ec, lw=lw, ls=ls, z=z)

    def seg(self, pts, color=BLK, lw=LW, ls="-", head="arrow", z=7, hl=1.9):
        """Connector that runs only horizontally and vertically. head: 'arrow', 'bar' or None."""
        for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
            assert abs(x0 - x1) < 1e-6 or abs(y0 - y1) < 1e-6, "connectors run horizontally or vertically"
        xs, ys = map(list, zip(*pts)); (x0, y0), (x1, y1) = pts[-2], pts[-1]
        d = np.array([x1 - x0, y1 - y0]); d = d / np.hypot(*d); n = np.array([-d[1], d[0]])
        if head == "arrow":
            xs[-1] -= d[0] * hl * 0.7; ys[-1] -= d[1] * hl * 0.7
        self.ov.plot(xs, ys, color=color, lw=lw, ls=ls, solid_capstyle="butt", solid_joinstyle="miter", zorder=z)
        p = np.array([x1, y1])
        if head == "arrow":
            b = p - d * hl
            self.ov.add_patch(Polygon([p, b + n * hl * 0.4, b - n * hl * 0.4], closed=True, fc=color, ec=color, lw=0.2, zorder=z + 0.1))
        elif head == "bar":
            self.ov.plot([p[0] - n[0] * 1.5, p[0] + n[0] * 1.5], [p[1] - n[1] * 1.5, p[1] + n[1] * 1.5], color=color, lw=lw * 1.6,
                         solid_capstyle="butt", zorder=z + 0.1)

    # ---- group-style furniture ------------------------------------------------------
    def frame(self, m=1.5):
        self.box(m, m, self.W - 2 * m, self.H - 2 * m, ec="#4A4A4A", fc="none", lw=0.7, r=0.01, ls=(0, (4.0, 2.6)), z=1)

    def pill(self, x, y, label, col, center=False):
        """Header tag: coloured outline, pale fill of the same colour. Returns its width."""
        w = tw(label, True) + 4.0; x = x - w / 2 if center else x
        self.box(x, y, w, 4.8, ec=col, fc=tint(col, 0.10), lw=0.9, r=0.8, z=8)
        self.txt(x + w / 2, y + 2.45, label, bold=True, color=col, ha="center"); return w

    def wrap(self, s_, w, pad=1.9):
        lines, cur = [], ""
        for wd in s_.split():
            if tw((cur + " " + wd).strip()) > w - 2 * pad:
                lines.append(cur); cur = wd
            else:
                cur = (cur + " " + wd).strip()
        return lines + [cur]

    def textbox(self, x, y, w, s_, h=None, pad=1.9, lh=3.15):
        """Black-outlined explanatory box. Returns its height."""
        lines = self.wrap(s_, w, pad); hb = len(lines) * lh + 2 * pad - 0.7 if h is None else h
        self.box(x, y, w, hb, ec=BLK, fc="white", lw=LW, r=0.6, z=8)
        for i, ln in enumerate(lines):
            self.txt(x + pad, y + pad + 1.2 + i * lh, ln)
        return hb

    def boxheight(self, w, s_, pad=1.9, lh=3.15):
        return len(self.wrap(s_, w, pad)) * lh + 2 * pad - 0.7

    def plabel(self, cx, y, letter):
        self.ov.text(cx, y, letter, ha="center", va="center", fontsize=FS, family="Times New Roman", color=BLK, zorder=10)

    def axes(self, x, y, w, h):
        """Matplotlib axes placed in mm on the canvas (fully boxed)."""
        ax = self.fig.add_axes([x / self.W, 1 - (y + h) / self.H, w / self.W, h / self.H]); ax.set_facecolor("white")
        ax.tick_params(direction="out", top=False, right=False); return ax

    # ---- objects ----------------------------------------------------------------------
    def mito(self, cx, cy, L=15.0, Wd=6.6, ang=0.0, fingers=5, base=MITO, z=5, ghost=False, shadow=True, lw=0.7, fx=None, fwid=None):
        """Mitochondrion in section: outer membrane, inner membrane folded into cristae, matrix."""
        outer = rot(rrect(cx - L / 2, cy - Wd / 2, L, Wd, Wd / 2, n=14), ang, cx, cy)
        if ghost:
            self.poly(outer, fc=tint(base, 0.05), ec=tint(base, 0.75), lw=lw, ls=(0, (2.4, 1.7)), z=z); return
        if shadow:
            self.shadow(cx + 0.25, cy + Wd * 0.50, L * 0.50, Wd * 0.30, 0.16, z - 0.3)
        self.gpoly(outer, [tint(base, 0.16), tint(base, 0.34)], z=z, ec=shade(base, 0.22), lw=lw)
        d = Wd * 0.15; ri = Wd / 2 - d; s_ = L / 2 - d - ri
        xf = np.asarray(fx, float) if fx is not None else (np.linspace(-s_ * 0.86, s_ * 0.86, fingers) if fingers > 1 else np.array([0.0]))
        fw = min(Wd * 0.13, (xf[1] - xf[0]) * 0.36 if len(xf) > 1 else Wd * 0.13) if fwid is None else fwid; fd = ri * 1.28
        u = np.linspace(0, np.pi, 9); p = [(-s_, -ri)]
        for i, x in enumerate(xf):                                   # top edge, left to right
            if i % 2 == 0:
                yc = -ri + fd - fw / 2
                p += [(x - fw / 2, -ri), (x - fw / 2, yc)] + [(x - fw / 2 * np.cos(v), yc + fw / 2 * np.sin(v)) for v in u] + [(x + fw / 2, -ri)]
        p += [(s_ + ri * np.sin(v), -ri * np.cos(v)) for v in u]     # right cap
        for i, x in list(enumerate(xf))[::-1]:                       # bottom edge, right to left
            if i % 2 == 1:
                yc = ri - fd + fw / 2
                p += [(x + fw / 2, ri), (x + fw / 2, yc)] + [(x + fw / 2 * np.cos(v), yc - fw / 2 * np.sin(v)) for v in u] + [(x - fw / 2, ri)]
        p += [(-s_ - ri * np.sin(v), ri * np.cos(v)) for v in u]     # left cap
        inner = rot(np.array(p) + (cx, cy), ang, cx, cy)
        self.gpoly(inner, [tint(base, 0.46), tint(base, 0.70)], z=z + 0.1, ec=shade(base, 0.12), lw=lw * 0.85)
        hx = np.linspace(-L * 0.30, L * 0.30, 30)                    # highlight along the upper edge
        hi = rot(np.column_stack([hx, np.full_like(hx, -Wd / 2 + d * 0.45)]) + (cx, cy), ang, cx, cy)
        self.line(hi[:, 0], hi[:, 1], color="white", lw=0.7, z=z + 0.2, cap="round", alpha=0.75)
        return dict(d=d, ri=ri, s=s_, xf=xf, fw=fw, fd=fd)       # geometry of the section, in local coordinates

    def save(self, stem, preview=2200):
        for ext in ("pdf", "svg"):
            self.fig.savefig(OUT / f"{stem}.{ext}", dpi=600)
        self.fig.savefig(OUT / f"{stem}.png", dpi=400)
        im = Image.open(OUT / f"{stem}.png").convert("RGB"); im.thumbnail((preview, preview)); im.save(OUT / f"{stem}_preview.png")


# =============================================================================================================
# High-quality objects: shaded spheres and a mitochondrion in section with double membranes and organic cristae
# =============================================================================================================
from matplotlib.path import Path as _MPath

_SPRITES = {}


def _sprite(col, n=72):
    """RGBA image of a lit sphere (light from the upper left)."""
    key = (mpl.colors.to_hex(col), n)
    if key not in _SPRITES:
        g = np.linspace(-1, 1, n); X, Y = np.meshgrid(g, g); R = np.hypot(X, Y)
        Z = np.sqrt(np.clip(1 - R ** 2, 0, 1)); lx, ly, lz = np.array([-0.45, -0.55, 0.70]) / np.linalg.norm([-0.45, -0.55, 0.70])
        dif = np.clip(X * lx + Y * ly + Z * lz, 0, 1)
        base = np.array(mpl.colors.to_rgb(col)); rgb = base[None, None, :] * (0.50 + 0.62 * dif[..., None]) * (0.82 + 0.18 * Z[..., None])
        spec = np.exp(-((X + 0.34) ** 2 + (Y + 0.40) ** 2) / 0.045) * 0.70
        rgb = np.clip(rgb * (1 - spec[..., None]) + spec[..., None], 0, 1)
        a = np.clip((1 - R) * n / 2.2, 0, 1)
        _SPRITES[key] = np.dstack([rgb, a])
    return _SPRITES[key]


def _sphere(self, x, y, r, col, z=6):
    self.ov.imshow(_sprite(col), extent=(x - r, x + r, y + r, y - r), origin="upper", aspect="auto", zorder=z, interpolation="bilinear")


Canvas.sphere = _sphere


def _mito_hq(self, cx, cy, L=60.0, Wd=23.0, ang=-3.0, n_cristae=8, base=MITO, z=4, seed=3, x_span=(-0.74, 0.74), bend=0.07,
             shadow=True, lwk=1.0):
    """Mitochondrion in section: bean-shaped body, double-line outer and inner membranes, finger-like cristae of varied
    length and tilt. Returns to_canvas(), the matrix polygon in local coordinates, and the two sides of every crista."""
    rg = np.random.default_rng(seed)
    a, b, n = L / 2, Wd / 2, 2.7
    gap = Wd * 0.105; ai, bi = a - gap, b - gap

    def sup(aa, bb, t):
        c, s_ = np.cos(t), np.sin(t)
        return np.column_stack([aa * np.sign(c) * np.abs(c) ** (2 / n), bb * np.sign(s_) * np.abs(s_) ** (2 / n)])

    def to_canvas(p):
        p = np.atleast_2d(np.asarray(p, float)).copy()
        p[:, 1] += bend * Wd * ((p[:, 0] / a) ** 2 - 0.4)                 # gentle bean bend: the ends drop
        return rot(p + (cx, cy), ang, cx, cy)

    edge = lambda x, sg: sg * bi * (1 - np.clip(np.abs(x / ai), 0, 1) ** n) ** (1 / n)  # noqa: E731  inner boundary, sg=-1 top
    w = Wd * 0.105                                                         # crista width
    xs = np.linspace(x_span[0] * a, x_span[1] * a, n_cristae) + rg.uniform(-0.10, 0.10, n_cristae) * w * 2
    fingers = []
    for i, xf in enumerate(xs):
        sg = -1 if i % 2 == 0 else 1                                       # even: from the top
        th = np.radians(rg.uniform(-7, 7)); ln = 2 * abs(edge(xf, sg)) * rg.uniform(0.60, 0.74)
        dr = np.array([np.sin(th), -sg * np.cos(th)]); ex = np.array([abs(dr[1]), -np.sign(dr[1]) * dr[0]])
        u = np.linspace(0, ln - w * 0.6, 26); ph = rg.uniform(0, np.pi); amp = w * rg.uniform(0.10, 0.22)
        cen = np.array([xf, edge(xf, sg)]) + np.outer(u, dr) + np.outer(amp * np.sin(np.pi * u / ln * 1.4 + ph) * np.clip(u / (ln * 0.25), 0, 1), ex)
        hw = w / 2 * (1 + 0.22 * np.clip((u - ln * 0.55) / (ln * 0.3), 0, 1))  # slightly bulbous end
        A = cen - ex * hw[:, None]; B = cen + ex * hw[:, None]
        A[0] = (xf - w / 2, edge(xf - w / 2, sg)); B[0] = (xf + w / 2, edge(xf + w / 2, sg))
        psi = np.linspace(0, np.pi, 14)[1:-1]
        tipAB = cen[-1] + hw[-1] * (-np.outer(np.cos(psi), ex) + np.outer(np.sin(psi), dr))
        fingers.append(dict(x=xf, sg=sg, A=A, B=B, tip=tipAB, cen=cen, hw=hw, dr=dr, ex=ex, ln=ln))
    # matrix outline: the inner boundary with a detour down every crista. The boundary is sampled along the angle of
    # the superellipse, so the rounded ends stay smooth.
    def tpar(x, sg):
        c = np.sign(x) * np.abs(np.clip(x / ai, -1, 1)) ** (n / 2); t_ = np.arccos(np.clip(c, -1, 1))
        return 2 * np.pi - t_ if sg == -1 else t_

    def run(t0, t1):
        m_ = max(4, int(abs(t1 - t0) / np.radians(2.5))); return list(sup(ai, bi, np.linspace(t0, t1, m_))[1:-1])

    path = []
    top = sorted([f for f in fingers if f["sg"] == -1], key=lambda f: f["x"]); bot = sorted([f for f in fingers if f["sg"] == 1], key=lambda f: -f["x"])
    t0 = np.pi
    for f in top:
        path += run(t0, tpar(f["x"] - w / 2, -1)) + list(f["A"]) + list(f["tip"]) + list(f["B"][::-1]); t0 = tpar(f["x"] + w / 2, -1)
    path += run(t0, 2 * np.pi); t0 = 0.0
    for f in bot:
        path += run(t0, tpar(f["x"] + w / 2, 1)) + list(f["B"]) + list(f["tip"][::-1]) + list(f["A"][::-1]); t0 = tpar(f["x"] - w / 2, 1)
    path += run(t0, np.pi)
    # the superellipse edge is vertical at the ends; resample those two caps along the angle for a smooth curve
    matrix_l = np.array(path)
    outer = to_canvas(sup(a, b, np.linspace(0, 2 * np.pi, 260))); matrix = to_canvas(matrix_l)
    dark, light = shade(base, 0.38), tint(base, 0.22)
    if shadow:
        self.shadow(cx + L * 0.01, cy + Wd * 0.50, L * 0.52, Wd * 0.26, 0.20, z - 0.5)
    self.gpoly(outer, [tint(base, 0.10), tint(base, 0.20), tint(base, 0.30)], z=z)                       # intermembrane space
    self.gpoly(matrix, [tint(base, 0.44), tint(base, 0.62), tint(base, 0.80)], z=z + 0.1)               # matrix
    clipm = self.poly(matrix, fc="none", ec="none", z=z + 0.15)                                         # soft light in the matrix
    g = np.linspace(-1, 1, 81); X, Y = np.meshgrid(g, g); arr = np.ones((81, 81, 4)); arr[..., 3] = np.clip(1 - (X ** 2 + Y ** 2), 0, 1) ** 1.5 * 0.42
    im = self.ov.imshow(arr, extent=(cx - a * 0.95, cx + a * 0.25, cy + b * 0.35, cy - b * 1.05), origin="upper", aspect="auto", zorder=z + 0.15,
                        interpolation="bilinear"); im.set_clip_path(clipm)
    self.poly(matrix, fc="none", ec=dark, lw=1.55 * lwk, z=z + 0.2); self.poly(matrix, fc="none", ec=light, lw=0.5 * lwk, z=z + 0.25)   # inner membrane
    self.poly(outer, fc="none", ec=dark, lw=2.1 * lwk, z=z + 0.3); self.poly(outer, fc="none", ec=light, lw=0.75 * lwk, z=z + 0.35)   # outer membrane
    t = np.linspace(np.radians(205), np.radians(322), 60)                                              # gloss along the upper edge
    hi = to_canvas(sup(a - gap * 0.45, b - gap * 0.45, t))
    self.line(hi[:, 0], hi[:, 1], color="white", lw=1.1 * lwk, z=z + 0.4, cap="round", alpha=0.70)
    sides = [(to_canvas(f["A"]), to_canvas(f["B"])) for f in fingers]
    return dict(to_canvas=to_canvas, matrix_local=matrix_l, path=_MPath(matrix_l), sides=sides, fingers=fingers, a=a, b=b, ai=ai, bi=bi, w=w)


Canvas.mito_hq = _mito_hq
