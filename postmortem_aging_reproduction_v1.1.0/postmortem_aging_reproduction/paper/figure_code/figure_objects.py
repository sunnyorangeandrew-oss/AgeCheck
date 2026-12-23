"""主图 2–5 用的实物部件：可数的基因格子、大箭头、小人、血管和血细胞、论文页、人体和器官。全部自画，不用素材库。"""
from figure_lib import *
from scipy.interpolate import splprep, splev

VENT, OTH, BLUE, TEAL = "#7A5C99", "#8FA9B8", "#2F6690", "#2E8B7A"      # 呼吸机死亡、其他死亡、校正后、活体
NUC = "#4B3F78"                                   # 中性粒细胞的核
RBC = "#C8595C"                                    # 红细胞的淡色，只作背景


def harrow(C, xa, xb, y, wd=2.6, col=DARK):
    hw, hl = wd / 2 + 1.5, 3.4
    C.gpoly([(xa, y - wd / 2), (xb - hl, y - wd / 2), (xb - hl, y - hw), (xb, y), (xb - hl, y + hw), (xb - hl, y + wd / 2), (xa, y + wd / 2)], [tint(col, 0.35), col], z=5, horizontal=True)


def panel(C, x, y, w, h):
    C.gpoly(rrect(x, y, w, h, 1.8), [tint(S1, 0.06), tint(S1, 0.22)], z=1.5); C.poly(rrect(x, y, w, h, 1.8), fc="none", ec=S3, lw=0.6, z=1.6)


def varr(C, x, y, up, col, s=1.0, z=5):
    d = 1 if up else -1; P = [(0, -1.25), (0.72, -0.25), (0.26, -0.25), (0.26, 1.25), (-0.26, 1.25), (-0.26, -0.25), (-0.72, -0.25)]
    C.poly([(x + u * s, y + d * v * s) for u, v in P], fc=col, ec="none", z=z)


def unit(C, x, y, w, h, same):
    """一格基因：两个箭头反向为红，同向为深蓝"""
    col = DARK if same else RED
    C.gpoly(rrect(x, y, w, h, 0.8, n=6), [tint(col, 0.80), col], z=4, ec=shade(col, 0.25), lw=0.4)
    s = h * 0.29; varr(C, x + w * 0.32, y + h / 2, True, "white", s); varr(C, x + w * 0.68, y + h / 2, same, "white", s)


def grid(C, x, y, n_red, nc=10, nr=10, w=4.7, h=3.5, px=5.3, py=4.1, order="col"):
    for k in range(nc * nr):
        c, r = divmod(k, nr); unit(C, x + c * px, y + r * py, w, h, k >= n_red)
    return (nc - 1) * px + w, (nr - 1) * py + h


def person(C, x, y, vent, s=1.0, z=4, old=False, col=None):
    """小人：头和肩。衣服深色并戴呼吸面罩为呼吸机死亡；头发深色为年轻，白发为年长"""
    k = col or (VENT if vent else OTH); top, bot = tint(k, 0.80 if vent else 0.55), k; ec = shade(k, 0.35)
    t = np.linspace(np.pi, 2 * np.pi, 24); C.gpoly(np.column_stack([x + 2.35 * s * np.cos(t), y + 5.0 * s + 2.75 * s * np.sin(t)]), [top, bot], z=z, ec=ec, lw=0.45)
    t = np.linspace(0, 2 * np.pi, 40); C.gpoly(np.column_stack([x + 1.32 * s * np.cos(t), y + 0.55 * s + 1.62 * s * np.sin(t)]), ["#F8E6D9", "#E5C5B0"], z=z + 0.2, ec="#A98672", lw=0.45)
    t = np.linspace(np.pi, 2 * np.pi, 24); C.poly(np.vstack([np.column_stack([x + 1.42 * s * np.cos(t), y + 0.35 * s + 1.62 * s * np.sin(t)]), np.column_stack([x + 1.3 * s * np.cos(t), y + 0.30 * s + 0.75 * s * np.sin(t)])[::-1]]), fc="white" if old else "#4A3A33", ec="#8E9AA3" if old else "#3A2D27", lw=0.4, z=z + 0.3)
    if vent:
        u = np.linspace(0, 1, 24); hx, hy = x + 0.5 * s + 2.0 * s * u, y + 1.45 * s + 2.9 * s * u ** 1.6; C.line(hx, hy, color=DARK, lw=1.9 * s, z=z + 0.35, cap="round"); C.line(hx, hy, color="#E8EDF1", lw=1.0 * s, z=z + 0.36, cap="round")
        C.poly(rrect(x - 0.82 * s, y + 0.62 * s, 1.64 * s, 1.25 * s, 0.45 * s), fc="white", ec=DARK, lw=0.55, z=z + 0.4)


def neutrophil(C, x, y, r=1.75, z=5, seed=0):
    g = np.random.default_rng(seed); C.shadow(x + 0.1, y + r * 0.85, r * 0.95, r * 0.4, 0.16, z=z - 0.2)
    C.ov.add_patch(Circle((x, y), r, fc="#EFE9F5", ec="#6F6399", lw=0.6, zorder=z))
    for _ in range(14):
        a, q = g.uniform(0, 2 * np.pi), r * np.sqrt(g.uniform(0, 0.72)); C.ov.add_patch(Circle((x + q * np.cos(a), y + q * np.sin(a)), r * 0.05, fc=S3, ec="none", zorder=z + 0.1))
    a0 = g.uniform(0, 2 * np.pi); L = [(x + r * 0.47 * np.cos(a0 + k * 2.0), y + r * 0.47 * np.sin(a0 + k * 2.0)) for k in range(3)]
    C.line([p[0] for p in L], [p[1] for p in L], color=NUC, lw=1.1 * r / 1.75, z=z + 0.2, cap="round")
    for k, p in enumerate(L): C.ov.add_patch(Ellipse(p, r * 0.74, r * 0.58, angle=np.degrees(a0 + k * 2.0) + 70, fc=NUC, ec="none", zorder=z + 0.3))


def rbc(C, x, y, r=1.15, z=4):
    C.ov.add_patch(Circle((x, y), r, fc=tint(RBC, 0.55), ec=tint(RBC, 0.95), lw=0.4, zorder=z)); C.ov.add_patch(Circle((x, y), r * 0.48, fc=tint(RBC, 0.28), ec="none", zorder=z + 0.05))


def vessel(C, x, y, w, h, n_neu, n_rbc=26, seed=1):
    """一段血管：上下管壁，红细胞作背景，中性粒细胞的个数按得分画"""
    g = np.random.default_rng(seed); wl = 1.5; C.gpoly([(x, y), (x + w, y), (x + w, y + h), (x, y + h)], [tint(RBC, 0.10), "white", tint(RBC, 0.10)], z=3)
    for yy in (y, y + h - wl): C.gpoly([(x, yy), (x + w, yy), (x + w, yy + wl), (x, yy + wl)], ["#B9696B", "#DDA3A0", "#B9696B"], z=6, ec="#8E4649", lw=0.4)
    P = []
    def put(r, n, gap):
        c = 0
        for _ in range(60000):
            if c == n: break
            u, v = g.uniform(x + r + 0.4, x + w - r - 0.4), g.uniform(y + wl + r + 0.25, y + h - wl - r - 0.25)
            if all((u - a) ** 2 + (v - b) ** 2 > (r + q + gap) ** 2 for a, b, q in P): P.append((u, v, r)); c += 1
        return c
    assert put(1.75, n_neu, 0.30) == n_neu, "neutrophils do not fit"; put(1.05, n_rbc, 0.12)
    for i, (a, b, r) in enumerate(P): neutrophil(C, a, b, r, seed=i + seed) if r > 1.5 else rbc(C, a, b, r)


def genelist(C, x, y, flip=(), col=DARK, w=25.0, n=12):
    """论文里的一页基因名单：每行一个基因和它的趋势；flip 为校正后调头的行"""
    ups = [1, 1, 0, 1, 0, 1, 1, 0, 1, 1, 0, 1]; h = n * 2.75 + 7.4; f = 4.4; C.shadow(x + w / 2, y + h + 0.5, w / 2 - 0.8, 0.8, 0.18, z=2.5)
    C.gpoly([(x, y), (x + w - f, y), (x + w, y + f), (x + w, y + h), (x, y + h)], ["white", tint(S1, 0.30)], z=3, ec=col, lw=1.0); C.poly([(x + w - f, y), (x + w - f, y + f), (x + w, y + f)], fc=tint(col, 0.30), ec=col, lw=0.7, z=3.1)
    C.line([x + 2.6, x + w - 7.0], [y + 3.2] * 2, color=S5, lw=2.0, z=4)
    for i in range(n):
        yy = y + 7.2 + i * 2.75; r = i in flip; up = bool(ups[i]) ^ r
        if r: C.box(x + 1.4, yy - 1.45, w - 2.8, 2.9, ec=RED, fc=tint(RED, 0.10), lw=0.9, r=0.6, z=3.5)
        C.line([x + 2.8, x + 2.8 + (9.5, 7.5, 10.5, 8.5)[i % 4]], [yy] * 2, color=RED if r else S2, lw=1.5, z=4); varr(C, x + w - 4.6, yy, up, RED if r else S5, 0.92, z=4)
    return h


def page(C, x, y, w=3.3, h=4.4, col=DARK, z=4):
    f = w * 0.30; C.gpoly([(x, y), (x + w - f, y), (x + w, y + f), (x + w, y + h), (x, y + h)], ["white", tint(S1, 0.55)], z=z, ec=col, lw=0.55); C.poly([(x + w - f, y), (x + w - f, y + f), (x + w, y + f)], fc=tint(col, 0.35), ec=col, lw=0.4, z=z + 0.1)
    for k, u in enumerate((0.46, 0.64, 0.82)): C.line([x + w * 0.18, x + w * (0.82 if k < 2 else 0.6)], [y + h * u] * 2, color=tint(col, 0.75), lw=0.6, z=z + 0.1)


# ================================================================ 人体和器官
def smooth(P, n=400, closed=True, s=0.0):
    P = np.array(P, float); P = np.vstack([P, P[:1]]) if closed else P
    tck, _ = splprep(P.T, s=s, per=closed, k=3); return np.column_stack(splev(np.linspace(0, 1, n), tck))


BODY = [(2.7, 11.6), (2.65, 14.0), (3.7, 15.7), (6.6, 16.8), (9.6, 17.6), (11.7, 19.3), (12.7, 22.2), (12.95, 25.5), (13.0, 29.0), (13.4, 32.8), (14.4, 36.2), (15.3, 39.8), (15.8, 43.6), (16.2, 47.0), (17.1, 49.2), (17.9, 52.0), (18.2, 55.0), (17.8, 57.2), (16.8, 57.6), (15.9, 55.6), (15.3, 53.4), (14.7, 54.0), (13.8, 53.6), (13.6, 51.6), (14.0, 49.4), (14.2, 47.2),
        (13.5, 43.4), (12.4, 39.8), (11.5, 36.6), (10.8, 33.0), (10.2, 29.2), (9.5, 26.0), (9.0, 29.2), (8.4, 33.5), (7.6, 37.8), (7.5, 41.0), (8.2, 45.0), (9.2, 48.8), (9.8, 53.0), (9.85, 57.5), (9.2, 63.5), (8.0, 69.0), (7.2, 72.8), (7.3, 76.0), (7.9, 80.0), (7.5, 85.0), (6.1, 90.8), (5.4, 94.2), (5.9, 96.3), (7.4, 98.3), (7.5, 99.6), (6.0, 100.0), (4.0, 99.8), (3.2, 98.0), (3.1, 95.0),
        (2.9, 91.0), (2.0, 85.5), (1.9, 80.5), (2.5, 75.8), (2.4, 71.5), (1.7, 64.5), (0.9, 57.5), (0.15, 52.6)]


def body(C, cx, y0, s=1.0, z=3, cols=None, ec=S4, detail=False):
    """正面人体，身高约八个头长；detail 加锁骨、手指、膝和踝等体表线"""
    c1, c2 = cols or (tint(S1, 0.50), tint(S2, 0.62)); R = np.array(smooth(np.array(BODY), 700, closed=False)); L = R[::-1].copy(); L[:, 0] *= -1; P = np.vstack([R, L]) * s + (cx, y0); lw = 0.8
    C.gpoly(P, [c1, c2, c1], z=z, ec=ec, lw=lw)
    for sg in (-1, 1): C.ov.add_patch(Ellipse((cx + sg * 4.35 * s, y0 + 6.7 * s), 1.2 * s, 2.7 * s, angle=sg * 8, fc=c2, ec=ec, lw=0.6, zorder=z + 0.05))
    h = smooth([(0, 0.0), (2.6, 0.7), (4.1, 3.0), (4.3, 6.2), (3.9, 9.0), (2.5, 11.6), (1.1, 12.7), (0, 12.9), (-1.1, 12.7), (-2.5, 11.6), (-3.9, 9.0), (-4.3, 6.2), (-4.1, 3.0), (-2.6, 0.7)], 200); C.gpoly(h * s + (cx, y0), [c1, c2], z=z + 0.1, ec=ec, lw=lw)
    if not detail: return
    q = lambda pts, w=0.5, zz=0.12: [C.line(cx + sg * smooth(pts, 40, closed=False)[:, 0] * s, y0 + smooth(pts, 40, closed=False)[:, 1] * s, color=ec, lw=w, z=z + zz, cap="round", alpha=0.75) for sg in (-1, 1)]
    q([(0.9, 18.2), (3.2, 17.9), (6.0, 18.1), (8.8, 18.6)]); q([(1.0, 13.4), (1.0, 15.0), (0.7, 16.4), (0.5, 17.6)], 0.4)                     # 锁骨、胸锁乳突肌
    for a0, a1 in (((16.0, 53.0), (16.9, 57.0)), ((16.7, 52.6), (17.5, 56.6)), ((15.4, 51.6), (15.3, 53.3))): m = ((a0[0] + a1[0]) / 2, (a0[1] + a1[1]) / 2); q([a0, ((a0[0] + m[0]) / 2, (a0[1] + m[1]) / 2), m, a1], 0.4)      # 手指
    q([(3.4, 71.6), (4.2, 71.0), (5.4, 71.0), (6.2, 71.7)], 0.45); q([(3.6, 74.6), (4.4, 75.4), (5.3, 75.4), (6.0, 74.6)], 0.45); q([(3.9, 78.0), (4.3, 82.0), (4.4, 86.0), (4.2, 90.0)], 0.35)   # 膝、胫骨前缘
    for k in range(4): q([(4.4 + 0.75 * k, 98.6), (4.45 + 0.75 * k, 98.9), (4.5 + 0.75 * k, 99.2), (4.5 + 0.75 * k, 99.6)], 0.35)                    # 脚趾
    q([(12.2, 36.2), (12.8, 36.6), (13.4, 36.6), (13.9, 36.2)], 0.35)                                                                                      # 肘窝


def tube(C, P, wd, col, z=5, haustra=False, ec=None):
    """沿路径的粗管：结肠带袋状膨出，小肠为光滑管"""
    P = smooth(P, 600, closed=False); d = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; k = 0.86 * wd if haustra else 0.16 * wd
    u = np.arange(0, d[-1] + 1e-6, k); X, Y = np.interp(u, d, P[:, 0]), np.interp(u, d, P[:, 1]); ec = ec or shade(col, 0.35)
    for dz, r, c in ((0, wd / 2 + 0.22, ec), (0.1, wd / 2, col), (0.2, wd * 0.30, tint(col, 0.72)), (0.3, wd * 0.12, tint(col, 0.45))):
        for a, b in zip(X, Y): C.ov.add_patch(Circle((a - (0.10 * wd if dz > 0.15 else 0), b - (0.10 * wd if dz > 0.15 else 0)), r, fc=c, ec="none", zorder=z + dz))


def g_lung(C, x, y, s, col):
    R = smooth([(1.0, -3.4), (2.2, -5.3), (3.9, -4.6), (5.2, -1.6), (5.9, 2.6), (5.7, 5.0), (3.9, 4.4), (1.9, 4.2), (1.5, 1.6), (1.1, -0.6)], 200)
    for sg in (-1, 1):
        C.gpoly(R * (sg * s, s) + (x, y), [tint(col, 0.55), tint(col, 0.95)], z=5, ec=shade(col, 0.35), lw=0.6)
        for q in ([(0.2, -2.6), (1.8, -1.4), (3.4, 0.2)], [(1.8, -1.4), (2.6, 1.0), (3.3, 3.2)], [(2.5, -0.9), (3.4, -2.4)], [(2.6, 1.0), (4.3, 1.8)]):
            C.line([x + sg * a * s for a, _ in q], [y + b * s for _, b in q], color="white", lw=0.8, z=5.3, cap="round", alpha=0.85)
    C.line([x, x], [y - 6.6 * s, y - 2.8 * s], color=shade(col, 0.35), lw=3.4 * s, z=5.4, cap="round"); C.line([x, x], [y - 6.6 * s, y - 2.8 * s], color=tint(col, 0.35), lw=2.1 * s, z=5.5, cap="round")


def g_blood(C, x, y, s, col):
    t = np.linspace(0, 2 * np.pi, 80); C.gpoly(np.column_stack([x + 6.2 * s * np.cos(t), y + 5.9 * s * np.sin(t)]), ["white", tint(S1, 0.40)], z=4, ec=shade(col, 0.2), lw=0.8)
    for a, b in ((-3.6, -2.4), (-0.9, -4.0), (3.9, 0.6), (-4.1, 1.2), (-1.8, 3.9), (1.4, 3.8), (3.0, -3.1), (-1.9, 0.6)): rbc(C, x + a * s, y + b * s, 1.18 * s, z=4.5)
    neutrophil(C, x + 1.0 * s, y - 0.2 * s, 2.0 * s, z=5, seed=3)


def g_breast(C, x, y, s, col):                      # 乳腺组织的侧面示意：腺叶经导管汇向乳头，外为皮肤轮廓
    ec = shade(col, 0.35); O = np.array([x + 5.0 * s, y + 0.9 * s]); sk = smooth([(-4.6, -6.6), (-1.6, -5.2), (2.6, -2.8), (5.3, -0.2), (6.0, 0.9), (5.3, 2.2), (2.8, 4.8), (-0.8, 6.0), (-4.6, 6.4)], 120, closed=False) * s + (x, y)
    C.line(sk[:, 0], sk[:, 1], color=ec, lw=1.1, z=4.2, cap="round")
    for k, (a, b) in enumerate(((-2.6, -3.7), (-4.2, -1.4), (-4.4, 1.2), (-3.6, 3.6), (-0.6, -1.9), (-0.9, 2.7))):
        e = np.array([x + a * s, y + b * s]); u = np.linspace(0, 1, 20)[:, None]; m = (e + O) / 2 + (0, 0.35 * (b - 0.9) * s); q = (1 - u) ** 2 * e + 2 * u * (1 - u) * m + u ** 2 * O; C.line(q[:, 0], q[:, 1], color=ec, lw=1.5 * s, z=4.6, cap="round"); C.line(q[:, 0], q[:, 1], color=tint(col, 0.40), lw=0.7 * s, z=4.7, cap="round")
        for j in range(6): v = j * np.pi / 3 + 0.3 * k; C.ov.add_patch(Circle((e[0] + 0.78 * s * np.cos(v), e[1] + 0.78 * s * np.sin(v)), 0.60 * s, fc=tint(col, 0.60 + 0.35 * (np.sin(v) > 0)), ec=ec, lw=0.35, zorder=5))
        C.ov.add_patch(Circle(e, 0.62 * s, fc=tint(col, 0.40), ec=ec, lw=0.3, zorder=5.1))


COLON = [(-4.6, 4.9), (-4.8, 1.2), (-4.7, -2.4), (-3.9, -4.2), (-1.6, -3.7), (0.2, -3.3), (2.2, -3.8), (4.2, -4.4), (5.0, -2.2), (4.9, 1.4), (4.2, 3.8), (2.4, 4.0), (1.3, 3.2), (0.4, 4.4), (0.2, 6.0)]


def g_colon(C, x, y, s, col, part):
    P = np.array(COLON); f = lambda q: [(x + a * s, y + b * s) for a, b in q]
    tube(C, f(P), 1.75 * s, tint(S1, 0.75), z=4.5, haustra=True, ec=S3); tube(C, f(P[3:8] if part == "t" else P[10:]), 1.95 * s, col, z=5.2, haustra=True)


def g_ileum(C, x, y, s, col):
    P = [(-5.2, -4.2), (-1.0, -4.6), (4.6, -4.2), (5.0, -2.3), (1.0, -1.9), (-4.4, -1.8), (-4.9, 0.2), (-1.0, 0.6), (4.5, 0.7), (4.9, 2.7), (1.0, 3.0), (-4.2, 3.1), (-4.6, 4.9), (-1.6, 5.4)]
    tube(C, [(x + a * s, y + b * s) for a, b in P], 1.65 * s, col, z=5)


def g_skin(C, x, y, s, col, sun):
    w, y0 = 6.4 * s, y - (0.6 if sun else 2.6) * s; u = np.linspace(-w, w, 80); wave = lambda a, f, b: y0 + b * s + a * s * np.sin(u / s * f); H = 7.0 * s
    top, mid = y0 + 0.12 * s * np.sin(u / s * 1.7), wave(0.42, 2.1, 1.7); low = wave(0.25, 0.9, 4.9); bot = np.full(80, y0 + H)
    for a, b, c, z in ((low, bot, [tint(S1, 0.30), tint(S1, 0.45)], 4), (mid, low, [tint(col, 0.38), tint(col, 0.50)], 4.1), (top, mid, [col, tint(col, 0.80)], 4.2)): C.gpoly(np.vstack([np.column_stack([x + u, a]), np.column_stack([x + u, b])[::-1]]), c, z=z, ec=shade(col, 0.3), lw=0.45)
    for a in np.arange(-5.2, 5.8, 2.1): C.ov.add_patch(Circle((x + a * s, y0 + 6.0 * s), 0.72 * s, fc="white", ec=S3, lw=0.4, zorder=4.4))
    for a in (-3.2, 2.6): C.line([x + a * s, x + (a + 0.9) * s], [y0 + 4.2 * s, y0 - 2.0 * s], color=shade(col, 0.4), lw=0.9, z=4.6, cap="round"); C.ov.add_patch(Ellipse((x + a * s, y0 + 4.2 * s), 0.9 * s, 1.3 * s, fc=shade(col, 0.4), ec="none", zorder=4.6))
    if sun:
        o = (x + 0.2 * s, y - 5.0 * s); C.ov.add_patch(Circle(o, 1.25 * s, fc=tint(OLD, 0.55), ec=OLD, lw=0.6, zorder=5))
        for a in np.radians(np.arange(0, 360, 45)): C.line([o[0] + 1.75 * s * np.cos(a), o[0] + 2.5 * s * np.cos(a)], [o[1] + 1.75 * s * np.sin(a), o[1] + 2.5 * s * np.sin(a)], color=OLD, lw=0.8, z=5, cap="round")


def g_fat(C, x, y, s, col):
    for a, b, r in ((-3.4, -2.8, 2.35), (1.0, -3.5, 2.1), (4.4, -1.0, 2.0), (-0.6, 0.6, 2.45), (-4.5, 1.6, 1.85), (3.4, 3.2, 2.35), (-1.7, 4.3, 1.75)):
        p = (x + a * s, y + b * s); C.ov.add_patch(Circle(p, r * s, fc=tint(col, 0.30), ec=shade(col, 0.2), lw=0.7, zorder=5)); C.ov.add_patch(Circle((p[0] - 0.3 * r * s, p[1] - 0.35 * r * s), r * 0.30 * s, fc="white", ec="none", alpha=0.8, zorder=5.1)); C.ov.add_patch(Ellipse((p[0] + 0.80 * r * s, p[1] + 0.42 * r * s), 0.6 * s, 0.95 * s, angle=-28, fc=shade(col, 0.4), ec="none", zorder=5.2))


def g_muscle(C, x, y, s, col):
    a = np.linspace(-6.6, 3.4, 60); hw = 0.7 + 2.9 * np.sin(np.pi * np.clip((a + 6.6) / 14.5, 0, 1)) ** 0.8; P = np.vstack([np.column_stack([a, -hw]), np.column_stack([a, hw])[::-1]]); ec = shade(col, 0.35); r = lambda q: rot(np.array(q) * s + (x, y), -24, x, y)
    C.gpoly(r(P), [tint(col, 0.55), col], z=5, ec=ec, lw=0.7)
    for f in (-0.62, -0.22, 0.22, 0.62): q = r(np.column_stack([a, f * hw])); C.line(q[:, 0], q[:, 1], color="white", lw=0.6, z=5.2, alpha=0.7)
    h = hw[-1]; C.ov.add_patch(Ellipse(tuple(r([(3.4, 0)])[0]), 3.5 * s, 2 * h * s, angle=-24, fc=tint(col, 0.30), ec=ec, lw=0.7, zorder=5.4))
    for u, v in ((0, 0), (0.1, -1.55), (0.1, 1.55), (0.85, -0.8), (0.85, 0.8), (-0.85, -0.8), (-0.85, 0.8)): C.ov.add_patch(Circle(tuple(r([(3.4 + u, v * h / 2.6)])[0]), 0.52 * s, fc=tint(col, 0.85), ec="white", lw=0.3, zorder=5.5))
