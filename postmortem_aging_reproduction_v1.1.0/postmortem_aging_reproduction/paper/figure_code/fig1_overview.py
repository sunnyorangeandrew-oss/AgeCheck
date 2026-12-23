"""图 1 总图（样稿 v2）：三步因果链。比较了谁 → 差在哪 → 看到什么；上行 GTEx，下行活体；底部为校正后的结论。"""
from canvas import *
from matplotlib.patches import Ellipse

W, H = 180.0, 141.5
C = Canvas(W, H); C.frame()
C.txt(W / 2, 6.0, "In GTEx blood, circumstances of death reverse how genes change with age", bold=True, ha="center")
X1, W1, X2, W2, X3, W3 = 6.0, 64.0, 80.0, 38.0, 128.0, 46.0     # 三列
CHT, R1, R2 = 33.0, 26.0, 75.0
BLUE, TEAL, BR = "#2F6690", "#2E8B7A", "#A98672"; SKIN = ["#F8E6D9", "#E5C5B0"]; HAIR_Y = "#4A3A33"; HAIR_O = "#F2F4F6"


def bez(P, n=24):
    P = np.array(P, float); t = np.linspace(0, 1, n)[:, None]
    return (1 - t) ** 3 * P[0] + 3 * (1 - t) ** 2 * t * P[1] + 3 * (1 - t) * t ** 2 * P[2] + t ** 3 * P[3]


def bust(cx, yb, s=1.0, old=False, vent=False, cloth=("#8FA9B8", "#5F7F92")):
    """半身像（正面、不画五官）：yb 为下沿；old 为白发加眼镜；vent 为面罩、螺纹管和监护仪"""
    hx, hy, a, b = cx, yb - 19.3 * s, 5.0 * s, 6.5 * s
    P = lambda pts: [(cx + u * s, yb + v * s) for u, v in pts]
    R = np.vstack([bez(P([(2.6, -12.2), (3.0, -9.6), (6.4, -9.0), (9.0, -8.2)])), bez(P([(9.0, -8.2), (12.2, -7.2), (13.0, -4.6), (13.2, 0)]))])
    L = R.copy(); L[:, 0] = 2 * cx - L[:, 0]
    C.gpoly(np.vstack([R, L[::-1]]), list(cloth), z=4, ec=shade(cloth[1], 0.35), lw=0.6)
    neck = np.vstack([P([(-2.5, -14.5), (2.5, -14.5), (2.7, -10.6)]), bez(P([(2.7, -10.6), (1.8, -7.6), (-1.8, -7.6), (-2.7, -10.6)]))])
    C.gpoly(neck, ["#D9B49D", "#EBCFBC"], z=4.5, ec=BR, lw=0.4)
    for sg in (-1, 1): C.ov.add_patch(Ellipse((hx + sg * a * 1.0, hy + 0.6 * s), 1.7 * s, 2.9 * s, fc="#E8CAB7", ec=BR, lw=0.4, zorder=4.8))
    t = np.linspace(0, 2 * np.pi, 90); face = np.column_stack([hx + a * np.cos(t) * (1 - 0.10 * np.clip(np.sin(t), 0, 1) ** 2), hy + b * np.sin(t)])
    C.gpoly(face, SKIN, z=5, ec=BR, lw=0.6)
    th = np.radians(np.linspace(188, 352, 60)); out = np.column_stack([hx + a * 1.10 * np.cos(th), hy + b * 1.08 * np.sin(th)])   # 头发外缘
    if old:
        inn = np.vstack([bez([(hx + a * 0.99, hy - 0.6 * s), (hx + a * 0.86, hy - b * 0.62), (hx + a * 0.55, hy - b * 0.86), (hx, hy - b * 0.80)]),
                         bez([(hx, hy - b * 0.80), (hx - a * 0.55, hy - b * 0.86), (hx - a * 0.86, hy - b * 0.62), (hx - a * 0.99, hy - 0.6 * s)])])
        C.gpoly(np.vstack([out, inn]), ["#FFFFFF", "#DCE2E7"], z=5.4, ec=S4, lw=0.6)
        for sg in (-1, 1):
            C.ov.add_patch(Circle((hx + sg * 2.1 * s, hy + 0.3 * s), 1.45 * s, fc=(1, 1, 1, 0.45), ec=DARK, lw=0.7, zorder=5.6))
            C.line([hx + sg * 3.55 * s, hx + sg * 5.0 * s], [hy + 0.2 * s, hy - 0.1 * s], color=DARK, lw=0.7, z=5.6)
        C.line([hx - 0.65 * s, hx + 0.65 * s], [hy + 0.1 * s] * 2, color=DARK, lw=0.7, z=5.6)
    else:
        inn = np.vstack([bez([(hx + a * 0.99, hy - 0.4 * s), (hx + a * 0.90, hy - b * 0.34), (hx + a * 0.62, hy - b * 0.50), (hx + a * 0.10, hy - b * 0.44)]),
                         bez([(hx + a * 0.10, hy - b * 0.44), (hx - a * 0.45, hy - b * 0.38), (hx - a * 0.86, hy - b * 0.40), (hx - a * 0.99, hy - 0.4 * s)])])
        C.gpoly(np.vstack([out, inn]), ["#6B554B", HAIR_Y], z=5.4, ec="#3A2D27", lw=0.6)
    if vent:
        mask = rrect(hx - 2.7 * s, hy + 1.3 * s, 5.4 * s, 4.3 * s, 1.7 * s)
        for sg in (-1, 1): C.line([hx + sg * 2.6 * s, hx + sg * 4.9 * s], [hy + 2.9 * s, hy + 1.3 * s], color=S5, lw=1.0, z=5.7)
        C.gpoly(mask, ["#FFFFFF", "#D3DBE1"], z=5.8, ec=DARK, lw=0.8)
        mx, my = cx - 18.3 * s, yb - 25.5 * s                 # 监护仪
        hose = bez([(hx, hy + 4.4 * s), (hx - 3.5 * s, hy + 10.5 * s), (mx + 9 * s, my + 17 * s), (mx + 4.4 * s, my + 8.4 * s)], 60)
        C.line(hose[:, 0], hose[:, 1], color=DARK, lw=3.2, z=6, cap="round"); C.line(hose[:, 0], hose[:, 1], color="#E8EDF1", lw=2.0, z=6.1, cap="round")
        C.ov.plot(hose[:, 0], hose[:, 1], color=S4, lw=2.0, ls=(0, (0.35, 0.9)), zorder=6.2)
        C.gpoly(rrect(mx, my, 10.4 * s, 8.6 * s, 1.0), ["#F4F6F8", "#C9D2DA"], z=6.4, ec=DARK, lw=0.8)
        C.poly(rrect(mx + 1.0 * s, my + 1.0 * s, 8.4 * s, 5.2 * s, 0.5), fc=DARK, z=6.5)
        u = np.array([0, 2.2, 2.9, 3.6, 4.3, 5.0, 7.2]); v = np.array([0, 0, -1.5, 1.4, -0.7, 0, 0])
        C.line(mx + (1.6 + u) * s, my + (3.7 + v) * s, color="white", lw=0.9, z=6.6, cap="round")
        for k in range(3): C.ov.add_patch(Circle((mx + (2.4 + 2.6 * k) * s, my + 7.4 * s), 0.45 * s, fc=S4, ec="none", zorder=6.6))


def card(x, y, w, col=None):
    C.gpoly(rrect(x, y, w, CHT, 1.4), ["#FFFFFF", "#E4E9ED"], z=2, ec=col or S3, lw=1.5 if col else 0.8)


def chip(x, y, w, lab, cols, ec):
    C.gpoly(rrect(x, y, w, 7.0, 0.9), cols, z=4, ec=ec, lw=0.8); C.txt(x + w / 2, y + 3.5, lab, bold=True, color="white", ha="center")


def trend(x, y, up, col):
    """小图：基因表达随年龄上升或下降（示意）"""
    ax = C.axes(x + 9.0, y + 3.0, W3 - 13.0, CHT - 10.5); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_xticks([0.12, 0.88]); ax.set_xticklabels(["Young", "Old"]); ax.set_yticks([])
    a_, b_ = (0.22, 0.80) if up else (0.80, 0.22)
    ax.annotate("", xy=(0.88, b_), xytext=(0.12, a_), arrowprops=dict(arrowstyle="-|>", color=col, lw=2.4, mutation_scale=11, shrinkA=0, shrinkB=0))
    ax.text(0.5, 0.88 if up else 0.12, "Rises with age" if up else "Falls with age", ha="center" , va="center", fontsize=FS, fontweight="bold", color=col, bbox=dict(fc="white", ec="none", pad=0.6))
    C.ov.text(x + 5.6, y + 3.0 + (CHT - 10.5) / 2, "Gene expression", rotation=90, ha="center", va="center", fontsize=FS, zorder=10)


for k, (x, w_, lab) in enumerate(((X1, W1, "Who is compared"), (X2, W2, "What differs"), (X3, W3, "What is seen"))):
    tot = 5.4 + tw(lab, True); x0 = x + (w_ - tot) / 2
    C.ov.add_patch(Circle((x0 + 1.8, 13.6), 1.8, fc=DARK, ec="white", lw=0.6, zorder=8)); C.ov.text(x0 + 1.8, 13.6, str(k + 1), ha="center", va="center_baseline", fontsize=FS, fontweight="bold", color="white", zorder=9)
    C.txt(x0 + 5.4, 13.6, lab, bold=True, color=BLK)
for y, lab, col, red in ((R1, "GTEx donors", DARK, RED), (R2, "Living people", TEAL, None)):
    C.pill(X1, y - 6.0, lab, col)
    card(X1, y, W1, None if red else TEAL); card(X2, y, W2, red or TEAL); card(X3, y, W3, red or TEAL)
    for xa, xb in ((X1 + W1, X2), (X2 + W2, X3)): C.seg([(xa + 1.2, y + CHT / 2), (xb - 1.2, y + CHT / 2)], color=red or TEAL, lw=1.3, hl=2.4)
yb = CHT - 4.6
bust(X1 + 22.5, R1 + yb, 0.98, vent=True, cloth=("#A48BBE", "#7A5C99")); bust(X1 + 49.0, R1 + yb, 0.98, old=True); [bust(X1 + u, R2 + yb, 0.98, old=o, cloth=("#6DB5A6", TEAL)) for u, o in ((18.0, False), (49.0, True))]
for x, y, t_, c_ in ((X1 + 22.5, R1, "Young, critically ill", RED), (X1 + 49.0, R1, "Old", BLK), (X1 + 18.0, R2, "Young", BLK), (X1 + 49.0, R2, "Old", BLK)): C.txt(x, y + CHT - 2.4, t_, ha="center", color=c_, bold=c_ == RED)
# ---- 差在哪
chip(X2 + 4, R1 + 3.6, W2 - 8, "Age", ["#5B8DB3", BLUE], shade(BLUE, 0.25)); C.txt(X2 + W2 / 2, R1 + 12.7, "+", bold=True, ha="center"); chip(X2 + 4, R1 + 14.8, W2 - 8, "Circumstances of death", ["#CB6A66", RED], shade(RED, 0.25))
C.txt(X2 + W2 / 2, R1 + 25.4, "Critical illness", ha="center"); C.txt(X2 + W2 / 2, R1 + 28.5, "changes the genes too", ha="center")
chip(X2 + 4, R2 + 9.2, W2 - 8, "Age", ["#5B8DB3", BLUE], shade(BLUE, 0.25)); C.txt(X2 + W2 / 2, R2 + 20.6, "No effect of death", ha="center")
# ---- 看到什么
trend(X3, R1, False, RED); trend(X3, R2, True, BLUE)
xm, ya, yb2 = X3 + W3 / 2, R1 + CHT + 1.0, R2 - 1.0; ym = (ya + yb2) / 2
C.seg([(xm, ym - 2.6), (xm, ya)], color=RED, lw=1.0); C.seg([(xm, ym + 2.6), (xm, yb2)], color=RED, lw=1.0); C.txt(xm, ym, "Opposite trends", bold=True, color=RED, ha="center")
# ---- 结论
CY = R2 + CHT + 7.0; C.seg([(xm, R2 + CHT + 0.8), (xm, CY - 0.5)], color=BLK, lw=1.1)
C.box(X1, CY, W - 2 * X1, 8.4, ec=BLUE, fc=BLUE, r=1.0, z=3)
C.txt(W / 2, CY + 4.2, "Adjust for circumstances of death   →   GTEx agrees better with living people", bold=True, color="white", ha="center")
KY = CY + 11.4
C.textbox(X1, KY, W - 2 * X1, "Aging raises neutrophils in blood, and so does critical illness. Young donors who died on a ventilator therefore have more neutrophils than old donors, and genes that follow neutrophils appear to fall with age.")
C.save("Fig1_overview")
