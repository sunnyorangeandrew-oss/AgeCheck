"""图 3（整合版）：校正后与活体更一致。一个基因 CD28 → 血液中变化最明显的基因 → 十种组织。配色：红=校正前，蓝=校正后，青绿=更接近活体，器官用近似本色。"""
from figure_objects import *
from scipy.stats import norm
BLUE, TEAL, GREY = "#2F6690", "#2E8B7A", "#8A97A2"
d = pd.read_csv(HERE / "figure_data" / "gtex_v10_blood_example_genes.tsv", sep="\t"); G = "CD28"; zc = lambda v: (v - v.mean()) / v.std(ddof=0)
hd = pd.get_dummies(d.hardy, drop_first=True).astype(float).values; N = np.column_stack([hd - hd.mean(0), zc(d.isch), zc(d.rin)]); X1 = np.column_stack([np.ones(len(d)), d.age10, d.female]); X3 = np.column_stack([X1, N])
b1, b3 = (np.linalg.lstsq(X, d[G], rcond=None)[0] for X in (X1, X3)); fem = d.female - d.female.mean(); y1, y3 = d[G] - b1[2] * fem, d[G] - b3[2] * fem - N @ b3[3:]
t = tissue("whole_blood"); BAR = []
for k in ("peters_blood", "blood_GSE53195"):
    z = arr(t["bench_z"][k]); ok = np.isfinite(z); S = ok & (2 * norm.sf(abs(z)) < 0.05 / ok.sum()); BAR.append([100 * np.mean(np.sign(arr(t["t"][h])[S]) == np.sign(z[S])) for h in ("H1", "H3")])
print(b1[1], b3[1], BAR); r = concord(); good = {TN[k]: v for k, v in r.groupby("tissue").better.any().items()}; assert sum(good.values()) == 7
PY, PH = 28.0, 36.0; NA = "Each dot is one GTEx donor. In living people, CD28 falls with age. GTEx shows this fall only after adjustment."; NB = "Living blood gives the right direction. Before adjustment GTEx does worse than a coin toss. After it, most genes are right."; c0 = Canvas(W, 10); HB = max(c0.boxheight(102.0, NA), c0.boxheight(60.0, NB)); plt.close(c0.fig); TY, TH, PIT = PY + PH + 14.0 + HB + 12.0, 11.8, 14.6; KY = TY + 4 * PIT + TH + 8.0; H = KY
C = base("After adjustment, aging genes in GTEx agree better with living people", H)
def step(x, n, s_): C.txt(x, 12.4 if n < 3 else TY - 5.4, s_, bold=True, color=BLK)
step(X0, 1, "One gene, CD28"); step(116.0, 2, "2,046 aging genes in blood"); step(X0, 3, "Ten tissues")
g = np.random.default_rng(4); age = d.age10 * 10 + g.uniform(-4.2, 4.2, len(d))
for x, y, b, lab, col, word in ((17.5, y1, b1, "Before adjustment", RED, "Opposite to living people"), (66.0, y3, b3, "After adjustment", BLUE, "Same as living people")):
    w = 38.0; C.pill(x + w / 2, 16.0, lab, col, center=True); C.txt(x + w / 2, 24.4, word, bold=True, color=col, ha="center"); ax = C.axes(x, PY, w, PH); ax.set_facecolor(tint(col, 0.045)); ax.scatter(age, y, s=4.4, fc=tint(col, 0.50), ec="white", lw=0.15, zorder=2, alpha=0.8)
    xx = np.array([21.0, 79.0]); yy = y.mean() + b[1] * (xx / 10 - d.age10.mean()); ax.plot(xx, yy, color="white", lw=4.4, zorder=3, solid_capstyle="round"); ax.plot(xx, yy, color=col, lw=2.7, zorder=4, solid_capstyle="round")
    ax.set_xlim(17, 83); ax.set_ylim(-3.1, 3.1); ax.set_xticks([20, 40, 60, 80]); ax.set_yticks([-2, 0, 2]); ax.set_yticklabels(["−2", "0", "2"]); ax.set_xlabel("Age (years)"); ax.text(80.5, 2.62, f"Slope {num(b[1])}", ha="right", va="center", fontsize=FS, fontweight="bold", color=col, zorder=6, bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.9))
    if x < 20: ax.set_ylabel("CD28 expression (s.d.)")
xb, wb = 131.0, 43.0; ax = C.axes(xb, 18.0, wb, PY + PH - 18.0); ax.axhline(50, color=GREY, lw=0.8, ls=(0, (3, 2)), zorder=1); u, v = BAR[0]
for q, val, col in ((0, u, RED), (1, v, BLUE)): ax.bar(q, val, 0.58, color=tint(col, 0.88), ec=col, lw=0.8, zorder=2); ax.text(q, val - 2.5, f"{val:.0f}%", ha="center", va="top", fontsize=FS, fontweight="bold", color="white", zorder=5)
ax.text(0, 51.5, "Coin toss", ha="center", va="bottom", fontsize=FS, color=S4, zorder=6); ax.set_xlim(-0.6, 1.6); ax.set_ylim(0, 100); ax.set_yticks([0, 50, 100]); ax.set_xticks([0, 1]); ax.set_xticklabels(["Before\nadjustment", "After\nadjustment"], linespacing=1.2); ax.set_ylabel("Genes with the right direction (%)")
YB = PY + PH + 14.0; C.textbox(X0, YB, 102.0, NA, h=HB); C.textbox(114.0, YB, 60.0, NB, h=HB)
for x, l in ((57.0, "(a)"), (144.0, "(b)")): C.plabel(x, YB - 3.0, l)
COL = {"Lung": "#D58E93", "Blood": "#B64342", "Small intestine": "#D99A86", "Skin, sun-exposed": "#C98A6A", "Adipose tissue": "#D8B466", "Breast": "#C97F9B", "Colon, transverse": "#B96A5E", "Colon, sigmoid": "#B96A5E", "Skin, not sun-exposed": "#DDA98C", "Muscle": "#A8484C"}
D = {"Lung": g_lung, "Blood": g_blood, "Small intestine": g_ileum, "Adipose tissue": g_fat, "Breast": g_breast, "Muscle": g_muscle, "Skin, sun-exposed": lambda *a: g_skin(*a, True), "Skin, not sun-exposed": lambda *a: g_skin(*a, False), "Colon, transverse": lambda *a: g_colon(*a, "t"), "Colon, sigmoid": lambda *a: g_colon(*a, "s")}
CX, BS, TW_ = W / 2, 0.735, 50.0; BY = TY - 2.6; body(C, CX, BY, BS, cols=("#F6E8DE", "#E9D2C2"), ec="#A98672", detail=True)
for P, c, zz in (([(-6.9, 34.6), (-6.6, 32.4), (-4.0, 31.4), (-0.5, 31.8), (2.6, 32.6), (1.2, 34.0), (-1.6, 35.0), (-4.0, 36.8), (-6.2, 37.2)], "#DDB9A8", 4.7), ([(1.2, 31.9), (2.2, 32.6), (3.4, 31.8), (5.4, 32.2), (6.0, 34.2), (4.6, 36.4), (2.0, 37.2), (0.2, 36.6), (0.6, 35.6), (2.4, 35.2), (2.6, 34.0)], "#E6C3B2", 4.6), ([(-0.6, 25.6), (1.0, 24.9), (2.4, 25.9), (2.8, 28.0), (2.2, 30.4), (0.6, 29.6), (-0.8, 27.8)], "#DDAFA6", 5.8)):
    Q = smooth(P, 160) * BS + (CX, BY); C.gpoly(Q, [tint(c, 0.75), c], z=zz, ec="#B98F7E", lw=0.5)      # 肝、胃、心：浅色背景
g_lung(C, CX, BY + 25.6 * BS, 1.12 * BS, COL["Lung"]); q_ = lambda P, k, cy: [(CX + a * k * BS, BY + (cy + b * k) * BS) for a, b in P]      # 躯干内按解剖位置放肺、小肠、结肠
g_ileum(C, CX - 0.1, BY + 43.6 * BS, 0.52 * BS, COL["Small intestine"]); tube(C, q_(COLON, 1.05, 43.0), 1.75 * BS, "#CDA79B", z=5.6, haustra=True, ec="#94675B"); tube(C, q_(COLON[3:8], 1.05, 43.0), 1.95 * BS, COL["Colon, transverse"], z=6.0, haustra=True); tube(C, q_(COLON[10:], 1.05, 43.0), 1.95 * BS, COL["Colon, sigmoid"], z=6.0, haustra=True)
def mark(C, x, y, ok):
    if ok: C.ov.add_patch(Circle((x + 1.9, y), 2.3, fc=TEAL, ec="none", zorder=6)); C.line([x + 0.8, x + 1.6, x + 3.1], [y + 0.1, y + 1.0, y - 1.0], color="white", lw=1.5, z=7, cap="round")
    else: C.ov.add_patch(Circle((x + 1.9, y), 2.3, fc="white", ec=GREY, lw=0.8, zorder=6)); [C.line([x + 0.8, x + 3.0], [y + q] * 2, color=GREY, lw=1.2, z=7) for q in (-0.55, 0.55)]
LEFT = [("Lung", -4.6, 27.0), ("Blood", -13.0, 35.6), ("Small intestine", -1.6, 43.6), ("Skin, sun-exposed", -7.0, 78.0), ("Adipose tissue", -4.6, 87.0)]
RIGHT = [("Breast", 7.0, 28.6), ("Colon, transverse", 4.0, 39.0), ("Colon, sigmoid", 3.6, 46.9), ("Skin, not sun-exposed", 1.6, 50.8), ("Muscle", 5.0, 80.5)]
for side, items in ((-1, LEFT), (1, RIGHT)):
    x = X0 if side < 0 else W - X0 - TW_
    for i, (n, bx, by) in enumerate(items):
        y = TY + i * PIT; ok = good[n]; ec = TEAL if ok else GREY; C.gpoly(rrect(x, y, TW_, TH, 1.2), ["white", tint(TEAL if ok else S1, 0.13 if ok else 0.25)], z=2, ec=ec, lw=1.0 if ok else 0.7)
        D[n](C, x + 8.0, y + TH / 2 + (0.3 if "Lung" in n else 0), 0.69, COL[n]); C.txt(x + 16.5, y + TH / 2, n, bold=True, color=DARK if ok else S4); mark(C, x + TW_ - 7.0, y + TH / 2, ok)
        px, py = CX + bx * BS, BY + by * BS; ye = y + TH / 2; xe = x + TW_ + 0.35 if side < 0 else x - 0.35; xk = CX + side * (18.0 + 1.6 * (i % 3)); pts = [(xe, ye), (xk, ye), (xk, py), (px, py)]; hp = [(xe - side, ye)] + pts[1:]
        C.ov.plot(*zip(*hp), color="white", lw=2.0, zorder=6.4, solid_capstyle="butt"); C.ov.plot(*zip(*pts), color=ec, lw=0.9, zorder=6.5); C.ov.add_patch(Circle((px, py), 0.85, fc=COL[n], ec="white", lw=0.7, zorder=7))
openkey(C, 143.0, TY - 5.4, [((lambda C, x, y: mark(C, x - 0.2, y, True), 4.2), "Closer to living people"), ((lambda C, x, y: mark(C, x - 0.2, y, False), 4.2), "No clear change")]); divider(C, (111.0, 10.5), (111.0, YB + HB)); divider(C, (X0, YB + HB + 3.0), (W - X0, YB + HB + 3.0))
C.plabel(W / 2, KY - 4.6, "(c)"); C.save("Fig3_agree")
