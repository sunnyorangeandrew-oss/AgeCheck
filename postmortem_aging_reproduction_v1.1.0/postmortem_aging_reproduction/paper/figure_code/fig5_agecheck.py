"""图 5：AgeCheck 怎么用。(a) 左侧主线 数据→AgeCheck→答案，每步向右放大；(b) 十种组织的真实结果矩阵。
矩阵每种组织取可靠程度最高、人数最多的一个活体数据集；最右列为 AgeCheck 综合全部可用活体数据集后的推荐。"""
from figure_objects import *
H = 176.0; C = base("AgeCheck shows which aging result to trust and how to report it", H)
PX, PW, PH, YS = 49.0, 125.0, 26.0, (11.0, 40.0, 69.0); IX = 24.0; CW = PW / 3
def two(cx, y, a, b): C.txt(cx, y, a, ha="center"); C.txt(cx, y + 3.1, b, ha="center")
def table(x, y, w=17.0, h=11.0, nc=5, nr=4):
    C.poly(rrect(x, y, w, h, 0.6), fc="white", ec=DARK, lw=0.8, z=4); g = np.random.default_rng(1)
    for i in range(nc):
        for j in range(nr):
            hd = j == 0 or i == 0; C.poly(rrect(x + 0.5 + i * (w - 1) / nc, y + 0.5 + j * (h - 1) / nr, (w - 1) / nc - 0.35, (h - 1) / nr - 0.35, 0.2), fc=S4 if hd else tint(S3, 0.12 + 0.55 * g.random()), z=4.2)
def tick(x, y, s=1.0, col=DARK, lw=2.2): C.line([x - 1.5 * s, x - 0.4 * s, x + 1.8 * s], [y, y + 1.3 * s, y - 1.6 * s], color=col, lw=lw, z=7, cap="round")
def minilist(x, y, flip=None, n=5):
    page(C, x, y, 14.0, 14.2, S5); C.poly([(x + 1, y + 4.6), (x + 13, y + 4.6), (x + 13, y + 13.6), (x + 1, y + 13.6)], fc="white", z=4.3)
    for i in range(n - 1):
        yy = y + 5.6 + i * 2.25; r = i == flip; up = i != 1
        if r: C.box(x + 0.9, yy - 1.1, 12.2, 2.2, ec=RED, fc=tint(RED, 0.12), lw=0.8, r=0.4, z=4.4)
        C.line([x + 2.0, x + 7.5], [yy] * 2, color=RED if r else S2, lw=1.4, z=4.6); varr(C, x + 10.8, yy, up ^ r, RED if r else S5, 0.75, z=4.6)
def minitrend(x, y, up, col):
    C.box(x, y, 13.0, 11.0, ec=col, fc="white", lw=0.9, r=0.4, z=4); a, b = (8.6, 2.4) if up else (2.4, 8.6)
    C.ov.annotate("", xy=(x + 11.4, y + b), xytext=(x + 1.6, y + a), arrowprops=dict(arrowstyle="-|>", color=col, lw=1.9, mutation_scale=8, shrinkA=0, shrinkB=0), zorder=6)
for k, (y, lab) in enumerate(zip(YS, ("Your data", "AgeCheck", "The answer"))):
    C.gpoly([(IX + 10.5, y + 7.0), (PX, y + 0.8), (PX, y + PH - 0.8), (IX + 10.5, y + 17.5)], [tint(S1, 0.75), tint(S1, 0.20)], z=1.2, horizontal=True); panel(C, PX, y, PW, PH)
    w = 5.0 + tw(lab, True); C.ov.add_patch(Circle((IX - w / 2 + 1.7, y + 21.4), 1.7, fc=DARK, ec="none", zorder=8)); C.ov.text(IX - w / 2 + 1.7, y + 21.4, str(k + 1), ha="center", va="center_baseline", fontsize=FS, fontweight="bold", color="white", zorder=9); C.txt(IX - w / 2 + 5.0, y + 21.4, lab, bold=True, color=DARK)
    if k < 2: C.seg([(IX, y + 24.0), (IX, YS[k + 1] + 4.2)], color=DARK, lw=1.5, hl=2.6)
    for c in (1, 2): C.line([PX + c * CW] * 2, [y + 3, y + PH - 3], color=S1, lw=0.7, z=2)
table(IX - 9.5, YS[0] + 6.0, 19.0, 12.0)
x, y = IX - 10.0, YS[1] + 6.0; C.gpoly(rrect(x, y, 20.0, 12.6, 1.0), ["white", tint(S1, 0.45)], z=4, ec=DARK, lw=1.0); C.poly(rrect(x, y, 20.0, 3.0, 0.8), fc=BLUE, z=4.2); [C.ov.add_patch(Circle((x + 1.6 + 1.6 * i, y + 1.5), 0.45, fc="white", ec="none", zorder=4.4)) for i in range(3)]; C.ov.add_patch(Circle((IX - 0.6, y + 7.4), 2.9, fc="white", ec=BLUE, lw=1.4, zorder=5)); C.line([IX + 1.6, IX + 4.0], [y + 9.5, y + 11.6], color=BLUE, lw=2.4, z=5, cap="round"); tick(IX - 0.7, y + 7.4, 0.8, col=TEAL, lw=1.7)
page(C, IX - 5.5, YS[2] + 4.4, 11.0, 14.4, DARK); tick(IX, YS[2] + 9.6, 1.0, lw=2.0) if False else None
cx = [PX + CW * (i + 0.5) for i in range(3)]; ty = 19.4
# 1 放进去什么
body(C, cx[0], YS[0] + 2.0, 0.145, z=4, cols=("#F6E8DE", "#E9D2C2"), ec="#A98672"); two(cx[0], YS[0] + ty, "Any of the 54", "GTEx tissues"); table(cx[1] - 8.5, YS[0] + 4.0, 17.0, 11.5); two(cx[1], YS[0] + ty, "Or your own data from", "donated tissue"); minilist(cx[2] - 7.0, YS[0] + 2.6); two(cx[2], YS[0] + ty, "Or a list of", "aging genes")
# 2 检查什么
for i in range(3): person(C, cx[0] - 13.5 + 5.2 * i, YS[1] + 6.4, True, 1.0); person(C, cx[0] + 4.0 + 5.2 * i, YS[1] + 6.4, False, 1.0, old=True)
two(cx[0], YS[1] + ty, "Did young and old donors", "die in different ways?")
minitrend(cx[1] - 16.0, YS[1] + 4.2, False, RED); minitrend(cx[1] + 3.0, YS[1] + 4.2, True, BLUE); harrow(C, cx[1] - 2.4, cx[1] + 2.4, YS[1] + 9.7, 1.0); two(cx[1], YS[1] + ty, "Does adjustment change", "the result?")
minitrend(cx[2] - 14.0, YS[1] + 4.2, True, BLUE); person(C, cx[2] + 9.5, YS[1] + 5.6, False, 1.35, col=TEAL); [C.line([cx[2] + 1.6, cx[2] + 4.8], [YS[1] + 9.7 + q] * 2, color=DARK, lw=1.7, z=6) for q in (-0.8, 0.8)]; two(cx[2], YS[1] + ty, "Which result is closer", "to living people?")
# 3 得到什么
for j, (s_, c_) in enumerate((("Adjusted", TEAL), ("Unadjusted", S4), ("Both", S4))): w = 22.0; C.box(cx[0] - w / 2, YS[2] + 2.6 + 5.0 * j, w, 4.2, ec=c_, fc=TEAL if j == 0 else "white", lw=0.9, r=0.8, z=5); C.txt(cx[0], YS[2] + 4.75 + 5.0 * j, s_, bold=True, color="white" if j == 0 else c_, ha="center")
two(cx[0], YS[2] + ty, "Which result to", "report")
minilist(cx[1] - 7.0, YS[2] + 2.6, flip=2); two(cx[1], YS[2] + ty, "Genes that reverse after", "adjustment")
C.line([cx[2] - 6.0] * 2, [YS[2] + 3.0, YS[2] + 16.4], color=S3, lw=0.8, ls=(0, (2, 1.6)), z=4)
for j, (m, w, c_) in enumerate(((5.0, 4.5, TEAL), (7.5, 5.0, TEAL), (-5.0, 5.0, S2), (3.0, 4.0, TEAL))): yy = YS[2] + 4.2 + 3.6 * j; C.line([cx[2] + m - w, cx[2] + m + w], [yy] * 2, color=c_, lw=1.2, z=5); C.ov.add_patch(Circle((cx[2] + m, yy), 0.95, fc=c_, ec="none", zorder=6))
two(cx[2], YS[2] + ty, "Evidence from each", "living dataset")
C.plabel(W / 2, 98.0, "(a)"); divider(C, (X0, 101.0), (W - X0, 101.0))
# ---- (b) 矩阵
G = {"高": ("High", 0), "中": ("Medium", 1), "低": ("Low", 2)}; HD = ["H2", "H3", "H4", "H5", "H6"]; CN = [("Circumstances", "of death"), ("With sample", "quality"), ("Ventilator", "cases only"), ("Fast deaths", "only"), ("Principal", "components")]
D = []
for f in (PROJ / "agecheck_tool/viewer/data/tissue").glob("*.json"):
    t = json.load(open(f, encoding="utf-8"))
    if not t.get("benchmarks"): continue
    b = sorted(t["benchmarks"], key=lambda q: (G[q["reliability"]][1], -q["n"]))[0]; c = {q["handling"]: q for q in t["conc"] if q["benchmark"] == b["id"]}; D.append((t["choice"] != "H3", list(TN.values()).index(TN[t["name"]]), TN[t["name"]], G[b["reliability"]][0], c, t["choice"])); print(TN[t["name"]], b["id"], t["choice"])
D.sort(key=lambda q: q[:2]); assert sum(not d[0] for d in D) == 5
X1, XG, XB, XR = X0 + 2.0, 53.0, 72.3, 155.0; dx = 16.3; HY = 108.6; RY = HY + 13.6; DY = 4.9
C.poly(rrect(X0, HY, 57.0, 11.0, 0.6), fc=S4, z=3); C.poly(rrect(X0 + 57.8, HY, XB - 7.4 + 5 * dx - 0.4 - X0 - 57.8, 11.0, 0.6), fc=BLUE, z=3); C.poly(rrect(XB - 7.4 + 5 * dx + 0.4, HY, W - X0 - (XB - 7.4 + 5 * dx + 0.4), 11.0, 0.6), fc=S4, z=3); C.poly(rrect(X0 + 57.5, HY, 0.1, 11, 0), fc="white", z=3)
C.txt(X1, HY + 5.5, "GTEx tissue", bold=True, color="white"); C.txt(XG, HY + 3.9, "Reliability of", bold=True, color="white", ha="center"); C.txt(XG, HY + 7.1, "living data", bold=True, color="white", ha="center"); xr = (XB - 7.0 + 5 * dx + W - X0) / 2; C.txt(xr, HY + 5.5, "What to report", bold=True, color="white", ha="center")
for j, (a, b) in enumerate(CN): C.txt(XB + j * dx, HY + 3.9, a, color="white", ha="center"); C.txt(XB + j * dx, HY + 7.1, b, color="white", ha="center")
R_ = lambda v: 0.35 + 3.0 * np.sqrt(abs(v)) * 0.95
for i, (_, _, n, g, c, ch) in enumerate(D):
    y = RY + i * DY; ok = ch == "H3"
    if i % 2 == 0: C.poly([(X0, y - DY / 2), (W - X0, y - DY / 2), (W - X0, y + DY / 2), (X0, y + DY / 2)], fc=tint(S1, 0.18), z=1.5)
    C.txt(X1, y, n, bold=ok, color=BLK); C.txt(XG, y, g, ha="center")
    for j, h in enumerate(HD):
        q = c[h]
        if q["label"] == "不可用": C.line([XB + j * dx - 0.9, XB + j * dx + 0.9], [y] * 2, color=S3, lw=0.8); continue
        col = {"改善": TEAL, "变差": RED}.get(q["label"], S1); C.ov.add_patch(Circle((XB + j * dx, y), R_(q["dM1"]), fc=col, ec=shade(col, 0.2), lw=0.4, zorder=5))
    C.box(xr - 11.5, y - 1.95, 23.0, 3.9, ec=TEAL if ok else S3, fc=TEAL if ok else "white", lw=0.7, r=0.7, z=5); C.txt(xr, y + 0.05, "Adjusted" if ok else "Both", bold=True, color="white" if ok else S4, ha="center")
ky = RY + 10 * DY
sz = lambda v: (lambda C, x, y: C.ov.add_patch(Circle((x + R_(v), y), R_(v), fc="white", ec=S4, lw=0.8, zorder=6)), 2 * R_(v))
openkey(C, W / 2, 104.8, [(dot(TEAL, TEAL, 1.3), "Closer to living people"), (dot(S1, S3, 1.3), "No clear change"), (dot(RED, RED, 1.3), "Further away"), (sz(0.05), "0.05"), (sz(0.4), "0.4, change in agreement")], gap=7.0)
C.plabel(W / 2, ky + 0.6, "(b)"); print("bottom", ky + 4.0); assert ky + 4.0 <= H; C.save("Fig5_agecheck")
