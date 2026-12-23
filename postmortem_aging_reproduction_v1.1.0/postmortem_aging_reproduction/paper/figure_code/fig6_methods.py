"""图 6 方法图：黑白线框，只有横线和竖线。内容逐项对应 src_rest.md 的方法部分。粗框为本研究提出的两步。"""
from figure_objects import *
CW, GAP, XL = 47.6, 4.6, 21.6; X = [XL + i * (CW + GAP) for i in range(3)]; LH = 3.15; PAD = 1.8
c0 = Canvas(W, 10)
def need(title, body, w): return 2.6 + (LH if title else 0) + sum(len(c0.wrap(b, w, PAD)) for b in body) * LH
def bx(x, y, w, h, title, body, lw=0.7, fill="white", num=None):
    C.poly([(x, y), (x + w, y), (x + w, y + h), (x, y + h)], fc=fill, ec=BLK, lw=lw, z=3); L = ([(title, True)] if title else []) + [(l, False) for b in body for l in C.wrap(b, w, PAD)]
    y0 = y + (h - (len(L) - 1) * LH) / 2
    for i, (l, b) in enumerate(L): C.txt(x + w / 2, y0 + i * LH, l, bold=b, ha="center")
def dn(x, y1, y2): C.seg([(x, y1), (x, y2)], color=BLK, lw=0.8, hl=1.7)
D = [("17 living datasets", ["Tissue from living people"]), ("GTEx release v10", ["RNA sequencing of donated tissue"]), ("Published aging studies", ["5,000 records screened"])]
P1 = [("Collect age effects", ["Published scores, or our own age regressions on public data"]), ("Select samples", ["One per donor, with age, sex, circumstances of death and sample quality"]), ("Read in full", ["224 studies, sorted by how they handled circumstances of death"])]
P2 = [("Score each gene", ["One z score, positive if the gene rises with age in living people"]), ("Select genes", ["At least 1 count per million in 20% of samples, log scale, standardized"]), ("Recheck", ["34 studies, of which 26 had not adjusted and 8 had adjusted"])]
P3 = [("Grade reliability", ["High, medium or low, by agreement between datasets and match with GTEx"]), ("Fit each gene", []), ("Read the direction", ["Whether the authors reported that the gene rises or falls with age"])]
T_ = [("Agreement with living people", ["H1 against H3. Correlation of age effects across all genes, 200 resamples"]), ("Shuffled control", ["H1 against H2. Circumstances of death shuffled 200 times within age groups"]), ("Turned genes", ["H1 against H2. Genes that match the report in H1 and point the other way in H2"])]
R = [("Closer to living people", ["7 of 10 tissues"]), ("Beyond the shuffled range", ["13 of 21 comparisons"]), ("Turned against the report", ["42,764 gene records, 1 in 12"])]
hh = lambda S: max(need(t, b, CW) for t, b in S); g = 4.4
y0 = 14.6; h0, h1, h2 = hh(D), hh(P1), hh(P2); MH = 4.7; h3 = 4.6 + 3 * (MH + 1.0) + 1.0; hT, hR = hh(T_), hh(R)
y1 = y0 + h0 + g; y2 = y1 + h1 + g; y3 = y2 + h2 + g; yb = y3 + h3 + 3.4; yT = yb + 4.6; yR = yT + hT + g; yA = yR + hR + 7.6; hA = 9.0; H = yA + hA + 5.2
C = base("Living people and shuffled controls decide which aging result to trust", H)
for i in range(3):
    xm = X[i] + CW / 2
    for y, h, S in ((y0, h0, D), (y1, h1, P1), (y2, h2, P2)): bx(X[i], y, CW, h, *S[i], fill="#E6E9EC" if S is D else "white"); dn(xm, y + h, y + h + g)
    if i != 1: bx(X[i], y3, CW, h3, *P3[i])
x = X[1]; C.poly([(x, y3), (x + CW, y3), (x + CW, y3 + h3), (x, y3 + h3)], fc="white", ec=BLK, lw=0.7, z=3); C.txt(x + CW / 2, y3 + 2.9, P3[1][0], bold=True, ha="center")
for k, (a, b) in enumerate((("H1", "age + sex"), ("H2", "H1 + circumstances of death"), ("H3", "H2 + sample quality"))):
    y = y3 + 5.0 + k * (MH + 1.0); C.poly([(x + 1.6, y), (x + CW - 1.6, y), (x + CW - 1.6, y + MH), (x + 1.6, y + MH)], fc="white", ec=BLK, lw=0.5, z=4); C.line([x + 8.2] * 2, [y, y + MH], color=BLK, lw=0.5, z=5); C.txt(x + 4.9, y + MH / 2 + 0.1, a, bold=True, ha="center"); C.txt(x + 10.0, y + MH / 2 + 0.1, b)
# 模型结果横向送到三项检验；活体与文献各自竖直进入
xb = [X[0] + CW * 0.72, X[1] + CW / 2, X[2] + CW * 0.28]; C.line([xb[1], xb[1]], [y3 + h3, yb], color=BLK, lw=0.8, z=5); C.line([xb[0], xb[2]], [yb, yb], color=BLK, lw=0.8, z=5)
for v in xb: dn(v, yb, yT)
for v in (X[0] + CW * 0.28, X[2] + CW * 0.72): dn(v, y3 + h3, yT)
for i in range(3):
    bx(X[i], yT, CW, hT, *T_[i], lw=1.7 if i != 1 else 0.7); dn(X[i] + CW / 2, yT + hT, yR); bx(X[i], yR, CW, hR, *R[i], fill="#E6E9EC"); C.line([X[i] + CW / 2] * 2, [yR + hR, yR + hR + 3.4], color=BLK, lw=0.8, z=5)
C.line([X[0] + CW / 2, X[2] + CW / 2], [yR + hR + 3.4] * 2, color=BLK, lw=0.8, z=5); dn(X[1] + CW / 2, yR + hR + 3.4, yA)
bx(X[0], yA, X[2] + CW - X[0], hA, "AgeCheck", ["The same checks for any GTEx tissue, for new data from donated tissue, or for a list of aging genes"], lw=1.2)
for a, b, l in ((y0, y0 + h0, "Data"), (y1, y3 + h3, "Preparation"), (yT, yT + hT, "Tests"), (yR, yR + hR, "Results"), (yA, yA + hA, "Tool")):
    C.poly([(X0, a), (X0 + 11.4, a), (X0 + 11.4, b), (X0, b)], fc="#3A3A3A", ec=BLK, lw=0.7, z=3); C.ov.text(X0 + 5.7, (a + b) / 2, l, rotation=90 if b - a > 18 else 0, ha="center", va="center", fontsize=FS, fontweight="bold", color="white", zorder=9)
openkey(C, X[1] + CW / 2, 11.2, [((lambda C, x, y: C.poly([(x, y - 1.3), (x + 5, y - 1.3), (x + 5, y + 1.3), (x, y + 1.3)], fc="white", ec=BLK, lw=1.7, z=4), 5.0), "Step introduced in this study"), ((lambda C, x, y: C.poly([(x, y - 1.3), (x + 5, y - 1.3), (x + 5, y + 1.3), (x, y + 1.3)], fc="#E6E9EC", ec=BLK, lw=0.7, z=4), 5.0), "Data or result")], gap=9.0)
print("H", round(H, 1)); C.save("Fig6_methods")
