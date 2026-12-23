"""图 4：复核 34 篇已发表的研究，环形图。一瓣是一篇，长度为校正后转为与原报告相反的基因记录比例，末端圆点面积为记录数。"""
from figure_objects import *
AB = {"nature aging": "Nat Aging", "cell reports": "Cell Rep", "nature communications": "Nat Commun", "geroscience": "GeroScience", "plos comp": "PLoS Comput Biol", "free radical": "Free Radic Biol Med", "aging cell": "Aging Cell", "skeletal": "Skelet Muscle", "journal of molecular": "J Mol Med", "febs": "FEBS Lett", "bioinformatics adv": "Bioinform Adv", "frontiers in aging": "Front Aging Neurosci",
      "the journal of bio": "J Biol Chem", "aging and disease": "Aging Dis", "mechanisms": "Mech Ageing Dev", "nucleic": "Nucleic Acids Res", "cell genomics": "Cell Genom", "signal": "STTT", "bmc genomics": "BMC Genomics", "scientific reports": "Sci Rep"}
def ab(j):
    j = j.lower()
    for k, v in AB.items():
        if j.startswith(k): return v
    assert j == "aging", j; return "Aging"
T = tsv("literature_recheck/literature_tiers.tsv"); G = []
for t_ in ("第一层", "第二层"):
    s = T[T["层"] == t_].copy(); s["a"] = s["与作者一致变不一致"].fillna(0); s["g"] = s["不一致变一致"].fillna(0); s["pa"], s["pg"] = 100 * s.a / s["匹配基因"], 100 * s.g / s["匹配基因"]; s["lab"] = [f"{ab(j)} {int(y)}" for j, y in zip(s["期刊"], s["年份"])]; G.append(s.sort_values(["pa", "pg"], ascending=[False, True]))
n1, n2 = len(G[0]), len(G[1]); print(n1, n2, G[0].a.sum(), G[0].g.sum(), G[1].a.sum(), G[1].g.sum()); assert (n1, n2) == (26, 8) and G[0].a.sum() == 42764
M1, M2 = G[0]["匹配基因"].sum(), G[1]["匹配基因"].sum(); O1, O2 = round(M1 / G[0].a.sum()), round(M2 / G[1].a.sum())
H = 143.0; C = base("Where circumstances of death were ignored, published aging genes turned against the report", H)
CX, CY, R0, SC = 63.6, 75.5, 13.5, 0.93; PAL = mpl.colors.LinearSegmentedColormap.from_list("r", ["#F0C3A8", "#DE8A73", "#C4534E", "#8E2F3C"]); STEP = 9.85; g_ = (360 - 34 * STEP) / 2
xy = lambda th, r: (CX + r * np.sin(np.radians(th)), CY - r * np.cos(np.radians(th)))
def wedge(t1, t2, r1, r2, n=14): a = np.linspace(t1, t2, n); return np.vstack([[xy(q, r1) for q in a], [xy(q, r2) for q in a[::-1]]])
T0 = 277.0; red = [(T0 + STEP * (k + 0.5), r) for k, r in enumerate(G[0].itertuples())]; blue = [(T0 + STEP * n1 + g_ + STEP * (k + 0.5), r) for k, r in enumerate(list(G[1].itertuples())[::-1])]; R3 = R0 + 30 * SC
for L, col in ((red, "#C4534E"), (blue, BLUE)):
    a, b = L[0][0] - STEP / 2 + 0.4, L[-1][0] + STEP / 2 - 0.4; C.poly(wedge(a, b, R0 - 3.0, R0 - 0.7, 200), fc=tint(col, 0.85), z=4)
    for th, r in L: C.poly(wedge(th - STEP * 0.40, th + STEP * 0.40, R0, R3), fc=tint(col, 0.10), z=2)
    for v in (10, 20, 30): q = np.linspace(a, b, 200); p = np.array([xy(u, R0 + v * SC) for u in q]); C.line(p[:, 0], p[:, 1], color="white" if v < 30 else tint(col, 0.35), lw=0.9 if v < 30 else 0.6, z=2.5)
    for th, r in L:
        rt = R0 + max(r.pa, 0.25) * SC; c = PAL(min(1.0, np.log10(max(r.a, 1)) / 4.35)); C.poly(wedge(th - STEP * 0.40, th + STEP * 0.40, R0, rt), fc=c, ec="white", lw=0.4, z=5)
        x, y = xy(th, R3 + 1.8); t = th % 360; rt_ = 90 - t if t < 180 else 270 - t; big = r.a > 1000
        C.ov.text(x, y, r.lab, rotation=rt_, rotation_mode="anchor", ha="left" if t < 180 else "right", va="center", fontsize=5.8, color=BLK if L is red else BLUE, fontweight="bold" if big or r.pa > 11 else "normal", zorder=8)
for v in (10, 20, 30): x, y = xy(T0 - g_ / 2, R0 + v * SC); C.txt(x, y, f"{v}%", ha="center", color=S5) if False else C.ov.text(x, y, f"{v}%", ha="center", va="center", fontsize=5.6, color=S5, zorder=9)
C.txt(CX, CY - 3.2, "34", bold=True, ha="center"); C.txt(CX, CY, "studies", ha="center"); C.txt(CX, CY + 3.2, "rechecked", ha="center")
# ---- 右栏
RX, RW = 131.0, 43.0; y = 14.0
for n, col, w1, a, o in ((n1, "#C4534E", "did not adjust", int(G[0].a.sum()), O1), (n2, BLUE, "had adjusted", int(G[1].a.sum()), O2)):
    C.poly(rrect(RX, y, RW, 14.4, 1.2), fc=tint(col, 0.08), ec=tint(col, 0.55), lw=0.7, z=2); C.poly(rrect(RX, y, 1.6, 14.4, 0.5), fc=col, z=3); C.txt(RX + 4.0, y + 3.2, f"{n} studies {w1}", bold=True, color=shade(col, 0.1)); C.txt(RX + 4.0, y + 7.4, f"{a:,} gene records turned"); C.txt(RX + 4.0, y + 11.2, f"1 in {o}", bold=True); y += 18.0
y += 6.0; C.txt(RX, y, "Most gene records turned", bold=True); y += 5.4; top = sorted(G[0].itertuples(), key=lambda r: -r.a)[:5]
for r in top:
    C.txt(RX, y, r.lab); C.txt(RX + RW, y, f"{int(r.a):,}", bold=True, ha="right"); w = RW * r.a / top[0].a; C.poly(rrect(RX, y + 2.0, RW, 1.3, 0.6), fc=tint("#C4534E", 0.10), z=2); C.poly(rrect(RX, y + 2.0, max(w, 1.3), 1.3, 0.6), fc=PAL(min(1.0, np.log10(r.a) / 4.35)), z=3); y += 7.4
NOTE = "Each petal is one study. A longer petal means a larger share of its genes turned against the report after adjustment. A darker petal means more gene records. STTT, Signal Transduct Target Ther."; hb = C.boxheight(RW, NOTE); C.textbox(RX, H - 5.0 - hb, RW, NOTE); print("free", H - 5.0 - hb - y)
divider(C, (128.4, 13.0), (128.4, H - 5.0)); C.save("Fig4_published")
