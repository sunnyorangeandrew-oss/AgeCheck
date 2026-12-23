"""图 2：原因。(a) 每十位捐献者里几位上呼吸机，血里有多少中性粒细胞；(b) 所有人放在一起，随年龄下降；(c) 同一种死亡方式里基本持平。一个点是一位捐献者。"""
from figure_objects import *
d = pd.read_csv(HERE / "figure_data" / "gtex_v10_blood_donor_cell_scores.tsv", sep="\t"); d["v"] = d.hardy == 0
Y, O = d[d.age10 < 4], d[d.age10 > 6]; nv = [round(10 * g.v.mean()) for g in (Y, O)]; ns = [round(9 + 7.5 * g.neutrophil.mean()) for g in (Y, O)]; print(len(Y), len(O), nv, ns, Y.v.mean(), O.v.mean())
def slope(x): X = np.column_stack([np.ones(len(x)), x.age10, x.female]); return np.linalg.lstsq(X, x.neutrophil, rcond=None)[0][1]
NA = "People on a ventilator are critically ill, and critical illness raises neutrophils. The number of neutrophils drawn follows the average score of each age group."
NB = "Each dot is one donor. Taken together, neutrophils seem to fall with age. Within each group they hardly change."
PA, PB = (X0, 87.0), (99.0, 75.0); RH, RY = 31.0, (17.0, 50.0); KY = 89.5; c0 = Canvas(W, 10); hb = max(c0.boxheight(PA[1], NA), c0.boxheight(PB[1], NB))
C = base("Young donors have more neutrophils mainly because more of them died on a ventilator", KY + hb + 1.0 + 4.0)
for (yt, lab, ages, k, n, word) in ((RY[0], "Young donors", "20 to 39 years", nv[0], ns[0], "Many neutrophils"), (RY[1], "Old donors", "60 to 79 years", nv[1], ns[1], "Few neutrophils")):
    panel(C, PA[0], yt, PA[1], RH); C.txt(PA[0] + 3.0, yt + 3.8, lab, bold=True, color=BLK); C.txt(PA[0] + 3.0 + tw(lab + "  ", True), yt + 3.8, ages)
    for i in range(10): person(C, PA[0] + 5.8 + (i % 5) * 6.5, yt + 8.8 + (i // 5) * 8.6, i < k, 1.18, old=yt > 40)
    C.txt(PA[0] + 18.8, yt + RH - 3.4, f"{k} of 10 on a ventilator", bold=True, color=BLK, ha="center")
    harrow(C, PA[0] + 38.0, PA[0] + 46.5, yt + RH / 2 + 0.3, 2.2); vx = PA[0] + 49.0; vessel(C, vx, yt + 7.0, PA[1] - 52.0, RH - 14.0, n, seed=5 if n > 9 else 8); C.txt(vx + (PA[1] - 52.0) / 2, yt + RH - 3.4, word, bold=True, color=BLK, ha="center")
g = np.random.default_rng(2); age = d.age10.values * 10 + g.uniform(-4.2, 4.2, len(d)); PW, PY = 31.0, RY[0]; PH = RY[1] + RH - 7.6 - PY; xs = (PB[0] + PB[1] - 2 * PW - 4.0, PB[0] + PB[1] - PW)
for x, mode, lab, col in ((xs[0], 0, "Everyone together", RED), (xs[1], 1, "Within each group", BLUE)):
    C.box(x, 11.2, PW, 4.8, ec=col, fc=tint(col, 0.10), lw=0.9, r=0.8, z=8); C.txt(x + PW / 2, 13.65, lab, bold=True, color=col, ha="center"); ax = C.axes(x, PY, PW, PH); ax.set_xlim(17, 83); ax.set_ylim(-3.6, 2.6); ax.set_xticks([20, 40, 60, 80]); ax.set_yticks([-2, 0, 2]); ax.set_yticklabels(["−2", "0", "2"] if mode == 0 else []); C.txt(x + PW / 2, RY[1] + RH - 1.1, "Age (years)", ha="center")
    if mode == 0: C.ov.text(PB[0] + 1.2, PY + PH / 2, "Neutrophil score in blood (s.d.)", rotation=90, ha="center", va="center", fontsize=FS, zorder=10)
    for v, c in ((False, OTH), (True, VENT)): q = (d.v == v).values; ax.scatter(age[q], d.neutrophil[q], s=4.2, fc=c, ec="white", lw=0.15, zorder=2, alpha=0.75)
    for q, c, yl, nm in (((d.v == d.v), RED, 2.05, "All donors"),) if mode == 0 else ((d.v, shade(VENT, 0.15), 2.05, "Ventilator"), (~d.v, shade(OTH, 0.30), -3.05, "Other death")):
        u = d[q]; b = slope(u); xx = np.array([21, 79]); yy = u.neutrophil.mean() + b * (xx / 10 - u.age10.mean()); ax.plot(xx, yy, color="white", lw=3.6, zorder=3, solid_capstyle="round"); ax.plot(xx, yy, color=c, lw=2.2, zorder=4, solid_capstyle="round")
        ax.text(80.5, yl, f"{nm}\nslope {num(b)}".replace("+0.00", "0.00"), ha="right", va="center", linespacing=1.25, fontsize=FS, fontweight="bold", color=c, zorder=6, bbox=dict(fc="white", ec="none", pad=0.5, alpha=0.85)); print(lab, round(b, 3), len(u))
P_ = lambda v: (lambda C, x, y: person(C, x + 1.9, y - 1.7, v, 0.72), 3.9)
openkey(C, PA[0] + PA[1] / 2, 13.6, [(P_(True), "Ventilator"), (P_(False), "Other death"), ((lambda C, x, y: neutrophil(C, x + 1.5, y, 1.5), 3.0), "Neutrophil"), ((lambda C, x, y: rbc(C, x + 1.1, y, 1.1), 2.2), "Red blood cell")])
divider(C, (96.0, 11.2), (96.0, KY - 1.6)); divider(C, (X0, KY - 1.6), (W - X0, KY - 1.6))
C.textbox(PA[0], KY + 1.0, PA[1], NA, h=hb); C.textbox(PB[0], KY + 1.0, PB[1], NB, h=hb); C.plabel(PA[0] + PA[1] / 2, 83.8, "(a)"); C.plabel(xs[0] + PW / 2, 83.8, "(b)"); C.plabel(xs[1] + PW / 2, 83.8, "(c)")
C.save("Fig2_cause")
