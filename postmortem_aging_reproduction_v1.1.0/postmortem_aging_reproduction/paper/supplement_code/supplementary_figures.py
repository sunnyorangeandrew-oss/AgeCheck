"""Supplementary Figs 1–8. Red = baseline or against the report, blue = adjusted or toward the report, grey = uncertain. No red–green contrasts."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'figure_code'))
import canvas as grouplib
from figure_objects import *
import common as K
grouplib.OUT = K.HERE.parent / 'supplement'; grouplib.OUT.mkdir(exist_ok=True); GREY = "#9AA5AE"; R = K.comparisons()
def frame_axes(C, x, y, w, h, xl, xt, lab, yl): ax = C.axes(x, y, w, h); ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_yticks([]); ax.set_xticks(xt); ax.set_xticklabels([f"{v:g}".replace("-", "−") for v in xt]); ax.set_xlabel(lab); return ax
def rowlabels(C, y, rh, xt=X0 + 1.0, xr=44.5, head=True):
    """tissue and reference labels for the 21 comparisons, one row each, with bands per tissue"""
    if head: C.txt(xt, y - 2.6, "GTEx tissue", bold=True); C.txt(xr, y - 2.6, "Reference", bold=True)
    last, band = None, 0
    for i, r in enumerate(R.itertuples()):
        if r.tissue != last: C.txt(xt, y + rh * (i + 0.5), K.TIS[r.tissue]); band += 1; last = r.tissue
        if band % 2: C.poly([(X0, y + rh * i), (W - X0, y + rh * i), (W - X0, y + rh * (i + 1)), (X0, y + rh * (i + 1))], fc=tint(S1, 0.20), z=0.5)
        C.txt(xr, y + rh * (i + 0.5), K.REF[r.reference])


def s1():
    d = tsv("analysis/step2_metadata/v5/gtex_v10_tissue_hardy_age.tsv"); d = d[d.n >= 100].sort_values("rho_age_hardy", ascending=False).reset_index(drop=True); assert len(d) == 49; print("rho range", d.rho_age_hardy.min(), d.rho_age_hardy.median(), d.rho_age_hardy.max())
    rh, y0 = 3.9, 20.0; H = y0 + 25 * rh + 13.0; C = base("Age and Hardy category correlate positively in all 49 GTEx tissues", H); d["brain"] = d.SMTSD.str.startswith("Brain")
    openkey(C, W / 2, 12.6, [(dot(BLUE, BLUE, 1.0), "Tissue with a living reference"), (dot(GREY, GREY, 1.0), "Other tissue"), (dot("white", GREY, 1.0), "Brain or pituitary")], gap=8)
    for k in range(2):
        q = d.iloc[25 * k:25 * (k + 1)]; x = X0 + 1.0 + 87.0 * k; ax = frame_axes(C, x + 50.0, y0, 31.0, 25 * rh, (0, 0.5), [0, 0.1, 0.2, 0.3, 0.4, 0.5], "Spearman correlation with age", (24.5, -0.5)); C.txt(x + 1.0, y0 - 2.4, "GTEx tissue", bold=True); C.txt(x + 48.5, y0 - 2.4, "n", bold=True, ha="right")
        for v in (0.1, 0.2, 0.3, 0.4): ax.axvline(v, color=S0, lw=0.5, zorder=0)
        for i, r in enumerate(q.itertuples()):
            y = y0 + rh * (i + 0.5); b = r.brain or r.SMTSD == "Pituitary"; own = r.SMTSD in K.TIS; C.txt(x + 1.0, y, {"Brain - Nucleus accumbens (basal ganglia)": "Brain - Nucleus accumbens", "Brain - Anterior cingulate cortex (BA24)": "Brain - Anterior cingulate cortex", "Skin - Not Sun Exposed (Suprapubic)": "Skin - Not Sun Exposed"}.get(r.SMTSD, r.SMTSD).replace(" - ", ", "), bold=own); C.txt(x + 48.5, y, f"{int(r.n):,}", ha="right"); ax.plot([0, r.rho_age_hardy], [i, i], color=tint(BLUE if own else GREY, 0.6), lw=1.0, zorder=2); ax.scatter([r.rho_age_hardy], [i], s=16, fc="white" if b else BLUE if own else GREY, ec=BLUE if own else GREY, lw=0.8, zorder=3)
    C.save("SupplementaryFig1")


def s2():
    d = pd.read_csv(HERE / "figure_data" / "gtex_v10_blood_donor_cell_scores.tsv", sep="\t"); v = d.hardy == 0; N = (("neutrophil", "Neutrophils"), ("T_cell", "T cells"), ("NK", "NK cells"), ("naive_T", "Naive T cells"), ("B_cell", "B cells"), ("monocyte", "Monocytes"), ("erythroid", "Erythroid cells"), ("platelet", "Platelets"))
    def fit(q, c): X = np.column_stack([np.ones(len(q)), q.age10]); b, *_ = np.linalg.lstsq(X, q[c], rcond=None); e = q[c] - X @ b; s = np.sqrt(e @ e / (len(q) - 2) * np.linalg.inv(X.T @ X)[1, 1]); from scipy.stats import t; h = t.ppf(0.975, len(q) - 2) * s; return b[1], b[1] - h, b[1] + h
    G = (("All donors, n = 783", d, RED), ("Ventilated, n = 428", d[v], VENT), ("Not ventilated, n = 355", d[~v], "#5F87A0")); y0, h = 20.0, 84.0; C = base("Age slopes of blood cell marker scores depend on ventilation status", y0 + h + 14.0); O = []
    openkey(C, W / 2, 12.6, [(dot(c, c, 1.1), l) for l, _, c in G], gap=9); ax = frame_axes(C, 40.0, y0, 132.0, h, (-0.42, 0.37), [-0.4, -0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3], "Change in marker score per decade of age (s.d.)", (7.5, -0.5)); ax.axvline(0, color=BLK, lw=0.8, zorder=1)
    for i, (c, l) in enumerate(N):
        C.txt(37.5, y0 + h * (i + 0.5) / 8, l, ha="right", bold=i < 3)
        if i % 2 == 0: ax.axhspan(i - 0.5, i + 0.5, color=tint(S1, 0.20), zorder=0, lw=0)
        for j, (n, q, col) in enumerate(G): b, lo, hi = fit(q, c); y = i + (j - 1) * 0.26; ax.plot([lo, hi], [y, y], color=col, lw=1.5, zorder=3); ax.scatter([b], [y], s=20, color=col, zorder=4, ec="white", lw=0.4); ax.text(hi + 0.008, y, K.f(b, 3), va="center", fontsize=FS - 0.4, color=shade(col, 0.15), zorder=5, bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.8)); O.append(dict(cell=l, donors=n.split(",")[0], n=len(q), slope=b, lo=lo, hi=hi))
    pd.DataFrame(O).to_csv(K.DATA / "marker_slopes.tsv", sep="\t", index=False); C.save("SupplementaryFig2")


def s3():
    rh, y0 = 4.5, 25.0; h = 21 * rh; C = base("Twelve of 21 comparisons improve after joint adjustment", y0 + h + 17.0); rowlabels(C, y0, rh)
    openkey(C, 100.0, 15.0, [(dot("white", RED, 1.0), "H1"), (dot(GREY, GREY, 1.0), "H2"), (dot(BLUE, BLUE, 1.0), "H3")], gap=5); openkey(C, 151.0, 15.0, [(dot(BLUE, BLUE, 1.0), "CI above zero"), (dot("white", GREY, 1.0), "CI includes zero")], gap=5)
    a = frame_axes(C, 72.0, y0, 52.0, h, (-0.22, 0.72), [-0.2, 0, 0.2, 0.4, 0.6], "Spearman correlation with the reference", (20.5, -0.5)); b = frame_axes(C, 129.0, y0, 44.0, h, (-0.2, 0.7), [-0.2, 0, 0.2, 0.4, 0.6], "Change from H1 to H3 (95% CI)", (20.5, -0.5))
    for x in (a, b): x.axvline(0, color=S3, lw=0.7, ls=(0, (3, 2)), zorder=1)
    for i, r in enumerate(R.itertuples()):
        a.plot([min(r.H1, r.H2, r.H3), max(r.H1, r.H2, r.H3)], [i, i], color=S1, lw=1.4, zorder=2); a.scatter([r.H2], [i], s=17, color=GREY, zorder=3); a.scatter([r.H1], [i], s=17, fc="white", ec=RED, lw=1.0, zorder=4); a.scatter([r.H3], [i], s=17, color=BLUE, zorder=5)
        ok = r.lo > 0; c = BLUE if ok else GREY; b.plot([r.lo, r.hi], [i, i], color=c, lw=1.5, zorder=3); b.scatter([r.d_joint], [i], s=19, fc=c if ok else "white", ec=c, lw=1.0, zorder=4)
    assert (R.lo > 0).sum() == 12; C.plabel(98.0, y0 + h + 11.6, "(a)"); C.plabel(151.0, y0 + h + 11.6, "(b)"); C.save("SupplementaryFig3")


def s4():
    rh, y0 = 4.5, 25.0; h = 21 * rh; C = base("In 13 of 21 comparisons the observed gain exceeds the range from permuted circumstances of death", y0 + h + 13.0); rowlabels(C, y0, rh); ok = R.d_circ > R.perm_hi; assert ok.sum() == 13
    openkey(C, 122.0, 15.0, [(line_(S2, 3.2), "Permuted, 2.5th to 97.5th percentile"), (dot(BLUE, BLUE, 1.1), "Observed, above range"), (dot("white", GREY, 1.1), "Observed, not above")], gap=5); a = frame_axes(C, 72.0, y0, 101.0, h, (-0.09, 0.36), [0, 0.1, 0.2, 0.3], "Change in correlation from H1 to H2", (20.5, -0.5)); a.axvline(0, color=S3, lw=0.7, ls=(0, (3, 2)), zorder=1)
    for i, (r, k) in enumerate(zip(R.itertuples(), ok)): a.plot([r.perm_lo, r.perm_hi], [i, i], color=S2, lw=3.4, solid_capstyle="butt", zorder=2); a.scatter([r.d_circ], [i], s=24, fc=BLUE if k else "white", ec=BLUE if k else GREY, lw=1.0, zorder=4)
    C.save("SupplementaryFig4")


def s5():
    rh, y0 = 4.5, 25.0; h = 21 * rh; C = base("The choice of interval changes the classification of one comparison", y0 + h + 13.0); rowlabels(C, y0, rh); assert (R.lo > 0).sum() == 12 and (R.plo > 0).sum() == 11
    openkey(C, 122.0, 15.0, [(line_(BLUE, 1.8), "Recentred interval, main analysis"), (line_("#C98A3A", 1.8), "Percentile interval, separate resamples")], gap=8); a = frame_axes(C, 72.0, y0, 101.0, h, (-0.2, 0.68), [-0.2, 0, 0.2, 0.4, 0.6], "Change in correlation from H1 to H3 (95% CI)", (20.5, -0.5)); a.axvline(0, color=BLK, lw=0.7, zorder=1)
    for i, r in enumerate(R.itertuples()):
        a.plot([r.lo, r.hi], [i - 0.17] * 2, color=BLUE, lw=1.6, zorder=3); a.plot([r.plo, r.phi], [i + 0.17] * 2, color="#C98A3A", lw=1.6, zorder=3); a.scatter([r.d_joint], [i], s=15, color=BLK, zorder=5)
        if (r.lo > 0) != (r.plo > 0): a.annotate("Monocytes", xy=(r.hi + 0.012, i), xytext=(r.hi + 0.06, i), va="center", fontsize=FS, color=RED, fontweight="bold", arrowprops=dict(arrowstyle="-", color=RED, lw=0.8))
    C.save("SupplementaryFig5")


def s6():
    S = K.studies(); n1, n2 = (S.group == "Not reported").sum(), (S.group == "Adjusted").sum(); assert (n1, n2) == (26, 8); SC, DN = 1.12, 13.0; YU, Y0 = 23.0, 17.0; UP = 33.0 * SC; YM = YU + UP; YD = YM + 1.6; YL = YD + DN * SC + 1.4; LH = 27.5; C = base("Studies differ widely in how many gene records change sides after adjustment", YL + LH + 3.0); AX0, GAP = 17.0, 3.6; P = (W - X0 - AX0 - GAP) / 34
    openkey(C, W / 2, 12.4, [(swatch(tint(RED, 0.88), RED), "Agreement to disagreement with the publication"), (swatch(tint(BLUE, 0.88), BLUE), "Disagreement to agreement")], gap=9)
    for a, b, lab, col in ((AX0, AX0 + P * 26, "26 studies without reported adjustment", RED), (AX0 + P * 26 + GAP, W - X0, "8 adjusted studies", BLUE)):
        C.box(a, Y0, b - a, 4.6, ec=col, fc=tint(col, 0.10), lw=0.9, r=0.8, z=8); C.txt((a + b) / 2, Y0 + 2.35, lab, bold=True, color=col, ha="center"); C.poly([(a, YU), (b, YU), (b, YD + DN * SC), (a, YD + DN * SC)], fc=tint(col, 0.035), z=1.2)
        for v in (10, 20, 30): C.line([a, b], [YM - v * SC] * 2, color=S1, lw=0.5, z=1.4)
        C.line([a, b], [YD + 10 * SC] * 2, color=S1, lw=0.5, z=1.4); C.line([a, b], [(YM + YD) / 2] * 2, color=BLK, lw=0.7, z=5)
    for v, y in ((30, YM - 30 * SC), (20, YM - 20 * SC), (10, YM - 10 * SC), (0, (YM + YD) / 2), (10, YD + 10 * SC)): C.txt(AX0 - 1.4, y, str(v), ha="right")
    C.ov.text(X0 + 1.2, (YU + YD + DN * SC) / 2, "Matched records changing sides (%)", rotation=90, ha="center", va="center", fontsize=FS, zorder=10)
    for i, r in enumerate(S.itertuples()):
        x = AX0 + P * (i + 0.5) + (GAP if i >= 26 else 0); w = P * 0.62
        for v, y, s_, col in ((r.rate, YM, -1, RED), (r.gain_rate, YD, 1, BLUE)):
            if v > 0: C.poly([(x - w / 2, y), (x + w / 2, y), (x + w / 2, y + s_ * v * SC), (x - w / 2, y + s_ * v * SC)], fc=tint(col, 0.88), ec=col, lw=0.6, z=4)
        C.ov.text(x, YM - r.rate * SC - 0.9, f"{r.reversed:,}", rotation=90, ha="center", va="bottom", fontsize=FS - 0.5, color=shade(RED, 0.1), zorder=8)
        if np.isnan(r.gained): C.txt(x, YD + 2.0, "†", ha="center", color=BLUE)
        C.ov.text(x, YL, f"{r.name.replace(' et al.', '')} {r.year}", rotation=90, ha="center", va="top", fontsize=FS - 0.3, zorder=8)
    C.save("SupplementaryFig6")


def s7():
    S = K.studies(); m = S[S.group == "Not reported"].copy(); A, M = m.reversed.sum(), m.matched.sum(); m["loo"] = 100 * (A - m.reversed) / (M - m.matched); m = m.sort_values("loo").reset_index(drop=True); big = m.pmid.isin(["36192477", "40295347"]); two = 100 * (A - m.reversed[big].sum()) / (M - m.matched[big].sum()); print("LOO", m.loo.min(), m.loo.max(), two); m[["pmid", "name", "year", "loo"]].to_csv(K.DATA / "leave_one_out.tsv", sep="\t", index=False)
    rh, y0 = 3.8, 18.0; n = 27; h = n * rh; C = base("Leaving out both large studies halves the pooled reversal rate", y0 + h + 13.0); a = frame_axes(C, 62.0, y0, 108.0, h, (3.8, 9.4), [4, 5, 6, 7, 8, 9], "Pooled reversal rate (%)", (n - 0.5, -0.5)); a.axvline(100 * A / M, color=RED, lw=1.0, ls=(0, (3, 2)), zorder=1); a.text(100 * A / M - 0.12, 13, "All 26 studies, 8.5%", color=RED, fontsize=FS, va="center", ha="right", fontweight="bold"); C.txt(59.5, y0 - 2.4, "Study left out", bold=True, ha="right")
    for i, (l, v, b) in enumerate([("Yamamoto and Arif, both", two, True)] + [(f"{r.name} {r.year}", r.loo, False) for r in m.itertuples()]):
        if i % 2 == 0: a.axhspan(i - 0.5, i + 0.5, color=tint(S1, 0.20), zorder=0, lw=0)
        c = BLUE if (b or abs(v - 100 * A / M) > 0.3) else GREY; C.txt(59.5, y0 + rh * (i + 0.5), l, ha="right", bold=c == BLUE); a.plot([100 * A / M, v], [i, i], color=tint(c, 0.6), lw=1.0, zorder=2); a.scatter([v], [i], s=19, color=c, zorder=3)
        if c == BLUE: a.text(v - 0.08, i, f"{v:.2f}", ha="right", va="center", fontsize=FS, color=c, fontweight="bold")
    C.save("SupplementaryFig7")


def s8():
    q = K.T(K.DATA / "strong_support.tsv"); q["k"] = [K.ORD.index((a, b)) for a, b in zip(q.tissue, q.reference)]; q = q.sort_values("k").reset_index(drop=True)
    def wil(k, n): z = 1.96; p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; e = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d; return 100 * (c - e), 100 * (c + e)
    G = [("Whole blood", K.REF[r.reference] + {"mono_GSE56045": ", monocytes"}.get(r.reference, ""), r.unique_agree, r.unique, r.unique_chance) if r.tissue == "Whole Blood" else (K.TIS[r.tissue], K.REF[r.reference], r.unique_agree, r.unique, r.unique_chance) for r in q.itertuples()]; G.append(("All", "", q.unique_agree.sum(), q.unique.sum(), q.unique_chance.sum())); assert G[-1][2:4] == (111, 130)
    rh, y0 = 7.0, 24.0; h = len(G) * rh; C = base("Living cohorts support strong reversals in skeletal muscle and whole blood, not in colon", y0 + h + 13.0); openkey(C, 120.0, 14.4, [(dot(BLUE, BLUE, 1.2), "Agreement with H2 (95% CI)"), (tick_("#C98A3A", 2.2), "Expected by chance")], gap=10); a = frame_axes(C, 88.0, y0, 84.0, h, (-3, 103), [0, 25, 50, 75, 100], "Unique comparisons agreeing with H2 (%)", (len(G) - 0.5, -0.5)); C.txt(X0 + 1, y0 - 2.6, "GTEx tissue", bold=True); C.txt(36.0, y0 - 2.6, "Reference", bold=True); C.txt(85.0, y0 - 2.6, "Agreement / total", bold=True, ha="right")
    for i, (t, r, k, n, e) in enumerate(G):
        y = y0 + rh * (i + 0.5); al = t == "All"; C.txt(X0 + 1, y, t if i == 0 or t != G[i - 1][0] else "", bold=al); C.txt(36.0, y, r); C.txt(85.0, y, f"{k}/{n}", ha="right", bold=al)
        if i % 2 == 0: C.poly([(X0, y0 + rh * i), (W - X0, y0 + rh * i), (W - X0, y0 + rh * (i + 1)), (X0, y0 + rh * (i + 1))], fc=tint(S1, 0.20), z=0.5)
        lo, hi = wil(k, n); a.plot([lo, hi], [i, i], color=BLUE, lw=2.0 if al else 1.5, zorder=3); a.scatter([100 * k / n], [i], s=34 if al else 24, color=BLUE, zorder=4); a.plot([100 * e / n] * 2, [i - 0.34, i + 0.34], color="#C98A3A", lw=2.0, zorder=5)
    C.save("SupplementaryFig8")
for k in (sys.argv[1:] or '12345678'): globals()['s' + k]()
