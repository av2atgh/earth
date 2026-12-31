"""Figures of the 2027 forecast. Reads the archive, never writes there."""
import csv
from scipy.stats import nbinom
from matplotlib.colors import BoundaryNorm, TwoSlopeNorm, LogNorm
from earthstyle import *
import matplotlib.patheffects as pe
HALO = [pe.withStroke(linewidth=1.8, foreground="white")]
S = json.loads((YEAR / "summary.json").read_text()); A = S["periods"]["year"]["without_core"]; Z = np.load(DATA / "f2027.npz"); V = list(csv.DictReader(open(YEAR / "volcanoes.csv")))
vla, vlo = np.array([float(v["lat"]) for v in V]), np.array([float(v["lon"]) for v in V]); vx = np.array([float(v["year_expected_without_core"]) for v in V]); on = np.array([v["erupting_at_issue"] == "1" for v in V]); NM = [v["volcano"] for v in V]
FIX = {"Fournaise, Piton de la": "Piton de la Fournaise", "Lengai, Ol Doinyo": "Ol Doinyo Lengai", "Poas": "Poás", "Atka Volcanic Complex": "Atka", "Lascar": "Láscar", "Whakaari/White Island": "Whakaari"}
def bar(fig, im, ax, lab, ticks=None, fmt=None, **k):
    c = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=.05, pad=.03, aspect=40, shrink=.8, ticks=ticks, **k); c.set_label(lab, fontsize=8); c.outline.set_linewidth(.4); c.ax.tick_params(labelsize=7.5, width=.4, length=2); c.ax.minorticks_off()
    if fmt: c.ax.set_xticklabels(fmt)
def out(fig, n): fig.savefig(f"{FIGS}/{n}.pdf", dpi=400); plt.close(fig)
def one(h=2.3): return plt.subplots(figsize=(W, h), layout="constrained")
LV = [.03, .1, .3, 1, 2, 4, 7, 10.2]; pc = lambda L: [f"{x:.2g}%" for x in L]
def disc(cmap, L):
    from matplotlib.colors import ListedColormap
    n = len(L) - 1; return ListedColormap([cmap(.14 + .86 * i / (n - 1)) for i in range(n)]), BoundaryNorm(L, n)
def show(ax, f, cmap, L):
    c, n = disc(cmap, L); v = 100 * f.astype(float); return cells(ax, np.ma.masked_less(v, L[0]), c, n)
def totals():
    q = [("Earthquakes, magnitude ≥ 5.77", "earthquakes_577", 3.98, QUAKE), ("Earthquakes, magnitude ≥ 7", "earthquakes_7", 1.42, QUAKE), ("Eruption starts", "eruption_starts", 1.05, ERUPT), ("Tsunamis of 1 m or more", "tsunamis_1m", 1.72, TSUN)]; fig, axs = grid(2, 2, h=3.5)
    for ax, (t, k, r, c), s in zip(axs.flat, q, "ABCD"):
        m, (a, b) = A[k]["expected"], A[k]["range95"]; x = np.arange(nbinom.ppf(5e-4, m / (r - 1), 1 / r), nbinom.ppf(.9995, m / (r - 1), 1 / r) + 1); p = nbinom.pmf(x, m / (r - 1), 1 / r); inn = (x >= a) & (x <= b); print(k, m, a, b, nbinom.ppf([.025, .975], m / (r - 1), 1 / r))
        ax.bar(x[inn], 100 * p[inn], 1 if len(x) > 60 else .82, color=c, lw=0); ax.bar(x[~inn], 100 * p[~inn], 1 if len(x) > 60 else .82, color=c, alpha=.28, lw=0); ax.axvline(m, color=INK, lw=.9, ls="--"); hd(ax, s, t); ax.title.set_fontsize(8.2); ax.set_xlabel("number in 2027"); ax.set_xlim(x[0] - .7, x[-1] + .7)
    for ax in axs[:, 0]: ax.set_ylabel("chance (%)")
    out(fig, "fig-2027-totals")
PL = [("Kamchatka", 158, 52, 176, 60), ("Japan", 143, 38, 160, 33), ("Solomons", 155, -6, 172, 3), ("Vanuatu", 168, -17, 160, -32), ("Tonga", 186, -18, 200, -28), ("Philippines", 126, 8, 141, 15), ("Sumatra", 97, 0, 75, -10), ("Chile", 288, -30, 262, -38), ("Central America", 268, 13, 243, 2), ("Aleutians", 185, 51.5, 203, 41)]
def names(ax, L):
    for n, x, y, a, b in L: ax.annotate(n, (x, y), (a, b), fontsize=7, ha="center", va="center", arrowprops=dict(arrowstyle="-", lw=.4, color=MUTED, shrinkA=0, shrinkB=1), zorder=6, path_effects=HALO)
def m7():
    fig, ax = one(); world(ax); im = show(ax, Z["mw7"], CQ, LV); names(ax, PL); bar(fig, im, ax, "chance of an earthquake of magnitude ≥ 7 within 100 km, 2027", LV, pc(LV)); out(fig, "fig-2027-m7")
def zoom():
    E = [("Japan and Kamchatka", (128, 172, 29, 60), [("Tokyo", 139.7, 35.7), ("Sendai", 140.9, 38.3), ("Petropavlovsk", 158.65, 53)]), ("Indonesia and Philippines", (93, 137, -12, 19), [("Manila", 121, 14.6), ("Jakarta", 106.85, -6.2)]), ("New Guinea to Tonga", (143, 187, -27, 4), [("Rabaul", 152.2, -4.2), ("Port Vila", 168.3, -17.7)]), ("Mexico to Colombia", (254, 298, -4, 27), [("Mexico City", 260.9, 19.4), ("Guatemala City", 269.5, 14.6), ("San José", 275.9, 9.9), ("Caracas", 293.1, 10.5)])]
    fig, axs = plt.subplots(2, 2, figsize=(W, 4.35), layout="constrained")
    for ax, (t, e, ci), s in zip(axs.flat, E, "ABCD"):
        world(ax, e); im = show(ax, Z["mw7"], CQ, LV); X = lon(vlo); k = (vx > .02) & (X > e[0]) & (X < e[1]) & (vla > e[2]) & (vla < e[3]); ax.scatter(X[k], vla[k], s=12 + 60 * np.minimum(vx[k], 1), marker="^", fc=ERUPT, ec="white", lw=.8, zorder=4)
        for n, a, b in ci: ax.plot(a, b, "s", ms=2.6, color=INK, zorder=5); r = n in ("Tokyo", "Sendai", "Petropavlovsk", "Port Vila", "Guatemala City", "San José"); ax.annotate(n, (a, b), (-3 if r else 3, -6 if n in ("Tokyo", "Guatemala City", "San José", "Caracas") else 5), textcoords="offset points", fontsize=6.8, ha="right" if r else ("center" if n in ("Caracas", "Mexico City") else "left"), va="center", zorder=6, path_effects=HALO)
        hd(ax, s, t); ax.title.set_fontsize(8.2)
    bar(fig, im, axs, "chance of an earthquake of magnitude ≥ 7 within 100 km, 2027", LV, pc(LV)); out(fig, "fig-2027-zoom")
def ratio():
    fig, ax = one(); world(ax); r = np.ma.array(Z["ratio"].astype(float), mask=Z["mw7"] < 1e-3); L = [.75, .9, 1.1, 1.5, 2, 3, 6, 12]
    from matplotlib.colors import ListedColormap
    c = ListedColormap(["#9fc3e6", "#dedbd2", "#f7d9b5", "#f3b27a", "#e9824a", "#cc4a20", "#7f1d08"]); im = cells(ax, r, c, BoundaryNorm(L, 7)); names(ax, [("Kamchatka", 159, 52, 178, 62), ("Venezuela", 292, 10.5, 312, 24), ("Nepal", 86, 28, 86, 46)]); print("ratio max", r.max()); bar(fig, im, ax, "chance in 2027 divided by the usual chance", L, [f"{x:g}" for x in L[:-1]] + ["more"]); out(fig, "fig-2027-ratio")
def eruptions():
    fig, ax = one(2.4); world(ax); X = lon(vlo); q = vx <= .02; ax.scatter(X[q], vla[q], s=1.2, color="#a49c8c", lw=0, zorder=2); k = ~q & ~on; sz = lambda v: 6 + 85 * np.minimum(v, 1); ax.scatter(X[k], vla[k], s=sz(vx[k]), fc=ERUPT, alpha=.6, ec="white", lw=.4, zorder=3); ax.scatter(X[on], vla[on], s=17, marker="^", fc=INK, ec="white", lw=.4, zorder=4)
    names(ax, [("Klyuchevskoy", 160.6, 56, 178, 66), ("Fournaise", 55.7, -21.2, 74, -33), ("Ulawun", 151.3, -5, 172, 5), ("Kikai", 130.3, 30.8, 146, 21), ("Whakaari", 177.2, -37.5, 200, -44)])
    h = [ax.scatter([], [], s=sz(v), fc=ERUPT, alpha=.6, ec="white", lw=.4, label=f"{v:g}") for v in (.05, .3, 1)] + [ax.scatter([], [], s=17, marker="^", fc=INK, ec="white", lw=.4, label="erupting at issue")]; fig.legend(handles=h, loc="outside lower center", ncol=4, title="eruption starts expected in 2027", title_fontsize=8, columnspacing=1.6); out(fig, "fig-2027-eruptions")
def tsunamis():
    fig, ax = one(); world(ax); L = [.01, .03, .1, .3, 1, 2, 3.5]; print("max tsunami", 100 * Z["tsunami1m"].max()); im = show(ax, Z["tsunami1m"], CT, L); names(ax, [p for p in PL if p[0] in ("Kamchatka", "Japan", "Solomons", "Sumatra", "Chile", "Tonga", "Philippines")]); bar(fig, im, ax, "chance of a tsunami source within 100 km, 1 m or more, 2027", L, pc(L)); out(fig, "fig-2027-tsunami")
def regions():
    R = A["regions"]; n = sorted(R, key=lambda k: R[k]["chance_M7"]); y = np.arange(len(n)); fig, axs = plt.subplots(1, 3, figsize=(W, 3.5), layout="constrained", sharey=True)
    for ax, (k, f, c, t, xl), s in zip(axs, [("chance_M7", 100, QUAKE, "Magnitude ≥ 7", "chance (%)"), ("eruption_starts", 1, ERUPT, "Eruptions", "expected starts"), ("chance_tsunami_1m", 100, TSUN, "Tsunami ≥ 1 m", "chance (%)")], "ABC"):
        v = [f * R[i][k] for i in n]; ax.hlines(y, 0, v, color=c, lw=1.1, alpha=.5); ax.plot(v, y, "o", color=c, ms=4.6); ax.set_xlim(0, max(v) * 1.06); ax.set_xlabel(xl); hd(ax, s, t); ax.title.set_fontsize(8)
    axs[0].set_yticks(y, [i.replace("Izu, Marianas, Taiwan, Philippines", "Izu, Marianas,\nTaiwan, Philippines").replace("New Guinea, Solomons, Vanuatu", "New Guinea,\nSolomons, Vanuatu").replace("Tonga, Kermadec, New Zealand", "Tonga, Kermadec,\nNew Zealand").replace("Mediterranean and Middle East", "Mediterranean,\nMiddle East").replace("Mexico and Central America", "Mexico and\nCentral America").replace("Kamchatka, Kurils, Japan", "Kamchatka,\nKurils, Japan").replace("Ocean ridges and elsewhere", "Ocean ridges and\nremote areas") for i in n], fontsize=7); axs[0].set_ylim(-.6, len(n) - .4); out(fig, "fig-2027-regions")
def volcanoes():
    LAND_ = [r["Country"] for r in csv.DictReader(open(ROOT / "data/raw/volcano/volcanoes.csv", encoding="utf-8-sig", newline=""))]
    T = A["volcanoes_most_likely_to_start"][::-1]; C = {"Etna": "Italy", "Klyuchevskoy": "Russia", "Fournaise, Piton de la": "Réunion", "Ulawun": "Papua New Guinea", "Poas": "Costa Rica", "Lengai, Ol Doinyo": "Tanzania", "Langila": "Papua New Guinea", "Kanlaon": "Philippines", "Kikai": "Japan", "Whakaari/White Island": "New Zealand", "Barren Island": "India", "Saunders": "South Sandwich Is.", "Raung": "Indonesia", "Lascar": "Chile", "Chikurachki": "Kuril Islands", "Dempo": "Indonesia", "Ahyi": "Mariana Islands", "Atka Volcanic Complex": "Aleutians", "Klyuchevskoy": "Kamchatka", "Karymsky": "Kamchatka"}
    fig, ax = plt.subplots(figsize=(W, 3.5), layout="constrained"); v = [100 * t[1] for t in T]; ax.barh(range(len(T)), v, .68, color=ERUPT); ax.set_yticks(range(len(T)), [f"{FIX.get(t[0], t[0])}, {C.get(t[0]) or LAND_[NM.index(t[0])]}" for t in T]); [ax.text(x - 1, i, f"{x:.0f}", va="center", ha="right", color="white", fontsize=7.5) for i, x in enumerate(v)]; ax.set_xlim(0, max(v)); ax.set_ylim(-.5, len(T) - .5); ax.set_xlabel("chance of at least one new eruption in 2027 (%)"); ax.tick_params(axis="y", length=0); out(fig, "fig-2027-volcanoes")
def cities():
    T = dat("cities")[::-1]; y = np.arange(len(T)); fig, ax = plt.subplots(figsize=(W, 3.4), layout="constrained"); u, c = [t["usual"] for t in T], [t["chance"] for t in T]; ax.hlines(y, u, c, color=QUAKE, lw=1.2, alpha=.5); ax.plot(u, y, "o", mfc="white", mec=MUTED, ms=5, label="usual year"); ax.plot(c, y, "o", color=QUAKE, ms=5, label="2027"); ax.set_xscale("log"); ax.set_xticks([.1, .3, 1, 3], ["0.1", "0.3", "1", "3"]); ax.minorticks_off(); ax.set_yticks(y, [t["city"].replace("-Kamchatsky", "") for t in T]); ax.set_ylim(-.6, len(T) - .4); ax.set_xlabel("chance of an earthquake of magnitude ≥ 7 within 100 km (%)"); ax.legend(loc="lower right"); out(fig, "fig-2027-cities")
def core():
    d = np.array(S["core"]["shift"]); h = S["core"]["h"]; la = np.radians(90 - .5 * (np.arange(360) + .5))[:, None]; lo = np.radians(-180 + .5 * (np.arange(720) + .5))[None]; P = np.cos(la) * np.cos(lo) * d[0] + np.cos(la) * np.sin(lo) * d[1] + np.sin(la) * d[2]; v = 100 * (np.exp(h * P) - 1); print("tilt", v.min(), v.max())
    fig, ax = one(2.3); world(ax, land=False); im = cells(ax, v, "PuOr_r", TwoSlopeNorm(0, -7.2, 7.2), alpha=.8); m = maps(); zz = m["relief"]; x = lon(float(m["lon0"]) + .5 * np.arange(zz.shape[1])); o = np.argsort(x); ax.contour(x[o], np.linspace(-90, 90, zz.shape[0]), zz[:, o], levels=[0], colors="#555555", linewidths=.4); k = vx > .02; ax.scatter(lon(vlo[k]), vla[k], s=3 + 30 * np.minimum(vx[k], 1), marker="^", color=INK, lw=0, zorder=4); T = [-6, -3, 0, 3, 6]; bar(fig, im, ax, "change of the eruption rate with the core (%)", T, [f"{t:+d}" if t else "0" for t in T]); out(fig, "fig-2027-core")
def regionmap():
    """Limits of the regions, from the code of the forecast. Where two overlap, the lower number counts."""
    L = REGIONS(); fig, ax = one(2.3); world(ax); col = [QUAKE, ERUPT, TSUN, CORE]
    for i, (n, a, b, c, d) in enumerate(L):
        x0 = c % 360 if c % 360 >= 20 else c % 360 + 360; k = col[i % 4]
        for s in ((x0, x0 + d - c), (x0 - 360, x0 + d - c - 360)):
            u, v = max(s[0], 20), min(s[1], 380)
            if v > u: ax.fill([u, v, v, u], [a, a, b, b], fc=k, alpha=.16, lw=0, zorder=2); ax.plot([u, v, v, u, u], [a, a, b, b, a], color=k, lw=.8, zorder=3)
        ux, vx_ = max(x0, 20), min(x0 + d - c, 380); ax.text((ux + vx_) / 2, (a + b) / 2, str(i + 1), ha="center", va="center", fontsize=8.5, weight="bold", color=INK, path_effects=HALO, zorder=6)
    out(fig, "fig-2027-regionmap")
def REGIONS():
    import ast
    s = next(l for l in (ROOT / "scripts/forecast_year.py").read_text().splitlines() if l.startswith("REG = ")); return ast.literal_eval(s[6:])
def tables():
    """Body of the tables of regions and of file codes."""
    L = REGIONS(); ew = lambda x: (lambda y: f"${abs(y)}^\\circ$" + ("E" if y > 0 else "W"))((x + 180) % 360 - 180); ns = lambda y: f"${abs(y)}^\\circ$" + ("N" if y > 0 else "S")
    P1, P2 = (S["periods"][k]["without_core"]["regions"] for k in ("jan_jun", "jul_dec")); R = A["regions"]; ix = {r[0]: i + 1 for i, r in enumerate(L)}; o = []
    for n in sorted(R, key=lambda k: -R[k]["chance_M7"]):
        a, b = P1[n], P2[n]; o.append(f"{'Ocean ridges and remote areas' if n not in ix else n} & " + " & ".join([f"${100 * a['chance_M7']:.0f}$", f"${100 * b['chance_M7']:.0f}$", f"${a['eruption_starts']:.1f}$", f"${b['eruption_starts']:.1f}$", f"${100 * a['chance_tsunami_1m']:.0f}$", f"${100 * b['chance_tsunami_1m']:.0f}$"]) + r" \\")
    tab("tab-regions.tex", "\n".join([r"\begin{tabular}{@{}lcccccc@{}}", r"\toprule", r" & \multicolumn{2}{c}{$\Mw\ge7$ (\%)} & \multicolumn{2}{c}{Eruptions} & \multicolumn{2}{c}{Tsunami (\%)} \\", r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(l){6-7}", r"Region & Jan--Jun & Jul--Dec & Jan--Jun & Jul--Dec & Jan--Jun & Jul--Dec \\", r"\midrule"] + o + [r"\bottomrule", r"\end{tabular}", ""]))
    tab("tab-limits.tex", "\n".join([r"\begin{tabular}{@{}rlll@{}}", r"\toprule", r" & Region & Latitude & Longitude \\", r"\midrule"] + [f"{i + 1} & {n} & {ns(a)} to {ns(b)} & {ew(c)} to {ew(d)} \\\\" for i, (n, a, b, c, d) in enumerate(L)] + [r"14 & Ocean ridges and remote areas & \multicolumn{2}{l}{all the rest} \\", r"\bottomrule", r"\end{tabular}", ""]))
    q = lambda n: n.replace("_", r"\_"); h = S["sha256"]; tab("tab-codes.tex", "\n".join([r"\begin{tabular}{@{}ll@{}}", r"\toprule", r"File & SHA-256 \\", r"\midrule"] + [f"\\texttt{{{q(n)}}} & \\texttt{{{c[:32]}}} \\\\*\n & \\texttt{{{c[32:]}}} \\\\" for n, c in h.items()] + [r"\bottomrule", r"\end{tabular}", ""]))
def events():
    """The table that opens the chapter: one row per event and period, with the first and last day to which the chance applies. January-June, then July-December."""
    TEX = {"Fournaise, Piton de la": "Piton de la Fournaise, Réunion", "Lengai, Ol Doinyo": "Ol Doinyo Lengai, Tanzania", "Poas": "Poás, Costa Rica", "Lascar": "Láscar, Chile", "Whakaari/White Island": "Whakaari, New Zealand", "Saunders": "Saunders, South Sandwich Islands", "Chikurachki": "Chikurachki, Kuril Islands", "Klyuchevskoy": "Klyuchevskoy, Kamchatka", "Karymsky": "Karymsky, Kamchatka", "Atka Volcanic Complex": "Atka, Aleutians", "Ahyi": "Ahyi, Mariana Islands", "San Cristobal": "San Cristóbal, Nicaragua"}
    raw = list(csv.DictReader(open(ROOT / "data/raw/volcano/volcanoes.csv", encoding="utf-8-sig", newline=""))); assert [r["Volcano_Name"] for r in raw] == NM; place = lambda i: TEX.get(NM[i], f"{NM[i]}, {raw[i]['Country']}")
    RIDGE = "Ocean ridges and elsewhere"; reg = lambda n: "Ocean ridges and remote areas" if n == RIDGE else n; level = lambda c: "high" if c >= .7 else "medium" if c >= .4 else "low"; num = lambda c: ">99" if c > .99 else f"{100 * c:.0f}"
    KIND = dict(earthquake=("Earthquake", r"$\ge7$", "earthquakes_7", "M7"), tsunami=("Tsunami", r"$\ge1$~m", "tsunamis_1m", "tsunami_1m")); body = []
    for per, a, b, title in (("jan_jun", "1 Jan", "30 Jun", "January to June"), ("jul_dec", "1 Jul", "31 Dec", "July to December, to be updated by 1 July")):
        B = S["periods"][per]["without_core"]; rows = []
        for k, (name, size, tot, key) in KIND.items():
            e = {n: r[f"expected_{key}"] for n, r in B["regions"].items()}; s = sum(e.values()); L = sorted(e.items(), key=lambda x: -x[1])[:6]; c = B[tot]["at_least_one"]; sub = [(reg(n), v / s) for n, v in L]; sub.append(("All other regions", 1 - sum(v for _, v in sub))); rows.append((2 + c, name, size, "At least one, in one of:" if per == "jan_jun" else "At least one, places as above", c, "" if per != "jan_jun" else "".join(f"\\\\*[-1pt] & & & \\footnotesize {n} (${100 * v:.0f}\\%$)" for n, v in sub)))
            rows += [(r[f"chance_{key}"], name, size, reg(n), r[f"chance_{key}"], "") for n, r in B["regions"].items() if r[f"chance_{key}"] >= .2]
        rows += [(float(v[f"{per}_chance_without_core"]), "Eruption", "any", place(i), float(v[f"{per}_chance_without_core"]), "") for i, v in enumerate(V) if float(v[f"{per}_chance_without_core"]) >= .2]; rows.sort(key=lambda r: -r[0]); print(per, len(rows), "rows")
        body += [("\\addlinespace[4pt]\\midrule\n" if body else "") + f"\\multicolumn{{5}}{{@{{}}l}}{{\\emph{{{title}}}}} \\\\*[2pt]"] + [f"{a} -- {b} & {n} & {z} & {w} & \\level{level(c)}{{${num(c)}\\%$}} {x}\\\\" for _, n, z, w, c, x in rows]
    head = "\\toprule\nStart -- end & Event & Size & Where & Chance \\\\\n\\midrule\n"
    tab("tab-events.tex", "\n".join([r"\begin{longtable}{@{}lll>{\raggedright\arraybackslash}p{0.452\linewidth}c@{}}", r"\caption{\textbf{Events of 2027.} Each chance is for at least one event between the two dates, both included. Size, moment magnitude of an earthquake or highest water of a tsunami. Red, $70\%$ or more; amber, $40$ to $70\%$; yellow, $20$ to $40\%$. In brackets, the share of each region.}\label{tab:2027-events}\\", head + "\\endfirsthead", head + "\\endhead", "\\midrule\n\\multicolumn{5}{r@{}}{\\emph{continued}} \\\\\n\\endfoot", "\\bottomrule\n\\endlastfoot"] + body + ["\\end{longtable}", ""]))
if __name__ == "__main__":
    for f in (totals, m7, zoom, ratio, eruptions, tsunamis, regions, volcanoes, cities, core, regionmap, tables, events): f(); print(f.__name__)
