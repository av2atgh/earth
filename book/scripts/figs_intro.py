"""Figures of Chapters 1 and 2: fig-world, fig-links, fig-gear1, fig-tohoku. Usage: figs_intro.py [name ...]"""
import sys
from earthstyle import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
maps()["relief"] = np.where(np.abs(maps()["relief"]).max() > 9500, .5, 1) * maps()["relief"]      # the grid file stores half metres
def chance():
    s = json.loads((YEAR / "summary.json").read_text())["versions"]["without_core"]; tk = [c for c in dat("cities") if c["city"] == "Tokyo"][0]["chance"]
    L = [("A", "Magnitude 7 or more, Kamchatka to Japan", s["regions"]["Kamchatka, Kurils, Japan"]["chance_M7"], QUAKE), ("B", "Magnitude 7 or more near Tokyo", tk / 100, QUAKE), ("C", "Etna starts to erupt", dict(map(tuple, s["volcanoes_most_likely_to_start"]))["Etna"], ERUPT), ("D", "A tsunami of 1 m or more, anywhere", s["tsunamis_1m"]["at_least_one"], TSUN)]
    fig, ax = plt.subplots(4, 1, figsize=(W, 4.4), layout="constrained"); rng = np.random.default_rng(3)
    for a, (h, n, p, c) in zip(ax, L):
        k = round(100 * p); on = np.zeros(100, bool); on[rng.permutation(100)[:k]] = True; X, Y = np.meshgrid(np.arange(25), np.arange(4)); a.scatter(X.ravel(), Y.ravel(), s=80, marker="s", c=[c if o else "#e4e1da" for o in on], lw=0); a.set_xlim(-.5, 27.6); a.set_ylim(-.6, 3.6); a.axis("off"); a.text(27.6, 1.5, f"{k}", ha="right", va="center", fontsize=13, color=c, fontweight="bold"); hd(a, h, n); print(n, k); a.no_fit = True
    save_plain(fig, "fig-chance")
def ideas():
    fig, ax = plt.subplots(1, 3, figsize=(W, 1.95), layout="constrained", sharey=True); t = np.linspace(-3, 10, 600); s = t > 0
    A = np.ones_like(t); B = 1 + np.where(s, 2.6 / (1 + np.maximum(t, 0) / .5), 0); D = np.where(s, 1 - np.exp(-np.maximum(t, 0) / 4), 1.)
    for a, y, h, n in zip(ax, (A, B, D), "ABC", ("No memory", "Aftershocks", "Stress release")): a.plot(t, y, c=QUAKE, lw=1.8, zorder=4); a.axvline(0, c="#999999", lw=.9, ls=":"); a.axhline(1, c=MUTED, lw=.9, ls="--"); a.set_xticks([0]); a.set_xticklabels(["large\nearthquake"]); a.set_yticks([1]); a.set_yticklabels(["usual"]); a.set_ylim(0, 3.8); a.no_fit = True; hd(a, h, n)
    ax[1].set_xlabel("Time"); ax[0].set_ylabel("Rate"); save_plain(fig, "fig-ideas")
def world_():
    m = maps(); fig, ax = grid(3, 1, h=6.25)
    for a in ax: world(a)
    q = m["quakes"]; q = q[np.argsort(q[:, 4])]; big = q[:, 4] >= 7
    ax[0].scatter(lon(q[~big, 2]), q[~big, 1], s=1.1, c="#a58acb", lw=0, zorder=2, rasterized=True); ax[0].scatter(lon(q[big, 2]), q[big, 1], s=2.2 * 2.2 ** (q[big, 4] - 6.5), c=QUAKE, ec="w", lw=.2, zorder=3, rasterized=True)
    v, n = m["volcanoes"], m["starts"]; k = n > 0; ax[1].scatter(lon(v[~k, 1]), v[~k, 0], s=1.6, c="#b0aca2", lw=0, zorder=2, rasterized=True); ax[1].scatter(lon(v[k, 1]), v[k, 0], s=4 + 1.6 * n[k], c=ERUPT, marker="^", ec="w", lw=.25, zorder=3)
    t = m["tsunamis"]; t = t[t[:, 3] >= 1]; t = t[np.argsort(-t[:, 3])]; ax[2].scatter(lon(t[:, 2]), t[:, 1], s=5 * np.sqrt(np.minimum(t[:, 3], 60)) , c=TSUN, ec="w", lw=.3, alpha=.9, zorder=3)
    hd(ax[0], "A", "Earthquakes"); hd(ax[1], "B", "Eruptions"); hd(ax[2], "C", "Tsunamis of 1 m or more"); save_plain(fig, "fig-world")
def links():
    fig, ax = plt.subplots(figsize=(W, 4.15)); ax.set_position([0, 0, 1, 1]); ax.set_xlim(0, 4.6); ax.set_ylim(0, 4.15); ax.axis("off")
    P = {"Core": (2.3, 3.72, CORE), "Earthquakes": (.95, 2.05, QUAKE), "Eruptions": (3.65, 2.05, ERUPT), "Tsunamis": (2.3, .36, TSUN)}; bw, bh = 1.12, .42
    for n, (x, y, c) in P.items(): ax.add_patch(FancyBboxPatch((x - bw / 2, y - bh / 2), bw, bh, boxstyle="round,pad=0,rounding_size=.07", fc=c, ec="none", zorder=5)); ax.text(x, y, n, color="w", ha="center", va="center", fontsize=10, fontweight="bold", zorder=6)
    def arrow(a, b, ok, c, rad=0.): ax.add_patch(FancyArrowPatch(a, b, connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>", mutation_scale=13 if ok else 9, lw=2.8 if ok else 1.1, ls="-" if ok else (0, (4, 3)), color=c if ok else "#8a8a8a", shrinkA=0, shrinkB=0, zorder=3))
    lab = lambda x, y, s, ok=False, ha="center": ax.text(x, y, s, ha=ha, va="center", fontsize=8, color=INK if ok else "#6a6a6a", zorder=7, linespacing=1.15)
    arrow((1.95, 3.5), (1.15, 2.28), 0, CORE); lab(1.42, 3.06, "not found", ha="right"); arrow((2.65, 3.5), (3.45, 2.28), 0, CORE); lab(3.18, 3.06, "not found", ha="left")
    arrow((1.52, 2.14), (3.08, 2.14), 0, INK); lab(2.3, 2.26, "not found"); arrow((3.08, 1.96), (1.52, 1.96), 0, INK); lab(2.3, 1.83, "not found")
    arrow((1.1, 1.83), (1.95, .58), 1, QUAKE); lab(1.36, 1.08, "strong", 1, "right"); arrow((3.5, 1.83), (2.65, .58), 1, ERUPT); lab(3.24, 1.08, "rare", 1, "left")
    arrow((.72, 2.27), (.5, 2.27), 1, QUAKE, 2.6); lab(.6, 2.86, "aftershocks", 1); arrow((3.88, 2.27), (4.1, 2.27), 1, ERUPT, -2.6); lab(4.0, 2.86, "own memory", 1)
    save_plain(fig, "fig-links")
def gear1():
    m = maps(); g = m["gear"].reshape(360, 720) * 1e6 * 86400 * 365.25 * 1e4 ; fig, ax = grid(2, 1, h=4.3)          # per year and 100 km x 100 km
    for a in ax: world(a, land=False)
    z = m["relief"]; x = lon(float(m["lon0"]) + .5 * np.arange(720)); o = np.argsort(x)
    nrm = LogNorm(1e-4, 1e-1); im = cells(ax[0], np.maximum(g, 1e-6), CQ, nrm); 
    for a in ax: a.contour(x[o], np.linspace(-90, 90, 360), z[:, o], levels=[0], colors="#6f6b62", linewidths=.35, zorder=1)
    cells(ax[1], np.maximum(g, 1e-6), CQ, nrm); q = m["quakes"]; q = q[q[:, 0] >= 16071]; ax[1].scatter(lon(q[:, 2]), q[:, 1], s=3, c="#f2b600", ec="#5a4300", lw=.15, zorder=3, rasterized=True); print("quakes 2014-25", len(q), "median rate", np.median(g))
    hd(ax[0], "A", "The map, from data up to 2013"); hd(ax[1], "B", "The earthquakes of 2014 to 2025 on the same map"); cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=.045, pad=.015, aspect=45, extend="both"); cb.set_label("Earthquakes per year in a square of 100 km by 100 km", fontsize=8.5); save_plain(fig, "fig-gear1")
def tohoku():
    d = dat("tohoku"); e = np.array(d["edges"]); n = np.array(d["n"]); w = np.diff(e); x = np.sqrt(e[1:] * e[:-1]); r = n / w; b = d["before_per_day"]; fig, ax = plt.subplots(figsize=(W, 2.95), layout="constrained")
    ax.errorbar(x, r, yerr=np.sqrt(n) / w, fmt="o", c=QUAKE, ms=5, lw=1, zorder=3); k = (x > .5) & (x < 1000); p = np.polyfit(np.log(x[k]), np.log(r[k]), 1, w=np.sqrt(n[k])); print("slope", p[0], "rate day 1", np.exp(p[1]), "last", r[-1], "before", b, "n", n.sum())
    ax.axhline(b, c=MUTED, ls="--", lw=1.1); ax.text(.055, b * 1.2, "usual rate in the ten years before", fontsize=8, color="#555555", va="bottom"); ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("Days after the earthquake"); ax.set_ylabel("Earthquakes per day"); ax.set_ylim(.03, 900)
    ax.set_xticks([.1, 1, 10, 100, 1000]); ax.set_xticklabels(["0.1", "1", "10", "100", "1000"]); ax.set_yticks([.1, 1, 10, 100]); ax.set_yticklabels(["0.1", "1", "10", "100"]); save_plain(fig, "fig-tohoku")
F = dict(world=world_, links=links, gear1=gear1, tohoku=tohoku, chance=chance, ideas=ideas)
for n in sys.argv[1:] or F: F[n]()
