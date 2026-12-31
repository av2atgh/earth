"""Figures of Chapter 3 (the model). Usage: figs_model.py prep | [name ...]"""
import math, sys
from earthstyle import *
from matplotlib.patches import FancyBboxPatch, Circle, Ellipse
sys.path.insert(0, str(ROOT / "scripts"))
def prep():
    """Rates that need the model code: the Kamchatka earthquake of July 2025, and one volcano through time."""
    import etas, forecast as F, regionfit as RF, jointsim as J
    T = F.P.TRIG; m = np.where((T[:, 4] >= 8.5) & (T[:, 0] > etas.day(2025)))[0][0]; print("mainshock", T[m]); t = T[m, 0]; mu = F.mu(30); a = F.make(T[:m], t - .01, 30, mu)[0]; b = F.make(T[:m + 1], t + .01, 30, mu)[0]; print("expected Mw>=5.77 in 30 days before/after", a.sum(), b.sum())
    Et, Ev, Ed, Ve, before, vl, sea = RF.eruptions(); vx = J.pts(vl); import csv; names = [r["Volcano_Name"] for r in csv.DictReader(open(etas.RAW / "volcano/volcanoes.csv", encoding="utf-8-sig", newline=""))]; v = names.index("Ulawun"); e_ = json.loads((YEAR / "summary.json").read_text())["eruption_parameters"]; s, w = e_["own_memory"], e_["neighbours"]; quiet = RF.QUIET; o = np.zeros(J.T); x = np.zeros(J.T); D = J.km(vx[v:v + 1], vx)[0]; free = np.ones(J.T, bool)
    for e, u, d in zip(Et, Ev, Ed):
        if u == v: free[e + 1:min(e + d + quiet, J.T) + 1] = False; k = np.arange(e + d + 1, J.T); o[k] += np.exp(-(k - e - d) / J.TS)
        elif D[u] < 1000: k = np.arange(e + 1, J.T); x[k] += math.exp(-D[u] / J.RW) * np.exp(-(k - e) / J.TW)
    r = (1 + s * np.minimum(o, 1)) * (1 + w * np.minimum(x, 1)); print("volcanoes", len(vl), "starts there", (Ev == v).sum(), "regions", RF.build("all", 1)["nr"]); np.savez_compressed(DATA / "model.npz", before=a.reshape(360, 720), after=b.reshape(360, 720), rate=r, free=free, starts=Et[Ev == v], ends=(Et + Ed)[Ev == v], epi=T[m, 1:3], quiet=quiet); print("rate relative to usual, highest", r[free].max())
def box(ax, x, y, w, h, title, text="", c="#444444", fill="#ffffff", ls="-"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=.12", fc=fill, ec=c, lw=1.1, ls=ls, zorder=3)); n = text.count("\n") + 1 if text else 0
    ax.text(x + w / 2, y + h / 2 + (.17 * n if text else 0), title, ha="center", va="center", fontsize=9, fontweight="bold", color=c, zorder=4)
    if text: ax.text(x + w / 2, y + h / 2 - .2, text, ha="center", va="center", fontsize=7.5, zorder=4, linespacing=1.15)
def arrow(ax, a, b, c="#444444", ls="-", rad=0., lw=1.3): ax.annotate("", b, a, arrowprops=dict(arrowstyle="-|>,head_width=.22,head_length=.4", color=c, lw=lw, ls=ls, connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=1), zorder=2)
def model():
    fig = plt.figure(figsize=(W, 5.3)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 9.2); ax.set_ylim(0, 10.6); ax.axis("off"); G = "#444444"; D = (0, (3, 2))
    box(ax, .1, 9.1, 2.75, 1.35, "Usual map", "where earthquakes\nhappen", QUAKE); box(ax, 3.22, 9.1, 2.75, 1.35, "Core", "a shift presses on\none side", CORE, ls=D); box(ax, 6.35, 9.1, 2.75, 1.35, "Volcano record", "how often each one\nerupts", ERUPT)
    box(ax, 2.95, 6.95, 3.3, 1.2, "Regional level", "slow change of a region", G, ls=D)
    box(ax, .1, 4.4, 3.2, 1.6, "Earthquakes", "usual rate\n+ aftershocks", QUAKE, "#f3eef8"); box(ax, 5.9, 4.4, 3.2, 1.6, "Eruptions", "usual rate\n" + r"$\times$ memory $\times$ neighbours", ERUPT, "#fdf0ec")
    box(ax, 2.6, 1.95, 4., 1.25, "Tsunamis", "a chance for each event", TSUN, "#eaf3fb"); box(ax, .9, .1, 7.4, .95, "Expected numbers by place, with ranges", "", G)
    arrow(ax, (1.2, 9.1), (1.2, 6.), QUAKE); arrow(ax, (8., 9.1), (8., 6.), ERUPT); arrow(ax, (3.25, 9.1), (2.0, 6.), CORE, D); arrow(ax, (5.95, 9.1), (7.2, 6.), CORE, D); arrow(ax, (3.6, 6.95), (2.75, 6.), G, D); arrow(ax, (5.6, 6.95), (6.45, 6.), G, D)
    arrow(ax, (3.3, 5.5), (5.9, 5.5), QUAKE, D); arrow(ax, (5.9, 4.85), (3.3, 4.85), ERUPT, D); ax.text(4.6, 5.68, "link $k$", ha="center", fontsize=8, color=QUAKE); ax.text(4.6, 4.4, "link $q$", ha="center", fontsize=8, color=ERUPT)
    arrow(ax, (2.4, 4.4), (3.4, 3.2), QUAKE); arrow(ax, (6.8, 4.4), (5.8, 3.2), ERUPT); arrow(ax, (1.2, 4.4), (1.2, 1.05), QUAKE); arrow(ax, (8., 4.4), (8., 1.05), ERUPT); arrow(ax, (4.6, 1.95), (4.6, 1.05), TSUN)
    fig.savefig(f"{FIGS}/fig-model.pdf"); plt.close(fig)
def kamchatka():
    z = np.load(DATA / "model.npz"); fig, axs = grid(1, 2, h=3.25)
    for ax, k, s, t in zip(axs, ("before", "after"), "AB", ("Just before", "Just after")): world(ax, (142, 172, 41, 60)); ax.set_aspect(1.55); im = cells(ax, np.ma.masked_less(z[k], 3e-4), CQ, LogNorm(3e-4, 1), zorder=.5); ax.plot(lon(z["epi"][1]), z["epi"][0], "*", ms=9, mfc="none" if s == "A" else "#ffd23f", mec=INK, mew=.8); hd(ax, s, t)
    c = fig.colorbar(im, ax=axs, orientation="horizontal", fraction=.07, pad=.03, aspect=40); c.set_label("Expected earthquakes per cell in the next 30 days"); fig.savefig(f"{FIGS}/fig-kamchatka.pdf"); plt.close(fig)
def growth():
    """Same cells as scripts/growth.py: 50 km, first shallow M >= 5 since 1973."""
    import etas; from interact import cell, NR, W as WC; from scipy.spatial import cKDTree
    _, U = etas.load(); U = U[U[:, 0] < etas.T2]; cid = cell(U[:, 1], U[:, 2])[0]; G = []
    for i in range(NR): c = 90 - (i + .5) * 180 / NR; n = max(int(round(2 * math.pi * etas.RE * math.cos(math.radians(c)) / WC)), 1); G.append(np.c_[np.full(n, i * 10000) + np.arange(n), np.full(n, c), (np.arange(n) + .5) / n * 360 - 180])
    G = np.concatenate(G); first = np.full(len(G), np.inf); np.minimum.at(first, np.searchsorted(G[:, 0].astype(int), cid), U[:, 0]); old = first < etas.T1; new = np.isfinite(first) & ~old; X = etas.xyz(G); d = 2 * etas.RE * np.arcsin(np.minimum(cKDTree(X[old]).query(X[~old])[0], 2) / 2); isn = new[~old]; print("old, new", old.sum(), new.sum(), "within 85", (d[isn] < 85).mean(), (d < 85).mean())
    fig = plt.figure(figsize=(W, 5.0), layout="constrained"); gs = fig.add_gridspec(2, 1, height_ratios=[1.45, 1]); ax = fig.add_subplot(gs[0]); world(ax, (90, 200, -38, 16)); ax.plot(lon(G[old, 2]), G[old, 1], "s", ms=1.9, color="#b9a3d6", mew=0, zorder=3); ax.plot(lon(G[new, 2]), G[new, 1], "s", ms=2.5, color=ERUPT, mew=0, zorder=4); hd(ax, "A", "Places known before 2014, and new ones since")
    ax.text(103, -31, "known", color=QUAKE, fontsize=8.5, ha="center"); ax.text(103, -35.5, "new", color=ERUPT, fontsize=8.5, ha="center")
    ax = fig.add_subplot(gs[1]); x = np.geomspace(35, 4000, 200); ax.semilogx(x, [100 * (d[isn] < v).mean() for v in x], color=ERUPT, label="new places"); ax.semilogx(x, [100 * (d < v).mean() for v in x], color=MUTED, ls="--", label="all empty places"); ax.set_xlabel("Distance to the nearest known place (km)"); ax.set_ylabel("Share within that\ndistance (%)"); ax.set_xticks([50, 100, 200, 500, 1000, 3000]); ax.set_xticklabels([50, 100, 200, 500, 1000, 3000]); ax.minorticks_off(); ax.set_ylim(0, 101); ax.set_xlim(35, 4000); ax.no_fit = True; ax.legend(loc="lower right"); hd(ax, "B", "New places appear beside known ones"); fig.savefig(f"{FIGS}/fig-growth.pdf"); plt.close(fig)
def fade():
    th = dat("tohoku")["theta"]; K, a, c, p, d, gm, nu = math.exp(th[0]), th[1], math.exp(th[2]), th[3], math.exp(th[4]), th[5], 1 + math.exp(th[6]); fig, axs = grid(2, 2, h=4.7); ax = axs.ravel(); t = np.geomspace(.01, 3650, 200); cols = ["#c0a9dd", "#8c62bd", "#3a1766"]
    for m, co, ls in zip((6, 7, 8), cols, (":", "--", "-")): ax[0].loglog(t, K * 10 ** (a * (m - 5)) * (t + c) ** -p, color=co, ls=ls, label=f"Magnitude {m}"); r = np.linspace(0, 400, 200); D = d * d * 10 ** (gm * (m - 5)); R = min(300 * 10 ** (.5 * (m - 5)), 4000.); f = lambda r: (1 + r * r / D) ** (1 - nu); ax[1].plot(r, 100 * (f(r) - f(R)) / (1 - f(R)), color=co, ls=ls, label=f"Magnitude {m}")
    ax[0].set_xlabel("Days after the earthquake"); ax[0].set_ylabel("Aftershocks per day"); ax[0].legend(); ax[1].set_xlabel("Distance (km)"); ax[1].set_ylabel("Aftershocks farther away (%)"); ax[1].legend(); hd(ax[0], "A", "Aftershocks in time"); hd(ax[1], "B", "Aftershocks in space")
    r = np.linspace(0, 400, 200); L = lambda m: 10 ** (.59 * m - 2.44)
    ax[2].plot(r, np.exp(-r / L(7)), color=QUAKE, ls="--", label="$k$, magnitude 7"); ax[2].plot(r, np.exp(-r / L(8)), color=QUAKE, label="$k$, magnitude 8"); ax[2].plot(r, np.exp(-r / 30), color=ERUPT, ls="--", label="$q$, 30 km"); ax[2].plot(r, np.exp(-r / 100), color=ERUPT, label="$q$, $w$, 100 km"); ax[2].set_xlabel("Distance (km)"); ax[2].set_ylabel("Size of the term"); ax[2].legend(loc="upper right", bbox_to_anchor=(1.04, 1.03)); hd(ax[2], "C", "Links in space")
    y = np.linspace(0, 5, 200); ax[3].plot(y, np.exp(-y * 365 / 30), color=ERUPT, ls="--"); ax[3].plot(y, np.exp(-y), color=INK); ax[3].plot(y, np.exp(-y / 5), color=QUAKE, ls="-."); ax[3].set_xlabel("Years after the event"); ax[3].set_ylabel("Size of the term"); ax[3].set_ylim(0, 1.0); ax[3].text(2.1, .75, "5 years: $k$", color=QUAKE); ax[3].text(1.25, .36, "1 year: $k$, $q$, $s$, $w$"); ax[3].text(.55, .035, "30 days: $k$, $q$", color=ERUPT, fontsize=7.5); hd(ax[3], "D", "Links in time"); ax[2].set_ylim(0, 1.0); save_plain(fig, "fig-fade")
def volcano():
    z = np.load(DATA / "model.npz"); fig, ax = grid(1, 1, h=2.2); y0 = 2005; i0 = int((y0 - 1977) * 365.25); t = 1977 + np.arange(len(z["rate"])) / 365.25; r = np.where(z["free"], z["rate"], np.nan); ax.plot(t[i0:], r[i0:], color=ERUPT, lw=1.6)
    for s, e in zip(z["starts"], z["ends"]):
        if 1977 + e / 365.25 > y0: ax.axvspan(max(1977 + s / 365.25, y0), min(max(1977 + e / 365.25, 1977 + s / 365.25 + .03), 2026), color=ERUPT, alpha=.28, lw=0); ax.axvspan(max(1977 + e / 365.25, y0), min(1977 + (e + z["quiet"]) / 365.25, 2026), color=MUTED, alpha=.22, lw=0)
    ax.axhline(1, color=MUTED, lw=.8, ls=":"); ax.set_xlim(y0, 2026); ax.set_ylim(.6, 1.06 * np.nanmax(r[i0:])); ax.set_xticks(range(2005, 2027, 3)); ax.set_ylabel("Rate of a new eruption,\ntimes the usual"); ax.set_xlabel("Year"); ax.no_fit = True; fig.savefig(f"{FIGS}/fig-volcano-rate.pdf"); plt.close(fig)
def regional():
    rng = np.random.default_rng(5); fig, axs = grid(2, 1, h=3.5, sharex=True); t = np.linspace(0, 49, 981)
    Z = 1 + 2.2 * np.exp(-((t - 31) / 6) ** 2); q = t[rng.random(len(t)) < .012 * Z]; e = t[rng.random(len(t)) < .02 * Z]; q2 = np.array([6., 17., 29, 41]); r = 1 + 2.2 * sum(np.where(t >= x, np.exp(-(t - x) / 2.2), 0) for x in q2); e2 = t[rng.random(len(t)) < .02 * r]
    for ax, y, a, b, s, ti in ((axs[0], Z, q, e, "A", "A region becomes more active"), (axs[1], r, q2, e2, "B", "Each earthquake raises the eruption rate")): ax.plot(t, y, color=INK); ax.vlines(a, .25, .6, color=QUAKE, lw=1.8); ax.vlines(b, -.25, .1, color=ERUPT, lw=1.8); ax.set_ylim(-.3, 3.4); ax.set_yticks([1, 2, 3]); ax.set_ylabel("Eruption rate"); hd(ax, s, ti); ax.no_fit = True; ax.set_xlim(0, 49)
    axs[1].set_xlabel("Years"); fig.savefig(f"{FIGS}/fig-regional.pdf"); plt.close(fig)
def core():
    fig = plt.figure(figsize=(W, 4.75)); ax = fig.add_axes([.01, .5, .98, .455]); ax.set_xlim(-2.15, 2.15); ax.set_ylim(-1.06, 1.0); ax.set_aspect("equal"); ax.axis("off"); th = np.linspace(0, 2 * np.pi, 400); u = np.array([.93, .37]); u /= np.hypot(*u); f = np.cos(th) * u[0] + np.sin(th) * u[1]; X = .93 * np.cos(th), .93 * np.sin(th); dv = plt.get_cmap("RdBu_r")
    ax.add_patch(Circle((0, 0), .93, fc="#f4f1ea", ec="none")); ax.scatter(*X, c=f, cmap=dv, vmin=-1.1, vmax=1.1, s=16, zorder=3, lw=0); ax.add_patch(Circle((0, 0), .5, fc="#e3dccb", ec="#b9ae94", lw=.8)); ax.add_patch(Circle((0, 0), .2, fc="none", ec=MUTED, lw=.9, ls="--")); s = .17 * u; ax.add_patch(Circle(s, .2, fc=CORE, ec="none", alpha=.85, zorder=4)); ax.plot(0, 0, "+", color=INK, ms=7, zorder=6); ax.annotate("", s, (0, 0), arrowprops=dict(arrowstyle="-|>", color="white", lw=1.6, shrinkA=0, shrinkB=0), zorder=7)
    ax.annotate("", 1.3 * u, 1.0 * u, arrowprops=dict(arrowstyle="-|>", color="#b2182b", lw=1.6)); ax.text(1.34 * u[0], 1.34 * u[1], "more pressure", color="#b2182b", va="center", fontsize=8.5); ax.annotate("", -1.0 * u, -1.3 * u, arrowprops=dict(arrowstyle="-|>", color="#2166ac", lw=1.6)); ax.text(-1.34 * u[0], -1.34 * u[1], "less pressure", color="#2166ac", va="center", ha="right", fontsize=8.5)
    ax.plot([s[0], 1.12], [s[1] - .1, -.55], color=MUTED, lw=.7, zorder=5); ax.text(1.14, -.57, r"core, shifted by $\mathbf{d}$", fontsize=8.5, va="center", color=CORE); ax.plot([-.0, -1.0], [0, .62], color=MUTED, lw=.7, zorder=5); ax.text(-1.02, .64, "centre of the Earth", fontsize=8.5, ha="right", va="center"); fig.text(.012, .965, r"$\mathbf{A}$   The core moves off centre", fontsize=9)
    ax = fig.add_axes([.01, .085, .98, .38]); world(ax); la = 90 - .5 * (np.arange(360) + .5); lo = -180 + .5 * (np.arange(720) + .5); d = np.array(json.loads((YEAR / "summary.json").read_text())["core"]["shift"]); d = d / np.linalg.norm(d); a, b = np.meshgrid(np.radians(la), np.radians(lo), indexing="ij"); P = np.cos(a) * np.cos(b) * d[0] + np.cos(a) * np.sin(b) * d[1] + np.sin(a) * d[2]
    from matplotlib.colors import Normalize; im = cells(ax, P, dv, Normalize(-1.1, 1.1), zorder=.4, alpha=.75); m = maps(); V = m["volcanoes"][m["starts"] > 0]; ax.plot(lon(V[:, 1]), V[:, 0], "^", ms=2.4, color=INK, mew=0, zorder=5); [c.remove() for c in ax.collections[:1]]
    fig.text(.012, .475, r"$\mathbf{B}$   The pressure term $P$ over the Earth, $\mathbf{d}$ of unit size", fontsize=9); cx = fig.add_axes([.25, .068, .5, .018]); c = fig.colorbar(im, cax=cx, orientation="horizontal", ticks=[-1, 0, 1]); c.ax.set_xticklabels(["$-1$, far side", "0", "$+1$, near side"]); print("near side", np.degrees(np.arcsin(d[2])), np.degrees(np.arctan2(d[1], d[0]))); fig.savefig(f"{FIGS}/fig-core.pdf"); plt.close(fig)
if __name__ == "__main__":
    if sys.argv[1:] == ["prep"]: prep()
    else: [globals()[n]() for n in (sys.argv[1:] or ["model", "kamchatka", "growth", "fade", "volcano", "regional", "core"])]
