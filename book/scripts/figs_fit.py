"""Figures of Chapter 4. Usage: figs_fit.py [name ...]"""
import sys
from scipy.stats import nbinom
from earthstyle import *

def yearly():
    m = maps(); y = np.arange(1977, 2026); q = np.bincount((1970 + m["quakes"][:, 0] / 365.2425 - 1977).astype(int), minlength=49)[:49]
    e = np.bincount((m["eyear"] - 1977).astype(int), minlength=49)[:49]; t = m["tsunamis"]; t = t[(t[:, 3] >= 1) & (t[:, 4] >= 1) & (t[:, 4] <= 7)]; n = np.bincount((t[:, 0] - 1977).astype(int), minlength=49)
    print("yearly", q.sum(), e.sum(), n.sum())
    fig, axs = grid(3, 1, h=5.4, sharex=True)
    for ax, v, c, s, l in zip(axs, (q, e, n), (QUAKE, ERUPT, TSUN), "ABC", (r"Shallow earthquakes, $M_{\mathrm{w}}\geq5.77$", "Eruption starts", "Tsunamis of 1 m or more, from earthquakes and volcanoes")):
        ax.bar(y, v, .8, color=c); ax.axhline(v.mean(), color=INK, lw=.8, ls="--"); hd(ax, s, l); ax.set_ylabel("per year")
    axs[2].set_xlim(1976.3, 2025.7); axs[2].set_xlabel("year"); save_plain(fig, "fig-yearly")

def gain():
    g = res("gear1_scores")["M5.767"]; fig, axs = grid(2, 1, h=3.9)
    ax = axs[0]; ax.barh([1, 0], [g["smoothed_I1"], g["I1"]], .6, color=[LIGHT, QUAKE]); ax.errorbar([g["I1"]], [0], xerr=[[g["I1"] - g["I1_ci"][0]], [g["I1_ci"][1] - g["I1"]]], color=INK, lw=1, capsize=2.5); ax.set_yticks([1, 0], ["past\nearthquakes", "past earthquakes\nand strain (GEAR1)"]); hd(ax, "A", "A map, against a uniform Earth"); ax.set_xlabel("bits per earthquake")
    ax = axs[1]; v = [res(f"past_map_test_{k}")["winner triggering, GEAR1 map"]["over_GEAR1"] for k in ("live", "1day", "30days")]; x = [r["gain"] for r in v]; print("gain", x)
    ye = res("forecast_year_check")["quakes"]["bits_per_event_over_GEAR1"]; ax.barh([3, 2, 1, 0], x + [ye], .6, color=QUAKE); ax.errorbar(x, [3, 2, 1], xerr=[[a["gain"] - a["ci"][0] for a in v], [a["ci"][1] - a["gain"] for a in v]], fmt="none", color=INK, lw=1, capsize=2.5); a, b = dat("halves")["yearly_gain_interval_bits"]; ax.errorbar([ye], [0], xerr=[[ye - a], [b - ye]], fmt="none", color=INK, lw=1, capsize=2.5)
    ax.set_yticks([3, 2, 1, 0], ["after every event", "every day", "every 30 days", "every year"]); hd(ax, "B", "Aftershocks added, against the map alone"); ax.set_xlabel("bits per earthquake"); save_plain(fig, "fig-gain")

def forward():
    g = res("regionfit")["forward"]["all_1"]["gain"]; K = [("memory_over_base", "own memory and\nneighbours"), ("shared_over_memory", "slow regional level\nshared with earthquakes"), ("k_over_shared", "link from earthquakes\nto eruptions, $k$"), ("q_over_shared", "link from eruptions\nto earthquakes, $q$")]
    fig, axs = grid(2, 1, h=4.3, height_ratios=[1.35, 1])
    for ax, ks, s, t in ((axs[0], K, "A", "All four additions"), (axs[1], K[1:], "B", "The last three, enlarged")):
        n = len(ks); ax.axvline(0, color=MUTED, lw=.8)
        for i, (k, l) in enumerate(ks): m, a, b = g[k][:3]; c = ERUPT if a > 0 else MUTED; ax.errorbar([m], [n - 1 - i], xerr=[[m - a], [b - m]], fmt="o", color=c, ms=5, lw=1.6, capsize=3)
        ax.set_yticks(range(n - 1, -1, -1), [l for _, l in ks]); ax.set_ylim(-.6, n - .4); ax.no_fit_y = True; hd(ax, s, t); ax.set_xlabel("gain in log likelihood, 1998–2025")
    save_plain(fig, "fig-forward")

def memory():
    d = dat("memory"); ed = np.array(d["edges"], float); r = np.array(d["seen"]) / np.array(d["expected"]); fig, axs = grid(2, 1, h=5.0, sharex=True); ax = axs[0]; ax.stairs(r, ed / 365.25, fill=True, color="#f7c3b5"); ax.stairs(r, ed / 365.25, color=ERUPT, lw=1.4)
    t = np.linspace(0, 5, 300); c = (1 + d["par"][2] * np.exp(-t)); w = np.diff(ed); QU = 90 / 365.25; mid = lambda a, b: np.mean((np.linspace(a, b, 200) > 90) * (1 + d["par"][2] * np.exp(-np.linspace(a, b, 200) / 365.25))); f = np.array([mid(a, b) for a, b in zip(ed[:-1], ed[1:])]); ex = np.array(d["expected"]); sc = (r * ex)[2:].sum() / (f * ex)[2:].sum(); print("memory scale", sc)
    k = t >= QU; ax.plot(np.r_[0, QU, QU, t[k]], np.r_[0, 0, sc * (1 + d["par"][2] * np.exp(-QU)), c[k] * sc], color=INK, lw=1.4, ls="--"); ax.axhline(1, color=MUTED, lw=.7); hd(ax, "A", "Starts after the end of an eruption")
    ax.annotate("restarts within about three\nmonths are filed as the\nsame eruption", (.09, .3), (1.25, .38), fontsize=8, arrowprops=dict(arrowstyle="-", lw=.6, color=INK), va="center"); ax.text(1.02, 2.35, "memory term", fontsize=8); ax.set_ylabel("starts, relative to\na steady volcano"); ax.set_xlim(0, 5); ax.set_ylim(0, max(sc * (1 + d["par"][2] * np.exp(-QU)), r.max()) * 1.05)
    m = res("memory_shape")["second"]; E = np.array([90, 120, 180, 240, 365, 545, 730, 1095, 1825]) / 365.25; ax = axs[1]; s = np.array(m["seen"][2:10]); x = np.array(m["expected"][2:10]); X = (E[1:] + E[:-1]) / 2; ax.errorbar(X, s / x, xerr=np.diff(E) / 2, yerr=np.sqrt(s) / x, fmt="o", color=ERUPT, ms=4, lw=1.2); print("seen/expected", (s / x).round(2))
    ax.axhline(1, color=INK, lw=.7); ax.set_ylim(0, 1.8); ax.no_fit_y = True; hd(ax, "B", "What the model still misses"); ax.set_xlabel("years since the last eruption of the volcano ended"); ax.set_ylabel("starts seen / expected\nby the model"); save_plain(fig, "fig-memory")

def calib():
    c = res("volcano_calibration"); e = np.array([[x["expected"] / x["cases"], x["seen"] / x["cases"], np.sqrt(x["seen"] * (1 - x["seen"] / x["cases"])) / x["cases"]] for x in c]) * 100; print(e.round(1)); fig, ax = grid(1, 1, h=2.9); ax.plot([0, 90], [0, 90], color=MUTED, lw=.8); ax.errorbar(e[:, 0], e[:, 1], yerr=e[:, 2], fmt="o", color=ERUPT, ms=5, lw=1); ax.set_xlabel("chance given to a volcano for the year (%)"); ax.set_ylabel("share that erupted (%)"); ax.set_xlim(-2, 84); ax.set_ylim(-2, 84); ax.no_fit = True; save_plain(fig, "fig-calib")

def links():
    c = res("regionsim")["cases"]; z = [x for x in c if x["shared"] == .5 and x["aligned"] == 1]; pw = lambda n, o: sorted((x[n], x["found"][n]) for x in z if x[o] == 0); fig, axs = grid(1, 2, h=2.5, sharey=True)
    for ax, n, o, s, t in ((axs[0], "k", "q", "A", "Earthquake to eruption"), (axs[1], "q", "k", "B", "Eruption to earthquake")):
        p = np.array(pw(n, o)); ax.plot(*p.T, "o-", color=ERUPT if n == "k" else QUAKE); ax.axhline(.05, color=MUTED, ls=":", lw=1); ax.axhline(.8, color=MUTED, ls="--", lw=.8); hd(ax, s, t); ax.set_xlabel(f"true strength, ${n}$"); print(n, p.tolist())
    axs[0].set_ylabel("share of synthetic\nEarths where found"); axs[0].set_ylim(0, 1.04); axs[0].no_fit = axs[1].no_fit = True; save_plain(fig, "fig-links-power")

def shiftpower():
    """Corrected code, 30-degree blocks. The runs are in data/cache (not in git), so the shares are kept in book/data."""
    f = DATA / "shiftpower.json"; out = []
    if not f.exists():
        for g in ("0", "0.1", "0.15", "0.2"): r = json.loads((ROOT / f"data/cache/shiftsim_10_{g}_{g}_0_0_0_1_b30.json").read_text())["res"]; out.append((float(g), float(np.mean([x[0] <= .05 for x in r])), len(r)))
        f.write_text(json.dumps(out))
    return json.loads(f.read_text())
def core():
    p = np.array(shiftpower()); print("shift power", p.tolist()); f = res("shiftfit")["fit"]["primary"]; fig, axs = grid(2, 1, h=4.6); ax = axs[0]
    ax.plot(100 * p[:, 0], p[:, 1], "o-", color=CORE); ax.axhline(.05, color=MUTED, ls=":", lw=1); ax.axhline(.8, color=MUTED, ls="--", lw=.8); ax.set_ylim(0, 1); ax.no_fit = True; ax.set_xlabel("strength of the core effect on both rates (%)"); ax.set_ylabel("share of synthetic\nEarths where found"); hd(ax, "A", "What 49 years can show")
    ax = axs[1]; v = f["cv"]; x = 1977 + 7 * np.arange(7); ax.bar(range(7), v, .65, color=[CORE if a > 0 else MUTED for a in v]); ax.axhline(0, color=INK, lw=.7); ax.set_xticks(range(7), [f"{a}–\n{a + 6}" for a in x]); ax.set_ylabel("gain in\nlog likelihood"); hd(ax, "B", "Real data: does the core help in years left out?"); save_plain(fig, "fig-core-power")

def tsunami():
    d = res("tsunami")["1m"]; b = np.array([v[0] for v in d["coefficients"].values()]); M = np.linspace(6, 9, 200); S = lambda dep, v, w, ds: 1 / (1 + np.exp(-(b[0] + b[1] * (M - 7) + b[2] * (dep / 10 - 2) + b[3] * v + b[4] * (np.log1p(w / 100) - 2) + b[5] * np.log1p(ds / 30))))
    fig, axs = grid(2, 1, h=5.0); ax = axs[0]
    for a, l, s, xy in (((20, .8, 1500, 0), "thrust, at sea", "-", (7.18, .60)), ((15, .1, 1500, 0), "strike-slip,\nat sea", "--", (7.82, .42)), ((20, .8, 0, 300), "thrust, 300 km\ninland", "-.", (8.45, .42))): ax.plot(M, 100 * S(*a), color=TSUN, ls=s, label=l.replace("\n", " "))
    ax.legend(loc="upper left")
    ax.set_xlabel(r"magnitude, $M_{\mathrm{w}}$"); ax.set_ylabel("chance (%)"); ax.set_ylim(0, 100); hd(ax, "A", "Chance of a tsunami of 1 m or more")
    ax = axs[1]; c = d["calibration"]; e = np.array([[x["expected"], x["seen"]] for x in c]); lim = np.array([2.2, 90]); ax.plot(lim, lim, color=MUTED, lw=.8); lo, hi = e[:, 1] - np.sqrt(e[:, 1]), e[:, 1] + np.sqrt(e[:, 1]); ax.errorbar(e[:, 0], e[:, 1], yerr=[e[:, 1] - lo, hi - e[:, 1]], fmt="o", color=TSUN, lw=1, ms=5); ax.set_xscale("log"); ax.set_yscale("log")
    from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
    for A in (ax.xaxis, ax.yaxis): A.set_major_locator(FixedLocator([3, 10, 30])); A.set_major_formatter(FixedFormatter(["3", "10", "30"])); A.set_minor_formatter(NullFormatter())
    ax.set_xlim(3.6, 75); ax.set_ylim(1.1, 75); ax.no_fit = True; ax.set_xlabel("tsunamis expected in the class"); ax.set_ylabel("tsunamis seen"); hd(ax, "B", "Six classes of chance, years left out"); save_plain(fig, "fig-tsunami")

def ahead():
    R = np.array(dat("yearly")); c = res("forecast_year_check"); y = R[:, 0]; fig, axs = grid(3, 1, h=5.6, sharex=True)
    for ax, i, k, col, s, t in ((axs[0], 1, "quakes", QUAKE, "A", r"Earthquakes, $M_{\mathrm{w}}\geq5.77$"), (axs[1], 3, "m7", QUAKE, "B", r"Earthquakes, $M_{\mathrm{w}}\geq7$"), (axs[2], 5, "eruptions", ERUPT, "C", "Eruption starts")):
        r = max(c[k]["spread"], 1.05); m = R[:, i]; lo, hi = (nbinom.ppf(q, m / (r - 1), 1 / r) for q in (.025, .975)); inside = int(((R[:, i + 1] >= lo) & (R[:, i + 1] <= hi)).sum()); print(k, "inside", inside, "of 12", m.sum(), R[:, i + 1].sum())
        ax.bar(y, hi - lo, .7, bottom=lo, color=col, alpha=.22, lw=0); ax.hlines(m, y - .35, y + .35, color=col, lw=1.6); ax.plot(y, R[:, i + 1], "o", color=INK, ms=4.5); hd(ax, s, t); ax.set_ylabel("per year"); b = min(lo.min(), R[:, i + 1].min()); u = max(hi.max(), R[:, i + 1].max()); e = .09 * (u - b); ax.set_ylim(b - e, u + e); ax.no_fit_y = True
    axs[2].set_xticks(np.arange(2014, 2026, 2)); axs[2].set_xlabel("year"); save_plain(fig, "fig-ahead")

def update():
    """July-December: what a forecast renewed on 1 July adds to the one of 1 January, year by year."""
    d = dat("halves")["years"]; y = np.array([int(k) for k in d]); v = np.array([d[k][2] for k in d]); fig, ax = grid(1, 1, h=2.3); ax.bar(y, v, .7, color=[ERUPT if a > 0 else MUTED for a in v]); ax.axhline(0, color=INK, lw=.7); ax.set_xticks(y[::1]); ax.set_xlabel("year"); ax.set_ylabel("gain of the update\n(log likelihood)"); ax.set_xlim(2013.4, 2025.6); save_plain(fig, "fig-update")

def small():
    R = [x for x in res("smallsim") if x["slow"] == 0]; fig, axs = grid(1, 2, h=2.6, sharey=True)
    for ax, n, o, f, s, t in ((axs[0], "k", "q", "found_before", "A", "Before an eruption"), (axs[1], "q", "k", "found_after", "B", "After an eruption")):
        for st, ls, mk, l in ((45, "-", "o", r"$M\geq4.5$, from 1995"), (50, "--", "s", r"$M\geq5$, from 1977")): p = np.array(sorted((x[n], x[f]) for x in R if x["set"] == st and x[o] == 0)); ax.plot(np.arange(len(p)), p[:, 1], ls=ls, marker=mk, color=QUAKE if st == 45 else MUTED, label=l); ax.set_xticks(range(len(p)), [f"{v:g}" for v in p[:, 0]])
        ax.axhline(.8, color=MUTED, ls="--", lw=.6); hd(ax, s, t); ax.set_xlabel(f"true strength, ${n}$"); ax.set_ylim(0, 1.04); ax.no_fit = True
    axs[0].set_ylabel("share of synthetic\nEarths where found"); axs[1].legend(loc="upper left"); save_plain(fig, "fig-small")

F = dict(yearly=yearly, gain=gain, forward=forward, memory=memory, links=links, core=core, tsunami=tsunami, ahead=ahead, calib=calib, update=update, small=small)
if __name__ == "__main__":
    for n in sys.argv[1:] or F: F[n]()
