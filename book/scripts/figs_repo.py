"""Figures of the chapter on the repository."""
from earthstyle import *
from matplotlib.patches import FancyBboxPatch
def flow():
    fig = plt.figure(figsize=(W, 5.7)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 4.6); ax.set_ylim(0, 5.7); ax.axis("off")
    def box(x, y, w, h, t, s, c):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=.06", fc=c + "18", ec=c, lw=1)); ax.text(x + w / 2, y + h - .15, t, ha="center", va="center", fontsize=9, weight="bold", color=INK); ax.text(x + w / 2, y + (h - .22) / 2, s, ha="center", va="center", fontsize=7.4, family="monospace", color=INK, linespacing=1.35)
    def ar(a, b, c=INK, st="-|>"): ax.annotate("", b, a, arrowprops=dict(arrowstyle=st, color=c, lw=1.1, shrinkA=1, shrinkB=1))
    G = "#666666"
    box(.9, 4.98, 2.8, .66, "Public catalogues", "download.py  completeness.py", G)
    box(.05, 3.42, 1.42, 1.2, "Earthquakes", "etas.py\npast_map.py\nforecast.py", QUAKE); box(1.59, 3.42, 1.42, 1.2, "Eruptions", "jointsim.py\nregionsim.py\nregionfit.py", ERUPT); box(3.13, 3.42, 1.42, 1.2, "Core", "shiftsim.py\nshiftfit.py", CORE)
    box(.05, 2.3, 1.42, .74, "Tsunamis", "tsunami.py", TSUN); box(1.59, 2.3, 1.42, .74, "Past years", "forecast_year.py\ncheck, check_halves", G)
    box(.9, 1.2, 2.8, .74, "Forecast", "forecast_year.py issue 2027\nforecast.py issue", INK)
    box(.05, .08, 2.1, .74, "Archive", "forecasts/\nSHA-256, commit, push", INK); box(2.45, .08, 2.1, .74, "Score", "check_forecast.py\nhalf-year: to be written", INK)
    for x, c in ((.76, QUAKE), (2.3, ERUPT), (3.84, CORE)): ar((min(max(x, 1.0), 3.6), 4.98), (x, 4.62), c)
    ar((.76, 3.42), (.76, 3.04), QUAKE); ar((2.3, 3.42), (2.3, 3.04), ERUPT); ar((3.84, 3.42), (3.4, 1.94), CORE); ax.text(3.72, 2.62, "core\nversion", fontsize=7.5, color=CORE, ha="left", va="center", style="italic"); ar((1.2, 2.3), (1.45, 1.94), TSUN); ar((2.3, 2.3), (2.3, 1.94), G); ar((1.6, 1.2), (1.25, .82)); ar((2.15, .45), (2.45, .45))
    fig.savefig(FIGS + "/fig-repo.pdf"); plt.close(fig)
def timeline():
    # commit times of design (open) and result (filled), from git log; minutes from the design
    T = [("Stress memory", "18:49", "18:57", 30), ("Aftershock decay, 1st", "18:59", "19:08", 30), ("Aftershock decay, 2nd", "19:08", "19:11", 30), ("Hidden core", "19:35", "19:42", 30), ("Day length", "19:42", "19:42", 30), ("Shifting core, simulated", "09:31", "09:43", 31), ("Shifting core, real data", "09:43", "11:43", 31), ("Correction of the model", "12:21", "12:24", 31)]
    f = lambda s: int(s[:2]) + int(s[3:]) / 60; fig, ax = plt.subplots(1, 2, figsize=(W, 2.5), layout="constrained", sharey=True, gridspec_kw=dict(width_ratios=[1, 1.5]))
    for i, (n, a, b, d) in enumerate(T):
        x = ax[d - 30]; x.plot([f(a), f(b)], [i, i], color=MUTED, lw=1.2, zorder=1); x.plot(f(a), i, "o", mfc="white", mec=INK, ms=6, zorder=2, label="design" if i in (0, 5) else None); x.plot(f(b), i, "o", color=CORE if n != "Aftershock decay, 1st" else ERUPT, ms=4 if a == b else 6, zorder=3, label="result" if i in (0, 5) else None)
    ax[0].set_yticks(range(len(T)), [t[0] for t in T]); ax[0].invert_yaxis(); ax[0].set_ylim(7.5, -.5)
    ax[0].set_xlim(18.7, 19.8); ax[0].set_xticks([19, 19.5], ["19:00", "19:30"]); ax[1].set_xlim(9.3, 12.6); ax[1].set_xticks([10, 11, 12], ["10:00", "11:00", "12:00"]); hd(ax[0], "A", "30 December"); hd(ax[1], "B", "31 December"); ax[1].tick_params(axis="y", length=0)
    ax[1].legend(loc="upper right"); fig.savefig(FIGS + "/fig-timeline.pdf"); plt.close(fig)
flow(); timeline()
