"""Title-page map: earthquakes, eruptions and tsunamis since 1977 on one map."""
from earthstyle import *
m = maps(); fig, ax = plt.subplots(figsize=(W, 1.86)); fig.subplots_adjust(0, 0, 1, 1); world(ax)
q = m["quakes"]; ax.scatter(lon(q[:, 2]), q[:, 1], s=.8 * 4 ** (q[:, 4] - 6), c=QUAKE, lw=0, alpha=.45, zorder=2, rasterized=True)
k = m["starts"] > 0; ax.scatter(lon(m["volcanoes"][k, 1]), m["volcanoes"][k, 0], s=9, marker="^", c=ERUPT, lw=0, zorder=3)
t = m["tsunamis"]; t = t[t[:, 3] >= 1]; ax.scatter(lon(t[:, 2]), t[:, 1], s=16, facecolors="none", edgecolors=TSUN, lw=.8, zorder=4)
fig.savefig(os.path.join(FIGS, "fig-title.pdf"), dpi=400)
