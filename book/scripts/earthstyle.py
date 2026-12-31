"""Shared by all figures of this book: colours by kind of event, Pacific-centred maps. from earthstyle import *"""
import json, pathlib
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from bookstyle import *
bigger()
ROOT = pathlib.Path(__file__).resolve().parents[2]; DATA = ROOT / "book/data"; RES = ROOT / "results"; YEAR = ROOT / "forecasts/2027-01-01"
QUAKE, ERUPT, TSUN, CORE = "#6b3fa0", "#e4572e", "#1f77c9", "#1b8a5a"          # one colour per kind, everywhere
LAND, SEA = "#e9e6df", "#ffffff"
ramp = lambda c, dark: LinearSegmentedColormap.from_list("r", ["#ffffff", c, dark])
CQ, CE, CT = ramp("#a58acb", "#3a1766"), ramp("#f3a58c", "#8c1d04"), ramp("#8abce8", "#0b3a6b")
def res(n): return json.loads((RES / f"{n}.json").read_text())
def dat(n): return json.loads((DATA / f"{n}.json").read_text())
def lon(x): return (np.asarray(x, float) - 20) % 360 + 20                      # 20E .. 380E, Pacific in the middle
_m = {}
def maps():
    if not _m: _m.update(np.load(DATA / "maps.npz"))
    return _m
def world(ax, extent=(20, 380, -62, 78), land=True):
    """Land in light grey, no frame clutter. Plot points with lon(x), lat."""
    m = maps(); z = m["relief"]; la = np.linspace(-90, 90, z.shape[0]); lo = float(m["lon0"]) + .5 * np.arange(z.shape[1]); x = lon(lo); o = np.argsort(x); x, zz = x[o], z[:, o]
    if land: ax.contourf(x, la, zz, levels=[0, 9999], colors=[LAND], zorder=0); ax.contour(x, la, zz, levels=[0], colors="#a9a59b", linewidths=.35, zorder=1)
    ax.set_xlim(extent[0], extent[1]); ax.set_ylim(extent[2], extent[3]); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(True); s.set_linewidth(.5); s.set_color("#999999")
    ax.no_fit = True
def cells(ax, v, cmap, norm, **k):
    """A 360 x 720 field (rows from 90N, columns from 180W) as an image on the map."""
    la = 90 - .5 * (np.arange(360) + .5); lo = lon(-180 + .5 * (np.arange(720) + .5)); o = np.argsort(lo); k.setdefault("zorder", .5); return ax.pcolormesh(lo[o], la, v[:, o], cmap=cmap, norm=norm, rasterized=True, shading="nearest", **k)
def tab(name, text): (ROOT / "book/data" / name).write_text(text)
