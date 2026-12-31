"""Shared figure style for the book (6.14 x 9.21 in monograph, text width 4.615 in).

Every book figure is drawn at its printed size, so fonts print at the sizes set here.
Rules (from the dataviz method, adapted to print):
- full text width: W = 4.6 in; heights in proportion to content;
- Times-like text and STIX math, 8 pt labels, 7 pt ticks, 9 pt bold panel letters A, B, C;
- one y-scale per axes (never twin axes);
- categorical colours in fixed order, each series also carries a marker and a line style,
  so the figure reads in greyscale; direct labels for <= 4 series;
- thin lines (0.9-1.2 pt), recessive axes (0.6 pt spines, no top/right spines);

Use: from bookstyle import *; fig, axs = figure(rows, cols, h); ...; save(fig, 'name').
"""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(os.path.dirname(HERE), 'figs')
REPO = os.path.dirname(os.path.dirname(HERE))       # ~/av2atg/emergence

W = 4.6          # full text width, inches
WH = 2.25        # half width (two side-by-side panels)

# Categorical order (validated: dataviz reference palette, light mode, slots 1-6).
C = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300']
MARK = ['o', 's', '^', 'D', 'v', 'P']
LS = ['-', '--', '-.', ':', (0, (5, 1.5, 1, 1.5)), (0, (1, 1))]
INK = '#222222'      # text and walls
MUTED = '#777777'    # reference lines, guides
LIGHT = '#d9d9d6'    # fills, shading
GRID = '#e6e6e3'


plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8,
    'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
    'xtick.major.size': 3, 'ytick.major.size': 3, 'xtick.minor.size': 1.6, 'ytick.minor.size': 1.6,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.edgecolor': INK, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK,
    'text.color': INK, 'lines.linewidth': 1.1, 'lines.markersize': 3.5,
    'legend.frameon': False, 'legend.handlelength': 1.8,
    'savefig.dpi': 600, 'savefig.bbox': 'standard', 'savefig.pad_inches': 0.02,
    'pdf.fonttype': 42,
})


def figure(rows=1, cols=1, h=None, **kw):
    """Full-width figure, exactly W wide (constrained layout, no tight bbox); h in inches."""
    h = h if h is not None else 1.9 * rows
    kw.setdefault('layout', 'constrained')
    fig, axs = plt.subplots(rows, cols, figsize=(W, h), **kw)
    return fig, axs


def panel(ax, s, x=-0.16, y=1.04):
    ax.text(x, y, s, transform=ax.transAxes, fontweight='bold', fontsize=9, va='bottom')


def schematic(ax):
    """Axes for a drawing: equal aspect, no frame."""
    ax.set_aspect('equal')
    ax.axis('off')


def walls(ax, segs, widths=None, color=INK, w0=1.6, w1=0.35, z=2):
    """Draw wall segments [(x0,y0,x1,y1), ...] in birth order; width falls with birth rank."""
    from matplotlib.collections import LineCollection
    n = len(segs)
    if widths is None:
        widths = [w1 + (w0 - w1) * (1 - i / max(n - 1, 1)) ** 2 for i in range(n)]
    lc = LineCollection([((a, b), (c, d)) for a, b, c, d in segs], linewidths=widths,
                        colors=color, capstyle='round', zorder=z)
    ax.add_collection(lc)
    return lc


def _content_width(fig):
    """Width (in) of the union of all drawn axes, labels and texts."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    boxes = [a.get_tightbbox(r) for a in fig.axes if a.get_visible()]
    boxes += [t.get_window_extent(r) for t in fig.texts]
    boxes = [b for b in boxes if b is not None and b.width > 0]
    if not boxes:
        return W
    x0 = min(b.x0 for b in boxes); x1 = max(b.x1 for b in boxes)
    return (x1 - x0) / fig.dpi


def _aspect_fill(fig):
    """Smallest ratio (box width / slot width) over the equal-aspect 2D axes."""
    fig.canvas.draw()
    r = 1.0
    for ax in fig.axes:
        if ax.name == '3d' or ax.get_aspect() in ('auto', None):
            continue
        slot = ax.get_position(original=True); box = ax.get_position()
        if slot.width > 0:
            r = min(r, box.width / slot.width)
    return r


def tighten_drawings(fig, margin=0.03):
    """For drawing panels (axis off, 2D), fit the view to what is drawn so it fills the box."""
    import numpy as np
    for ax in fig.axes:
        if ax.name == '3d' or ax.axison or ax.get_aspect() in ('auto', None):
            continue
        dl = ax.dataLim
        if not np.all(np.isfinite([dl.x0, dl.x1, dl.y0, dl.y1])) or dl.width <= 0 or dl.height <= 0:
            continue
        m = margin * max(dl.width, dl.height)
        x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
        # only shrink the view to the drawing; never widen a view the author set
        ax.set_xlim(max(min(x0, x1), dl.x0 - m), min(max(x0, x1), dl.x1 + m))
        ax.set_ylim(max(min(y0, y1), dl.y0 - m), min(max(y0, y1), dl.y1 + m))


def enlarge_plots(fig, factor=1.25, hmax=6.5):
    """Data figures (no equal-aspect drawing panels) get taller panels, so plots print large."""
    if any(a.name == '3d' or a.get_aspect() not in ('auto', None) for a in fig.axes):
        return
    w, h = fig.get_size_inches()
    fig.set_size_inches(W, min(hmax, h * factor))


def fill_width(fig, target=0.98, hmax=6.5, grow_max=1.5):
    """Grow the height until every equal-aspect panel fills the width of its own slot.
    Stops when the panels fill (ratio >= target), when growth no longer helps, or at hmax."""
    prev = None
    h_start = fig.get_size_inches()[1]
    hmax = min(hmax, grow_max * h_start)
    for _ in range(10):
        ra = _aspect_fill(fig)
        if ra >= target or (prev is not None and ra <= prev + 0.003):
            break
        w, h = fig.get_size_inches()
        nh = min(hmax, h * min(1.6, target / ra + 0.01))
        if nh <= h * 1.002:
            break
        prev = ra
        fig.set_size_inches(W, nh)


def _data_points(ax):
    """Display coordinates of everything drawn in ax (lines densified, markers, scatter)."""
    import numpy as np
    pts = []
    for ln in ax.get_lines():
        if not ln.get_visible():
            continue
        xy = ln.get_xydata()
        if len(xy) == 0:
            continue
        d = ax.transData.transform(xy)
        d = d[np.isfinite(d).all(1)]
        if len(d) > 1:       # densify segments so a line through the box is detected
            seg = np.diff(d, axis=0)
            n = np.clip((np.hypot(*seg.T) / 2).astype(int), 1, 200)
            dense = [d[i] + np.outer(np.linspace(0, 1, n[i], endpoint=False), seg[i]) for i in range(len(seg))]
            d = np.vstack(dense + [d[-1:]])
        pts.append(d)
    for c in ax.collections:
        try:
            off = c.get_offsets()
            if len(off):
                pts.append(c.get_offset_transform().transform(off))
        except Exception:
            pass
    from matplotlib.patches import Rectangle
    for p in ax.patches:          # bars and histogram columns: sample their outline
        if isinstance(p, Rectangle) and p.get_visible() and p.get_data_transform() is ax.transData:
            x0, y0, w, h = p.get_x(), p.get_y(), p.get_width(), p.get_height()
            s = np.linspace(0, 1, 6)
            gx, gy = np.meshgrid(x0 + w * s, y0 + h * s)
            xy = np.c_[gx.ravel(), gy.ravel()]
            pts.append(ax.transData.transform(xy))
    return np.vstack(pts) if pts else np.zeros((0, 2))


def _overlap(leg, pts, r):
    bb = leg.get_window_extent(r).expanded(1.04, 1.08)
    if len(pts) == 0:
        return 0
    return int(((pts[:, 0] > bb.x0) & (pts[:, 0] < bb.x1) & (pts[:, 1] > bb.y0) & (pts[:, 1] < bb.y1)).sum())


def declutter_legends(fig, tol=0):
    """Move every legend that covers more than tol data points to the location with the least
    overlap; if none is clear, below the axes. Legends anchored by hand stay."""
    locs = ['upper right', 'upper left', 'lower left', 'lower right', 'center right',
            'center left', 'lower center', 'upper center', 'center']
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for ax in fig.axes:
        leg = ax.get_legend()
        if leg is None or getattr(ax, 'pin_legend', False):     # pinned: placed by hand
            continue
        lb = leg.get_window_extent(r); ab = ax.get_window_extent(r)
        if lb.x0 >= ab.x1 - 1 or lb.x1 <= ab.x0 + 1 or lb.y1 <= ab.y0 + 1 or lb.y0 >= ab.y1 - 1:
            continue          # already outside the axes
        if tol and leg._bbox_to_anchor is not None:
            continue
        pts = _data_points(ax)
        best = (_overlap(leg, pts, r), None)
        if best[0] <= tol:
            continue
        for loc in locs:
            leg.set_loc(loc)
            fig.canvas.draw()
            o = _overlap(leg, pts, r)
            if o < best[0]:
                best = (o, loc)
            if o == 0:
                break
        if best[0] > tol:     # no clear corner: move the legend below the axes, never wider than it
            handles, labels = ax.get_legend_handles_labels()
            n = len(labels)
            leg.remove()
            xb = ax.xaxis.get_tightbbox(r)
            ab = ax.get_window_extent(r)
            drop_pt = ((ab.y0 - xb.y0) if xb is not None else 20.0) * 72.0 / fig.dpi + 3.0
            aw = ab.width
            for ncol in range(min(3, n), 0, -1):
                # anchored to the bottom of the axes, pushed down by the tick labels and the
                # x label in absolute units, so a later change of the axes size cannot overlap
                lg = ax.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, 0.0),
                               ncol=ncol, frameon=False, fontsize=6.5,
                               borderaxespad=drop_pt / 6.5, columnspacing=1.0, handlelength=1.6)
                fig.canvas.draw()
                if lg.get_window_extent(r).width <= aw * 1.02 or ncol == 1:
                    break
                lg.remove()
            best = (0, 'below')
        elif best[1] is not None:
            leg.set_loc(best[1])
        print(f'  legend moved in {ax.get_title() or "panel"} -> {best[1]} (overlap {best[0]})')


def _is_panel_letter(t):
    s = t.get_text().strip()
    return len(s) == 1 and s.isupper() and str(t.get_fontweight()) in ('bold', '700')


def align_panels(fig, dx=0.30, dy=0.05):
    """Panel letters as figure-level text, placed from the final panel positions: each letter
    sits dx in left of and dy in above the top-left corner of its axes box; letters in one
    column share x and letters in one row share y. Equal-aspect 2D panels are anchored to the
    left of their slot so that they line up with the panels below them."""
    for ax in fig.axes:
        if ax.name != '3d' and ax.get_aspect() not in ('auto', None):
            ax.set_anchor('W')
    items = []
    for ax in fig.axes:
        for t in list(ax.texts):
            if _is_panel_letter(t):
                items.append([t.get_text(), ax, t.get_fontsize()])
                t.remove()                       # letters must not take part in the layout
    if not items:
        return
    fig.canvas.draw()                            # final layout without the letters
    r = fig.canvas.get_renderer()
    H = fig.get_size_inches()[1]
    for it in items:
        p = it[1].get_position()
        off = dx if it[1].axison else 0.13      # drawings have no y labels to clear
        top = p.y1 * H
        tb = it[1].get_tightbbox(r)              # titles and top tick labels sit above the box
        if tb is not None:
            top = max(top, tb.y1 / fig.dpi - dy + 0.01)
        it += [p.x0 * W - off + dx, top]
    tol = 0.18
    for it in items:
        it.append(min(j[3] for j in items if abs(j[3] - it[3]) < tol))
        it.append(max(j[4] for j in items if abs(j[4] - it[4]) < tol))
    for txt, ax, fs, x0, y1, xc, yr in items:
        fig.text(max(0.01, xc - dx) / W, min(H - 0.14, yr + dy) / H, txt, fontweight='bold',
                 fontsize=fs, ha='left', va='bottom')
    try:
        fig.set_layout_engine('none')            # freeze the layout with the letters placed
    except Exception:
        pass



NO_FIT = {'fig-map', 'fig-sat-space', 'fig-thermo-gas',     # maps and schematics keep their drawn ranges
          'fig-complex-gamma'}            # beta axis runs to 1 to show the macro limit


def _data_extent(ax):
    """Data-coordinate points of everything drawn in data coordinates (lines, fills, bars,
    scatter, error bars, text anchored in data coordinates)."""
    import numpy as np
    from matplotlib.patches import Rectangle, Polygon
    P = []
    td = ax.transData
    for ln in ax.get_lines():
        if ln.get_visible() and ln.get_transform() is td:
            P.append(np.asarray(ln.get_xydata(), float))
    for c in ax.collections:
        if not c.get_visible():
            continue
        try:
            if c.get_transform() is td:
                for pa in c.get_paths():
                    if len(pa.vertices):
                        P.append(np.asarray(pa.vertices, float))
            off = np.asarray(c.get_offsets(), float)
            if len(off) and c.get_offset_transform() is td:
                P.append(off)
        except Exception:
            pass
    for pt in ax.patches:
        if pt.get_visible() and isinstance(pt, (Rectangle, Polygon)) and pt.get_data_transform() is td:
            try:
                P.append(np.asarray(pt.get_patch_transform().transform(pt.get_path().vertices), float))
            except Exception:
                pass
    for t in ax.texts:
        if t.get_visible() and t.get_transform() is td:
            P.append(np.asarray([t.get_position()], float))
    if not P:
        return None
    A = np.vstack([p.reshape(-1, 2) for p in P])
    return A[np.isfinite(A).all(1)]


def _fit_axis(lo, hi, vals, log, gap=0.12, pad=0.04):
    import numpy as np
    if hi <= lo:
        return lo, hi
    f = np.log10 if log else (lambda v: v)
    finv = (lambda v: 10 ** v) if log else (lambda v: v)
    v = vals[vals > 0] if log else vals
    v = v[(v >= lo) & (v <= hi)]
    if len(v) < 2 or (log and lo <= 0):
        return lo, hi
    L, H, a, b = f(lo), f(hi), f(v.min()), f(v.max())
    R = H - L
    if b - a <= 0 or R <= 0:
        return lo, hi
    p = pad * (b - a)
    sym = (not log) and lo < 0 < hi and abs(lo + hi) <= 1e-9 * abs(hi)
    if sym:
        m = max(abs(a), abs(b)) + p
        return (-m, m) if (H - m) / R > gap else (lo, hi)
    nL, nH = L, H
    if (a - L) / R > gap and not ((not log) and lo == 0 and a >= 0):
        nL = max(L, a - p)
    if (H - b) / R > gap:
        nH = min(H, b + p)
    return finv(nL), finv(nH)


def fit_to_data(fig, name=''):
    """Shrink every axis range that leaves more than 12% of the panel empty to the data, with a
    4% margin. A zero floor of a linear axis and a symmetric range are kept; shared axes are fitted
    together; axes with images, hidden axes and maps (NO_FIT) are left alone. Data come first:
    legends are placed afterwards."""
    import numpy as np
    if name in NO_FIT:
        return
    done = set()
    for ax in fig.axes:
        if not ax.get_visible() or not ax.axison or ax.images or getattr(ax, 'no_fit', False):
            continue
        for which in ('x', 'y'):
            if (id(ax), which) in done:
                continue
            group = list((ax.get_shared_x_axes() if which == 'x' else ax.get_shared_y_axes()).get_siblings(ax))
            for g in group:
                done.add((id(g), which))
            vals = [e[:, 0 if which == 'x' else 1] for e in (_data_extent(g) for g in group) if e is not None and len(e)]
            if not vals or getattr(ax, 'no_fit_' + which, False):
                continue
            vals = np.concatenate(vals)
            lo, hi = ax.get_xlim() if which == 'x' else ax.get_ylim()
            if hi < lo:
                continue
            log = (ax.get_xscale() if which == 'x' else ax.get_yscale()) == 'log'
            nlo, nhi = _fit_axis(lo, hi, vals, log)
            if (nlo, nhi) != (lo, hi):
                for g in group:
                    (g.set_xlim if which == 'x' else g.set_ylim)(nlo, nhi)

def save(fig, name, fill=True, hmax=6.5):
    """Save at exactly the text width; by default grow the height so panels fill the width.
    hmax caps the height, for figures whose caption would otherwise not fit on the page."""
    fit_to_data(fig, name)
    if fill:
        tighten_drawings(fig)
        enlarge_plots(fig, hmax=hmax)
        fill_width(fig, hmax=hmax)
    declutter_legends(fig)          # may move a legend below its axes ...
    if fill:
        fill_width(fig, hmax=hmax)             # ... so lay out again before the letters are placed
    align_panels(fig)
    path = os.path.join(FIGS, name + '.pdf')
    fig.savefig(path)
    plt.close(fig)
    return path


def rows(n, ncols=3, h=None, row_h=1.55):
    """n panels in rows of ncols at full width; a short last row is centred.
    Returns (fig, list_of_axes) so callers can index axs[k] or zip over it."""
    nr = -(-n // ncols)
    h = h if h is not None else row_h * nr
    fig = plt.figure(figsize=(W, h), layout='constrained')
    gs = fig.add_gridspec(nr, 2 * ncols)
    axs = []
    for k in range(n):
        r, c = divmod(k, ncols)
        left = n - r * ncols
        off = (ncols - left) if (r == nr - 1 and left < ncols) else 0
        axs.append(fig.add_subplot(gs[r, 2 * c + off:2 * c + off + 2]))
    return fig, axs


def headed(ax, s, title, fontsize=8):
    """Panel letter and title on one line, left-aligned with the y axis."""
    ax.set_title(r"$\mathbf{" + s + r"}$" + "   " + title, loc="left", fontsize=fontsize, pad=4)


# Larger print style (author's 2026-12 rules): ticks 8 pt, labels 8.5 pt, titles 9 pt,
# legends 7.5 pt, thicker lines and markers. Scripts opt in with bigger().
BIG = {'font.size': 8.5, 'axes.labelsize': 8.5, 'axes.titlesize': 9,
       'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 7.5,
       'lines.linewidth': 1.4, 'lines.markersize': 4.5, 'axes.linewidth': 0.7,
       'xtick.major.width': 0.7, 'ytick.major.width': 0.7}


def bigger():
    plt.rcParams.update(BIG)


def hd(ax, s, title=""):
    """headed() at the 9 pt title size."""
    headed(ax, s, title, fontsize=9)


def grid(rows, cols, w=W, h=None, **kw):
    """Equal-size axes in a grid, constrained layout, at width w (in)."""
    h = h if h is not None else 2.3 * rows
    kw.setdefault('layout', 'constrained')
    fig, axs = plt.subplots(rows, cols, figsize=(w, h), **kw)
    return fig, axs



def place_legends(fig, tol=5):
    """Move a legend that covers more than tol data points to the corner that covers the fewest;
    never below the axes (save_plain keeps the layout). Legends anchored by hand stay."""
    locs = ['upper right', 'upper left', 'lower left', 'lower right', 'center right',
            'center left', 'lower center', 'upper center', 'center']
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for ax in fig.axes:
        leg = ax.get_legend()
        if leg is None or leg._bbox_to_anchor is not None:
            continue
        pts = _data_points(ax)
        orig = leg._loc
        best = (_overlap(leg, pts, r), orig)
        if best[0] <= tol:
            continue
        for loc in locs:
            leg.set_loc(loc)
            fig.canvas.draw()
            o = _overlap(leg, pts, r)
            if o < best[0]:
                best = (o, loc)
            if o == 0:
                break
        leg.set_loc(best[1])


def save_plain(fig, name):
    """Save as laid out (no legend moves, no letter placement); print legends that cover data."""
    fit_to_data(fig, name)
    declutter_legends(fig, tol=5)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for i, ax in enumerate(fig.axes):
        leg = ax.get_legend()
        if leg is not None:
            o = _overlap(leg, _data_points(ax), r)
            if o:
                print(f'  {name}: legend in axes {i} covers {o} data points')
    path = os.path.join(FIGS, name + '.pdf')
    fig.savefig(path)
    plt.close(fig)
    return path
