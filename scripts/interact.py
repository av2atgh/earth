"""Seismic areas from interactions (graph-tool environment).

links SEED real|shuffled   For every shallow ComCat event M >= 4.5 draw its parent, or none, from the
    ETAS probabilities (time and space decay fitted with the GEAR1 background; K and mu refitted
    here because the targets are smaller). A link joins the 50 km cells of parent and child.
    shuffled: event times are permuted, and as many links are drawn as in the real network.
fit SEED real|shuffled     Nested degree-corrected block model of the 1973-2013 multigraph.
"""
import csv, glob, json, math, pathlib, sys
from datetime import datetime
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import etas
CACHE = etas.CACHE; MAXDT = 1000.0; W = 50.0; NR = int(round(math.pi * etas.RE / W))

def cell(la, lo):                                                       # same grid as areas.py
    i = np.minimum(((90 - la) / 180 * NR).astype(int), NR - 1); c = 90 - (i + 0.5) * 180 / NR
    n = np.maximum(np.round(2 * math.pi * etas.RE * np.cos(np.radians(c)) / W), 1).astype(int); j = (((lo + 180) % 360) / 360 * n).astype(int) % n
    return i * 10000 + j, c, (j + 0.5) / n * 360 - 180

def events():
    f = CACHE / "m45.npy"
    if not f.exists():
        U = []
        for g in glob.glob(str(etas.RAW / "usgs/m4_*.csv")):
            for r in csv.DictReader(open(g, newline="", encoding="utf-8")):
                if r["type"] == "earthquake" and float(r["mag"]) >= 4.45 and float(r["depth"] or 0) <= 70:
                    U.append(((datetime.fromisoformat(r["time"][:19]) - etas.EPOCH).total_seconds() / 86400, float(r["latitude"]), float(r["longitude"]), float(r["mag"])))
        U = np.array(U); np.save(f, U[np.argsort(U[:, 0])])
    return np.load(f)

def links(seed, kind):
    rng = np.random.default_rng(seed); E = events(); t = E[:, 0].copy()
    if kind == "shuffled": t = rng.permutation(t)
    th = np.array(json.load(open(etas.ROOT / "results/etas_aux_gear1.json"))["theta"]); a, c, p, d, g, q = th[1], math.exp(th[2]), th[3], math.exp(th[4]), th[5], 1 + math.exp(th[6])
    m = E[:, 3]; R = np.minimum(300 * 10 ** (0.5 * (m - 5)), 4000.0); D2 = d * d * 10 ** (g * (m - 5)); A = 10 ** (a * (m - 5)) * (q - 1) / (math.pi * D2) / (1 - (1 + R * R / D2) ** (1 - q))
    X = etas.xyz(np.c_[t, E[:, 1:3]]); n = len(E); S = np.zeros(n); par = np.full(n, -1); npairs = 0
    order = np.argsort(t); u = etas.at(etas.background("gear1"), np.c_[t, E[:, 1:3]])
    for lo in np.arange(4.4, 9.5, 0.3):                                 # one pass per magnitude class; reservoir draw of the parent
        k = np.where((m >= lo) & (m < lo + 0.3))[0]
        if not len(k): continue
        k = k[np.argsort(t[k])]; rad = 2 * math.sin(min(300 * 10 ** (0.5 * (lo + 0.3 - 5)), 4000.0) / etas.RE / 2)
        # time enters as a fourth coordinate in blocks: triggers and children sorted by time
        for s in range(0, len(k), 4000):
            kk = k[s:s + 4000]; ch = order[np.searchsorted(t[order], t[kk[0]]):np.searchsorted(t[order], t[kk[-1]] + MAXDT)]
            if not len(ch): continue
            nb = cKDTree(X[kk]).sparse_distance_matrix(cKDTree(X[ch]), rad, output_type="coo_matrix"); i, j = kk[nb.row], ch[nb.col]
            dt = t[j] - t[i]; ok = (dt > etas.LAG) & (dt < MAXDT); i, j, dt = i[ok], j[ok], dt[ok]; r2 = (2 * etas.RE * np.arcsin(nb.data[ok] / 2)) ** 2; ok = r2 <= R[i] ** 2; i, j, dt, r2 = i[ok], j[ok], dt[ok], r2[ok]
            w = A[i] * (dt + c) ** -p * (1 + r2 / D2[i]) ** -q; npairs += len(i); o = np.argsort(j, kind="stable"); i, j, w = i[o], j[o], w[o]
            if not len(j): continue
            uj, st = np.unique(j, return_index=True); tot = np.add.reduceat(w, st); S[uj] += tot
            cs = np.cumsum(w); base = np.r_[0, cs][st]; pick = np.searchsorted(cs, base + rng.random(len(uj)) * tot); pick = np.minimum(pick, np.r_[st[1:], len(j)] - 1)
            take = rng.random(len(uj)) < tot / S[uj]; par[uj[take]] = i[pick[take]]
    T = t.max() - t.min(); y = np.minimum(t.max() - t, MAXDT); G = (10 ** (a * (m - 5)) * np.maximum(etas.Data.omori(np.full(n, etas.LAG), np.maximum(y, etas.LAG), c, p), 0)).sum()
    mu, K = 0.5 * n / T, 0.5 * n / G
    for _ in range(3000):
        l = mu * u + K * S; mu2, K2 = mu * (u / l).sum() / T, K * (S / l).sum() / G
        if abs(K2 / K - 1) + abs(mu2 / mu - 1) < 1e-8: break
        mu, K = mu2, K2
    pt = K * S / (mu * u + K * S)
    if kind == "real": tr = rng.random(n) < pt; json.dump(int(tr.sum()), open(CACHE / f"ntrig_{seed}.json", "w"))
    else: tr = np.zeros(n, bool); h = np.where(par >= 0)[0]; tr[rng.choice(h, min(json.load(open(CACHE / f"ntrig_{seed}.json")), len(h)), replace=False)] = True
    j = np.where(tr & (par >= 0))[0]; i = par[j]; cid = cell(E[:, 1], E[:, 2])[0]; z = np.load(CACHE / "nodes.npz"); ids = cell(z["lat"], z["lon"])[0]
    s = np.argsort(ids); f = lambda c: np.where(ids[s][np.minimum(np.searchsorted(ids[s], c), len(s) - 1)] == c, s[np.minimum(np.searchsorted(ids[s], c), len(s) - 1)], -1)
    np.savez_compressed(CACHE / f"ilinks_{kind}_{seed}.npz", a=f(cid[i]), b=f(cid[j]), t=t[j], node=f(cid), te=t)
    da = 2 * etas.RE * np.arcsin(np.linalg.norm(X[i] - X[j], axis=1) / 2); x = cid[i] != cid[j]
    print(json.dumps(dict(kind=kind, seed=seed, events=n, pairs=npairs, triggered_share=round(float(pt.mean()), 3), links=len(j), between_cells=int(x.sum()), median_km=round(float(np.median(da)), 1), q90_km=round(float(np.percentile(da[x], 90))))), flush=True)

def fit(seed, kind):
    import graph_tool.all as gt
    z = np.load(CACHE / f"ilinks_{kind}_{seed}.npz"); k = (z["t"] < etas.T1) & (z["a"] >= 0) & (z["b"] >= 0) & (z["a"] != z["b"]); e = np.c_[z["a"], z["b"]][k]
    v, inv = np.unique(e, return_inverse=True); gt.seed_rng(seed); np.random.seed(seed); g = gt.Graph(directed=False); g.add_vertex(len(v)); g.add_edge_list(inv.reshape(e.shape))
    cc, h = gt.label_components(g); s = gt.minimize_nested_blockmodel_dl(g); B = np.array([np.unique(s.project_level(l).get_state().a, return_inverse=True)[1] for l in range(len(s.levels))])
    np.savez_compressed(CACHE / f"iareas_{kind}_{seed}.npz", v=v, B=B, comp=cc.a.copy()); print(json.dumps(dict(kind=kind, seed=seed, nodes=len(v), links=len(e), components=len(h), largest=round(float(h.max() / len(v)), 3), blocks=[int(b.max() + 1) for b in B if b.max() > 0])), flush=True)

if __name__ == "__main__": (links if sys.argv[1] == "links" else fit)(int(sys.argv[2]), sys.argv[3])
