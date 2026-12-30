"""Do area borders found before 2014 matter for interactions in 2014-2025?

For each new link a-b (different cells) draw surrogate cells b' at the same distance from a (within 20% or
30 km), in proportion to their 2014-2025 activity. Excess = share of real links inside one area minus the share of
surrogates inside one area. Borders that only cut space give zero. Intervals resample test years.
"""
import json, pathlib, sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas
C = etas.CACHE; z = np.load(C / "nodes.npz"); X = etas.xyz(np.c_[z["lat"], z["lat"], z["lon"]]); n = len(X); rng = np.random.default_rng(5); RE = etas.RE
def iarea(kind, s):
    f = np.load(C / f"iareas_{kind}_{s}.npz"); B = np.full((len(f["B"]), n), -1); B[:, f["v"]] = f["B"]; return B
def radius(b, use):
    r = []
    for k in np.unique(b[use]):
        x = X[use & (b == k)]; c = x.sum(0); c /= np.linalg.norm(c); r.append(np.sqrt((np.arccos(np.clip(x @ c, -1, 1)) ** 2).mean()) * RE)
    return r
P = {"interactions": [iarea("real", s) for s in (1, 2, 3)], "shuffled times": [iarea("shuffled", s) for s in (1, 2, 3)], "distance only": [np.load(C / f"areas_{k}.npz")["B"] for k in ("150_1", "200_1", "300_1")]}
known = np.all([np.all([B[0] >= 0 for B in v], 0) for v in P.values()], 0); print("cells in every partition", known.sum())
L = np.load(C / "ilinks_real_1.npz"); k = (L["t"] >= etas.T1) & (L["a"] >= 0) & (L["b"] >= 0) & (L["a"] != L["b"]); a, b, yr = L["a"][k], L["b"][k], ((L["t"][k] - etas.T1) / 365.25).astype(int).clip(0, 12)
ok = known[a] & known[b]; print("test links", len(a), "usable", ok.sum()); a, b, yr = a[ok], b[ok], yr[ok]
act = np.bincount(L["node"][(L["te"] >= etas.T1) & (L["node"] >= 0)], minlength=n) * known; T = cKDTree(X); d = 2 * RE * np.arcsin(np.linalg.norm(X[a] - X[b], axis=1) / 2); NS = 20; sur = np.full((len(a), NS), -1)
for i in range(len(a)):
    w = max(30, 0.2 * d[i]); q = np.array(T.query_ball_point(X[a[i]], 2 * np.sin((d[i] + w) / RE / 2))); x = 2 * RE * np.arcsin(np.linalg.norm(X[q] - X[a[i]], axis=1) / 2); q = q[(x >= d[i] - w) & (q != a[i]) & (act[q] > 0)]
    if len(q) > 1: sur[i] = rng.choice(q, NS, p=act[q] / act[q].sum())
g = sur[:, 0] >= 0; a, b, yr, sur, d = a[g], b[g], yr[g], sur[g], d[g]; print("with surrogates", len(a), "median km", round(float(np.median(d)), 1)); bands = {"all": d > 0, ">100 km": d > 100}
out = []
def score(b0):
    x = (b0[a] == b0[b]).astype(float); y = (b0[a][:, None] == b0[sur]).mean(1); return x, y
boot = rng.integers(0, yr.max() + 1, (1000, yr.max() + 1))
for N in (600, 170, 56, 22):
    ref = P["interactions"][0]; ref = ref[np.argmin(abs(np.log((ref.max(1) + 1) / N)))]; N1 = len(np.unique(ref[known])); V = [cKDTree(X[rng.choice(np.where(known)[0], N1, replace=False)]).query(X)[1] for _ in range(5)]
    for name, parts in {**{k: [B[np.argmin(abs(np.log((B.max(1) + 1) / N)))] for B in v] for k, v in P.items()}, "plain tiling": V}.items():
        r = dict(areas=[len(np.unique(p[known])) for p in parts], partition=name); S = [score(p) for p in parts]
        for lab, m in bands.items():
            x = np.mean([s[0] for s in S], 0)[m]; y = np.mean([s[1] for s in S], 0)[m]; s = np.bincount(yr[m], x - y, yr.max() + 1); c = np.bincount(yr[m], minlength=yr.max() + 1)
            bt = s[boot].sum(1) / c[boot].sum(1); r[lab] = dict(inside=round(float(x.mean()), 3), surrogate=round(float(y.mean()), 3), excess=round(float((x - y).mean()), 3), ci=[round(float(v), 3) for v in np.percentile(bt, [2.5, 97.5])], n=int(m.sum()))
        rr = radius(parts[0], known); r["median_radius_km"] = round(float(np.median(rr))); r["share_wider_2000km"] = round(float(np.mean(np.array(rr) > 2000)), 2); out.append(r); print(json.dumps(r), flush=True)
(etas.ROOT / "results/interact_test.json").write_text(json.dumps(out, indent=1))
