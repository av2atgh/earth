"""New seismic nodes: where and when do 50 km cells become active for the first time?

Shallow ComCat M >= 5 from 1973. A new node is a cell with its first event in the window.
Rule: a new node appears at displacement r from an existing node, chosen uniformly, with a step
kernel f(r) learned by EM on 2004-2013 (nodes known in 2003), plus a uniform part. Scored on 2014-2025
against GEAR1, both normalised over the cells still empty at the start of the window.
Timing: share of new nodes near and within 1 year after a CMT Mw >= 7 event, against 1000 shifts of the large events in time.
"""
import json, math, pathlib, sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas
from interact import cell, NR, W
RE = etas.RE; rng = np.random.default_rng(2); chord = lambda km: 2 * np.sin(np.asarray(km) / RE / 2)
C, U = etas.load(); U = U[U[:, 0] < etas.T2]; cid = cell(U[:, 1], U[:, 2])[0]
# every cell of the grid
G = []
for i in range(NR):
    c = 90 - (i + 0.5) * 180 / NR; n = max(int(round(2 * math.pi * RE * math.cos(math.radians(c)) / W)), 1); G.append(np.c_[np.full(n, i * 10000) + np.arange(n), np.full(n, c), (np.arange(n) + 0.5) / n * 360 - 180])
G = np.concatenate(G); ids = G[:, 0].astype(int); XG = etas.xyz(np.c_[G[:, 0], G[:, 1:]]); idx = np.searchsorted(ids, cid); assert (ids[idx] == cid).all()
first = np.full(len(G), np.inf); np.minimum.at(first, idx, U[:, 0]); fe = np.full(len(G), -1); o = np.argsort(U[:, 0]); u, k = np.unique(idx[o], return_index=True); fe[u] = o[k]
H = np.load(etas.CACHE / "gear1_5p767.npy"); la = np.clip(((90 - G[:, 1]) / 0.1).astype(int), 2, 1797); lo = ((G[:, 2] + 180) / 0.1).astype(int); hw = [(a, b) for a in (-2, 0, 2) for b in (-2, 0, 2)]
gear = np.mean([H[la + a, (lo + np.round(b / np.maximum(np.cos(np.radians(G[:, 1])), 0.05)).astype(int)) % 3600] for a, b in hw], 0)
EDGE = [0, 60, 85, 120, 170, 250, 400, 700, 1200, 2500]; out = {}

def window(t0, t1):
    old = first < t0; new = (first >= t0) & (first < t1); empty = ~old; T = cKDTree(XG[old]); ce = np.where(empty)[0]
    cum = np.stack([T.query_ball_point(XG[ce], chord(r), return_length=True, workers=3) for r in EDGE[1:]], 1); F = np.c_[np.diff(np.c_[np.zeros(len(ce)), cum], axis=1), np.ones(len(ce))].astype(float)
    return old, new, ce, F, F[new[ce]], T.query(XG[ce])[0]
def em(F, Fn):
    f = np.full(F.shape[1], 1.0); f[-1] = 1e-3; S = F.sum(0)
    for _ in range(3000): r = Fn * f; r /= r.sum(1, keepdims=True); f = r.sum(0) / np.maximum(S, 1e-9)
    return f, r.sum(0) / len(Fn)
A = window(etas.day(2004), etas.T1); f, share = em(A[3], A[4]); B = window(etas.T1, etas.T2); old, new, ce, F, Fn, dn = B
lam = F @ f; p = lam / lam.sum(); g = gear[ce] / gear[ce].sum(); near = np.exp(-0) ; m = new[ce]; N = len(ce)
near = (F[:, 0] > 0).astype(float); dk = 2 * RE * np.arcsin(np.minimum(dn, 2) / 2); bits = lambda q: np.log2(q[m] * N)
def ci(x): b = x[rng.integers(0, len(x), (4000, len(x)))].mean(1); return [round(float(v), 2) for v in np.percentile(b, [2.5, 97.5])]
mix = {w: w * p + (1 - w) * g for w in (0.25, 0.5, 0.75)}
gA = gear[A[2]] / gear[A[2]].sum(); lA = A[3] @ f; lA /= lA.sum(); mA = A[1][A[2]]; w = max(np.linspace(0, 1, 21), key=lambda w: np.log(w * lA[mA] + (1 - w) * gA[mA]).sum())
q = w * p + (1 - w) * g; d = dk[m]
out["cells"] = dict(old=int(old.sum()), new=int(m.sum()), grid=len(G)); ev = U[(U[:, 0] >= etas.T1)]; out["share_of_events_that_open_a_cell"] = round(float(m.sum() / len(ev)), 3)
out["distance_to_nearest_old_km"] = dict(median=round(float(np.median(d))), within_85=round(float((d < 85).mean()), 3), within_170=round(float((d < 170).mean()), 3), beyond_500=round(float((d > 500).mean()), 3), all_empty_cells_median=round(float(np.median(dk))), all_empty_within_85=round(float((dk < 85).mean()), 3))
out["kernel"] = dict(edges_km=EDGE, per_cell=[float("%.2g" % v) for v in f], share=[round(float(v), 3) for v in share])
out["bits_over_uniform"] = {"growth rule": [round(float(bits(p).mean()), 2), ci(bits(p))], "GEAR1": [round(float(bits(g).mean()), 2), ci(bits(g))], "growth minus GEAR1": [round(float((bits(p) - bits(g)).mean()), 2), ci(bits(p) - bits(g))], f"mixture, weight {w:.2f} from 2004-2013, minus GEAR1": [round(float((bits(q) - bits(g)).mean()), 2), ci(bits(q) - bits(g))]}
# new nodes per year and per 1000 events
yr = lambda t: np.array([sum(x >= etas.day(y) for y in range(1974, 2026)) for x in t]) + 1973; y = yr(first[np.isfinite(first)]); ey = np.bincount(yr(U[:, 0]) - 1973, minlength=53); ny = np.bincount(y - 1973, minlength=53)
out["new_per_100_events"] = {f"{a}-{a+9}": round(float(100 * ny[a-1973:a-1963].sum() / ey[a-1973:a-1963].sum()), 1) for a in range(1976, 2026, 10)}
# timing against large events, window 2014-2025
L = C[(C[:, 4] >= 6.9999) & (C[:, 3] <= 70) & (C[:, 0] >= etas.T1 - 365) & (C[:, 0] < etas.T2)]; e = U[fe[np.where(new)[0]]]; ot = U[(U[:, 0] >= etas.T1) & (first[idx] < etas.T1)]
R = 3 * 10 ** (0.5 * L[:, 4] - 1.85); YL = etas.xyz(L); span = etas.T2 - etas.T1 + 365
def near_large(E): return np.linalg.norm(etas.xyz(E)[:, None] - YL[None], axis=2) < chord(np.maximum(R, 100))
def hit(M, t, s): dt = t[:, None] - (etas.T1 - 365 + (L[:, 0] - etas.T1 + 365 + s) % span)[None]; return (M & (dt > -0.01) & (dt < 365)).any(1).mean()
for n, E in (("new nodes", e), ("events in old nodes", ot)):
    M = near_large(E); o0 = hit(M, E[:, 0], 0.0); nul = np.array([hit(M, E[:, 0], s) for s in rng.uniform(400, span - 400, 1000 if n == "new nodes" else 200)])
    out["after_large, " + n] = dict(n=len(E), observed=round(float(o0), 3), shifted_mean=round(float(nul.mean()), 3), shifted_97p5=round(float(np.percentile(nul, 97.5)), 3), p=round(float((1 + (nul >= o0).sum()) / (len(nul) + 1)), 4))
big = L[L[:, 0] >= etas.T1]; bi = np.searchsorted(ids, cell(big[:, 1], big[:, 2])[0]); out["large_events_in_cells_empty_before"] = [int((first[bi] >= big[:, 0] - 1).sum()), len(big)]
big_d = 2 * RE * np.arcsin(cKDTree(XG[old]).query(etas.xyz(big))[0] / 2); out["large_events_km_from_node_known_in_2013"] = dict(median=round(float(np.median(big_d))), max=round(float(big_d.max())), within_85=round(float((big_d < 85).mean()), 3))
(etas.ROOT / "results/growth.json").write_text(json.dumps(out, indent=1)); [print(k, json.dumps(v)) for k, v in out.items()]
