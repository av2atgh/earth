"""Synthetic Earth with a core that shifts as a point: pressure on area i is d(t).n_i. Design in MODEL.md.
Usage: shiftsim.py areas | run TAU G H K GLOBAL WIDE SEED [R] | report
GLOBAL: strength of a same-sign core. WIDE: 1 = local noise shared inside 30 degree tiles, 2 = same, tiles not aligned with the blocks.
Set BLOCK=30 to shift 30 degree blocks in the chance level (default 15)."""
import csv, json, math, os, pathlib, sys, time
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas
from coresim import CA, T, YR, BR, TAUA, WA, SX, TX, SV, TV, tile
NY = 49; TAUS = (1., 3., 10., 30.); TH = np.arange(8) * np.pi / 8; NS = 199; BLOCK = os.environ.get("BLOCK", "15"); FILE = CA / "shiftsim_areas.npz"
def events():
    C, _ = etas.setup("aux"); C = C[(C[:, 0] >= etas.T0) & (C[:, 0] < etas.T2)]; vol = {r["Volcano_Number"]: (float(r["Latitude"]), float(r["Longitude"])) for r in csv.DictReader(open(etas.RAW / "volcano/volcanoes.csv", encoding="utf-8-sig", newline=""))}; E = []
    for r in csv.DictReader(open(etas.RAW / "volcano/eruptions.csv", encoding="utf-8-sig", newline="")):
        if not r["Activity_Type"].startswith("Confirmed") or not r["StartDateYear"]: continue
        y = int(float(r["StartDateYear"])); u = float(r["StartDateDayUncertainty"] or 0)
        if 1977 <= y < 2026 and u <= 45 and r["StartDateMonth"] not in ("", "0") and r["Volcano_Number"] in vol: E.append((y, *vol[r["Volcano_Number"]]))
    return C, np.array(E)
def areas():
    C, E = events(); P = np.r_[C[:, 1:3], E[:, 1:3]]; a = tile(P[:, 0], P[:, 1]); ids, inv = np.unique(a, return_inverse=True); q = len(C); A = len(ids)
    x = etas.xyz(np.c_[np.zeros(len(P)), P]); n = np.array([np.bincount(inv, x[:, j], A) for j in range(3)]).T; n /= np.linalg.norm(n, axis=1)[:, None]; la = np.degrees(np.arcsin(n[:, 2])); lo = np.degrees(np.arctan2(n[:, 1], n[:, 0]))
    np.savez(FILE, nq=np.bincount(inv[:q], minlength=A), ne=np.bincount(inv[q:], minlength=A), n=n, block=np.unique(tile(la, lo, 12), return_inverse=True)[1], wide=np.unique(tile(la, lo, 6), return_inverse=True)[1])
    z = np.load(FILE); print("areas", A, "blocks", z["block"].max() + 1, "wide tiles", z["wide"].max() + 1, "events", z["nq"].sum(), z["ne"].sum(), "| part of a shift left in global counts (rms over directions): quakes", *[round(float(np.linalg.norm(z[k] @ n / z[k].sum()) / math.sqrt(1)), 2) for k in ("nq", "ne")])
def simulate(tau, g, h, k, glob, wide, R, rng):
    z = np.load(FILE); m = z["nq"] / T * (1 - BR); nv = z["ne"] / T; A = len(m); dirs = z["n"]; x = dirs[:, [1, 2, 0]]; w = z["wide"] if wide < 2 else np.unique(tile(np.degrees(np.arcsin(x[:, 2])), np.degrees(np.arctan2(x[:, 1], x[:, 0])), 6), return_inverse=True)[1]; nw = w.max() + 1; yr = np.minimum((np.arange(T) / YR).astype(int), NY - 1); NQ, NE, AF = (np.zeros((NY, R, A), np.float32) for _ in range(3)); D = np.zeros((NY, R, 3)); st = 10
    dr = (lambda: rng.normal(size=(R, nw))[:, w]) if wide else (lambda: rng.normal(size=(R, A)))
    ou = lambda s, sd, ta, e: s * math.exp(-st / ta) + sd * math.sqrt(1 - math.exp(-2 * st / ta)) * e; d = rng.normal(size=(R, 3)); c = rng.normal(size=(R, 1)); X, V = dr() * SX, dr() * SV; S = np.zeros((3, R, A)); L = np.zeros((R, A)); dec = np.exp(-1 / TAUA)[:, None, None]
    for t in range(T):
        if t % st == 0:
            d = ou(d, 1, tau * YR, rng.normal(size=d.shape)); c = ou(c, 1, tau * YR, rng.normal(size=c.shape)); X = ou(X, SX, TX, dr()); V = ou(V, SV, TV, dr()); P = d @ dirs.T
            bq = m * np.exp(g * P - g * g / 2 + glob * c - glob ** 2 / 2 + X - SX ** 2 / 2); bv = nv * np.exp(h * P - h * h / 2 + glob * c - glob ** 2 / 2 + V - SV ** 2 / 2)
        a = S.sum(0); q = rng.poisson(bq + a); e = rng.poisson(bv * (1 + k * L)); i = yr[t]; NQ[i] += q; NE[i] += e; AF[i] += a; D[i] += d; S *= dec; L *= math.exp(-1 / YR); r, j = np.nonzero(q)
        if len(r):
            mag = np.minimum(5.77 + rng.exponential(1 / math.log(10), len(r)), 9.0); pr = 10 ** (0.65 * (mag - 5.77)) / 2.72
            for b in range(3): np.add.at(S[b], (r, j), BR * pr * WA[b] * (1 / dec[b, 0, 0] - 1) * dec[b, 0, 0])
            big = mag >= 7; np.maximum.at(L, (r[big], j[big]), 1.0)
    return NQ, AF, NE, D / np.bincount(yr)[:, None, None]
DT = np.abs(np.arange(NY)[:, None] - np.arange(NY)[None]); KK = np.array([np.exp(-DT / t) for t in TAUS])
def usual(N, A, s):
    """Usual rate of each area: mean with the same weights as the score, so that no constant offset is left."""
    m = (N - A).mean(0)
    for _ in range(30): q = np.maximum(m, .3 / len(N)); w = q / (q + A + (q * s) ** 2); m = (w * (N - A)).sum(0) / w.sum(0)
    return m, w
def scores(N, A, s, n, block):
    """Block x year x 4: the shift score (3) and the global-count score (1). Also the information on d per year."""
    m, w = usual(N, A, s); r = N - A - m; m = np.maximum(m, .3 / NY); f = (w * m).mean(0); c = n - f @ n / f.sum(); B = np.zeros((block.max() + 1, NY, 4)); np.add.at(B, block, np.einsum("ti,ij->itj", w * r, np.c_[c, np.ones(len(n))])); return B, np.einsum("ti,ij,ik->tjk", w * m, c, c)
def power(U, V):
    """U, V: (..., year, comp). Quadratic form for each tau and each ratio of strengths."""
    a, b, x = (np.einsum("...ti,kts,...si->...k", p, KK, q, optimize=True) for p, q in ((U, U), (V, V), (U, V))); return a[..., None] * np.cos(TH) ** 2 + b[..., None] * np.sin(TH) ** 2 + 2 * x[..., None] * np.cos(TH) * np.sin(TH)
def test(BU, BV, rng, ns=NS):
    """p value and best (tau, ratio), for the shift and for global counts. Blocks are shifted in time independently."""
    G = len(BU); sh = np.r_[np.zeros((1, G), int), rng.integers(0, NY, (ns, G))]; ix = (np.arange(NY)[None, None] + sh[:, :, None]) % NY; U = np.zeros((ns + 1, NY, 4)); V = U.copy()
    for b in range(G): U += BU[b][ix[:, b]]; V += BV[b][ix[:, b]]
    out = []
    for cs in (slice(0, 3), slice(3, 4)):
        su, sv = (np.sqrt((x[1:, :, cs] ** 2).mean()) for x in (U, V)); Q = power(U[..., cs] / su, V[..., cs] / sv); z = (Q - Q[1:].mean(0)) / Q[1:].std(0); mx = z.reshape(ns + 1, -1).max(1); j = np.unravel_index(z[0].argmax(), z[0].shape); out += [float((mx >= mx[0]).mean()), [TAUS[j[0]], round(float(np.degrees(TH[j[1]])), 1)]]
    return out
def recover(U, V, MU, MV, g, h, tau):
    """Best estimate of d(t) with strengths known; correlation with the truth is computed by the caller."""
    P = np.kron(np.linalg.inv(np.exp(-DT / tau)), np.eye(3))
    for t in range(NY): P[3 * t:3 * t + 3, 3 * t:3 * t + 3] += g * g * MU[t] + h * h * MV[t]
    return np.linalg.solve(P, (g * U + h * V).ravel()).reshape(NY, 3)
if __name__ == "__main__":
    if sys.argv[1] == "areas": areas()
    elif sys.argv[1] == "run":
        t0 = time.time(); tau, g, h, k, gl, wi = map(float, sys.argv[2:8]); seed = int(sys.argv[8]); R = int(sys.argv[9]) if len(sys.argv) > 9 else 100; rng = np.random.default_rng([seed, *[int(1000 * abs(x)) + (x < 0) for x in (tau, g, h, k, gl, wi)]]); z = dict(np.load(FILE)); z["block"] = z["wide" if BLOCK == "30" else "block"]; NQ, AF, NE, D = simulate(tau, g, h, k, gl, wi, R, rng); t1 = time.time(); res = []; rec = []
        for j in range(R):
            BU, MU = scores(NQ[:, j].astype(float), AF[:, j].astype(float), SX, z["n"], z["block"]); BV, MV = scores(NE[:, j].astype(float), np.zeros_like(NE[:, j], float), SV, z["n"], z["block"]); res.append(test(BU, BV, rng))
            if g or h: e = recover(BU.sum(0)[:, :3], BV.sum(0)[:, :3], MU, MV, g, h, tau); rec.append(float(np.corrcoef((e - e.mean(0)).ravel(), (D[:, j] - D[:, j].mean(0)).ravel())[0, 1]))
        o = dict(tau=tau, g=g, h=h, k=k, glob=gl, wide=wi, seed=seed, block=int(BLOCK), res=res, rec=rec); (CA / f"shiftsim_{'_'.join(sys.argv[2:9])}{'_b30' if BLOCK == '30' else ''}.json").write_text(json.dumps(o)); p = np.array([[r[0], r[2]] for r in res]); print("block", BLOCK, *sys.argv[2:8], "| found shift, global:", *(p <= .05).mean(0).round(2), "| recovery", round(float(np.mean(rec)), 2) if rec else "-", "| events", round(float(NQ.sum() / R)), round(float(NE.sum() / R)), "| s", round(t1 - t0), round(time.time() - t1), flush=True)
    elif sys.argv[1] == "report":
        G = {}
        for f in CA.glob("shiftsim_*_*.json"): o = json.load(open(f)); o.setdefault("block", 15); e = G.setdefault(tuple(o[a] for a in ("block", "tau", "g", "h", "k", "glob", "wide")), [[], []]); e[0] += o["res"]; e[1] += o["rec"]
        out = []
        for key, (r, c) in sorted(G.items()): p = np.array([[x[0], x[2]] for x in r]); out.append(dict(zip(("block_degrees", "tau", "g", "h", "local_link", "global_core", "wide_noise"), key), earths=len(r), found_shift=round(float((p[:, 0] <= .05).mean()), 3), found_global_counts=round(float((p[:, 1] <= .05).mean()), 3), recovery=round(float(np.mean(c)), 2) if c else None)); print(list(out[-1].values()))
        (etas.ROOT / "results/shiftsim.json").write_text(json.dumps(out, indent=1))
