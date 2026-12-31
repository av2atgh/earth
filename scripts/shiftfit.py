"""Shifting core d(t), pressure d(t).n_i, on real yearly residuals by area. Design in MODEL.md.
Usage: shiftfit.py prep | test CASE | fit CASE | chance SEED N | bound TAU SEED | report
CASE: primary, vei2, part2 (other areas), no2004, no2011, quakes, eruptions"""
import csv, json, math, pathlib, sys
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, shiftsim as S
from coresim import CA, SX, SV, tile
Y = np.arange(1977, 2026); FILE = CA / "shiftfit.npz"; CASES = ["primary", "vei2", "part2", "no2004", "no2011", "quakes", "eruptions"]
def prep():
    import decay
    C, _ = etas.setup("aux"); f = CA / "shiftfit_theta.json"; D = etas.Data(C, C, etas.T0, etas.T2)
    if not f.exists(): g = etas.at(etas.background("gear1"), D.targ); f.write_text(json.dumps(decay.fit(decay.Model("base"), D, g, g)))
    fitd = json.loads(f.read_text()); th = np.array(fitd["theta"]); c, p, q = math.exp(th[2]), th[3], 1 + math.exp(th[6]); print("ETAS triggered share", round(fitd["triggered"], 3))
    E = []; V = {r["Volcano_Number"]: (float(r["Latitude"]), float(r["Longitude"])) for r in csv.DictReader(open(etas.RAW / "volcano/volcanoes.csv", encoding="utf-8-sig", newline=""))}
    for r in csv.DictReader(open(etas.RAW / "volcano/eruptions.csv", encoding="utf-8-sig", newline="")):
        if not r["Activity_Type"].startswith("Confirmed") or not r["StartDateYear"] or r["StartDateMonth"] in ("", "0") or r["Volcano_Number"] not in V: continue
        y = int(float(r["StartDateYear"]))
        if 1977 <= y < 2026 and float(r["StartDateDayUncertainty"] or 0) <= 45: E.append((y, *V[r["Volcano_Number"]], float(r["ExplosivityIndexMax"] or -1)))
    E = np.array(E); T = C[(C[:, 0] >= etas.T0) & (C[:, 0] < etas.T2)]; eds = np.array([etas.day(y) for y in range(1977, 2027)]); ty = np.searchsorted(eds, T[:, 0], "right") - 1
    # expected aftershocks of each trigger per year, and 100 points that stand for their spread in space
    kap = math.exp(th[0]) * 10 ** (th[1] * (C[:, 4] - 5)); x = np.maximum(eds[:-1] - C[:, :1], etas.LAG); e = eds[1:] - C[:, :1]; W = kap[:, None] * np.where(e > x, etas.Data.omori(x, np.maximum(e, x), c, p), 0)
    k = np.arange(100); Dm = math.exp(2 * th[4]) * 10 ** (th[5] * (C[:, 4] - 5)); F = 1 - (1 + etas.reach(C[:, 4]) ** 2 / Dm) ** (1 - q); r = np.sqrt(Dm[:, None] * ((1 - (k + .5) / 100 * F[:, None]) ** (1 / (1 - q)) - 1)) / etas.RE; az = 2.399963 * k
    X = etas.xyz(C); la, lo = np.radians(C[:, 1]), np.radians(C[:, 2]); no = np.c_[-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)]; ea = np.c_[-np.sin(lo), np.cos(lo), 0 * lo]; Q = X[:, None] * np.cos(r)[..., None] + (no[:, None] * np.cos(az)[None, :, None] + ea[:, None] * np.sin(az)[None, :, None]) * np.sin(r)[..., None]
    out = {}; P = np.r_[etas.xyz(T), etas.xyz(E)]; nT = len(T)
    ll = lambda x, n: tile(np.degrees(np.arcsin(np.clip(x[:, 2], -1, 1))), np.degrees(np.arctan2(x[:, 1], x[:, 0])), n)
    for part in (1, 2):
        rot = (lambda x: x) if part == 1 else (lambda x: x[:, [1, 2, 0]]); ids, inv = np.unique(ll(rot(P), 24), return_inverse=True); A = len(ids); n = np.array([np.bincount(inv, P[:, j], A) for j in range(3)]).T; n /= np.linalg.norm(n, axis=1)[:, None]
        N = np.zeros((49, A)); np.add.at(N, (ty, inv[:nT]), 1); V1, V2 = np.zeros((49, A)), np.zeros((49, A)); yy = E[:, 0].astype(int) - 1977; np.add.at(V1, (yy, inv[nT:]), 1); b = E[:, 3] >= 2; np.add.at(V2, (yy[b], inv[nT:][b]), 1)
        fl = Q.reshape(-1, 3); t = ll(rot(fl), 24); ix = np.minimum(np.searchsorted(ids, t), A - 1); miss = ids[ix] != t; ix[miss] = cKDTree(n).query(fl[miss])[1]; AF = np.zeros((49, A)); ix = ix.reshape(len(C), 100)
        for y in range(49): AF[y] = np.bincount(ix.ravel(), np.repeat(W[:, y] / 100, 100), A)
        out |= {f"N{part}": N, f"A{part}": AF, f"V{part}": V1, f"W{part}": V2, f"n{part}": n, f"b{part}": np.unique(ll(rot(n), 6), return_inverse=True)[1]}; print("partition", part, "areas", A, "blocks", out[f"b{part}"].max() + 1, "| quakes", N.sum(), "aftershocks expected", AF.sum().round(), "eruptions", V1.sum(), V2.sum())
    np.savez(FILE, **out)
def data(case):
    z = np.load(FILE); p = 2 if case == "part2" else 1; keep = ~np.isin(Y, {"no2004": [2004, 2005], "no2011": [2011, 2012]}.get(case, [])); return [z[f"N{p}"][keep], z[f"A{p}"][keep], z[("W" if case == "vei2" else "V") + str(p)][keep], z[f"n{p}"], z[f"b{p}"], Y[keep]]
def setyears(y): S.NY = len(y); S.DT = np.abs(y[:, None] - y[None]).astype(float); S.KK = np.array([np.exp(-S.DT / t) for t in S.TAUS])
def parts(case, given=None):
    """Per block and year: score U and information M for d, quakes and eruptions."""
    N, A, V, n, b, y = given or data(case); setyears(y); G = b.max() + 1; out = []
    for X, B in ((N, A), (V, 0 * V)):
        r = X - B; m = r.mean(0); s = math.sqrt(max(((r - m) ** 2 - np.maximum(m, 0) - B).sum() / len(y) / (m ** 2).sum(), 0)); m, w = S.usual(X, B, s); r = r - m; q = np.maximum(m, .3 / len(y)); f = (w * q).mean(0); c = n - f @ n / f.sum(); U, M = np.zeros((G, len(y), 3)), np.zeros((G, len(y), 3, 3)); np.add.at(U, b, np.einsum("ti,ij->itj", w * r, c)); np.add.at(M, b, np.einsum("ti,ij,ik->itjk", w * q, c, c)); out += [U, M, s]
    return out, y
def series(P, sh=None):
    """Yearly estimate of the shift from each series, with its noise; blocks moved in time by sh."""
    L = P[0].shape[1]; Z, W = [], np.zeros((6 * L, 6 * L))
    for k, (U, M) in enumerate(((P[0], P[1]), (P[3], P[4]))):
        if sh is not None: ix = (np.arange(L)[None] + sh[:, None]) % L; g = np.arange(len(U))[:, None]; U, M = U[g, ix], M[g, ix]
        I = np.linalg.inv(M.sum(0)); Z.append(np.einsum("tij,tj->ti", I, U.sum(0)).ravel())
        for t in range(L): a = 3 * (k * L + t); W[a:a + 3, a:a + 3] = I[t]
    return np.concatenate(Z), W
def cov(v, W, y, shift):
    """Noise (scaled), a free constant offset per series and direction, and the shift."""
    L = len(y); sc = np.repeat([math.exp(v[0]), math.exp(v[1])], 3 * L); K = W * np.sqrt(np.outer(sc, sc)) + np.kron(np.kron(np.eye(2), np.ones((L, L))), np.eye(3))
    if shift: l = np.array(v[2:4]); K += np.kron(np.kron(np.outer(l, l), np.exp(-np.abs(y[:, None] - y[None]) / math.exp(v[4]))), np.eye(3))
    return K
def ll(v, z, W, y, shift, ix=None):
    K = cov(v, W, y, shift); K, z = (K, z) if ix is None else (K[np.ix_(ix, ix)], z[ix])
    c = np.linalg.cholesky(K); x = np.linalg.solve(c, z); return -(x @ x) / 2 - np.log(np.diag(c)).sum()
def fit(z, W, y, ix=None, quick=False):
    f = lambda v, s: -ll(v, z, W, y, s, ix); bd = [(-2, 3)] * 2; a = minimize(f, [0, 0], args=(False,), method="L-BFGS-B", bounds=bd); st = ([.08, .08, .7], [.08, -.08, 2.2]) if quick else ([.08, .08, .7], [.08, -.08, .7], [.08, .08, 2.2], [.08, -.08, 2.2], [.03, .15, 1.5], [.1, .02, -.5])
    b = min((minimize(f, np.r_[a.x, s], args=(True,), method="L-BFGS-B", bounds=bd + [(0, 1), (-1, 1), (-.7, 3)]) for s in st), key=lambda r: r.fun); return a.x, b.x, 2 * (a.fun - b.fun)
def cv(z, W, y, quick=False):
    o = []
    for f in range(7): k = ~np.isin(y, Y[f * 7:f * 7 + 7]); ix = np.where(np.tile(np.repeat(k, 3), 2))[0]; a, b, _ = fit(z, W, y, ix, quick); o.append((ll(b, z, W, y, True) - ll(b, z, W, y, True, ix)) - (ll(a, z, W, y, False) - ll(a, z, W, y, False, ix)))
    return o
if __name__ == "__main__":
    m = sys.argv[1]
    if m == "prep": prep()
    elif m == "test":
        case = sys.argv[2]; N, A, V, n, b, y = data(case); setyears(y); rng = np.random.default_rng(20261231); BU, _ = S.scores(N, A, SX, n, b); BV, _ = S.scores(V, 0 * V, SV, n, b)
        if case in ("quakes", "eruptions"): S.TH = np.array([0.0 if case == "quakes" else np.pi / 2])
        r = S.test(BU, BV, rng, 1999); o = dict(case=case, p_shift=round(r[0], 4), best_tau_ratio=r[1], p_global_counts=round(r[2], 4)); (CA / f"shiftfit_test_{case}.json").write_text(json.dumps(o)); print(json.dumps(o))
    elif m == "fit":
        case = sys.argv[2]; P, y = parts(case); z, W = series(P); a, b, LR = fit(z, W, y); c = cv(z, W, y); L = len(y); K = cov(b, W, y, True); kd = np.kron(np.kron(b[2:4][None], np.exp(-np.abs(y[:, None] - y[None]) / math.exp(b[4]))), np.eye(3)); d = kd @ np.linalg.solve(K, z); sd = np.sqrt(np.maximum(1 - np.einsum("ij,ji->i", kd, np.linalg.solve(K, kd.T)), 0))
        o = dict(case=case, local_noise=[round(P[2], 2), round(P[5], 2)], noise_scale=np.round(np.exp(b[:2]), 2).tolist(), g=round(b[2], 3), h=round(b[3], 3), tau=round(math.exp(b[4]), 1), LR=round(LR, 2), cv=np.round(c, 2).tolist(), cv_total=round(sum(c), 2), years=y.tolist(), d=np.round(d.reshape(L, 3), 3).tolist(), d_sd=np.round(sd.reshape(L, 3), 3).tolist()); (CA / f"shiftfit_fit_{case}.json").write_text(json.dumps(o)); print(json.dumps({k: v for k, v in o.items() if k not in ("years", "d", "d_sd")}), flush=True)
    elif m == "chance":                                                                       # LR (and gain on left-out years) when blocks are moved in time
        seed, M = int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed); P, y = parts("primary"); R = []
        for k in range(M): z, W = series(P, rng.integers(0, len(y), len(P[0]))); R.append([fit(z, W, y, quick=True)[2], sum(cv(z, W, y, True)) if k % 4 == 0 else None])
        (CA / f"shiftfit_chance_{seed}.json").write_text(json.dumps(R)); print("chance LR 50/90/95", np.round(np.quantile([r[0] for r in R], [.5, .9, .95]), 1), flush=True)
    elif m == "bound":                                                                        # same strength in both (g = h): Earths with the real rates and aftershocks, own estimate each
        tau = float(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3])); D = data("primary"); N, A, V, n, b, y = D; real, _ = parts("primary"); s = real[2]; mq, mv = np.maximum(S.usual(N, A, s)[0], 0), V.mean(0); gr = np.r_[0, np.linspace(.01, .4, 27)]; Lc, L1 = (np.linalg.cholesky(np.exp(-S.DT / t) + 1e-9 * np.eye(49)) for t in (tau, 1.0))
        def est(P): z, W = series(P); a = minimize(lambda v: -ll(v, z, W, y, False), [0, 0], method="L-BFGS-B", bounds=[(-2, 3)] * 2).x; return gr[int(np.argmax([ll([*a, g, g, math.log(tau)], z, W, y, True) for g in gr]))]
        o = dict(tau=tau, real=float(est(real)), above={})
        for g in (0, .04, .08, .12, .16, .2, .25):
            R = []
            for _ in range(100): p = g * (Lc @ rng.normal(size=(49, 3))) @ n.T - g * g / 2; R.append(est(parts("", [rng.poisson(mq * np.exp(p + s * (L1 @ rng.normal(size=N.shape)) - s * s / 2) + A).astype(float), A, rng.poisson(mv * np.exp(p)).astype(float), n, b, y])[0]))
            o["above"][str(g)] = [round(float((np.array(R) > o["real"]).mean()), 2), round(float(np.median(R)), 3)]
        (CA / f"shiftfit_bound_{tau:g}.json").write_text(json.dumps(o)); print(json.dumps(o), flush=True)
    else: assert m == "report", m
    if m == "report":
        o = {k: {f.stem.split(f"_{k}_")[1]: json.loads(f.read_text()) for f in sorted(CA.glob(f"shiftfit_{k}_*.json"))} for k in ("test", "fit", "chance", "bound")}; (etas.ROOT / "results/shiftfit.json").write_text(json.dumps(o, indent=1)); print("saved")
