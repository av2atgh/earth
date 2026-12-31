"""Synthetic Earth where earthquakes and eruptions change each other's rates. Design in MODEL.md, joint model.
Usage: jointsim.py run K Q S W SHARED SEED N | report"""
import csv, json, math, pathlib, sys, time
import numpy as np
from datetime import date
from scipy.optimize import minimize
from scipy.spatial import cKDTree
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas
from coresim import CA, T, BR, TAUA, WA, tile
RHO = (1., 3.); TQ = (30., 365., 1825.); RE_ = (30., 100.); TE = (30., 365.); VMIN = (2, 3); KQ = [(a, b) for a in RHO for b in TQ]; KE = [(c, a, b) for c in VMIN for a in RE_ for b in TE]; TS, RW, TW = 365., 100., 365.; SIG = 20.; TRUE_Q, TRUE_E = KQ.index((1., 365.)), KE.index((2, 30., 365.))
CACHE_ = {}; TZ = 730.; GQ = 1.0
L_ = lambda m: 10 ** (0.59 * m - 2.44)
km = lambda a, b: 2 * etas.RE * np.arcsin(np.clip(np.sqrt(np.maximum(2 - 2 * a @ b.T, 0)) / 2, 0, 1))
def real():
    C, _ = etas.setup("aux"); C = C[(C[:, 0] >= etas.T0) & (C[:, 0] < etas.T2)]; V = {r["Volcano_Number"]: (float(r["Latitude"]), float(r["Longitude"])) for r in csv.DictReader(open(etas.RAW / "volcano/volcanoes.csv", encoding="utf-8-sig", newline=""))}; E = []; o0 = date(1977, 1, 1).toordinal(); num = lambda x: int(float(x)) if x else 0
    for r in csv.DictReader(open(etas.RAW / "volcano/eruptions.csv", encoding="utf-8-sig", newline="")):
        if not r["Activity_Type"].startswith("Confirmed") or not r["StartDateYear"] or r["StartDateMonth"] in ("", "0") or r["Volcano_Number"] not in V: continue
        y, u = num(r["StartDateYear"]), float(r["StartDateDayUncertainty"] or 0)
        if not 1977 <= y < 2026 or u > 45: continue
        t = date(y, num(r["StartDateMonth"]), max(num(r["StartDateDay"]), 1)).toordinal() - o0
        e = date(num(r["EndDateYear"]), num(r["EndDateMonth"]), max(num(r["EndDateDay"]), 1)).toordinal() - o0 if r["EndDateYear"] and num(r["EndDateMonth"]) else (t + 30 if r["EndDateYear"] else T)
        E.append((t, r["Volcano_Number"], max(e - t, 1), num(r["ExplosivityIndexMax"]), u))
    E.sort(); ids = sorted({e[1] for e in E}); ix = {v: i for i, v in enumerate(ids)}; return C, np.array([(e[0], ix[e[1]], e[2], e[3], e[4]) for e in E]), np.array([V[v] for v in ids])
def pts(ll): return etas.xyz(np.c_[np.zeros(len(ll)), ll])
def exposures(Qt, Qx, Qm, Et, Ev, Ed, vx, back=False):
    """Terms Q (6 variants), O, W at each eruption (each capped at 1), and integrals over the days when the volcano is not erupting:
    I[0:6] Q, I[6:12] QO, I[12:18] QW, I[18:24] QOW, then O, W, OW, days. back: time reversed for Q only."""
    nv = len(vx); D = km(vx, Qx); w = np.stack([np.exp(-D / (r * L_(Qm))) for r in RHO]); Wv = np.exp(-km(vx, vx) / RW); np.fill_diagonal(Wv, 0); free = np.ones((T, nv))
    for t, v, d in zip(Et, Ev, Ed): free[t + 1:min(t + d, T) + 1, v] = 0
    qd = [[] for _ in range(T)]; ed = [[] for _ in range(T)]; en = [[] for _ in range(T + 1)]; at = np.zeros((len(Et), 8)); I = np.zeros((28, nv)); rq = np.array([a == 3. for a, _ in KQ], int); dc = np.array([math.exp(-1 / b) for _, b in KQ])[:, None]; do, dw = math.exp(-1 / TS), math.exp(-1 / TW)
    for a, t in enumerate(Qt): qd[t].append(a)
    for a, t in enumerate(Et): ed[t].append(a); en[min(t + Ed[a], T)].append(Ev[a])
    OO, WW = np.zeros((T, nv)), np.zeros((T, nv)); o, x = np.zeros(nv), np.zeros(nv)
    for t in range(T):
        OO[t], WW[t] = np.minimum(o, 1), np.minimum(x, 1)
        for a in ed[t]: x = x + Wv[Ev[a]]
        for v in en[t]: o[v] += 1
        o = o * do; x = x * dw
    at[:, 6], at[:, 7] = OO[Et, Ev], WW[Et, Ev]; I[24], I[25], I[26], I[27] = (OO * free).sum(0), (WW * free).sum(0), (OO * WW * free).sum(0), free.sum(0); X = np.zeros((6, nv))
    for t in (range(T - 1, -1, -1) if back else range(T)):
        c = np.minimum(X, 1)
        for a in ed[t]: at[a, :6] = c[:, Ev[a]]
        c = c * free[t]; I[:6] += c; g = c * OO[t]; I[6:12] += g; I[12:18] += c * WW[t]; I[18:24] += g * WW[t]
        if qd[t]: X += w[:, :, qd[t]].sum(2)[rq]
        X *= dc
    return at, I
def fitV(at, I, Ev):
    """2 log likelihood ratio and estimate of k for each variant, with own memory and neighbours in the null. Rates: product of (1 + link x term)."""
    n = np.bincount(Ev, minlength=I.shape[1]); ok = n > 0; n = n[ok]; I = I[:, ok]; O, W = at[:, 6], at[:, 7]
    def nll(p, i):
        k, s, w = (0., *p) if i is None else p; Q = 0 * O if i is None else at[:, i]; IQ, IQO, IQW, IQOW = (0, 0, 0, 0) if i is None else I[[i, i + 6, i + 12, i + 18]]; B = I[27] + s * I[24] + w * I[25] + s * w * I[26] + k * (IQ + s * IQO + w * IQW + s * w * IQOW); r = n / B
        g = [r @ (IQ + s * IQO + w * IQW + s * w * IQOW) - (Q / (1 + k * Q)).sum()] if i is not None else []; g += [r @ (I[24] + w * I[26] + k * (IQO + w * IQOW)) - (O / (1 + s * O)).sum(), r @ (I[25] + s * I[26] + k * (IQW + s * IQOW)) - (W / (1 + w * W)).sum()]
        return n @ np.log(B) - np.log1p(k * Q).sum() - np.log1p(s * O).sum() - np.log1p(w * W).sum(), np.array(g)
    r0 = minimize(nll, [0., 0.], args=(None,), jac=True, method="L-BFGS-B", bounds=[(-.95, 200)] * 2); o = [min((minimize(nll, np.r_[a, r0.x], args=(i,), jac=True, method="L-BFGS-B", bounds=[(-.95, 500)] + [(-.95, 200)] * 2) for a in (0., 2.)), key=lambda r: r.fun) for i in range(6)]
    return np.array([2 * (r0.fun - r.fun) for r in o]), np.array([r.x[0] for r in o]), r0.x
def fitQ(Qt, Qx, pb, Et, Ev, Evei, vx, bx, m, back=False):
    """Same for q: earthquakes with probability pb of being background. m: usual rate per day of each background point bx."""
    out = []; D = km(vx, Qx); near = [np.where(D[v] < 20 * RE_[1])[0] for v in range(len(vx))]
    if "near" not in CACHE_: B = km(vx, bx); CACHE_["near"] = {R: np.exp(-B / R).sum(1) for R in RE_}
    for c in VMIN:
        i = Evei >= c; te, ve = Et[i], Ev[i]; J = np.concatenate([near[v] for v in ve]); K = np.repeat(np.arange(len(ve)), [len(near[v]) for v in ve]); dt = (Qt[J] - te[K]) * (-1 if back else 1); g = dt > 0; J, K, dt = J[g], K[g], dt[g]; d = D[ve[K], J]; left = te if back else T - 1 - te
        for R in RE_:
            for tau in TE:
                a = pb * np.bincount(J, np.exp(-dt / tau - d / R), len(Qt)); a = a[a > 1e-9]; A = float((CACHE_["near"][R][ve] * m * (1 - np.exp(-left / tau)) / (math.exp(1 / tau) - 1)).sum())
                f = lambda q: (-np.log1p(q[0] * a).sum() + q[0] * A, np.array([-(a / (1 + q[0] * a)).sum() + A])); r = minimize(f, [0.], jac=True, method="L-BFGS-B", bounds=[(-.95 / max(a.max(initial=0), 1), 500)]); out.append((-2 * r.fun, r.x[0], A))
    return np.array(out).T
def simulate(k, q, s, w, shared, rng, G):
    C, E, vx, N, free, bx = G; nv = len(vx); m = (1 - BR) * len(C) / T / len(bx); nr = N / free; Dv = km(vx, bx); gr = np.exp(-Dv / 30.); gs = gr.sum(1); Wv = np.exp(-km(vx, vx) / RW); np.fill_diagonal(Wv, 0)
    # shared slow local change of both kinds of event, on 7.5 degree areas
    lt = lambda x: tile(np.degrees(np.arcsin(np.clip(x[:, 2], -1, 1))), np.degrees(np.arctan2(x[:, 1], x[:, 0]))); ids, inv = np.unique(np.r_[lt(vx), lt(bx)], return_inverse=True); av, ab = inv[:nv], inv[nv:]; st = 30; ns = T // st + 1; Z = np.zeros((ns, len(ids)))
    if shared:
        Z[0] = rng.normal(size=len(ids)); a = math.exp(-st / TZ)
        for i in range(1, ns): Z[i] = a * Z[i - 1] + math.sqrt(1 - a * a) * rng.normal(size=len(ids))
        Z = np.exp(shared * Z - shared ** 2 / 2)
    else: Z += 1
    Zq = Z if GQ == 1 else Z ** GQ / (Z ** GQ).mean()
    due = [[] for _ in range(T)]; Q, Er = [], []; stQ, stO, stW = np.zeros(nv), np.zeros(nv), np.zeros(nv); until = np.zeros(nv, int); ends = [[] for _ in range(T + 1)]; dq, ds, dw = (math.exp(-1 / x) for x in (365., TS, TW)); jit = lambda x, r: (lambda y: y / np.linalg.norm(y))(x + r / etas.RE * rng.normal(size=3)); u01 = rng.random((T, nv)); bk = [rng.integers(0, len(bx), c) for c in rng.poisson(m * len(bx) * Zq.max(), T)]; mx = Zq.max(); own = [np.where(E[:, 1] == v)[0] for v in range(nv)]
    for t in range(T):
        z = Z[t // st]; rate = nr * z[av] * (1 + k * np.minimum(stQ, 1)) * (1 + s * np.minimum(stO, 1)) * (1 + w * np.minimum(stW, 1)); hit = np.where((u01[t] < 1 - np.exp(-rate)) & (until <= t))[0]
        new = [jit(bx[j], SIG) for j in bk[t] if rng.random() * mx < Zq[t // st, ab[j]]] + due[t]
        for x in new:
            M = min(5.77 + rng.exponential(1 / math.log(10)), 9.0); Q.append((t, x, M)); d = 2 * etas.RE * np.arcsin(np.minimum(np.linalg.norm(vx - x, axis=1) / 2, 1)); stQ += np.exp(-d / L_(M))
            for _ in range(rng.poisson(BR * 10 ** (.65 * (M - 5.77)) / 2.72)):
                y = t + 1 + int(rng.exponential(TAUA[rng.choice(3, p=WA)]))
                if y < T: due[y].append(jit(x, L_(M) / 2 + 5))
        for v in hit:
            e = E[own[v][rng.integers(len(own[v]))]]; Er.append((t, v, int(e[2]), int(e[3]), e[4])); until[v] = t + int(e[2]); ends[min(until[v], T)].append(v); stW += Wv[v]
            if q > 0 and e[3] >= 2:
                for _ in range(rng.poisson(q * m * gs[v] * 365)):
                    y = t + 1 + int(rng.exponential(365.))
                    if y < T: due[y].append(jit(bx[rng.choice(len(bx), p=gr[v] / gs[v])], SIG))
        for v in ends[t]: stO[v] += 1
        stQ *= dq; stO *= ds; stW *= dw
    return Q, Er, m
def background_share(Qt, Qx, Qm, bx, m):
    """Probability that each earthquake is not an aftershock, with the true aftershock parameters."""
    tb, tq = cKDTree(bx), cKDTree(Qx); g = lambda d2, s: np.exp(-d2 / 2 / s ** 2) / (2 * math.pi * s ** 2); u = np.zeros(len(Qt)); tr = u.copy(); nb = tb.query_ball_point(Qx, 100 / etas.RE); nq = tq.query_ball_point(Qx, 600 / etas.RE)
    for j in range(len(Qt)):
        i = np.array(nb[j], int); u[j] = m * g(((bx[i] - Qx[j]) ** 2).sum(1) * etas.RE ** 2, SIG).sum(); i = np.array(nq[j], int); i = i[Qt[i] < Qt[j]]
        if len(i): dt = Qt[j] - Qt[i] - 1; tr[j] = (BR * 10 ** (.65 * (Qm[i] - 5.77)) / 2.72 * (WA / TAUA * np.exp(-dt[:, None] / TAUA)).sum(1) * g(((Qx[i] - Qx[j]) ** 2).sum(1) * etas.RE ** 2, L_(Qm[i]) / 2 + 5)).sum()
    return u / np.maximum(u + tr, 1e-30)
if __name__ == "__main__":
    if sys.argv[1] == "run":
        k, q, s, w, sh = map(float, sys.argv[2:7]); seed, n = int(sys.argv[7]), int(sys.argv[8]); rng = np.random.default_rng([seed] + [int(1000 * abs(x)) for x in (k, q, s, w, sh)]); C, E, vl = real(); E = E.astype(float); vx = pts(vl); bx = etas.xyz(C); N = np.bincount(E[:, 1].astype(int), minlength=len(vx)); busy = np.bincount(E[:, 1].astype(int), np.minimum(E[:, 2], T - E[:, 0]), len(vx)); G = (C, E, vx, N, np.maximum(T - busy, T / 20), bx); R = []; t0 = time.time()
        for _ in range(n):
            Q, Er, m = simulate(k, q, s, w, sh, rng, G); Qt = np.array([a[0] for a in Q]); Qx = np.array([a[1] for a in Q]); Qm = np.array([a[2] for a in Q]); Er = np.array(Er); u = Er[:, 4]; Et = np.clip(Er[:, 0] + np.round(rng.uniform(-1, 1, len(u)) * u), 0, T - 1).astype(int); Ev, Ed, Ve = Er[:, 1].astype(int), Er[:, 2].astype(int), Er[:, 3].astype(int)
            f, ke, sw = fitV(*exposures(Qt, Qx, Qm, Et, Ev, Ed, vx), Ev); at, I = exposures(Qt, Qx, Qm, Et, Ev, Ed, vx, True); b = fitV(at, I, Ev)[0]; pb = background_share(Qt, Qx, Qm, bx, m); a1 = fitQ(Qt, Qx, pb, Et, Ev, Ve, vx, bx, m); a2 = fitQ(Qt, Qx, pb, Et, Ev, Ve, vx, bx, m, True)
            R.append(dict(nq=len(Qt), ne=len(Et), kf=f.tolist(), kb=b.tolist(), k=float(ke[TRUE_Q]), sw=sw.tolist(), qf=a1[0].tolist(), qb=a2[0].tolist(), q=float(a1[1][TRUE_E]), Aq=float(a1[2][TRUE_E]), Ak=float((I[TRUE_Q] * N / G[4]).sum())))
        (CA / f"jointsim_{'_'.join(sys.argv[2:8])}.json").write_text(json.dumps(dict(k=k, q=q, s=s, w=w, shared=sh, R=R))); g = lambda a: round(float(np.median([r[a] for r in R])), 2)
        print(*sys.argv[2:7], "| events", g("nq"), g("ne"), "| median k, q", g("k"), g("q"), "own, neighbours", np.round(np.median([r["sw"] for r in R], 0), 2), "| usual events exposed: eruptions", g("Ak"), "quakes", g("Aq"), "| s", round(time.time() - t0), flush=True)
    elif sys.argv[1] == "report":
        F = {}
        for f in sorted(CA.glob("jointsim_*.json")): o = json.loads(f.read_text()); F.setdefault(tuple(o[a] for a in ("k", "q", "s", "w", "shared")), []).extend(o["R"])
        st = lambda r: np.array([max(r["kf"]), max(r["kf"]) - max(r["kb"]), max(r["qf"]), max(r["qf"]) - max(r["qb"])]); nul = np.array([st(r) for r in F[(0., 0., 0., 0., 0.)]]); th = np.quantile(nul, .95, 0); out = []; print("thresholds", th.round(1), "from", len(nul))
        for key, R in sorted(F.items()): p = (np.array([st(r) for r in R]) > th).mean(0).round(2).tolist(); out.append(dict(zip(("k", "q", "own", "neighbours", "shared"), key), earths=len(R), found=dict(zip(("k", "k_directional", "q", "q_directional"), p)), median_k=round(float(np.median([r["k"] for r in R])), 2), median_q=round(float(np.median([r["q"] for r in R])), 2), exposed_eruptions=round(float(np.mean([r["Ak"] for r in R])), 1), exposed_quakes=round(float(np.mean([r["Aq"] for r in R])), 1))); print(key, len(R), p, out[-1]["median_k"], out[-1]["median_q"])
        (etas.ROOT / "results/jointsim.json").write_text(json.dumps(dict(thresholds=th.round(2).tolist(), cases=out), indent=1))
