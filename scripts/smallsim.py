"""Small earthquakes near volcanoes and eruptions: what could the data show? Real earthquakes, synthetic eruptions. Design in MODEL.md.
Usage: smallsim.py prep | run SET K Q SLOW SEED N | report       (SET: 45 = M >= 4.5 from 1995, 50 = M >= 5 from 1977)"""
import json, math, pathlib, sys, time
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.spatial import cKDTree
from scipy.special import gammaln
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, jointsim as J
from coresim import CA, T
KV = [(R, t) for R in (15., 50.) for t in (7., 30., 180.)]; TRUE = 1; ST = 5; NG = T // ST; START = {45: 1995, 50: 1977}
def quakes():
    """Shallow ComCat events with u, the chance of not being an aftershock of an M >= 5.77 one."""
    import interact; interact.events() if not (CA / "m45.npy").exists() else None; Q = np.load(CA / "m45.npy"); Q = Q[(Q[:, 0] < etas.T2) & (Q[:, 3] >= 4.45)]; X = etas.xyz(np.c_[Q[:, 0], Q[:, 1:3]]); big = np.where(Q[:, 3] >= 5.767)[0]; th = json.loads((CA / "shiftfit_theta.json").read_text())["theta"]
    K, a, c, p, d2, g, q = math.exp(th[0]) * 10 ** 1.27, th[1], math.exp(th[2]), th[3], math.exp(2 * th[4]), th[5], 1 + math.exp(th[6]); tr = np.zeros(len(Q)); tree = cKDTree(X)
    for i in big:
        dm = Q[i, 3] - 5; Rm = min(300 * 10 ** (.5 * dm), 4000.0); j = np.array(tree.query_ball_point(X[i], 2 * math.sin(Rm / etas.RE / 2)), int); j = j[Q[j, 0] > Q[i, 0]]; r2 = (np.linalg.norm(X[j] - X[i], axis=1) * etas.RE) ** 2; D = d2 * 10 ** (g * dm); tr[j] += K * 10 ** (a * dm) * (q - 1) / (math.pi * D) / (1 - (1 + Rm ** 2 / D) ** (1 - q)) * (Q[j, 0] - Q[i, 0] + c) ** -p * (1 + r2 / D) ** -q
    nb = np.array([len(x) for x in tree.query_ball_point(X, 50 / etas.RE)]); bg = nb / (math.pi * 2500) / (Q[-1, 0] - Q[0, 0]) * .7; return Q, X, bg / (bg + tr)
def prep():
    Q, X, u = quakes(); C, E, vl = J.real(); vx = J.pts(vl); t = Q[:, 0] - etas.T0; print("events", len(Q), "mean u", u.mean().round(2))
    for s in (45, 50):
        ok = (Q[:, 3] >= (4.45 if s == 45 else 4.95)) & (Q[:, 3] < 5.767) & (t >= (0 if s == 50 else etas.day(1994) - etas.T0)); D = J.km(vx, X[ok]); near = D.min(0) < 300; D, tt, uu = D[:, near], t[ok][near], u[ok][near]; o = np.argsort(tt); D, tt, uu = D[:, o], tt[o], uu[o]; day = np.maximum(tt.astype(int), 0); S = np.zeros((6, T, len(vx)), np.float32); w = {R: (uu * np.exp(-D / R)).astype(np.float32) for R in (15., 50.)}; X_ = np.zeros((6, len(vx))); Z = np.zeros((T, len(vx)), np.float32); z = np.zeros(len(vx)); dc = np.exp(-1 / np.array([b for _, b in KV]))[:, None]; ptr = np.searchsorted(day, np.arange(T + 1))
        for d in range(T):
            S[:, d] = np.minimum(X_, 1); Z[d] = z; a, b = ptr[d], ptr[d + 1]
            if b > a: g = {R: w[R][:, a:b].sum(1) for R in w}; X_ += np.array([g[R] for R, _ in KV]); z = z + g[50.]
            X_ *= dc; z = z * math.exp(-1 / 730)
        d0 = int(etas.day(START[s]) - etas.T0); Z = np.minimum(Z / np.maximum(2 * Z[d0:].mean(0), 1e-3), 1); np.savez(CA / f"smallsim_{s}.npz", S=S, Z=Z, t=tt, w15=w[15.], w50=w[50.], d0=d0); print("set", s, "earthquakes near volcanoes", len(tt), "| within 30 km of one:", int((D.min(0) < 30).sum()), "| mean S", S[:, d0:].mean((1, 2)).round(3))
class Data:
    def __init__(s, st):
        z = np.load(CA / f"smallsim_{st}.npz"); s.S, s.Z, s.t, s.d0 = z["S"], z["Z"], z["t"], int(z["d0"]); s.w = {15.: z["w15"], 50.: z["w50"]}; s.C, s.E, s.vl = J.real(); s.vx = J.pts(s.vl); s.g = np.arange(s.d0 + ST // 2, T, ST); s.SG = s.S[:, s.g]; s.ZG = s.Z[s.g]; K = np.exp(-J.km(s.vx, s.vx) / J.RW); np.fill_diagonal(K, 0); s.K = K
        e = s.E.astype(int); s.N = np.bincount(e[:, 1], minlength=len(s.vx)); s.dur = [e[e[:, 1] == v, 2] for v in range(len(s.vx))]; s.rate = s.N / np.maximum(T - np.bincount(e[:, 1], np.minimum(e[:, 2], T - e[:, 0]), len(s.vx)), T / 20) / 1.4; s.long = {R: s.w[R].sum(1) / (T - s.t[0] if st == 45 else T) for R in s.w}
def simulate(D, k, slow, rng, s=2.3, w=.16):
    """Eruptions day by day. slow: rate follows the two-year local earthquake activity with this strength."""
    nv = len(D.vx); u = rng.random((T, nv)); O, W = np.zeros((T, nv), np.float32), np.zeros((T, nv), np.float32); F = np.ones((T, nv), bool); o, x = np.zeros(nv), np.zeros(nv); until = np.zeros(nv, int); ends = [[] for _ in range(T + 1)]; Et, Ev = [], []; do, dw = math.exp(-1 / J.TS), math.exp(-1 / J.TW); m = np.exp(slow * (D.Z - .5)) if slow else None
    for t in range(T):
        O[t], W[t] = np.minimum(o, 1), np.minimum(x, 1); F[t] = until <= t; r = D.rate * (1 + k * D.S[TRUE, t]) * (1 + s * O[t]) * (1 + w * W[t]) * (m[t] if slow else 1)
        for v in np.where((u[t] < 1 - np.exp(-r)) & F[t])[0]: Et.append(t); Ev.append(v); until[v] = t + D.dur[v][rng.integers(len(D.dur[v]))]; ends[min(until[v], T)].append(v); x = x + D.K[v]
        for v in ends[t]: o[v] += 1
        o = o * do; x = x * dw
    return np.array(Et), np.array(Ev), O, W, F
class Fit:
    def __init__(s, D, Et, Ev, O, W, F, a=None, b=None):
        a = D.d0 if a is None else a; b = T if b is None else b; g = (D.g >= a) & (D.g < b); i = (Et >= a) & (Et < b); t, v = Et[i], Ev[i]; s.F = F[D.g[g]] * float(ST); s.O, s.W, s.Z, s.S = O[D.g[g]], W[D.g[g]], D.ZG[g], D.SG[:, g]; s.eo, s.ew, s.ez, s.es = O[t, v], W[t, v], D.Z[t, v], D.S[:, t, v]; s.N = np.bincount(v, minlength=len(D.vx))
    def ll(s, th, k=0., i=0):
        al, be = np.exp(th[:2]); L = s.F * (1 + th[2] * s.O) * (1 + th[3] * s.W) * (1 + th[4] * s.Z); f = np.log1p(th[2] * s.eo).sum() + np.log1p(th[3] * s.ew).sum() + np.log1p(th[4] * s.ez).sum()
        B = L.sum(0)
        if k: B = B + k * (L * s.S[i]).sum(0); f += np.log1p(k * s.es[i]).sum()
        return f + (al * math.log(be) - gammaln(al) + gammaln(al + s.N) - (al + s.N) * np.log(be + B)).sum()
    def null(s):
        x = np.array([0., 7.5, 2., .2, .1]); bd = [(-4, 4), (1, 14), (-.9, 30), (-.9, 30), (-.9, 30)]
        for eps in (1e-3, 1e-4): r = minimize(lambda t: -s.ll(t), x, method="L-BFGS-B", bounds=bd, options=dict(eps=eps, maxiter=50, ftol=1e-8)); x = r.x
        s.th, s.l0 = x, -r.fun; return x
    def links(s):
        o = []
        for i in range(6): r = minimize_scalar(lambda y: -s.ll(s.th, math.exp(y) - 1, i), bounds=(-2.5, 5), method="bounded", options=dict(xatol=.03)); o.append((max(2 * (-r.fun - s.l0), 0), math.exp(r.x) - 1))
        return np.array(o)
def after(D, Et, Ev, q, rng):
    """Weighted count after eruption starts against the volcano's own average, six kernels; q adds earthquakes with the kernel TRUE."""
    i = Et >= D.d0; Et, Ev = Et[i], Ev[i]; o = []; ex = []
    if q:
        R, tau = KV[TRUE]
        for t, v in zip(Et, Ev):
            for _ in range(rng.poisson(q * D.long[R][v] * tau)): c = D.w[R][v]; j = rng.choice(len(c), p=c / c.sum()); ex.append((t, v, j, rng.exponential(tau)))
    for R, tau in KV:
        a = 0.0; e = 0.0; full = 0.0; sz = (D.w[R] ** 2).sum(1) / np.maximum(D.w[R].sum(1), 1e-9)      # mean weight of an extra earthquake
        for t, v in zip(Et, Ev): lo, hi = np.searchsorted(D.t, [t + 1, t + 8 * tau]); a += (D.w[R][v, lo:hi] * np.exp(-(D.t[lo:hi] - t) / tau)).sum(); x = D.long[R][v] * tau; e += x * (1 - math.exp(-min(8, (T - t) / tau))); full += x * sz[v] / 2
        a += sum(D.w[R][v, j] * math.exp(-dt / tau) for t, v, j, dt in ex); o.append((a - e) / full)
    return o
if __name__ == "__main__":
    if sys.argv[1] == "prep": prep()
    elif sys.argv[1] == "run":
        st = int(sys.argv[2]); k, q, slow = map(float, sys.argv[3:6]); seed, n = int(sys.argv[6]), int(sys.argv[7]); rng = np.random.default_rng([seed, st, int(k * 10), int(q * 10), int(slow * 10)]); D = Data(st); R = []; t0 = time.time(); half = int(etas.day(1998 if st == 50 else 2005) - etas.T0)
        for _ in range(n):
            e = simulate(D, k, slow, rng); F = Fit(D, *e); th = F.null(); L = F.links(); A = Fit(D, *e, None, half); A.null(); La = A.links(); i = int(La[:, 0].argmax()); g = (F.ll(A.th, La[i, 1], i) - A.ll(A.th, La[i, 1], i)) - (F.ll(A.th) - A.l0); R.append(dict(n=int((e[0] >= D.d0).sum()), th=th.tolist(), lr=L[:, 0].tolist(), k=L[:, 1].tolist(), gain=float(g), late=int((e[0] >= half).sum()), after=after(D, e[0], e[1], q, rng)))
        (CA / f"smallsim_{'_'.join(sys.argv[2:7])}.json").write_text(json.dumps(dict(case=[st, k, q, slow], R=R))); m = lambda f: np.round(np.median([f(r) for r in R], 0), 2); print(*sys.argv[2:6], "| eruptions", m(lambda r: r["n"]), "memory, neighbours, slow", m(lambda r: r["th"][2:]), "| k", m(lambda r: r["k"][TRUE]), "max LR", m(lambda r: max(r["lr"])), "forecast gain", m(lambda r: r["gain"]), "| q", m(lambda r: r["after"][TRUE]), "| s", round(time.time() - t0), flush=True)
    elif sys.argv[1] == "report":
        G = {}
        for f in sorted(CA.glob("smallsim_*_*.json")): o = json.loads(f.read_text()); G.setdefault(tuple(o["case"]), []).extend(o["R"])
        out = []
        for st in (45, 50):
            nul = G[(st, 0., 0., 0.)]; a = np.array([r["after"] for r in nul]); mu, sd = a.mean(0), a.std(0); f = lambda r: (max(r["lr"]), float(((np.array(r["after"]) - mu) / sd).max())); th = np.quantile([f(r) for r in nul], .95, 0); print("set", st, "null", len(nul), "thresholds", th.round(1), "| after: chance spread of q", sd.round(2))
            for c, R in sorted(G.items()):
                if c[0] == st: p = (np.array([f(r) for r in R]) > th).mean(0).round(2).tolist(); g = [r["gain"] for r in R]; out.append(dict(set=st, k=c[1], q=c[2], slow=c[3], earths=len(R), found_before=p[0], found_after=p[1], k_median=round(float(np.median([r["k"][TRUE] for r in R])), 2), q_median=round(float(np.median([r["after"][TRUE] - mu[TRUE] for r in R])), 2), forecast_gain=round(float(np.median(g)), 1), gain_positive=round(float(np.mean(np.array(g) > 0)), 2))); print(out[-1])
        (etas.ROOT / "results/smallsim.json").write_text(json.dumps(out, indent=1))
