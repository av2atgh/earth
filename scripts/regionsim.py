"""Joint model with a hidden regional activity level shared by earthquakes and eruptions. Design in MODEL.md, second version.
Usage: regionsim.py run K Q S W SHARED ALIGNED SEED N | report       (ALIGNED 0: the true regions are not those of the fit)"""
import json, math, pathlib, sys, time
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import gammaln
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, jointsim as J
from coresim import CA, T, tile
NB = 98; BIN = np.arange(T) * NB // T; DAYS = np.bincount(BIN).astype(float); EDGE = np.r_[np.searchsorted(BIN, np.arange(NB)), T]; TB = (np.arange(NB) + .5) * 49 / NB; DTB = np.abs(TB[:, None] - TB[None]); RANK = 40
KV = [(1., 30.), (1., 365.), (1., 1825.), (3., 365.)]; QV = [(30., 30.), (30., 365.), (100., 30.), (100., 365.)]
def region(x, aligned=True):
    x = x if aligned else x[:, [1, 2, 0]]; return tile(np.degrees(np.arcsin(np.clip(x[:, 2], -1, 1))), np.degrees(np.arctan2(x[:, 1], x[:, 0])))
def terms(Qt, Qx, Qm, Et, Ev, Ed, vx, before=(), quiet=0):
    """Q, O, W (capped at 1) at each eruption, and their integrals by half-year and volcano over free days. before: (start, end, volcano) of eruptions begun before day 0. quiet: days after an end in which the catalogue lists no new start."""
    nv = len(vx); D = J.km(vx, Qx); w = np.stack([np.exp(-D / (r * J.L_(Qm))) for r, _ in KV]); Wv = np.exp(-J.km(vx, vx) / J.RW); np.fill_diagonal(Wv, 0); free = np.ones((T, nv)); nk = len(KV)
    for t, v, d in zip(Et, Ev, Ed): free[t + 1:min(t + d + quiet, T) + 1, v] = 0
    I = np.zeros((4 + 4 * nk, NB, nv)); at = np.zeros((len(Et), nk + 2)); qd = [[] for _ in range(T)]; ed = [[] for _ in range(T)]; en = [[] for _ in range(T + 1)]; dc = np.array([math.exp(-1 / b) for _, b in KV])[:, None]; do, dw = math.exp(-1 / J.TS), math.exp(-1 / J.TW); X, o, x = np.zeros((nk, nv)), np.zeros(nv), np.zeros(nv)
    for t, e, v in before:
        if e + quiet >= 0: free[max(t + 1, 0):min(e + quiet, T) + 1, v] = 0
        if e >= 0: en[min(e, T)].append(v)
        else: o[v] += math.exp(e / J.TS)
    for a, t in enumerate(Qt): qd[t].append(a)
    for a, t in enumerate(Et): ed[t].append(a); en[min(t + Ed[a], T)].append(Ev[a])
    for t in range(T):
        c, O, W, f, b = np.minimum(X, 1), np.minimum(o, 1), np.minimum(x, 1), free[t], BIN[t]
        for a in ed[t]: v = Ev[a]; at[a, :nk] = c[:, v]; at[a, nk], at[a, nk + 1] = O[v], W[v]
        fo, fw = f * O, f * W; fow = fo * W; I[0, b] += f; I[1, b] += fo; I[2, b] += fw; I[3, b] += fow; I[4:4 + nk, b] += c * f; I[4 + nk:4 + 2 * nk, b] += c * fo; I[4 + 2 * nk:4 + 3 * nk, b] += c * fw; I[4 + 3 * nk:, b] += c * fow
        if qd[t]: X += w[:, :, qd[t]].sum(2)
        for a in ed[t]: x = x + Wv[Ev[a]]
        for v in en[t]: o[v] += 1
        X *= dc; o = o * do; x = x * dw
    return at, I
def quake_terms(Qt, Qx, pb, Et, Ev, Ve, vx, bx, m, rb, nr, G=None):
    """For each q variant: pb x E at each earthquake, and the integral of E by region and half-year."""
    i = Ve >= 2 if Ve.dtype != bool else Ve; te, ve = Et[i], Ev[i]; D = J.km(vx, Qx); near = [np.where(D[v] < 1000)[0] for v in range(len(vx))]; a = np.concatenate([near[v] for v in ve]); e = np.repeat(np.arange(len(ve)), [len(near[v]) for v in ve]); dt = Qt[a] - te[e]; g = dt > 0; a, e, dt = a[g], e[g], dt[g]; d = D[ve[e], a]; out = []; B = J.km(vx, bx) if G is None else None; G0 = G
    for R, tau in QV:
        S = pb * np.bincount(a, np.exp(-dt / tau - d / R), len(Qt)); G = G0[R] if G0 else np.array([np.bincount(rb[rb >= 0], (np.exp(-B[v] / R) * m)[rb >= 0], nr) for v in range(len(vx))]); lo = np.maximum(EDGE[:-1][None], te[:, None] + 1) - te[:, None]; hi = EDGE[1:][None] - te[:, None]; tm = np.where(hi > lo, (np.exp(-lo / tau) - np.exp(-np.maximum(hi, lo) / tau)) / (1 - math.exp(-1 / tau)), 0); out.append((S, np.einsum("er,eb->rb", G[ve], tm)))
    return out
class Fit:
    """Units: volcanoes (gamma base rate) and one earthquake unit per region (free base rate). All units of a region share Z."""
    def __init__(s, at, I, Et, Ev, Qt, pb, qr, qt, base, rv, nr):
        nv = len(rv); s.at, s.I, s.qt, s.nv, s.nr, s.base, s.qok = at, I, qt, nv, nr, base, qr >= 0; s.r = np.r_[rv, np.arange(nr)]; s.c = np.zeros((nr, NB)); np.add.at(s.c, (rv[Ev], BIN[Et]), 1); ok = s.qok; s.cq = np.zeros((nr, NB)); s.g = 1.0; np.add.at(s.cq, (qr[ok], BIN[Qt[ok]]), pb[ok]); s.N = np.r_[np.bincount(Ev, minlength=nv), np.bincount(qr[ok], pb[ok], nr)]; s.x = np.zeros((nr, RANK)); s.S = np.zeros((nr, len(s.r))); s.S[s.r, np.arange(len(s.r))] = 1; mu = np.bincount(s.r).max(); s.pad = np.full((nr, mu), len(s.r)); cn = np.zeros(nr, int)
        for u, j in enumerate(s.r): s.pad[j, cn[j]] = u; cn[j] += 1
    def loglik(s, th, k=0., ik=0, q=0., iq=0, shared=True):
        al, be, sg, ta = np.exp(th[[0, 1, 4, 5]]); a, w = th[2], th[3]; I, n = s.I, len(KV); L = I[0] + a * I[1] + w * I[2] + a * w * I[3]; f = np.log1p(a * s.at[:, n]).sum() + np.log1p(w * s.at[:, n + 1]).sum()
        if k: L = L + k * (I[4 + ik] + a * I[4 + n + ik] + w * I[4 + 2 * n + ik] + a * w * I[4 + 3 * n + ik]); f += np.log1p(k * s.at[:, ik]).sum()
        Lq = s.base
        if q: Lq = Lq + q * s.qt[iq][1]; f += np.log1p(q * s.qt[iq][0][s.qok]).sum()
        Lam = np.r_[L.T, Lq]; A = np.r_[np.full(s.nv, al), np.zeros(s.nr)] + s.N; b = np.r_[np.full(s.nv, be), np.full(s.nr, 1e-9)]; nv = s.nv; f += s.nv * (al * math.log(be) - gammaln(al)) + gammaln(A[:nv]).sum()
        if not shared: return f - (A * np.log(b + Lam.sum(1))).sum()
        ev, U = np.linalg.eigh(np.exp(-DTB / ta)); P = U[:, -RANK:] * np.sqrt(np.maximum(ev[-RANK:], 0)) * sg; x = s.x.copy(); E = np.eye(RANK); PP = (P[:, :, None] * P[:, None]).reshape(NB, -1); c = s.c + s.g * s.cq; ld = np.r_[np.ones(s.nv), np.full(s.nr, s.g)][:, None]
        def val(x): Z = np.clip(x @ P.T, -30, 30); return (c * Z).sum(1) - s.S @ (A * np.log(b + (Lam * np.exp(Z[s.r] * ld)).sum(1))) - (x * x).sum(1) / 2
        v = val(x)
        for it in range(25):
            M = Lam * np.exp((x @ P.T)[s.r] * ld); rho = A / (b + M.sum(1)); M = M * rho[:, None] * ld; g1 = M @ P; d = s.S @ (M * ld); g = c @ P - s.S @ g1 - x; h = g1 / np.sqrt(np.maximum(A, 1e-9))[:, None]; H = E + (d @ PP).reshape(s.nr, RANK, RANK); t = np.vstack([h, np.zeros(RANK)])[s.pad]; H = H - t.transpose(0, 2, 1) @ t
            dx = np.linalg.solve(H, g[..., None])[..., 0]; st = np.ones(s.nr); nx = x + dx; nvl = val(nx)
            for _ in range(8):
                bad = nvl < v - 1e-9
                if not bad.any(): break
                st[bad] /= 2; nx = x + st[:, None] * dx; nvl = val(nx)
            done = np.abs(nvl - v).max() < 1e-4; x, v = nx, nvl
            if done: break
        s.x = x; return f + v.sum() - np.linalg.slogdet(H)[1].sum() / 2
    def null(s):
        bd = [(-3, 4), (4, 14), (-.9, 30), (-.9, 30), (math.log(.03), .7), (math.log(.3), math.log(15))]; f = lambda t: -s.loglik(t); x = np.array([0., 7., .1, .1, -1.2, .7])
        for eps in (1e-3, 1e-4): r = minimize(f, x, method="L-BFGS-B", bounds=bd, options=dict(eps=eps, maxiter=60, ftol=1e-7)); x = r.x
        g = lambda t: -s.loglik(np.r_[t, 0, 0], shared=False); r0 = minimize(g, x[:4], method="L-BFGS-B", bounds=bd[:4]); s.th, s.l0 = x, -r.fun; return x, 2 * (r0.fun - r.fun)
    def links(s):
        o = []
        for i in range(len(KV)): r = minimize_scalar(lambda y: -s.loglik(s.th, k=math.exp(y) - 1, ik=i), bounds=(-2.5, 3.5), method="bounded", options=dict(xatol=.03)); o.append((max(-2 * (r.fun + s.l0), 0), math.exp(r.x) - 1))
        for i in range(len(QV)): lo = -.95 / max(s.qt[i][0].max(), 1); r = minimize_scalar(lambda y: -s.loglik(s.th, q=math.exp(y) - 1, iq=i), bounds=(math.log1p(lo), 3.5), method="bounded", options=dict(xatol=.03)); o.append((max(-2 * (r.fun + s.l0), 0), math.exp(r.x) - 1))
        return np.array(o)
def make(Qt, Qx, Qm, pb, Et, Ev, Ed, Ve, vx, bx, m, aligned=True):
    ids, rv = np.unique(region(vx, aligned), return_inverse=True); nr = len(ids)
    def loc(x): t = region(x, aligned); i = np.minimum(np.searchsorted(ids, t), nr - 1); return np.where(ids[i] == t, i, -1)
    rb, qr = loc(bx), loc(Qx); base = np.bincount(rb[rb >= 0], minlength=nr)[:, None] * m * DAYS[None]; return Fit(*terms(Qt, Qx, Qm, Et, Ev, Ed, vx), Et, Ev, Qt, pb, qr, quake_terms(Qt, Qx, pb, Et, Ev, Ve, vx, bx, m, rb, nr), base + 1e-12, rv, nr)
if __name__ == "__main__":
    if sys.argv[1] == "run":
        k, q, s, w, sh, al = map(float, sys.argv[2:8]); seed, n = int(sys.argv[8]), int(sys.argv[9]); rng = np.random.default_rng([seed] + [int(1000 * abs(x)) for x in (k, q, s, w, sh, al)]); C, E, vl = J.real(); E = E.astype(float); vx = J.pts(vl); bx = etas.xyz(C); ev = E[:, 1].astype(int); N = np.bincount(ev, minlength=len(vx)); busy = np.bincount(ev, np.minimum(E[:, 2], T - E[:, 0]), len(vx)); G = (C, E, vx, N, np.maximum(T - busy, T / 20), bx); R = []; t0 = time.time(); ts = 0
        for _ in range(n):
            t1 = time.time(); Q, Er, m = J.simulate(k, q, s, w, sh, rng, G); Qt = np.array([a[0] for a in Q]); Qx = np.array([a[1] for a in Q]); Qm = np.array([a[2] for a in Q]); Er = np.array(Er); Et = np.clip(Er[:, 0] + np.round(rng.uniform(-1, 1, len(Er)) * Er[:, 4]), 0, T - 1).astype(int); pb = J.background_share(Qt, Qx, Qm, bx, m); F = make(Qt, Qx, Qm, pb, Et, *(Er[:, i].astype(int) for i in (1, 2, 3)), vx, bx, m, al > 0); ts += time.time() - t1; th, LR = F.null(); o = F.links(); R.append(dict(th=th.tolist(), LRz=LR, lr=o[:, 0].tolist(), est=o[:, 1].tolist()))
        (CA / f"regionsim_{'_'.join(sys.argv[2:9])}.json").write_text(json.dumps(dict(case=[k, q, s, w, sh, al], R=R))); md = lambda f: np.round(np.median([f(r) for r in R], 0), 2)
        print(*sys.argv[2:8], "| memory, neighbours", md(lambda r: r["th"][2:4]), "| regional size", md(lambda r: math.exp(r["th"][4])), "time", md(lambda r: math.exp(r["th"][5])), "LR", md(lambda r: r["LRz"]), "| k, q", md(lambda r: [r["est"][1], r["est"][5]]), "| max LR", md(lambda r: [max(r["lr"][:4]), max(r["lr"][4:])]), "| s", round(ts), round(time.time() - t0), flush=True)
    elif sys.argv[1] == "report":
        F = {}
        for f in sorted(CA.glob("regionsim_*.json")): o = json.loads(f.read_text()); F.setdefault(tuple(o["case"]), []).extend(o["R"])
        st = lambda r: [max(r["lr"][:4]), max(r["lr"][4:]), r["LRz"]]; nul = np.array([st(r) for r in F[(0., 0., 0., 0., 0., 1.)]]); th = np.quantile(nul, .95, 0); out = []; print("thresholds k, q, regional", th.round(1), "from", len(nul))
        for key, R in sorted(F.items()): p = (np.array([st(r) for r in R]) > th).mean(0).round(2).tolist(); med = lambda f: round(float(np.median([f(r) for r in R])), 2); out.append(dict(zip(("k", "q", "own", "neighbours", "shared", "aligned"), key), earths=len(R), found=dict(zip(("k", "q", "regional"), p)), median=dict(k=med(lambda r: r["est"][1]), q=med(lambda r: r["est"][5]), own=med(lambda r: r["th"][2]), neighbours=med(lambda r: r["th"][3]), regional=med(lambda r: math.exp(r["th"][4]))))); print(key, len(R), "found k, q, regional", p, "median", out[-1]["median"])
        (etas.ROOT / "results/regionsim.json").write_text(json.dumps(dict(thresholds=th.round(2).tolist(), cases=out), indent=1))
