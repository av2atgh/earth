"""Hidden core in yearly counts of earthquakes (3 types) and eruptions (2 types). Design in CORE_TEST.md.
Usage: corefit.py prep | check | fit VMIN | cv VMIN | boot VMIN SEED N       (VMIN: -1 all eruptions, 2 for VEI >= 2)"""
import csv, json, math, pathlib, re, sys
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas
CA = etas.CACHE; Y = np.arange(1977, 2026); n = len(Y); DT = np.abs(Y[:, None] - Y[None]).astype(float); NAMES = ["EQ subduction", "EQ ocean ridge", "EQ continent", "ER subduction", "ER other"]
SER = np.repeat(np.arange(5), n); ISE = SER < 3
def prep():
    import decay
    C, _ = etas.setup("aux"); L = [re.match(r".*?\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s.*?\b(SUB|OSR|OTF|CTF|CRB|CCB|OCB)\b", l) for l in open(etas.RAW / "plates/PB2002_steps.dat.txt")]
    L = [(float(m[1]), float(m[2]), float(m[3]), float(m[4]), m[5]) for m in L if m]; print("steps read", len(L)); P = []; K = []
    for a, b, c, d, k in L:                                                      # points along each step
        A, B = etas.xyz(np.array([[0, b, a], [0, d, c]])); w = np.linspace(0, 1, 6)[:, None]; q = A * (1 - w) + B * w; P.append(q / np.linalg.norm(q, axis=1)[:, None]); K += [dict(SUB=0, OCB=0, OSR=1, OTF=1).get(k, 2)] * 6
    typ = np.array(K)[cKDTree(np.concatenate(P)).query(etas.xyz(C))[1]]; D = etas.Data(C, C, etas.T0, etas.T2); g = etas.at(etas.background("gear1"), D.targ); r = decay.fit(decay.Model("base"), D, g, g); th = np.array(r["theta"]); c, p = math.exp(th[2]), th[3]; print("ETAS, CMT triggers: p", round(p, 3), "a", round(th[1], 3), "triggered", round(r["triggered"], 3), "targets", r["n"])
    kap = math.exp(th[0]) * 10 ** (th[1] * (C[:, 4] - 5)); N = np.zeros((3, n)); A = np.zeros((3, n))
    for i, y in enumerate(Y):
        a, b = etas.day(y), etas.day(y + 1); x = np.maximum(a - C[:, 0], etas.LAG); e = b - C[:, 0]; v = kap * np.where(e > x, etas.Data.omori(x, np.maximum(e, x), c, p), 0)
        for j in range(3): A[j, i] = v[typ == j].sum(); N[j, i] = ((typ == j) & (C[:, 0] >= a) & (C[:, 0] < b)).sum()
    S = {r["Volcano_Number"]: r["Tectonic_Setting"] for r in csv.DictReader(open(etas.RAW / "volcano/volcanoes.csv", encoding="utf-8-sig", newline=""))}; V = {-1: np.zeros((2, n)), 2: np.zeros((2, n))}
    for r_ in csv.DictReader(open(etas.RAW / "volcano/eruptions.csv", encoding="utf-8-sig", newline="")):
        if not r_["Activity_Type"].startswith("Confirmed") or not r_["StartDateYear"] or r_["StartDateMonth"] in ("", "0"): continue
        y = int(float(r_["StartDateYear"])); s = S.get(r_["Volcano_Number"], "")
        if 1977 <= y < 2026 and float(r_["StartDateDayUncertainty"] or 0) <= 45 and s:
            for m in V: V[m][0 if s.startswith("Subd") else 1, y - 1977] += float(r_["ExplosivityIndexMax"] or -1) >= m
    np.savez(CA / "corefit.npz", N=N, A=A, V1=V[-1], V2=V[2]); print("earthquakes by type", N.sum(1), "expected aftershocks", A.sum(1).round(), "eruptions", V[-1].sum(1), V[2].sum(1))
def series(vmin):
    z = np.load(CA / "corefit.npz"); N, A, V = z["N"], z["A"], z["V1" if vmin < 0 else "V2"]; B = (N - A).mean(1); return np.r_[((N - A) / B[:, None] - 1).ravel(), (V / V.mean(1)[:, None] - 1).ravel()], np.r_[((A + B[:, None]) / B[:, None] ** 2).ravel(), np.repeat(1 / V.mean(1), n)]
K5 = np.tile(DT, (5, 5)); OWN = SER[:, None] == SER[None]; SAME = ISE[:, None] == ISE[None]; EE = OWN & ISE[:, None]; VV = OWN & ~ISE[:, None]; J = OWN * 1.0
def cov(v, model, w, grad=False):
    aE, aV, tE, tV = np.exp(v[:4]); k1, k2 = np.exp(-K5 / tE), np.exp(-K5 / tV); S1, S2 = aE ** 2 * k1 * EE, aV ** 2 * k2 * VV; S = np.diag(w) + J + S1 + S2; G = [2 * S1, 2 * S2, S1 * K5 / tE, S2 * K5 / tV]
    if model:
        l = v[4:9][SER]; tc = math.exp(v[9]); k = np.exp(-K5 / tc) * (1.0 if model == 1 else SAME); S = S + np.outer(l, l) * k
        for j in range(5): e = (SER == j) * 1.0; G.append((np.outer(e, l) + np.outer(l, e)) * k)
        G.append(np.outer(l, l) * k * K5 / tc)
    return (S, G) if grad else S
def lp(v, y, w, model, ix=None):
    S = cov(v, model, w); ix = np.arange(len(y)) if ix is None else ix; Lc = np.linalg.cholesky(S[np.ix_(ix, ix)]); x = np.linalg.solve(Lc, y[ix]); return -(x @ x) / 2 - np.log(np.diag(Lc)).sum() - len(ix) / 2 * math.log(2 * math.pi)
def nll(v, y, w, model, ix):
    S, G = cov(v, model, w, True); q = np.ix_(ix, ix); Si = np.linalg.inv(S[q]); a = Si @ y[ix]; return a @ y[ix] / 2 + np.linalg.slogdet(S[q])[1] / 2, np.array([((Si - np.outer(a, a)) * g[q]).sum() / 2 for g in G])
BD = [(-5, 1), (-5, 1), (-.7, 4), (-.7, 4)]; START = {0: [[]], 1: [[.1, .1, .1, .1, .1, 1.5], [.1, .1, .1, -.1, -.1, 1.5], [.1, -.1, .1, .1, -.1, 2.5], [.1, .1, -.1, .1, .1, .7], [.05, .1, .1, .1, -.1, 1.5]]}; START[2] = START[1]
def fit(y, w, model, ix=None, base=None, starts=5):
    ix = np.arange(len(y)) if ix is None else ix; best = None
    for s in START[model][:starts]:
        r = minimize(nll, np.r_[[-2.5, -2, 1, 1] if base is None else base, s], args=(y, w, model, ix), jac=True, method="L-BFGS-B", bounds=BD + ([(-1, 1)] * 5 + [(-.7, 4)] if model else []), options=dict(maxiter=150)); best = r if best is None or r.fun < best.fun else best
    return best.x, -best.fun - len(ix) / 2 * math.log(2 * math.pi)
def show(v): return dict(own_quakes=round(math.exp(v[0]), 3), own_eruptions=round(math.exp(v[1]), 3), tau_quakes=round(math.exp(v[2]), 1), tau_eruptions=round(math.exp(v[3]), 1), **({"loadings": dict(zip(NAMES, np.round(v[4:9], 3).tolist())), "tau_core": round(math.exp(v[9]), 1)} if len(v) > 4 else {}))
if __name__ == "__main__":
    m = sys.argv[1]
    if m == "prep": prep(); sys.exit()
    vm = int(sys.argv[2]) if len(sys.argv) > 2 else -1; y, w = series(vm); tag = "all" if vm < 0 else "vei2"
    if m == "check":
        v = np.array([-2.2, -1.5, .8, 1.1, .1, -.05, .2, .15, -.1, 1.4]); ix = np.arange(len(y))
        for mod in (1, 2): f, g = nll(v, y, w, mod, ix); num = np.array([(nll(v + e, y, w, mod, ix)[0] - nll(v - e, y, w, mod, ix)[0]) / 2e-5 for e in np.eye(10) * 1e-5]); print("gradient error, model", mod, float(np.abs(g - num).max()))
        rng = np.random.default_rng(1); v[4:9] = [.15, .15, .15, .2, .2]; Lc = np.linalg.cholesky(cov(v, 1, w) - J)
        for _ in range(4): ys = Lc @ rng.normal(size=len(y)); a, l0 = fit(ys, w, 0); b, l1 = fit(ys, w, 1, base=a); c, l2 = fit(ys, w, 2, base=a); print("synthetic core .15/.20: LR", round(2 * (l1 - l0), 1), "M1-M2", round(l1 - l2, 1), "loadings", np.round(b[4:9], 2))
    elif m == "fit":
        a, l0 = fit(y, w, 0); b, l1 = fit(y, w, 1, base=a); c, l2 = fit(y, w, 2, base=a); out = dict(M0=dict(loglik=round(l0, 2), **show(a)), M1=dict(loglik=round(l1, 2), **show(b)), M2=dict(loglik=round(l2, 2), **show(c)), LR_core_vs_none=round(2 * (l1 - l0), 2), core_minus_separate=round(l1 - l2, 2)); l = b[4:9][SER]; k = np.exp(-np.abs(np.tile(Y, 5)[None] - Y[:, None]) / math.exp(b[9])) * l; Si = np.linalg.inv(cov(b, 1, w)); out["C"] = np.round(k @ Si @ y, 3).tolist(); out["C_sd"] = np.round(np.sqrt(np.maximum(1 - np.einsum("ij,jk,ik->i", k, Si, k), 0)), 3).tolist(); out["var_over_mean_yearly_residual"] = [round(float(y[SER == j].var(ddof=1) / w[SER == j].mean()), 2) for j in range(5)]
        (etas.ROOT / f"results/corefit_{tag}.json").write_text(json.dumps(out, indent=1)); [print(a_, json.dumps(b_)) for a_, b_ in out.items()]
    elif m == "cv":
        R = np.zeros((7, 3))
        for f in range(7):
            out_ = np.isin(np.tile(Y, 5), Y[f * 7:f * 7 + 7]); ix = np.where(~out_)[0]; a, _ = fit(y, w, 0, ix)
            for mod in (0, 1, 2): v = a if mod == 0 else fit(y, w, mod, ix, base=a)[0]; R[f, mod] = lp(v, y, w, mod) - lp(v, y, w, mod, ix)
        d = dict(blocks=[f"{Y[i*7]}-{Y[i*7+6]}" for i in range(7)], core_minus_none=np.round(R[:, 1] - R[:, 0], 2).tolist(), core_minus_separate=np.round(R[:, 1] - R[:, 2], 2).tolist(), totals=np.round(R.sum(0) - R[:, 0].sum(), 2).tolist()); (etas.ROOT / f"results/corefit_cv_{tag}.json").write_text(json.dumps(d, indent=1)); print("CV", tag, json.dumps(d))
    elif m == "boot":
        rng = np.random.default_rng(int(sys.argv[3])); a, _ = fit(y, w, 0); Lc = np.linalg.cholesky(cov(a, 0, w) - J); r = []
        for _ in range(int(sys.argv[4])): ys = Lc @ rng.normal(size=len(y)); b, l0 = fit(ys, w, 0); l1 = fit(ys, w, 1, base=b, starts=5)[1]; r.append(2 * (l1 - l0))
        (CA / f"corefit_boot_{tag}_{sys.argv[3]}.json").write_text(json.dumps(r)); print("boot", len(r), "quantiles 50/90/95", np.round(np.quantile(r, [.5, .9, .95]), 1))
