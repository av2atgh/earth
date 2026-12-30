"""Do large earthquakes change the rate of shallow Mw >= 5.767 earthquakes far away?

rate = mu u(x) + k ETAS(t,x) + eps u(x) sum_i h(t-t_i),  sum over large events i (CMT Mw >= M, any depth)
with x at distance [r0, r1) from event i and h(s) = exp(-s/tau). mu, k, eps are refitted, so the
null already has a free background and free local triggering. eps/mu is the fractional rise in the
distant background rate just after one large event. Negative values (quiescence) are allowed.
Null distribution: the whole list of large events is shifted in time (circularly), 400 times.
Catalogue 1977-2025. Usage: distant.py BACKGROUND
"""
import json, math, sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import etas

back = sys.argv[1]; NS = 400; rng = np.random.default_rng(7)
TAU = [1, 10, 100, 1000]; RNG = {">1000 km": (1000, 1e9), "1000-5000 km": (1000, 5000)}; MAGS = [7.5, 8.0]
C, _ = etas.load(); targ, trig = etas.setup("aux"); Tb, Te = etas.T0, etas.T2; T = Te - Tb
P = json.load(open(etas.ROOT / f"results/etas_aux_{back}.json")); th = np.array(P["theta"])
D = etas.Data(trig, targ, Tb, Te); S, kap, c, p = D.parts(th); ES = D.expected(kap, c, p)
B = etas.background(back); u = etas.at(B, D.targ); N = len(u); t = D.targ[:, 0]; X = etas.xyz(D.targ)
# coarse 1-degree background for the share of u within each distance range
W = (B * etas.AREA[:, None]).reshape(180, 10, 360, 10).sum((1, 3)).ravel()
la, lo = np.meshgrid(89.5 - np.arange(180), -179.5 + np.arange(360), indexing="ij"); G = etas.xyz(np.c_[np.zeros(la.size), la.ravel(), lo.ravel()])
A0, E0 = S / u, ES                                             # work with rate / u

def solve(F, E, tol=1e-7):
    """Maximum likelihood of sum log(F b) - E b (concave), with damped Newton. Returns b, loglik, se."""
    b = np.array([N * 0.6 / T] + [0.8] + [0.0] * (F.shape[1] - 2)); ll = lambda b: np.log(F @ b).sum() - E @ b if (F @ b).min() > 0 else -np.inf
    f = ll(b)
    for _ in range(60):
        l = F @ b; g = (F / l[:, None]).sum(0) - E; Hm = (F / l[:, None]).T @ (F / l[:, None]); s = np.linalg.solve(Hm, g); a = 1.0
        while ll(b + a * s) < f and a > 1e-8: a /= 2
        fn = ll(b + a * s); b = b + a * s
        if fn - f < tol: break
        f = fn
    return b, fn, np.sqrt(np.diag(np.linalg.inv(Hm)))

one = np.ones(N); b0, f0, _ = solve(np.c_[one, A0], np.array([T, E0])); out = dict(back=back, N=N, mu0=b0[0] * 365.25, k0=b0[1], tests=[])
allz = []
for M in MAGS:
    L = C[(C[:, 4] >= M - 1e-4) & (C[:, 0] >= Tb) & (C[:, 0] < Te)]; Y = etas.xyz(L)
    dist = etas.RE * np.arccos(np.clip(X @ Y.T, -1, 1)); dg = etas.RE * np.arccos(np.clip(G @ Y.T, -1, 1))
    for rn, (r0, r1) in RNG.items():
        far = (dist >= r0) & (dist < r1); share = np.array([W[(dg[:, i] >= r0) & (dg[:, i] < r1)].sum() for i in range(len(L))])
        for tau in TAU:
            def term(shift):
                s = Tb + (L[:, 0] - Tb + shift) % T; dt = t[:, None] - s[None]; ok = far & (dt > etas.LAG)
                x = np.where(ok, np.exp(-np.maximum(dt, 0) / tau), 0).sum(1)
                e = (share * tau * (math.exp(-etas.LAG / tau) - np.exp(-(Te - s) / tau))).sum(); return x, e
            def run(shift):
                x, e = term(shift); m = e / T                       # centred, so eps is decoupled from mu
                b, f, se = solve(np.c_[one, A0, x - m], np.array([T, E0, 0.0])); return b[2] / b[0], se[2] / b[0], 2 * (f - f0)
            obs = run(0.0); null = np.array([run(s) for s in rng.uniform(5 * tau if tau < 1000 else 1500, T - (5 * tau if tau < 1000 else 1500), NS)])
            sd = null[:, 0].std(ddof=1); z = (obs[0] - null[:, 0].mean()) / sd; pv = (1 + (np.abs(null[:, 0] - null[:, 0].mean()) >= abs(obs[0] - null[:, 0].mean())).sum()) / (NS + 1)
            q = float(share.mean()); ex = lambda e: e * b0[0] * q * tau            # extra distant events per large event
            out["tests"].append(dict(M=M, range=rn, tau=tau, n_large=len(L), eps=round(obs[0], 4), se_lik=round(obs[1], 4), sd_shift=round(float(sd), 4), z=round(float(z), 2), p=round(float(pv), 4),
                upper95=round(float(obs[0] - null[:, 0].mean() + 1.645 * sd), 4), detectable80=round(float(2.8 * sd), 4), extra=round(ex(obs[0]), 2), extra_upper95=round(ex(float(obs[0] - null[:, 0].mean() + 1.645 * sd)), 2)))
            allz.append((null[:, 0] - null[:, 0].mean()) / sd); print(json.dumps(out["tests"][-1]), flush=True)
m = np.abs(np.array(allz)).max(0); best = max(abs(r["z"]) for r in out["tests"]); out["family"] = dict(max_abs_z=best, p=round((1 + float((m >= best).sum())) / (NS + 1), 4))      # max over all tests
(etas.ROOT / f"results/distant_{back}.json").write_text(json.dumps(out, indent=1)); print(out["family"], out["mu0"], out["k0"])
