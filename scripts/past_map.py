"""ETAS with a background map built only from earlier earthquakes. Design in DECAY_TEST.md, second attempt.
Usage: past_map.py fit KIND S Y0 Y1 YMAP | choose | test       KIND: all, main, strain"""
import json, math, pathlib, sys
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, decay
RE = etas.RE; TARG, TRIG = etas.setup("aux"); ST = etas.background("strain"); M = decay.Model("base"); cs = np.cumsum((ST * etas.AREA[:, None]).ravel()); z = np.searchsorted(cs, np.random.default_rng(0).random(20000) * cs[-1]); Q = np.c_[z * 0.0, 89.95 - 0.1 * (z // 3600), -179.95 + 0.1 * (z % 3600)]

def main_only(U):
    """Gardner-Knopoff: drop events inside the window of an earlier or later larger one."""
    X = etas.xyz(U); T = cKDTree(X); keep = np.ones(len(U), bool); o = np.argsort(-U[:, 4], kind="stable")
    for i in o:
        if not keep[i]: continue
        m = U[i, 4]; L = 10 ** (0.1238 * m + 0.983); d = 10 ** (0.032 * m + 2.7389) if m >= 6.5 else 10 ** (0.5409 * m - 0.547); j = np.array(T.query_ball_point(X[i], 2 * math.sin(L / RE / 2))); dt = U[j, 0] - U[i, 0]
        j = j[(dt < d) & (dt > -d) & (j != i) & (U[j, 4] <= m)]; keep[j] = False
    return U[keep]
def smooth(E, kind, s, ymap):
    U = TRIG[TRIG[:, 0] < etas.day(ymap + 1)]; U = main_only(U) if kind == "main" else U; X = etas.xyz(U).astype(np.float32); Y = etas.xyz(E).astype(np.float32); r = np.empty(len(E))
    for a in range(0, len(E), 500): r[a:a + 500] = ((np.maximum(2 - 2 * Y[a:a + 500] @ X.T, 0) * RE ** 2 + s * s) ** -1.5).sum(1)
    return r * s / (2 * math.pi) / len(U)                                                     # density per km^2
class Map:
    """Density at places E: S^e T^(1-e) / Z, with Z from 20,000 points drawn from T."""
    def __init__(m, E, kind, s, ymap):
        m.t = etas.at(ST, E); m.strain = kind == "strain"
        if not m.strain: m.r = np.log(smooth(E, kind, s, ymap) / m.t); m.rq = np.log(smooth(Q, kind, s, ymap) / etas.at(ST, Q))
    def u(m, e): return m.t if m.strain else m.t * np.exp(e * m.r) / np.exp(e * m.rq).mean()
def fit(D, mp):
    T, N = D.t1 - D.t0, len(D.targ)
    def nll(v, full=False):
        th, e = v[:7], v[7]
        if not (M.ok(th) and -0.2 < e < 1.5): return 1e9
        tr = M.trig(D, th); u = mp.u(e); mu = N * 0.5 / T
        for _ in range(60):
            new = (mu * u / (mu * u + tr)).sum() / T
            if abs(new - mu) < 1e-9 * mu: break
            mu = new
        f = -(np.log(mu * u + tr).sum() - mu * T - M.expected(D, th)); return (f, mu) if full else f
    v = np.array(json.load(open(etas.ROOT / "results/etas_aux_strain.json"))["theta"] + [0.0 if mp.strain else 0.6]); v[3] = 1.0
    for step in (1e-4, 1e-5): v = minimize(nll, v, method="L-BFGS-B", options=dict(maxiter=100, eps=step)).x
    f, mu = nll(v, True); return dict(v=v.tolist(), mu=mu, loglik=-f, n=N, triggered=1 - mu * T / N)
name = lambda k, s, y0, y1, ym: etas.CACHE / f"pm_{k}_{s}_{y0}_{y1}_{ym}.json"
V = [("strain", 0), ("all", 15), ("all", 40), ("main", 15), ("main", 40)]
def score(P, kind, s, y0, y1, ymap, w=None, years=None, bg=None):
    """bits per event relative to 1 event per day per km^2, by event, with the expected number; mu matched on the fit years"""
    v = np.array(P["v"]); th = v[:7]; t0, t1 = etas.day(y0), etas.day(y1); fy = P["years"]; f0, f1 = etas.day(fy[0]), etas.day(fy[1]); D0 = etas.Data(TRIG, TARG[(TARG[:, 0] >= f0)][:50], f0, f1); mu = (P["n"] - M.expected(D0, th, f0, f1, w)) / (f1 - f0)
    D = etas.Data(TRIG, TARG, t0, t1, None if w is None else (lambda t: t0 + w * np.floor((t - t0) / w))); u = bg(D.targ) if bg else Map(D.targ, kind, s, ymap).u(v[7]); E = mu * (t1 - t0) + M.expected(D, th, w=w); return np.log2(mu * u + M.trig(D, th)) - E / len(D.targ) / math.log(2), E, D.targ
def boot(x, T, y0, y1):
    yr = np.searchsorted([etas.day(y) for y in range(y0, y1)], T[:, 0], "right") - 1; n = y1 - y0; k = np.random.default_rng(1).integers(0, n, (4000, n)); s = np.bincount(yr, x, n); c = np.bincount(yr, minlength=n); b = s[k].sum(1) / c[k].sum(1)
    return dict(gain=round(float(x.mean()), 3), se=round(float(b.std()), 3), ci=[round(float(q), 3) for q in np.percentile(b, [2.5, 97.5])], years=f"{int((s > 0).sum())}/{n}")
if __name__ == "__main__":
    if sys.argv[1] == "fit":
        k, s, y0, y1, ym = sys.argv[2], *map(int, sys.argv[3:7]); D = etas.Data(TRIG, TARG, etas.day(y0), etas.day(y1)); r = fit(D, Map(D.targ, k, s, ym)); r["years"] = [y0, y1]; name(k, s, y0, y1, ym).write_text(json.dumps(r)); print(k, s, y0, y1, "p", round(r["v"][3], 3), "e", round(r["v"][7], 3), "triggered", round(r["triggered"], 3), "loglik", round(r["loglik"], 1), flush=True)
    elif sys.argv[1] == "choose":
        R = {f"{k} {s}": score(json.load(open(name(k, s, 1995, 2005, 1994))), k, s, 2005, 2014, 2004) for k, s in V}; b = R["strain 0"]; out = {n: dict(boot(x - b[0], T, 2005, 2014), expected=round(E), observed=len(T)) for n, (x, E, T) in R.items()}; (etas.ROOT / "results/past_map_choose.json").write_text(json.dumps(out, indent=1)); [print(n, json.dumps(v)) for n, v in out.items()]
    elif sys.argv[1] == "test":
        w = {"live": None, "1 day": 1, "30 days": 30}[sys.argv[2]]; G = etas.background("gear1"); B0 = json.load(open(etas.ROOT / "results/etas_aux_strain.json")); best = dict(v=B0["theta"] + [0.0], n=B0["targets"], years=[1977, 2014]); a = (2014, 2026, 2013); k, s = "main", 15
        R = {"winner": score(json.load(open(name(k, s, 1995, 2014, 1994))), k, s, *a, w), "base refit": score(json.load(open(name("strain", 0, 1995, 2014, 1994))), "strain", 0, *a, w), "best so far": score(best, "", 0, *a, w, bg=lambda E: etas.at(G, E)), "winner triggering, GEAR1 map": score(json.load(open(name(k, s, 1995, 2014, 1994))), "", 0, *a, w, bg=lambda E: etas.at(G, E))}
        T = R["winner"][2]; g = np.log2(175.97 / 365.25 * etas.at(G, T)) - 175.97 * 12 / len(T) / math.log(2); big = T[:, 4] >= 6.9999
        out = {n: dict(over_GEAR1=boot(x - g, T, 2014, 2026), over_best=boot(x - R["best so far"][0], T, 2014, 2026), large_over_GEAR1=round(float((x - g)[big].mean()), 2), expected=round(E), observed=len(T)) for n, (x, E, _) in R.items()}
        (etas.ROOT / f"results/past_map_test_{sys.argv[2].replace(' ', '')}.json").write_text(json.dumps(out, indent=1)); print("\n".join(f"{sys.argv[2]} | {n} | {json.dumps(v)}" for n, v in out.items()), flush=True)
