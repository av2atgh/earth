"""ETAS with other aftershock decays and backgrounds. Design in DECAY_TEST.md.
Usage: decay.py fit MODEL Y0 Y1 [Y1 of an earlier fit to start from]    -> data/cache/decay_MODEL_Y0_Y1.json"""
import json, math, pathlib, sys, time
import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaincc, gamma
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas
EXTRA = {"base": [], "taper": ["tau"], "pm": ["b"], "mix": ["w"], "taper+mix": ["tau", "w"], "taper+pm+mix": ["tau", "b", "w"]}
INIT = {"tau": math.log(20 * 365.25), "b": 0.0, "w": 0.0}; LIM = {"tau": (math.log(30), math.log(1e6)), "b": (-0.5, 0.5), "w": (-9, 9)}

def upper(a, x):
    """Upper incomplete gamma for -1 < a < 1 (one recurrence step when a <= 0)."""
    a = np.where(np.abs(a) < 1e-5, 1e-5, a); f = lambda s, y: gammaincc(s, y) * gamma(s)
    return np.where(a > 0, f(np.maximum(a, 1e-5), x), (f(a + 1, x) - x ** a * np.exp(-x)) / a)

def omori(x, y, c, p, tau):
    """Integral of (t+c)^-p exp(-t/tau) from x to y."""
    if tau is None:
        a = np.where(np.abs(1 - p) < 1e-6, 1e-6, 1 - p); return ((y + c) ** a - (x + c) ** a) / a
    return math.exp(c / tau) * tau ** (1 - p) * (upper(1 - p, (x + c) / tau) - upper(1 - p, (y + c) / tau))

class Model:
    def __init__(s, name): s.ex = EXTRA[name]; s.name = name
    def get(s, th, k): return th[7 + s.ex.index(k)] if k in s.ex else None
    def ok(s, th): return 0 < th[1] < 3 and 0.3 < th[3] < 1.9 and -1 < th[5] < 3 and abs(th[6]) < 4 and -12 < th[2] < 4 and -4 < th[4] < 7 and all(LIM[k][0] < th[7 + i] < LIM[k][1] for i, k in enumerate(s.ex))
    def u(s, th, ug, us):
        w = s.get(th, "w"); w = 0.0 if w is None else 1 / (1 + math.exp(-w)); return w * ug + (1 - w) * us
    def time(s, th, dm):
        c = math.exp(th[2]); b = s.get(th, "b"); p = np.clip(th[3] + (b * dm if b is not None else 0 * dm), 0.05, 1.95); t = s.get(th, "tau"); return c, p, None if t is None else math.exp(t)
    def trig(s, D, th):
        c, p, tau = s.time(th, D.dm); q = 1 + math.exp(th[6]); Dd = math.exp(2 * th[4]) * 10 ** (th[5] * D.dm); Rm2 = etas.reach(D.trig[:, 4]) ** 2
        A = math.exp(th[0]) * 10 ** (th[1] * D.dm) * (q - 1) / (math.pi * Dd) / (1 - (1 + Rm2 / Dd) ** (1 - q))
        e = np.log(A)[D.i] - p[D.i] * np.log(D.dt + c) - q * np.log1p(D.r2 / Dd[D.i])
        if tau: e -= D.dt / tau
        return np.bincount(D.j, np.exp(e), len(D.targ))
    def expected(s, D, th, t0=None, t1=None, w=None):
        """Triggered targets in t0..t1; with w, only from triggers known at the start of each w-day window."""
        t0, t1 = t0 or D.t0, t1 or D.t1; t = D.trig[:, 0]; c, p, tau = s.time(th, D.dm)
        st = t0 if w is None else np.maximum(t0 + w * np.ceil((t - t0) / w), t0); x = np.maximum(st - t, etas.LAG); y = t1 - t; ok = y > x
        r = np.zeros(len(t)); r[ok] = omori(x[ok], y[ok], c, p[ok], tau); return float((math.exp(th[0]) * 10 ** (th[1] * D.dm) * r).sum())

def fit(M, D, ug, us, start=None):
    T, N = D.t1 - D.t0, len(D.targ)
    def nll(th, full=False):
        if not M.ok(th): return 1e9
        tr = M.trig(D, th); u = M.u(th, ug, us); mu = max(N * 0.3 / T, 1e-6)
        for _ in range(60):
            new = (mu * u / (mu * u + tr)).sum() / T
            if abs(new - mu) < 1e-9 * mu: break
            mu = new
        f = -(np.log(mu * u + tr).sum() - mu * T - M.expected(D, th)); return (f, mu) if full else f
    base = json.load(open(etas.ROOT / "results/etas_aux_strain.json"))["theta"]; best = None
    for p0 in ([start] if start else [None] if M.name == "base" else [None, 1.1]):     # second start: faster decay
        th = np.array(start or base + [INIT[k] for k in M.ex])
        if p0 and not start: th[3] = p0; th[0] += 0.5
        for step in (1e-4, 1e-5): r = minimize(nll, th, method="L-BFGS-B", options=dict(maxiter=120, eps=step)); th = r.x
        f, mu = nll(th, True); best = min([best, (f, mu, th.tolist())] if best else [(f, mu, th.tolist())])
    f, mu, th = best; return dict(theta=th, mu=mu, loglik=-f, n=N, triggered=1 - mu * T / N)

if __name__ == "__main__":
    name, y0, y1 = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); t = time.time(); targ, trig = etas.setup("aux"); D = etas.Data(trig, targ, etas.day(y0), etas.day(y1)); M = Model(name)
    r = fit(M, D, etas.at(etas.background("gear1"), D.targ), etas.at(etas.background("strain"), D.targ), json.load(open(etas.CACHE / f"decay_{name}_{y0}_{sys.argv[5]}.json"))["theta"] if len(sys.argv) > 5 else None); r.update(model=name, y0=y0, y1=y1, seconds=round(time.time() - t))
    (etas.CACHE / f"decay_{name}_{y0}_{y1}.json").write_text(json.dumps(r)); print(name, json.dumps(r), flush=True)
