"""Upper bound on a core of equal strength g in all five series, and power of the test of CORE_TEST.md. Usage: core_bound.py bound | power G SEED N"""
import json, math, pathlib, sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import corefit as F
y, w = F.series(-1); ix = np.arange(len(y)); a0, _ = F.fit(y, w, 0)
def prof(y, g, tc, h=None):
    fx = np.r_[[g] * 3, [g if h is None else h] * 2, math.log(tc)]
    def f(u): v, d = F.nll(np.r_[u, fx], y, w, 1, ix); return v, d[:4]
    return min(minimize(f, s, jac=True, method="L-BFGS-B", bounds=F.BD).fun for s in (a0, np.array([-4, -4, 1, 1.])))
if sys.argv[1] == "bound":
    G = np.arange(0, .42, .02); out = {}
    for tc in (3, 5, 10, 20):
        p = np.array([prof(y, g, tc) for g in G]); b = p.argmin(); up = [g for g, q in zip(G, p) if g >= G[b] and 2 * (q - p[b]) > 2.71]; out[f"tau_core {tc} y"] = dict(best=round(float(G[b]), 2), LR_vs_zero=round(float(2 * (p[0] - p[b])), 2), upper95=round(float(up[0]), 2) if up else ">0.4")
    (F.etas.ROOT / "results/core_bound.json").write_text(json.dumps(out, indent=1)); [print(k, v) for k, v in out.items()]
else:
    g = float(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3])); Lc = np.linalg.cholesky(F.cov(np.r_[a0, [g] * 5, math.log(10)], 1, w) - F.J); r = []
    for _ in range(int(sys.argv[4])): ys = Lc @ rng.normal(size=len(y)); b, l0 = F.fit(ys, w, 0); r.append(2 * (F.fit(ys, w, 1, base=b)[1] - l0))
    print("strength", g, "share found (LR > 12.0)", round(float((np.array(r) > 12.0).mean()), 2), len(r), flush=True)
