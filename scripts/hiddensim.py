"""Can the number of hidden ridge eruptions be found from listed eruptions and earthquake swarms? Design in MODEL.md. Usage: hiddensim.py"""
import json, pathlib
import numpy as np
from scipy.stats import binom, norm
ROOT = pathlib.Path(__file__).resolve().parents[1]; rng = np.random.default_rng(1); LN = np.linspace(np.log(14), np.log(20000), 160); SG = np.linspace(.005, .995, 100); out = []
def posterior(x, R, S, T):
    """Flat in log N and in sigma. S swarms = eruptive (binomial) + tectonic (known within 30%)."""
    N, s = np.exp(LN)[:, None], SG[None]; mu = N * s + T; sd = np.sqrt(N * s + T + (.3 * T) ** 2); l = binom.logpmf(x, R, SG)[None] + norm.logpdf(S, mu, sd) ; p = np.exp(l - l.max()).sum(1); c = np.cumsum(p) / p.sum(); return np.exp(np.interp([.025, .5, .975], c, LN))
for dep in (1, 3):
    for R in (14, 50):
        for N in (100, 300, 1000):
            for s in (.1, .3, .6):
                q = []
                for _ in range(200):
                    T0 = 60; sw = rng.random(N) < s; w = np.where(sw, dep, 1.0); L = rng.choice(N, R, replace=False, p=w / w.sum()); S = sw.sum() + rng.poisson(T0 * max(1 + .3 * rng.normal(), 0)); q.append(posterior(sw[L].sum(), R, S, T0))
                q = np.array(q); out.append(dict(listed_with_swarm_bias=dep, listed=R, N=N, sigma=s, median_estimate=round(float(np.median(q[:, 1]))), within_factor_2=round(float((np.abs(np.log(q[:, 1] / N)) < np.log(2)).mean()), 2), truth_in_interval=round(float(((q[:, 0] <= N) & (q[:, 2] >= N)).mean()), 2), interval_ratio=round(float(np.median(q[:, 2] / q[:, 0])), 1))); print(*out[-1].values())
(ROOT / "results/hiddensim.json").write_text(json.dumps(out, indent=1))
