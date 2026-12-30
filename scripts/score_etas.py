"""Score the fitted ETAS on 2014-2025 against GEAR1 (information gain, bits per earthquake).

live   forecast updated after every event (2-minute floor)
1 day / 30 days   forecast issued at the start of each window, using only earlier triggers.
       What the window's own events will trigger is unknown at issue time; its average share,
       measured on 1977-2013, is added to the background.
Gain = [sum log rate - expected number] differences / events, so wrong totals are penalised.
Usage: score_etas.py [NAME ...]
"""
import json, math, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import etas
from score_gear1 import mainshocks

rng = np.random.default_rng(1); names = sys.argv[1:] or ["aux_strain", "cmt_strain"]
B = {k: etas.background(k) for k in ("gear1", "strain")}; G = 175.97 / 365.25
Y = lambda t: np.array([next(y for y in range(2014, 2026) if x < etas.day(y + 1)) for x in t])

def issued(D, th, w):
    """Expected target count from triggers known at the start of each window of w days."""
    if w is None: 
        _, kap, c, p = D.parts(th); return D.expected(kap, c, p)
    _, kap, c, p = D.parts(th); t = D.trig[:, 0]
    s = D.t0 + w * np.ceil((t - D.t0) / w); x = np.maximum(s, D.t0) - t       # usable from the next window on
    return float((kap * np.where(D.t1 - t > x, D.omori(np.maximum(x, etas.LAG), np.maximum(D.t1 - t, x), c, p), 0)).sum())

out = {}
for name in names:
    P = json.load(open(etas.ROOT / f"results/etas_{name}.json")); th = np.array(P["theta"]); targ, trig = etas.setup(P["trig"]); out[name] = {}
    for lab, w in (("live", None), ("1 day", 1), ("30 days", 30)):
        ku = None if w is None else (lambda t, t0, w=w: t0 + w * np.floor((t - t0) / w))
        tr = etas.Data(trig, targ, etas.T0, etas.T1, ku and (lambda t: ku(t, etas.T0)))
        mu = (len(tr.targ) - issued(tr, th, w)) / (etas.T1 - etas.T0)          # training total is matched; no test data used
        D = etas.Data(trig, targ, etas.T1, etas.T2, ku and (lambda t: ku(t, etas.T1)))
        S = D.parts(th)[0]; E = mu * (etas.T2 - etas.T1) + issued(D, th, w); g = etas.at(B["gear1"], D.targ); n = len(D.targ); yr = Y(D.targ[:, 0])
        base = G * g; Eg = G * (etas.T2 - etas.T1); r = {"n": n, "expected": round(E, 1), "expected_gear1": round(Eg, 1)}
        for bk in ("gear1", "strain"):
            x = np.log2((mu * etas.at(B[bk], D.targ) + S) / base) - (E - Eg) / n / math.log(2)
            k = rng.integers(0, 12, (4000, 12)); s = np.array([x[yr == y].sum() for y in range(2014, 2026)]); c = np.array([(yr == y).sum() for y in range(2014, 2026)])
            r[bk] = dict(gain=round(float(x.mean()), 3), ci=[round(float(v), 3) for v in np.percentile(s[k].sum(1) / c[k].sum(1), [2.5, 97.5])], yearly=np.round(s / c, 2).tolist())
            if bk == "gear1":
                m = mainshocks(np.c_[D.targ[:, 0] / 365.25, D.targ[:, 1:]]); big = D.targ[:, 4] >= 6.9999
                r[bk].update(median=round(float(np.median(x)), 3), after=round(float(x[~m].mean()), 3), main=round(float(x[m].mean()), 3), n_big=int(big.sum()), big=round(float(x[big].mean()), 3),
                             big_main=round(float(x[big & m].mean()), 3), share_of_gain_top10pct=round(float(np.sort(x)[::-1][:n // 10].sum() / x.sum()), 2))
        out[name][lab] = r
(etas.ROOT / "results/etas_scores.json").write_text(json.dumps(out, indent=1))
for a in out:
    for b in out[a]: print(a, b, json.dumps(out[a][b]))
