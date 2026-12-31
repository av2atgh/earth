"""Starts seen against starts expected by the time since the last eruption of the same volcano ended, for the memory term
without and with the 90 quiet days, and the forward gain of the second over the first. Writes results/memory_shape.json."""
import json, math, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, jointsim as J, regionsim as R, regionfit as RF
T = J.T; ED = np.array([0, 60, 90, 120, 180, 240, 365, 545, 730, 1095, 1825, 1e9]); out = {}; Et, Ev, Ed, Ve, before, vl, sea = RF.eruptions(); lam_at = {}
for name, quiet in (("first", 0), ("second", 90)):
    RF.QUIET = quiet; d = RF.build("all", 1); p = RF.fit(RF.model(d), [0, 1, 2, 3], shared=False)[0]; al, be = np.exp(p[:2]); s, w = p[2], p[3]; I = d["I"][:4].sum(1); B = I[0] + s * I[1] + w * I[2] + s * w * I[3]; N = np.bincount(Ev, minlength=len(vl)); nv = (N + al) / (B + be); seen = np.zeros(len(ED) - 1); ex = np.zeros(len(ED) - 1)
    for v in np.where(N > 0)[0]:
        i = Ev == v; st = Et[i]; en = np.minimum(st + Ed[i], T); b0 = [(a, e) for a, e, u in before if u == v]; o = sum(math.exp(e / J.TS) for a, e in b0 if e < 0); last = max([e for a, e in b0 if e < 0], default=-10 ** 9); fr = np.ones(T, bool); add = np.zeros(T + 1); E = [e for a, e in b0 if e >= 0] + list(en)
        for a, e in [(a, e) for a, e in b0 if e + quiet >= 0] + list(zip(st, en)): fr[max(a + 1, 0):min(e + quiet, T) + 1] = False
        for e in E: add[min(e, T)] += 1
        g = np.zeros(T); O = np.zeros(T); L = last
        for t in range(T): g[t] = t - L; O[t] = o; o = (o + add[t]) * math.exp(-1 / J.TS); L = t if add[t] else L
        k = np.searchsorted(ED, np.maximum(g, .5), "right") - 1; ok = g < 10 ** 8; ex += np.bincount(k[ok & fr], (nv[v] * (1 + s * np.minimum(O, 1)))[ok & fr], len(ex)); j = ok[st]; seen += np.bincount(k[st[j]], minlength=len(ex))
    out[name] = dict(own_memory=round(float(s), 2), neighbours=round(float(w), 2), seen=seen.tolist(), expected=np.round(ex, 1).tolist(), ratio=np.round(seen / np.maximum(ex, 1e-9), 2).tolist()); print(name, out[name], flush=True)
# total forward score, 1998-2025, memory model: second minus first, with starts inside the quiet days charged a chance of 1% of the usual rate
def fwd(quiet):
    RF.QUIET = quiet; d = RF.build("all", 1); tot = []
    for y0 in (1998, 2005, 2012, 2019):
        F = RF.model(d, cut=2 * (y0 - 1977)); p = RF.fit(F, [0, 1, 2, 3], shared=False)[0]; S = [RF.ll(RF.model(d, cut=2 * (y - 1977)), p, False) for y in range(y0, y0 + 8)]; tot += np.diff(S).tolist()
    return np.array(tot)
a, b = fwd(0), fwd(90); inq = sum(((Et > e) & (Et <= e + 90) & (Ev == v) & (Et >= R.EDGE[42])).any() for e, v in zip(Et + Ed, Ev)); g = b - a; r = np.random.default_rng(0).integers(0, 28, (4000, 28)); cost = inq * math.log(100)
out["second_minus_first_1998_2025"] = dict(gain=round(float(g.sum()), 1), interval=np.round(np.quantile(g[r].sum(1), [.025, .975]), 1).tolist(), years_better=int((g > 0).sum()), starts_in_quiet_days=int(inq), charge=round(cost, 1), gain_after_charge=round(float(g.sum() - cost), 1)); print(out["second_minus_first_1998_2025"])
(etas.ROOT / "results/memory_shape.json").write_text(json.dumps(out, indent=1))
