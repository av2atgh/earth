"""Final score on 2014-2025: gain over GEAR1 alone, live and 30 days ahead, and counts in old rupture zones."""
import json, math, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, decay
import memory_test as Z
targ, trig = etas.setup("aux"); G, S = (etas.background(b) for b in ("gear1", "strain")); rate = 175.97 / 365.25; out = {}; X = {}; YR = np.arange(2014, 2026)
for n in ("base", "mix", "taper+mix"):
    P = json.load(open(etas.CACHE / f"decay_{n}_1977_2014.json")); M = decay.Model(n); th = np.array(P["theta"]); out[n] = dict(p=round(th[3], 3), triggered=round(P["triggered"], 3), a=round(th[1], 3), w=None if M.get(th, "w") is None else round(1 / (1 + math.exp(-M.get(th, "w"))), 3), tau_days=None if M.get(th, "tau") is None else round(math.exp(M.get(th, "tau"))))
    for lab, w in (("live", None), ("30 days", 30)):
        ku = lambda t0: None if w is None else (lambda t: t0 + w * np.floor((t - t0) / w)); D0 = etas.Data(trig, targ[(targ[:, 0] >= etas.T0)][:50], etas.T0, etas.T1); N0 = ((targ[:, 0] >= etas.T0) & (targ[:, 0] < etas.T1)).sum(); mu = (N0 - M.expected(D0, th, etas.T0, etas.T1, w)) / (etas.T1 - etas.T0)
        D = etas.Data(trig, targ, etas.T1, etas.T2, ku(etas.T1)); g = etas.at(G, D.targ); lam = mu * M.u(th, g, etas.at(S, D.targ)) + M.trig(D, th); E = mu * (D.t1 - D.t0) + M.expected(D, th, w=w); n_ = len(D.targ)
        X[n, lab] = np.log2(lam / (rate * g)) - (E - rate * (D.t1 - D.t0)) / n_ / math.log(2); yr = np.searchsorted([etas.day(y) for y in YR], D.targ[:, 0], "right") - 1; big = D.targ[:, 4] >= 6.9999; out[n][lab] = dict(expected=round(E), observed=n_, gain_big=round(float(X[n, lab][big].mean()), 2))
rng = np.random.default_rng(1); k = rng.integers(0, 12, (4000, 12)); c = np.bincount(yr, minlength=12)
def ci(x): s = np.bincount(yr, x, 12); return [round(float(x.mean()), 3)] + [round(float(v), 3) for v in np.percentile(s[k].sum(1) / c[k].sum(1), [2.5, 97.5])] + [f"{int((s > 0).sum())}/12"]
for n in out:
    for lab in ("live", "30 days"):
        out[n][lab]["gain_over_GEAR1"] = ci(X[n, lab])
        if n != "base": out[n][lab]["gain_over_base"] = ci(X[n, lab] - X["base", lab])
z = Z.Z[Z.Z[:, 4] >= 7.499]; r = Z.half(z[:, 4], 1)
for lab, t0, t1 in (("1977-2013", etas.T0, etas.T1), ("2014-2025", etas.T1, etas.T2)):
    E, V = Z.points(z, r, 1, 30, t0, t1, 16000, np.random.default_rng(3)); m = Z.cover(z, r, 1, 30, E); w = np.where(m > 0, 1 / np.maximum(m, 1), 0) * V; T = targ[(targ[:, 0] >= t0) & (targ[:, 0] < t1)]; h = Z.cover(z, r, 1, 30, T) > 0; Ds = [etas.Data(trig, E[a:a + 4000], -1e9, 1e9) for a in range(0, 16000, 4000)]
    for n in ("base", "mix", "taper+mix"):
        P = json.load(open(etas.CACHE / f"decay_{n}_1977_2014.json")); M = decay.Model(n); th = np.array(P["theta"]); x = w * (P["mu"] * M.u(th, etas.at(G, E), etas.at(S, E)) + np.concatenate([M.trig(D, th) for D in Ds]))
        out[n]["old zones " + lab] = dict(expected=round(float(x.mean())), mc=round(float(x.std() / 16000 ** 0.5)), observed=int(h.sum()), observed_over_expected=round(float(h.sum() / x.mean()), 2))
(etas.ROOT / "results/decay_test.json").write_text(json.dumps(out, indent=1))
for n in out: [print(n, a, json.dumps(b)) for a, b in out[n].items()]
