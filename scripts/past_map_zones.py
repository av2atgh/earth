"""Mw >= 5.77 events in zones ruptured 1-30 years before (as in MEMORY_TEST.md), 2014-2025: expected by each model against observed."""
import json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, memory_test as Z, past_map as P
n = 16000; z = Z.Z[Z.Z[:, 4] >= 7.499]; r = Z.half(z[:, 4], 1); E, V = Z.points(z, r, 1, 30, etas.T1, etas.T2, n, np.random.default_rng(3)); m = Z.cover(z, r, 1, 30, E); w = np.where(m > 0, 1 / np.maximum(m, 1), 0) * V
T = P.TARG[(P.TARG[:, 0] >= etas.T1) & (P.TARG[:, 0] < etas.T2)]; obs = int((Z.cover(z, r, 1, 30, T) > 0).sum()); Ds = [etas.Data(P.TRIG, E[a:a + 4000], -1e9, 1e9) for a in range(0, n, 4000)]; out = dict(observed=obs); G = etas.at(etas.background("gear1"), E)
B0 = json.load(open(etas.ROOT / "results/etas_aux_strain.json")); W = json.load(open(P.name("main", 15, 1995, 2014, 1994)))
for lab, th, mu, u in (("best so far", np.array(B0["theta"]), B0["mu_per_year"] / 365.25, G), ("winner", np.array(W["v"][:7]), W["mu"], P.Map(E, "main", 15, 2013).u(W["v"][7])), ("winner triggering, GEAR1 map", np.array(W["v"][:7]), W["mu"], G)):
    x = w * (mu * u + np.concatenate([P.M.trig(D, th) for D in Ds])); out[lab] = dict(expected=round(float(x.mean())), mc=round(float(x.std() / n ** 0.5)), ratio=round(float(obs / x.mean()), 2))
(etas.ROOT / "results/past_map_zones.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
