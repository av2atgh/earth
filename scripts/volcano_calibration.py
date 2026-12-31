"""Chance of at least one start in a year, per volcano, against what happened, 2014-2025. Parameters from 1977-2013. Writes results/volcano_calibration.json."""
import json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, forecast_year as Y, jointsim as J
par, d = Y.params(74); iv, vl, sea = Y.intervals(); vx = J.pts(vl); rng = np.random.default_rng(3); P, H = [], []
for y in range(2014, 2026):
    E, _, _ = Y.eruption_year(y, par, d, iv, vx, rng, n=1000); a = (d["Et"] >= etas.day(y) - etas.T0) & (d["Et"] < etas.day(y + 1) - etas.T0); P.append((E > 0).mean(0)); H.append(np.bincount(d["Ev"][a], minlength=len(vx)) > 0)
p, h = np.concatenate(P), np.concatenate(H); ed = [0, .02, .05, .1, .2, .35, .5, .7, 1.01]; o = [dict(range=[ed[i], min(ed[i + 1], 1)], cases=int(m.sum()), expected=round(float(p[m].sum()), 1), seen=int(h[m].sum())) for i in range(8) if (m := (p >= ed[i]) & (p < ed[i + 1])).any()]
(etas.ROOT / "results/volcano_calibration.json").write_text(json.dumps(o, indent=1)); [print(x) for x in o]
