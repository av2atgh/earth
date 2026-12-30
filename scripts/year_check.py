"""One-year-ahead skill of the archived model on 2014-2025, yearly totals, and the spread of yearly counts."""
import json, math, pathlib, sys
import numpy as np
from scipy.stats import nbinom, poisson
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, forecast as F, past_map as P
C, _ = etas.load(); C = C[C[:, 3] <= 70]; cnt = lambda m: np.array([((C[:, 0] >= etas.day(y)) & (C[:, 0] < etas.day(y + 1)) & (C[:, 4] >= m)).sum() for y in range(1977, 2026)])
out = {}
for n, m in (("Mw5.77", 2 / 3 * 8.65 - 1e-4), ("Mw7", 6.9999), ("Mw7.5", 7.4999), ("Mw8", 7.9999), ("Mw8.5", 8.4999)): c = cnt(m); out[n] = dict(mean=round(float(c.mean()), 2), var_over_mean=round(float(c.var(ddof=1) / c.mean()), 2), min=int(c.min()), max=int(c.max()), years_with_none=int((c == 0).sum()), last12=c[-12:].tolist())
m365 = F.mu(365); rows = []; gain5 = []; gain7 = []
for y in range(2014, 2026):
    t = etas.day(y); w = etas.day(y + 1) - t; F5, nt = F.make(P.TRIG[P.TRIG[:, 0] < t], t, w, m365); F7 = F5 * F.SHARE; G5, G7 = F.H5 * F.SEC(w), F.H7 * F.SEC(w); T = C[(C[:, 0] >= t) & (C[:, 0] < t + w) & (C[:, 4] >= 2 / 3 * 8.65 - 1e-4)]; j = np.minimum(((90 - T[:, 1]) / .5).astype(int), 359) * 720 + ((T[:, 2] + 180) / .5).astype(int) % 720; b = T[:, 4] >= 6.9999
    gain5.append((np.log2(F5[j] / G5[j]).sum() - (F5.sum() - G5.sum()) / math.log(2), len(T))); gain7.append((np.log2(F7[j[b]] / G7[j[b]]).sum() - (F7.sum() - G7.sum()) / math.log(2), b.sum())); rows.append([y, round(float(F5.sum())), len(T), round(float(F7.sum()), 1), int(b.sum())])
out["yearly [year, exp5.77, obs, exp7, obs]"] = rows; k = np.random.default_rng(1).integers(0, 12, (4000, 12))
for n, g in (("5.77", np.array(gain5)), ("7", np.array(gain7))): bs = g[k, 0].sum(1) / g[k, 1].sum(1); out[f"one-year gain over GEAR1, Mw{n}, bits per event"] = [round(float(g[:, 0].sum() / g[:, 1].sum()), 3), np.round(np.percentile(bs, [2.5, 97.5]), 3).tolist(), f"{int((g[:, 0] > 0).sum())}/12"]
(etas.ROOT / "results/year_check.json").write_text(json.dumps(out, indent=1)); [print(a, json.dumps(b)) for a, b in out.items()]
