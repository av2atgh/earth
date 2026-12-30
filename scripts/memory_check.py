"""After the primary result: local share of Mw >= 7 (GEAR1 Mw>=7 / Mw>=5.767 maps) instead of one global share, and
one-sided 95% upper bounds on the deficit. Not in the original design; written after seeing memory_test.json."""
import json, math, pathlib, sys
import numpy as np
from scipy.stats import chi2, poisson
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, memory_test as M
P = {b: json.load(open(etas.ROOT / f"results/etas_aux_{b}.json")) for b in ("strain", "gear1")}; B = {b: etas.background(b) for b in P}
H5, H7 = np.load(etas.CACHE / "gear1_5p767.npy"), np.load(etas.CACHE / "gear1_7p00.npy"); SH = np.where(H5 > 0, H7 / np.maximum(H5, 1e-300), 0)
T = M.TARG[(M.TARG[:, 0] >= etas.T0) & (M.TARG[:, 0] < etas.T2)]; big = T[:, 4] >= 6.9999; tr = T[:, 0] < etas.T1; s = etas.at(SH, T); cal = big[tr].sum() / s[tr].sum()
out = dict(calibration_of_local_share=round(float(cal), 3), local_share_at_large=round(float(cal * s[big].mean()), 4), local_share_at_small=round(float(cal * s[~big].mean()), 4)); N = 40000
def zones(m): z = M.Z[M.Z[:, 4] >= m - 1e-3]; return z, M.half(z[:, 4], 1)
def one(bk, m, a, b, seed):
    z, r = zones(m); rng = np.random.default_rng(seed); E, V = M.points(z, r, a, b, etas.T0, etas.T2, N, rng); n = M.cover(z, r, a, b, E); w = np.where(n > 0, 1 / np.maximum(n, 1), 0) * V * M.rate(P[bk], E, B[bk]); L = cal * etas.at(SH, E)
    h = M.cover(z, r, a, b, T) > 0; return [(w * M.F7).mean(), (w * L).mean(), (w * (1 - L)).mean(), (h & big).sum(), (h & ~big).sum()]
for bk, m, a, b in (("strain", 7.5, 1, 30), ("gear1", 7.5, 1, 30), ("strain", 7.5, 1, 10), ("strain", 7.5, 1, 75), ("strain", 8.0, 1, 30), ("strain", 7.0, 1, 30)):
    R = np.array([one(bk, m, a, b, k) for k in (1, 2, 3)]); g, l, sm = R[:, :3].mean(0); n, ns = R[0, 3:]; low = chi2.ppf(0.05, 2 * n) / 2; f = ns / sm
    out[f"{bk} M{m} {a}-{b}y"] = dict(observed=int(n), expected_global_share=round(g, 1), runs=np.round(R[:, 0], 1).tolist(), expected_local_share=round(l, 1), A_local=round(1 - n / l, 2), deficit_upper95_local=round(1 - low / l, 2), deficit_upper95_global=round(1 - low / g, 2), p_deficit_local=round(float(poisson.cdf(n, l)), 3), small_obs_over_exp=round(f, 2), A_local_scaled_by_small=round(1 - n / (l * f), 2), deficit_upper95_scaled=round(1 - low / (l * f), 2))
(etas.ROOT / "results/memory_check.json").write_text(json.dumps(out, indent=1)); [print(k, json.dumps(v)) for k, v in out.items()]
