"""Can the data show a deficit of large earthquakes in recently ruptured zones? Expected counts only.
Zones: discs of radius k x half the rupture length (10^(0.5 M - 1.85) km, Wells-Coppersmith type) around shallow M >= Mz
events of ISC-GEM v1.05 (1900-1976) and CMT (1976-). Expected Mw >= 7 events: GEAR1 rate x time inside the
union of zones ruptured 1 to A years before. No observed count is computed or printed."""
import csv, json, math, pathlib, sys
import numpy as np
from scipy.stats import poisson
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas
from scipy.spatial import cKDTree
C, _ = etas.load(); C = C[C[:, 3] <= 70]; I = []
for l in open(etas.RAW / "iscgem/isc-gem-cat.csv", encoding="latin1"):
    if l.startswith("#"): continue
    c = [x.strip() for x in l.split(",")]
    try: t, la, lo, dep, mw = float(c[0][:4]) + (int(c[0][5:7]) - 0.5) / 12, float(c[1]), float(c[2]), float(c[7]), float(c[10])
    except ValueError: continue
    if t < 1976 and dep <= 70: I.append((t, la, lo, dep, mw))
Z = np.r_[np.array(I), np.c_[1970 + C[:, 0] / 365.25, C[:, 1:]]]; H = np.load(etas.CACHE / "gear1_7p00.npy"); R = (H * etas.AREA[:, None] * 1e6 * 365.25 * 86400).ravel()
top = np.argsort(-R)[: int(np.searchsorted(np.cumsum(np.sort(R)[::-1]), 0.98 * R.sum()))]; la = 89.95 - 0.1 * (top // 3600); lo = -179.95 + 0.1 * (top % 3600); T = cKDTree(etas.xyz(np.c_[la, la, lo])); w = R[top]; out = []
for Mz in (7.0, 7.5, 8.0):
    z = Z[Z[:, 4] >= Mz - 1e-3]
    for k in (1.0, 2.0):
        rad = 2 * np.sin(k * 0.5 * 10 ** (0.5 * z[:, 4] - 1.85) / etas.RE / 2); nb = [np.array(T.query_ball_point(x, r), int) for x, r in zip(etas.xyz(z), rad)]
        for A in (10, 30, 75):
            ex = 0.0
            for y in range(1977, 2026):
                m = np.zeros(len(top), bool)
                for i in np.where((z[:, 0] < y - 0.5) & (z[:, 0] >= y + 0.5 - A))[0]: m[nb[i]] = True
                ex += w[m].sum()
            # largest true ratio (rate in zone / GEAR1 rate) that a one-sided 5% test rejects in favour of a deficit with 80% power
            crit = poisson.ppf(0.05, ex) - 1; crit = crit if poisson.cdf(crit + 1, ex) > 0.05 else crit + 1; g = np.linspace(0, 1, 1001); ok = g[poisson.cdf(crit, g * ex) >= 0.8] if crit >= 0 else []
            out.append(dict(zone_M=Mz, radius_factor=k, years_since=A, ruptures=len(z), expected_Mw7=round(ex, 1), deficit_detectable=(f"{100*(1-ok.max()):.0f}%" if len(ok) else "none"))); print(json.dumps(out[-1]))
(etas.ROOT / "results/memory_power.json").write_text(json.dumps(out, indent=1))
