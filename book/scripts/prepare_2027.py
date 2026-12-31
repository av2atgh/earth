"""Reads the archived 2027 forecast and turns cells into chances within 100 km. Writes book/data/f2027.npz and cities.json."""
import json, math, pathlib, sys
import numpy as np
from scipy.spatial import cKDTree
ROOT = pathlib.Path(__file__).resolve().parents[2]; OUT = ROOT / "book/data"; sys.path.insert(0, str(ROOT / "scripts"))
import etas, forecast as F
z = np.load(ROOT / "forecasts/2027-01-01/cells_year_without_core.npz"); f = {k[5:]: 2.0 ** z[k].astype(float).ravel() for k in z.files}; print({k: round(v.sum(), 2) for k, v in f.items()})
base = F.H7 * F.SEC(365); R = 2 * math.sin(100 / 6371 / 2); o = {}
ok = np.abs(F.GLA) < 80; q = np.where(ok)[0]; acc = {k: np.zeros(len(F.X)) for k in ("mw7", "mw577", "tsunami1m", "base7")}
for p in np.array_split(q, 60):
    nb = F.TREE.query_ball_point(F.X[p], R); L = np.array([len(x) for x in nb]); j = np.concatenate(nb).astype(int); i = np.repeat(np.arange(len(p)), L)
    for k, v in (("mw7", f["mw7"]), ("mw577", f["mw577"]), ("tsunami1m", f["tsunami1m"]), ("base7", base)): acc[k][p] = np.bincount(i, v[j], len(p))
np.savez_compressed(OUT / "f2027.npz", **{k: (1 - np.exp(-v)).reshape(360, 720).astype(np.float32) for k, v in acc.items() if k != "base7"}, ratio=(acc["mw7"] / np.maximum(acc["base7"], 1e-30)).reshape(360, 720).astype(np.float32))
C = [("Rabaul", -4.20, 152.17), ("Port Vila", -17.73, 168.32), ("Taipei", 25.03, 121.57), ("Sendai", 38.27, 140.87), ("Petropavlovsk-Kamchatsky", 53.02, 158.65), ("Tokyo", 35.68, 139.69), ("San José", 9.93, -84.08), ("Guatemala City", 14.63, -90.51), ("Lima", -12.05, -77.04), ("Manila", 14.60, 120.98), ("Santiago", -33.45, -70.67), ("Jakarta", -6.21, 106.85), ("Wellington", -41.29, 174.78), ("Mexico City", 19.43, -99.13), ("Caracas", 10.48, -66.90), ("Los Angeles", 34.05, -118.24), ("Kathmandu", 27.72, 85.32), ("Istanbul", 41.01, 28.98), ("Tehran", 35.69, 51.39)]
b7 = base; T = []
for n, la, lo in C: j = F.TREE.query_ball_point(etas.xyz(np.array([[0, la, lo]]))[0], R); T.append(dict(city=n, chance=round(100 * (1 - math.exp(-f["mw7"][j].sum())), 2), usual=round(100 * (1 - math.exp(-b7[j].sum())), 2), ratio=round(float(f["mw7"][j].sum() / b7[j].sum()), 2)))
T.sort(key=lambda t: -t["chance"]); (OUT / "cities.json").write_text(json.dumps(T, indent=1)); [print(t) for t in T]
print("theta", dict(zip(etas.NAMES, np.round(F.TH, 3))))
# aftershocks of Tohoku 2011 seen in ComCat, M >= 5 within 300 km of the epicentre
E = F.P.TRIG; m = np.argmax((E[:, 4] >= 9.0) * (E[:, 0] > etas.day(2011)) * (E[:, 0] < etas.day(2012))); t0, x0 = E[m, 0], etas.xyz(E[m:m + 1])[0]; a = E[(E[:, 0] > t0) & (np.linalg.norm(etas.xyz(E) - x0, axis=1) < 300 / 6371)]; dt = a[:, 0] - t0; ed = np.geomspace(.05, 4000, 18); n = np.histogram(dt, ed)[0]; pre = E[(E[:, 0] < t0 - 3) & (E[:, 0] > t0 - 3653) & (np.linalg.norm(etas.xyz(E) - x0, axis=1) < 300 / 6371)]
(OUT / "tohoku.json").write_text(json.dumps(dict(edges=ed.tolist(), n=n.tolist(), before_per_day=len(pre) / 3650, M=float(E[m, 4]), theta=F.TH.tolist(), total=len(a)))); print("Tohoku", E[m], n, len(pre) / 3650)
