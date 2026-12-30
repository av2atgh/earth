"""Stress memory: Mw >= 7 events in zones ruptured 1-30 years before, against ETAS. Design in MEMORY_TEST.md.
Expected counts: Monte Carlo integral of the ETAS rate over the union of zones (points drawn in each disc and in time,
weighted by 1/number of zones covering them). Usage: memory_test.py [points]"""
import json, math, pathlib, sys
import numpy as np
from scipy.stats import poisson, beta
from scipy.spatial import cKDTree
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas
RE, Y = etas.RE, 365.25; NP = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
C, _ = etas.load(); C = C[C[:, 3] <= 70]; I = []
for l in open(etas.RAW / "iscgem/isc-gem-cat.csv", encoding="latin1"):
    if l.startswith("#"): continue
    c = [x.strip() for x in l.split(",")]
    try: y, mo, la, lo, dep, mw = int(c[0][:4]), int(c[0][5:7]), float(c[1]), float(c[2]), float(c[7]), float(c[10])
    except ValueError: continue
    if y < 1976 and dep <= 70: I.append((etas.day(y) + (mo - 0.5) * 30.44, la, lo, dep, mw))
Z = np.r_[np.array(I), C]; TARG, TRIG = etas.setup("aux"); BIG = TARG[:, 4] >= 6.9999
tr = (TARG[:, 0] >= etas.T0) & (TARG[:, 0] < etas.T1); F7 = BIG[tr].mean()
half = lambda m, k: k * 0.5 * 10 ** (0.5 * m - 1.85); chord = lambda km: 2 * np.sin(np.asarray(km) / RE / 2)

def cover(z, rad, a, b, E):
    """Number of zones covering each (time, place) of E at age a..b years; 0 if its latest rupture is younger than a."""
    X = etas.xyz(E); n = np.zeros(len(E), int); young = np.zeros(len(E), bool); T = cKDTree(X)
    for t0, x, r in zip(z[:, 0], etas.xyz(z), chord(rad)):
        j = np.array(T.query_ball_point(x, r), int)
        if len(j): age = (E[j, 0] - t0) / Y; n[j] += (age >= a) & (age < b); young[j] |= (age > 0) & (age < a)
    return np.where(young, 0, n)

def points(z, rad, a, b, t0, t1, n, rng):
    lo, hi = np.maximum(z[:, 0] + a * Y, t0), np.minimum(z[:, 0] + b * Y, t1); ok = hi > lo; z, rad, lo, hi = z[ok], rad[ok], lo[ok], hi[ok]
    V = 2 * math.pi * RE ** 2 * (1 - np.cos(rad / RE)) * (hi - lo); k = rng.choice(len(z), n, p=V / V.sum())
    t = rng.uniform(lo[k], hi[k]); r = np.arccos(1 - rng.random(n) * (1 - np.cos(rad[k] / RE))); az = rng.uniform(0, 2 * math.pi, n); la = np.radians(z[k, 1])
    l2 = np.arcsin(np.sin(la) * np.cos(r) + np.cos(la) * np.sin(r) * np.cos(az)); o = np.radians(z[k, 2]) + np.arctan2(np.sin(az) * np.sin(r) * np.cos(la), np.cos(r) - np.sin(la) * np.sin(l2))
    return np.c_[t, np.degrees(l2), (np.degrees(o) + 180) % 360 - 180, np.zeros(n), np.zeros(n)], V.sum()

def rate(P, E, B):
    """ETAS rate of all targets (Mw >= 5.767) per day and km^2."""
    s = np.zeros(len(E)); th = np.array(P["theta"])
    for a in range(0, len(E), 5000):
        D = etas.Data(TRIG, E[a:a + 5000], -1e9, 1e9); s[a:a + 5000] = D.parts(th)[0]
    return P["mu_per_year"] / Y * etas.at(B, E) + s

def run(P, B, z, rad, a, b, t0, t1, n, seed):
    rng = np.random.default_rng(seed); E, V = points(z, rad, a, b, t0, t1, n, rng); m = cover(z, rad, a, b, E); w = np.where(m > 0, 1 / np.maximum(m, 1), 0)
    x = V * w * rate(P, E, B); T = TARG[(TARG[:, 0] >= t0) & (TARG[:, 0] < t1)]; h = cover(z, rad, a, b, T) > 0; big = T[:, 4] >= 6.9999
    return dict(exp=float(x.mean()), se=float(x.std() / math.sqrt(n)), n7=int((h & big).sum()), ns=int((h & ~big).sum()))

def report(r):
    e7, es = r["exp"] * F7, r["exp"] * (1 - F7); n, s = r["n7"], r["ns"]; lo = poisson_ci(n)
    rel = (n / e7) / (s / es) if s and e7 else float("nan"); q = [beta.ppf(0.025, n, s + 1) if n else 0, beta.ppf(0.975, n + 1, s)]; odds = [v / (1 - v) * (1 - F7) / F7 for v in q]
    return dict(expected7=round(e7, 1), mc_err=round(r["se"] * F7, 1), observed7=n, A=round(1 - n / e7, 2), A_ci=[round(1 - lo[1] / e7, 2), round(1 - lo[0] / e7, 2)], p_deficit=round(float(poisson.cdf(n, e7)), 3), p_excess=round(float(poisson.sf(n - 1, e7)), 4),
                small_expected=round(es, 1), small_observed=s, small_ratio=round(s / es, 2), A_rel=round(1 - rel, 2), A_rel_ci=[round(1 - odds[1], 2), round(1 - odds[0], 2)])
def poisson_ci(n):
    from scipy.stats import chi2
    return (chi2.ppf(0.025, 2 * n) / 2 if n else 0.0, chi2.ppf(0.975, 2 * n + 2) / 2)

if __name__ == "__main__":
    P = {b: json.load(open(etas.ROOT / f"results/etas_aux_{b}.json")) for b in ("strain", "gear1")}; B = {b: etas.background(b) for b in P}; out = dict(share7=round(float(F7), 4))
    # check: expected number over the whole globe, all years 1977-2013, one zone covering everything
    whole = np.array([[etas.T0 - 1.0, 0.0, 0.0, 0.0, 0.0]]); E, V = points(whole, np.array([math.pi * RE * 0.99999]), 0, 100, etas.T0, etas.T1, 4 * NP, np.random.default_rng(9)); x = V * P["strain"]["mu_per_year"] / Y * etas.at(B["strain"], E)
    out["check_background_integral"] = [round(float(x.mean())), round(float(x.std() / len(x) ** 0.5)), round(P["strain"]["mu_per_year"] * 37)]
    def zones(M, k): z = Z[Z[:, 4] >= M - 1e-3]; return z, half(z[:, 4], k)
    z, r = zones(7.5, 1); sp = [(etas.T0, etas.T1), (etas.T1, etas.T2)]
    a = [run(P["strain"], B["strain"], z, r, 1, 30, *s, NP, 1 + i) for i, s in enumerate(sp)]
    out["PRIMARY strain M7.5 k1 1-30y, 1977-2013"] = report(a[0]); out["same, 2014-2025"] = report(a[1]); out["same, 1977-2025"] = report({k: a[0][k] + a[1][k] for k in a[0]})
    A = 1 - a[0]["n7"] / (a[0]["exp"] * F7); n7 = int(BIG[TARG[:, 0] >= etas.T1].sum())
    if A < 1: out["score 2014-2025, bits per Mw7"] = round((a[1]["n7"] * math.log2(1 - A) + A * a[1]["exp"] * F7 / math.log(2)) / n7, 3)
    rng = np.random.default_rng(5); cum = []                                   # control: zones moved 500-2000 km to equal background
    G = np.argwhere(B["strain"] > 0)[::1]; pick = rng.choice(NP * 0 + 1800 * 3600, 400000, p=((B["strain"] * etas.AREA[:, None]).ravel() / (B["strain"] * etas.AREA[:, None]).sum())); gla, glo = 89.95 - 0.1 * (pick // 3600), -179.95 + 0.1 * (pick % 3600)
    GX = etas.xyz(np.c_[gla, gla, glo]); gb = B["strain"][pick // 3600, pick % 3600]; zb = etas.at(B["strain"], z); zx = etas.xyz(z); d = [2 * RE * np.arcsin(np.minimum(np.linalg.norm(GX - v, axis=1) / 2, 1)) for v in zx]; moved = 0
    for rep in range(12):
        c = z.copy()
        for i in range(len(z)):
            j = np.where((d[i] > 500) & (d[i] < 2000) & (np.abs(np.log(gb / zb[i])) < math.log(1.2)))[0]
            if len(j): q = rng.choice(j); c[i, 1], c[i, 2] = gla[q], glo[q]; moved += 1
        cum.append(run(P["strain"], B["strain"], c, r, 1, 30, etas.T0, etas.T2, NP // 8, 100 + rep))
    out["control zones moved, 1977-2025, sum of 12"] = report(dict(exp=sum(c["exp"] for c in cum), se=math.sqrt(sum(c["se"] ** 2 for c in cum)), n7=sum(c["n7"] for c in cum), ns=sum(c["ns"] for c in cum))); out["control_moved_share"] = round(moved / 12 / len(z), 2)
    for lab, bk, M, k, lo, hi in (("GEAR1 background", "gear1", 7.5, 1, 1, 30), ("radius x2", "strain", 7.5, 2, 1, 30), ("1-10 y", "strain", 7.5, 1, 1, 10), ("1-75 y", "strain", 7.5, 1, 1, 75), ("zones M7", "strain", 7.0, 1, 1, 30), ("zones M8", "strain", 8.0, 1, 1, 30)):
        zz, rr = zones(M, k); out["secondary " + lab + ", 1977-2025"] = report(run(P[bk], B[bk], zz, rr, lo, hi, etas.T0, etas.T2, NP // 2, 50))
    (etas.ROOT / "results/memory_test.json").write_text(json.dumps(out, indent=1)); [print(k, json.dumps(v)) for k, v in out.items()]
