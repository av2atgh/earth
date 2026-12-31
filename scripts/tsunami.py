"""Chance of a tsunami given an earthquake or an eruption, and expected numbers. Rules in MODEL.md. Usage: tsunami.py"""
import gzip, json, math, pathlib, sys
import numpy as np
from datetime import datetime
from scipy.optimize import minimize
from scipy.stats import beta, poisson
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas
RELIEF = etas.RAW / "relief/earth_relief_15m_p.grd"; YB = etas.day; out = {}
def relief():
    import h5py
    with h5py.File(RELIEF) as f: z, la, lo = np.array(f["z"], float) * float(np.ravel(f["z"].attrs.get("scale_factor", 1))[0]), np.array(f["lat"]), np.array(f["lon"])
    return (z if la[0] < la[-1] else z[::-1]), lo[0]
def around(z, lon0, la, lo, km=40.):
    """Mean water depth (m, land = 0) and share of sea within km."""
    n, m = z.shape; W, S = [], []
    for a, b in zip(la, lo):
        r = km / 111.2; i = np.arange(max(int((a - r + 90) * 4), 0), min(int((a + r + 90) * 4) + 1, n)); h = r / max(math.cos(math.radians(a)), .05); j = np.arange(math.floor((b - h - lon0) * 4), math.floor((b + h - lon0) * 4) + 1) % m; y = z[np.ix_(i, j)]; W.append(np.maximum(-y, 0).mean()); S.append((y < 0).mean())
    return np.array(W), np.array(S)
def quakes():
    """All CMT events with |Mrr|/M0, in the order of etas.load()."""
    L = gzip.open(etas.RAW / "cmt/jan76_dec25.ndk.gz", "rt", encoding="latin1").read().split("\n"); T, V = [], []
    for i in range(0, len(L) - 4, 5):
        h, m, s = L[i][16:26].split(":"); T.append((datetime(int(L[i][5:9]), int(L[i][10:12]), int(L[i][13:15])) - etas.EPOCH).total_seconds() / 86400 + (int(h) * 3600 + int(m) * 60 + float(s)) / 86400); V.append(abs(float(L[i + 3][2:9])) / float(L[i + 4][49:56]))
    C, _ = etas.load(); o = np.argsort(T); T = np.array(T)[o]; assert len(T) == len(C) and np.abs(T - C[:, 0]).max() < 1e-4; return C, np.clip(np.array(V)[o], 0, 1)
def load():
    C, V = quakes(); X = etas.xyz(C); d = [e for e in json.load(open(etas.RAW / "tsunami/tsunamis.json")) if (e.get("eventValidity") or 0) >= 3 and 1977 <= e["year"] < 2026]; hit = np.zeros(len(C)); H = np.full(len(C), -1.0); vol = []; lost = 0
    for e in d:
        if e.get("causeCode") in (4, 5, 6, 7): vol.append(e)
        if e.get("causeCode") not in (1, 2, 3, 4, 5): continue
        if not e.get("month") or not e.get("day") or e.get("latitude") is None: lost += 1; continue
        t = (datetime(e["year"], e["month"], e["day"], e.get("hour") or 0, e.get("minute") or 0) - etas.EPOCH).total_seconds() / 86400; x = etas.xyz(np.array([[0, e["latitude"], e["longitude"]]]))[0]; q = C[:, 0] - t; i = np.where((np.linalg.norm(X - x, axis=1) < 300 / etas.RE) & ((abs(q) < .021) if e.get("hour") is not None else ((q >= 0) & (q < 1.2))))[0]
        if len(i): j = i[np.argmax(C[i, 4])]; hit[j] = 1; H[j] = max(H[j], e.get("maxWaterHeight") or 0)
        else: lost += 1
    return C, V, hit, H, vol, lost
def to_sea(z, lon0, la, lo):
    """Distance (km) to the nearest 15-minute cell deeper than 50 m."""
    from scipy.spatial import cKDTree
    i, j = np.where(z < -50); q = etas.xyz(np.c_[0 * i, -90 + i / 4, lon0 + j / 4]); d = cKDTree(q).query(etas.xyz(np.c_[0 * la, la, lo]))[0]; return np.maximum(2 * etas.RE * np.arcsin(d / 2) - 15, 0)
def design(C, V, W, D): return np.c_[np.ones(len(C)), C[:, 4] - 7, C[:, 3] / 10 - 2, V, np.log1p(W / 100) - 2, np.log1p(D / 30)]
sig = lambda x: 1 / (1 + np.exp(-np.clip(x, -40, 40)))
def logit(X, y):
    f = lambda b: (np.logaddexp(0, X @ b).sum() - y @ (X @ b) + .005 * (b[1:] ** 2).sum(), X.T @ (sig(X @ b) - y) + .01 * np.r_[0, b[1:]]); r = minimize(f, np.r_[-3, np.zeros(X.shape[1] - 1)], jac=True, method="BFGS"); p = sig(X @ r.x); return r.x, np.sqrt(np.diag(np.linalg.inv((X * (p * (1 - p))[:, None]).T @ X + 1e-9 * np.eye(X.shape[1]))))
ll = lambda p, y: float((y * np.log(np.maximum(p, 1e-12)) + (1 - y) * np.log(np.maximum(1 - p, 1e-12))).sum())
def tapered(mc, b=1.0):
    """Magnitude bins above 5.767 and their share, tapered Gutenberg-Richter in moment."""
    e = np.arange(5.767, 9.81, .05); M = lambda m: 10 ** (1.5 * m); s = (M(e) / M(5.767)) ** (-b / 1.5) * np.exp((M(5.767) - M(e)) / M(mc)); return (e[:-1] + e[1:]) / 2, s[:-1] - s[1:]
if __name__ == "__main__":
    z, lon0 = relief(); C, V, hit, H, vol, lost = load(); ok = (C[:, 0] >= etas.T0) & (C[:, 0] < etas.T2) & (C[:, 3] <= 70) & (C[:, 4] >= 5.7667); C, V, hit, H = C[ok], V[ok], hit[ok], H[ok]; W, S = around(z, lon0, C[:, 1], C[:, 2]); D = to_sea(z, lon0, C[:, 1], C[:, 2]); X = design(C, V, W, D); yr = 1970 + C[:, 0] / 365.2425; blk = np.minimum(((yr - 1977) // 7).astype(int), 6); print("earthquakes", len(C), "with tsunami", int(hit.sum()), ">=1 m", int((H >= 1).sum()), "unpaired records", lost)
    for name, y in (("any", hit), ("1m", (H >= 1) * 1.0)):
        b, se = logit(X, y); g = np.zeros((7, 3)); P = np.zeros(len(y))
        for k in range(7): tr = blk != k; te = ~tr; base = np.full(te.sum(), y[tr].mean()); pm = sig(X[te, :2] @ logit(X[tr, :2], y[tr])[0]); P[te] = sig(X[te] @ logit(X[tr], y[tr])[0]); g[k] = ll(pm, y[te]) - ll(base, y[te]), ll(P[te], y[te]) - ll(pm, y[te]), y[te].sum() - P[te].sum()
        t, st = logit(np.c_[X, (yr - 2001) / 10], y); ed = [0, .003, .01, .03, .1, .3, 1.01]; cal = [dict(range=[ed[i], min(ed[i + 1], 1)], quakes=int(m.sum()), expected=round(float(P[m].sum()), 1), seen=int(y[m].sum())) for i in range(6) if (m := (P >= ed[i]) & (P < ed[i + 1])).any()]
        out[name] = dict(events=int(y.sum()), coefficients=dict(zip(["constant", "magnitude", "depth_10km", "vertical", "water", "distance_to_sea"], [[round(float(u), 2), round(float(v), 2)] for u, v in zip(b, se)])), left_out_gain=dict(magnitude_over_constant=np.round(g[:, 0], 1).tolist(), full_over_magnitude=np.round(g[:, 1], 1).tolist()), seen_minus_expected_by_block=np.round(g[:, 2], 1).tolist(), trend_per_decade=[round(float(t[-1]), 2), round(float(st[-1]), 2)], calibration=cal); print(name, json.dumps(out[name]))
        ex = lambda m, dep, v, w, ds: round(float(sig(design(np.array([[0, 0, 0, dep, m]]), np.array([v]), np.array([w]), np.array([ds])) @ b)[0]), 3); out[name]["examples"] = {f"M{m}": dict(thrust_at_sea=ex(m, 20, .8, 3000, 0), strike_slip_at_sea=ex(m, 15, .1, 3000, 0), thrust_300km_inland=ex(m, 20, .8, 0, 300)) for m in (6.5, 7, 7.5, 8, 8.5)}; print(json.dumps(out[name]["examples"]))
    # rate forecast: places known before Y give the number and the map of the next 7 years, >= 1 m
    y = (H >= 1) * 1.0; F = []; reg = np.floor((C[:, 1] + 90) / 15).astype(int) * 100 + np.floor((C[:, 2] + 180) / 30).astype(int)
    for mc in (8.5, 9.0):
        mb, sh = tapered(mc)
        for y0 in (1991, 1998, 2005, 2012, 2019):
            tr = C[:, 0] < YB(y0); te = ~tr & (C[:, 0] < YB(y0 + 7)); b = logit(X[tr], y[tr])[0]; eta = X[tr] @ b - X[tr, 1] * b[1]; r = (sig(eta[:, None] + b[1] * (mb - 7)) @ sh) / (y0 - 1977) * 7; mu = r.sum(); n = y[te].sum(); R = np.bincount(reg[tr], r, 1300) + 1e-3 * mu / 1300; U = np.bincount(reg[tr], minlength=1300) + 1e-3; U = U / U.sum() * R.sum(); o = np.bincount(reg[te], y[te], 1300); F.append(dict(corner=mc, start=y0, expected=round(float(mu), 1), seen=int(n), p_low=round(float(poisson.cdf(n, mu)), 2), p_high=round(float(poisson.sf(n - 1, mu)), 2), map_gain_over_earthquake_map=round(float((o * np.log(R / U)).sum()), 1))); print(json.dumps(F[-1]))
    out["rate_forecast_1m"] = F
    miss = np.array([((hit == 1) & (H == 0) & (blk == k)).sum() for k in range(7)]); big = [int(((C[:, 4] >= 7.5) & (blk == k)).sum()) for k in range(7)]; print("tsunamis without height by block", miss.tolist(), "| Mw >= 7.5 by block", big, "| >= 1 m", [int((y[blk == k]).sum()) for k in range(7)]); yearly = np.bincount((yr[y > 0] - 1977).astype(int), minlength=49); out["yearly_1m"] = dict(mean=round(float(yearly.mean()), 2), var_over_mean=round(float(yearly.var(ddof=1) / yearly.mean()), 2)); print(out["yearly_1m"])
    # eruptions
    import regionfit as RF; Et, Ev, Ed, Ve, before, vl, sea = RF.eruptions(); wv, sv = around(z, lon0, vl[:, 0], vl[:, 1]); cls = np.where(sea, 0, np.where(sv > 0.1, 1, 2)); vx = etas.xyz(np.c_[np.zeros(len(vl)), vl]); T = []
    for e in vol:
        if e.get("latitude") is None: continue
        d = np.linalg.norm(vx - etas.xyz(np.array([[0, e["latitude"], e["longitude"]]]))[0], axis=1) * etas.RE; act = np.zeros(len(vl), bool); t = (datetime(e["year"], e.get("month") or 7, e.get("day") or 1) - datetime(1977, 1, 1)).days; act[Ev[(Et <= t + 30) & (Et + Ed >= t - 30)]] = True; act[[v for a, b_, v in before if a <= t + 30 and b_ >= t - 30]] = True; d2 = np.where(act, d, d + 60); j = int(np.argmin(d2)); T.append((e["year"], e.get("locationName"), e.get("maxWaterHeight"), j if d[j] < 100 else -1, bool(act[j]), int(cls[j])))
    EV = {}
    for k, nm in enumerate(("underwater", "coast_or_island", "inland")):
        n = int((cls[Ev] == k).sum()); G = {(t[3], t[0]) for t in T if t[5] == k and t[4] and t[3] >= 0}; G1 = {(t[3], t[0]) for t in T if t[5] == k and t[4] and t[3] >= 0 and (t[2] or 0) >= 1}; EV[nm] = dict(eruptions=n, VEI2plus=int(((cls[Ev] == k) & (Ve >= 2)).sum()), **{lab: dict(tsunami_years=len(s), per_eruption=round(len(s) / n, 4), interval=[round(float(beta.ppf(.025, len(s) + .5, n - len(s) + .5)), 4), round(float(beta.ppf(.975, len(s) + .5, n - len(s) + .5)), 4)], volcanoes=len({a for a, _ in s})) for lab, s in (("any", G), ("1m", G1))}); print(nm, json.dumps(EV[nm]))
    print("no eruption under way or no volcano near:", [t[:3] for t in T if not t[4] or t[3] < 0]); out["eruptions"] = EV; (etas.ROOT / "results/tsunami.json").write_text(json.dumps(out, indent=1))
