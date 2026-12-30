"""Score GEAR1 and its smoothed-seismicity parent on shallow CMT earthquakes after 2013.

Test events: Global CMT, centroid depth <= 70 km, M0 >= 10^17.7 N m (Mw 5.767 in GEAR1's
convention), or Mw >= 7. Neither model used any of them. Scores in bits per earthquake:
I1 = mean log2(rate density at the event / global mean density), Kagan (2009). With both totals
set to the observed count, I1 is also the Poisson information gain over a uniform Earth.
Writes results/gear1_scores.json.
"""
import gzip, json, math, pathlib, zipfile
import numpy as np
from datetime import datetime, timedelta

ROOT = pathlib.Path(__file__).resolve().parents[1]; RAW = ROOT / "data/raw"
Y0, Y1 = 2014, 2025
rng = np.random.default_rng(1)
NLAT, NLON = 1800, 3600                    # rows from north to south, columns from 180 W

def cached(name, build):
    p = ROOT / "data/cache" / f"{name}.npy"
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True); np.save(p, build())
    return np.load(p)

def grd(name):
    s = (RAW / "gear1" / name).read_text().split("Area integral")[0].split("\n", 2)[2]
    return np.array(s.replace("D", "E").split(), float).reshape(NLAT, NLON)

def smoothed():
    z = zipfile.ZipFile(RAW / "gear1/GL_HAZTBLT_M5_B2_2013.zip")
    with z.open(z.namelist()[0]) as f:
        for _ in range(16): f.readline()
        out = np.empty(NLAT * NLON); 
        for i, line in enumerate(f):
            if i >= out.size: break
            c = line.split(None, 3); out[i] = float(c[2])
            if i in (0, 1, 3600): lonlat[i] = (float(c[0]), float(c[1]))
    assert lonlat[0] == (-179.95, 89.95) and lonlat[1][0] == -179.85 and lonlat[3600][1] == 89.85
    return out.reshape(NLAT, NLON)
lonlat = {}

lat = 89.95 - 0.1 * np.arange(NLAT)
area = np.cos(np.radians(lat)) * math.radians(0.1) * 2 * math.sin(math.radians(0.05)) * 6371000.0 ** 2   # m^2
H5 = cached("gear1_5p767", lambda: grd("GEAR1_5p767_2014plus_from_XML.grd.txt"))
H7 = cached("gear1_7p00", lambda: grd("GEAR1_7p00_2014plus_from_XML.grd.txt"))
S = cached("smoothed_5p767", smoothed)
YEAR = 365.25 * 86400

def cmt():
    L = gzip.open(RAW / "cmt/jan76_dec25.ndk.gz", "rt", encoding="latin1").read().split("\n")
    ev = []
    for i in range(0, len(L) - 4, 5):
        d = L[i][5:15]; h, m, s = L[i][16:26].split(":")
        t = datetime(int(d[:4]), int(d[5:7]), int(d[8:10])) + timedelta(hours=int(h), minutes=int(m), seconds=float(s))
        c = L[i + 2]; t += timedelta(seconds=float(c[9:18]))
        m0 = float(L[i + 4][49:56]) * 10.0 ** (int(L[i + 3][:2]) - 7)
        ev.append((t.year + (t - datetime(t.year, 1, 1)).total_seconds() / YEAR, float(c[22:29]), float(c[34:42]),
                   float(c[47:53]), 2 / 3 * (math.log10(m0) - 9.05), m0))
    a = np.array(ev)
    assert (np.abs(a[:, 1]) <= 90).all() and (np.abs(a[:, 2]) <= 180).all()
    assert np.mean(np.abs(a[:, 1:3] * 10 - np.round(a[:, 1:3] * 10)) > 1e-6, axis=0).min() > 0.5   # two decimals kept
    return a[np.argsort(a[:, 0], kind="stable")]

def cells(e):
    i = np.clip(((90 - e[:, 1]) / 0.1).astype(int), 0, NLAT - 1)
    return i, (((e[:, 2] + 180) / 0.1).astype(int)) % NLON

def bits(R, e):
    mean = (R.sum(1) * area).sum() / (area.sum() * NLON); i, j = cells(e)
    return np.log2(R[i, j] / mean)

def mainshocks(e):
    """Gardner-Knopoff windows, larger events first."""
    keep = np.ones(len(e), bool); p, l = np.radians(e[:, 1]), np.radians(e[:, 2])
    for k in np.argsort(-e[:, 4]):
        if not keep[k]: continue
        m = e[k, 4]; T = 10 ** (0.032 * m + 2.7389 if m >= 6.5 else 0.5409 * m - 0.547) / 365.25; D = 10 ** (0.1238 * m + 0.983)
        c = np.sin(p[k]) * np.sin(p) + np.cos(p[k]) * np.cos(p) * np.cos(l - l[k])
        w = (6371 * np.arccos(np.clip(c, -1, 1)) <= D) & (np.abs(e[:, 0] - e[k, 0]) <= T); w[k] = False
        keep[w & (e[:, 4] <= m)] = False
    return keep

def yearboot(x, yr, n=4000):
    """95% interval resampling whole years, so sequences stay together."""
    ys = np.arange(Y0, Y1 + 1); s = np.array([x[yr == y].sum() for y in ys]); c = np.array([(yr == y).sum() for y in ys])
    k = rng.integers(0, len(ys), (n, len(ys))); b = s[k].sum(1) / c[k].sum(1)
    return [round(float(v), 3) for v in np.percentile(b, [2.5, 97.5])]

def main():
    E = cmt(); E = E[(E[:, 3] <= 70)]
    T5 = E[(E[:, 0] >= Y0) & (E[:, 0] < Y1 + 1) & (E[:, 5] >= 10 ** 17.7 * 0.9999)]
    T7 = T5[T5[:, 4] >= 6.9999 - 0.0]
    out = {"area_check": round(float(area.sum() * NLON / (4 * math.pi * 6371000.0 ** 2)), 6)}
    cal = E[(E[:, 0] >= 1977) & (E[:, 0] < 2014) & (E[:, 5] >= 10 ** 17.7 * 0.9999)]
    out["events_1977_2013"] = [len(cal), "published learning catalogue: 6476"]

    for name, R, T, base in (("M5.767", H5, T5, S), ("M7", H7, T7, None)):
        yr = T[:, 0].astype(int); pred = float((R.sum(1) * area).sum() * YEAR); n = np.array([(yr == y).sum() for y in range(Y0, Y1 + 1)])
        h = bits(R, T); keep = mainshocks(T)
        r = dict(n=len(T), predicted_per_year=round(pred, 2), observed_per_year=round(len(T) / len(n), 2), yearly_counts=n.tolist(),
                 fano=round(float(n.var(ddof=1) / n.mean()), 2), I1=round(float(h.mean()), 3), I1_ci=yearboot(h, yr),
                 I1_yearly=[round(float(h[yr == y].mean()), 2) for y in range(Y0, Y1 + 1)],
                 mainshocks=int(keep.sum()), I1_mainshocks=round(float(h[keep].mean()), 3))
        # S-test: score expected if events really came from the forecast (independent events)
        P = (R * area[:, None]).ravel(); c = np.cumsum(P); lb = np.log2(R / (P.sum() / (area.sum() * NLON))).ravel()
        for lab, x in (("all", h), ("mainshocks", h[keep])):
            sim = lb[np.searchsorted(c, rng.random((2000, len(x))) * c[-1])].mean(1)
            r[f"S_test_{lab}"] = dict(expected=round(float(sim.mean()), 3), quantile=round(float((sim <= x.mean()).mean()), 4))
        # calibration: ten zones holding equal forecast rate, from quietest to most active
        o = np.argsort(R.ravel()); q = np.empty(o.size); q[o] = np.cumsum(P[o]) / P.sum(); i, j = cells(T); z = np.minimum((q[i * NLON + j] * 10).astype(int), 9)
        r["zones_observed"] = np.bincount(z, minlength=10).tolist(); r["zones_mainshocks"] = np.bincount(z[keep], minlength=10).tolist()
        r["zones_area_percent"] = [round(100 * float((area.repeat(NLON)[(q > a / 10) & (q <= (a + 1) / 10 + 1e-12)]).sum() / (area.sum() * NLON)), 2) for a in range(10)]
        if base is not None:
            s = bits(base, T); d = h - s
            r["smoothed_I1"] = round(float(s.mean()), 3); r["smoothed_yearly"] = [round(float(s[yr == y].mean()), 2) for y in range(Y0, Y1 + 1)]
            r["gain_over_smoothed"] = round(float(d.mean()), 3); r["gain_ci"] = yearboot(d, yr); r["gain_mainshocks"] = round(float(d[keep].mean()), 3)
            r["years_gear1_wins"] = int(sum(d[yr == y].mean() > 0 for y in range(Y0, Y1 + 1)))
        k = np.argsort(h)[:6]; r["worst"] = [[round(float(v), 2) for v in (*T[a, :5], h[a])] for a in k]
        out[name] = r
    (ROOT / "results/gear1_scores.json").write_text(json.dumps(out, indent=1))
    for k, v in out.items():
        print(k, v if not isinstance(v, dict) else ""); [print("  ", a, b) for a, b in v.items()] if isinstance(v, dict) else None

if __name__ == "__main__":
    main()
