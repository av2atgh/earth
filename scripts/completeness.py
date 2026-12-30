"""Completeness of the stage-0 catalogues. Reads data/raw, writes results/completeness.json.

Start of the complete window: change point in yearly counts, with a permutation test
(years shuffled, so overdispersion from aftershocks is kept to within a year). The test is
repeated on the later part until no significant RISE is left. A real rise in the rate cannot
be told apart from better recording.
"""
import csv, glob, gzip, json, math, pathlib
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]; RAW = ROOT / "data" / "raw"
LAST = 2025                                # last full year
rng = np.random.default_rng(1)

def lr(x):
    """Poisson log-likelihood ratio of one change point; x is (..., years)."""
    n = x.shape[-1]; c = np.cumsum(x, -1)[..., :-1]; tot = x.sum(-1, keepdims=True)
    k = np.arange(1, n)
    f = lambda s, m: np.where(s > 0, s * np.log(np.maximum(s, 1e-12) / m), 0.0)
    L = f(c, k) + f(tot - c, n - k) - f(tot, n)
    return np.where((k >= 5) & (n - k >= 10), L, -np.inf)

def windows(years, start, nperm=2000, alpha=0.01):
    x = np.bincount(np.asarray(years, int) - start, minlength=LAST - start + 1)[:LAST - start + 1].astype(float)
    s, steps = 0, []
    while len(x) - s >= 20 and x[s:].sum() >= 10:
        y = x[s:]; L = lr(y); k = int(np.argmax(L)) + 1
        null = lr(rng.permuted(np.tile(y, (nperm, 1)), axis=1)).max(-1)
        p = (1 + (null >= L.max()).sum()) / (nperm + 1)
        a, b = y[:k].mean(), y[k:].mean()
        if p > alpha: break
        steps.append(dict(year=start + s + k, before=round(a, 2), after=round(b, 2), p=round(float(p), 4)))
        if b < a: break                    # a fall is reported, not used as a start
        s += k
    rises = [t for t in steps if t["after"] > t["before"]]
    first = rises[-1]["year"] if rises else start
    y = x[first - start:]
    return dict(complete_from=first, n=int(y.sum()), rate=round(float(y.mean()), 2),
                fano=round(float(y.var(ddof=1) / y.mean()), 2) if y.sum() else None, steps=steps)

def mc_b(m):
    """Maximum curvature + 0.2, and Aki-Utsu b for 0.1 bins."""
    m = np.round(m, 1); v, c = np.unique(m, return_counts=True)
    mc = v[np.argmax(c)] + 0.2; t = m[m >= mc - 1e-6]
    return round(float(mc), 1), round(float(np.log10(np.e) / (t.mean() - mc + 0.05)), 2), len(t)

out = {}
files = sorted(glob.glob(str(RAW / "usgs/*.csv")))
Y, M, T, typ = [], [], [], []
ids = set(); dup = 0
for f in files:
    for r in csv.DictReader(open(f, newline="", encoding="utf-8")):
        if r["id"] in ids: dup += 1; continue
        ids.add(r["id"]); Y.append(int(r["time"][:4])); M.append(float(r["mag"])); T.append(r["magType"].lower()); typ.append(r["type"])
if files:
    Y, M, T, typ = map(np.array, (Y, M, T, typ)); q = typ == "earthquake"
    out["earthquakes"] = dict(files=len(files), rows=len(Y), duplicates=dup, not_earthquake=int((~q).sum()),
        magtypes={k: int(v) for k, v in sorted(zip(*np.unique(T, return_counts=True)), key=lambda z: -z[1])[:8]})
    Y, M, T = Y[q], M[q], T[q]
    out["earthquakes"]["mc"] = {f"{a}-{min(a+4, LAST)}": mc_b(M[(Y >= a) & (Y < a + 5)]) for a in range(1975, 2026, 5) if ((Y >= a) & (Y < a+5)).sum() > 500}
    for m, s in ((5.0, 1973), (5.5, 1900), (6.0, 1900), (6.5, 1900), (7.0, 1900), (7.5, 1900), (8.0, 1900)):
        out["earthquakes"][f"M>={m}"] = windows(Y[(M >= m) & (Y <= LAST) & (Y >= s)], s)

# CMT: one moment-magnitude scale throughout, so scale changes cannot mimic a rate change
L = gzip.open(RAW / "cmt/jan76_dec25.ndk.gz", "rt", encoding="latin1").read().split("\n")
cy, cm = [], []
for i in range(0, len(L) - 4, 5):
    cy.append(int(L[i][5:9])); cm.append(2 / 3 * (math.log10(float(L[i+4][49:56])) + int(L[i+3][:2]) - 16.1))
cy, cm = np.array(cy), np.round(cm, 1)
out["cmt"] = dict(events=len(cy), mc={f"{a}-{a+4}": mc_b(cm[(cy >= a) & (cy < a + 5)]) for a in range(1976, 2026, 5)})
for m in (5.5, 6.0, 6.5, 7.0, 7.5):
    out["cmt"][f"Mw>={m}"] = windows(cy[cm >= m], 1976)

E = [r for r in csv.DictReader(open(RAW / "volcano/eruptions.csv", newline="", encoding="utf-8"))
     if r["Activity_Type"] == "Confirmed Eruption" and r["StartDateYear"]]
ey = np.array([int(r["StartDateYear"]) for r in E]); vei = np.array([float(r["ExplosivityIndexMax"] or -1) for r in E])
out["eruptions"] = dict(confirmed=len(E), since_1900=int((ey >= 1900).sum()),
    no_vei_by_decade={int(d): round(float((vei[(ey >= d) & (ey < d + 10)] < 0).mean()), 2) for d in range(1900, 2030, 10)},
    no_month_since_1900=int(sum(1 for r in E if int(r["StartDateYear"]) >= 1900 and r["StartDateMonth"] in ("", "0"))))
for v in (-1, 2, 3, 4):
    out["eruptions"]["all" if v < 0 else f"VEI>={v}"] = windows(ey[(vei >= v) & (ey >= 1800) & (ey <= LAST)], 1800)

S = json.load(open(RAW / "tsunami/tsunamis.json"))
ok = [r for r in S if r.get("eventValidity", 0) >= 3 and r.get("year") is not None]
sy = np.array([r["year"] for r in ok]); h = np.array([r.get("maxWaterHeight") or 0 for r in ok]); cc = np.array([r.get("causeCode", -1) for r in ok])
new = sy >= 1900
out["tsunamis"] = dict(rows=len(S), valid=len(ok), since_1900=int(new.sum()),
    no_height_since_1900=int(((h == 0) & new).sum()), cause_codes_since_1900={int(k): int(v) for k, v in zip(*np.unique(cc[new], return_counts=True))})
for t in (0, 1, 2, 5):
    out["tsunamis"][f"height>={t}m"] = windows(sy[(h >= t) & (sy >= 1800) & (sy <= LAST)], 1800)

(ROOT / "results").mkdir(exist_ok=True)
(ROOT / "results/completeness.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=None, separators=(",", ":")).replace('},"', '},\n"'))
