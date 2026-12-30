"""Issue a worldwide forecast of shallow Mw >= 5.77 and Mw >= 7 earthquakes for the next 1 and 30 days.
Model: GEAR1 map + ETAS triggering of DECAY_TEST.md (past_map main 15, fit 1995-2013). Rules in FORECASTS.md.
Usage: forecast.py issue | hindcast YYYY-MM-DD   (hindcast only prints; it is never archived)"""
import csv, gzip, hashlib, io, json, math, pathlib, subprocess, sys
from datetime import datetime, timedelta, timezone
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, past_map as P
RE = etas.RE; M = P.M; OUT = etas.ROOT / "forecasts"; WIN = {"1d": 1, "30d": 30}; ST = 0.5; NA, NO = 360, 720
W = json.load(open(P.name("main", 15, 1995, 2014, 1994))); TH = np.array(W["v"][:7])
GLA, GLO = np.meshgrid(90 - ST * (np.arange(NA) + .5), -180 + ST * (np.arange(NO) + .5), indexing="ij"); GLA, GLO = GLA.ravel(), GLO.ravel()
CELL = np.radians(ST) * RE ** 2 * (np.sin(np.radians(GLA + ST / 2)) - np.sin(np.radians(GLA - ST / 2))); X = etas.xyz(np.c_[GLA, GLA, GLO]); TREE = cKDTree(X)
def block(name): B = np.load(etas.CACHE / name) * etas.AREA[:, None]; return B.reshape(NA, 5, NO, 5).sum((1, 3)).ravel()
H5, H7 = block("gear1_5p767.npy"), block("gear1_7p00.npy"); BG = H5 / H5.sum()
def _cal():
    T = P.TARG; k = (T[:, 0] >= etas.T0) & (T[:, 0] < etas.T1); a, b = np.load(etas.CACHE / "gear1_5p767.npy"), np.load(etas.CACHE / "gear1_7p00.npy"); return (T[k, 4] >= 6.9999).sum() / (etas.at(b, T[k]) / etas.at(a, T[k])).sum()
SHARE = _cal() * H7 / np.maximum(H5, 1e-300)                     # local share of Mw >= 7

def mu(w):
    f0, f1 = map(etas.day, W["years"]); D = etas.Data(P.TRIG, P.TARG[P.TARG[:, 0] >= f0][:50], f0, f1); return (W["n"] - M.expected(D, TH, f0, f1, w)) / (f1 - f0)
def recent(t):
    """All shallow M >= 4.95 of the last 60 days, fresh from USGS; replaces the frozen catalogue there."""
    s = etas.EPOCH + timedelta(days=t - 60); u = ("https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv&minmagnitude=4.95&maxdepth=70&eventtype=earthquake&orderby=time-asc&starttime=" + s.isoformat(timespec="seconds"))
    txt = subprocess.run(["curl", "-sf", "-m", "90", u], capture_output=True, text=True, check=True).stdout; E = [((datetime.fromisoformat(r["time"].replace("Z", "+00:00")).replace(tzinfo=None) - etas.EPOCH).total_seconds() / 86400, float(r["latitude"]), float(r["longitude"]), float(r["depth"] or 0), float(r["mag"])) for r in csv.DictReader(io.StringIO(txt))]
    assert 20 < len(E) < 5000, len(E); return np.r_[P.TRIG[P.TRIG[:, 0] < t - 60], np.array(E)], txt
def make(trig, t, w, m):
    """Expected Mw >= 5.77 per cell in t..t+w. Each trigger's kernel is evaluated at cell centres and rescaled to keep its total."""
    U = trig[trig[:, 0] < t - etas.LAG]; dm = U[:, 4] - 5; c, p, _ = M.time(TH, dm); q = 1 + math.exp(TH[6]); a = t - U[:, 0]
    n = math.exp(TH[0]) * 10 ** (TH[1] * dm) * P.decay.omori(a, a + w, c, p, None); D = math.exp(2 * TH[4]) * 10 ** (TH[5] * dm); R = etas.reach(U[:, 4]); XU = etas.xyz(U); f = np.zeros(len(X)); o = np.argsort(R)
    for k in np.array_split(o, 60):
        nb = TREE.query_ball_point(XU[k], 2 * np.sin(np.maximum(R[k], 60) / RE / 2)); L = np.array([len(x) for x in nb]); j = np.concatenate(nb).astype(int); i = np.repeat(np.arange(len(k)), L)
        r2 = (2 * RE * np.arcsin(np.minimum(np.linalg.norm(X[j] - XU[k][i], axis=1) / 2, 1))) ** 2; g = (1 + r2 / D[k][i]) ** -q * CELL[j]; f += np.bincount(j, g / np.bincount(i, g, len(k))[i] * n[k][i], len(X))
    return m * w * BG + f, float(n.sum())
def zones(F5, F7, w, n=8, rad=300):
    """Places with the highest chance of an Mw >= 7 within 300 km, and the ratio to the GEAR1 long-term rate."""
    top = np.argsort(-F7)[:4000]; nb = TREE.query_ball_point(X[top], 2 * math.sin(rad / RE / 2)); s = np.array([F7[x].sum() for x in nb]); base = np.array([H7[x].sum() * SEC(w) for x in nb]); out = []; used = np.zeros(len(top), bool)
    for i in np.argsort(-s):
        if used[i]: continue
        used |= np.linalg.norm(X[top] - X[top[i]], axis=1) < 2 * math.sin(2 * rad / RE / 2); out.append(dict(lat=float(GLA[top[i]]), lon=float(GLO[top[i]]), p7=float(1 - math.exp(-s[i])), ratio=float(s[i] / base[i]), p577=float(1 - math.exp(-F5[nb[i]].sum()))))
        if len(out) == n: return out
def SEC(w): return w * 86400 * 1e6 * K7
K7 = float((np.load(etas.CACHE / "gear1_7p00.npy") * etas.AREA[:, None]).sum() / H7.sum())      # 1: H7 already holds rate x km^2, per second and m^2
def run(trig, t):
    r = {}
    for lab, w in WIN.items(): F5, nt = make(trig, t, w, mu(w)); F7 = F5 * SHARE; r[lab] = (F5, F7, dict(expected577=round(float(F5.sum()), 3), expected7=round(float(F7.sum()), 4), p7_world=round(1 - math.exp(-F7.sum()), 3), triggered=round(nt, 3), highest=[{k: float("%.3g" % v) for k, v in z.items()} for z in zones(F5, F7, w)]))
    return r
if __name__ == "__main__":
    if sys.argv[1] == "hindcast":
        d = datetime.fromisoformat(sys.argv[2]); t = (d - etas.EPOCH).total_seconds() / 86400; r = run(P.TRIG[P.TRIG[:, 0] < t], t); F5, F7, s = r["30d"]; O = P.TRIG[(P.TRIG[:, 0] >= t) & (P.TRIG[:, 0] < t + 30) & (P.TRIG[:, 4] >= 5.75)]; print(sys.argv[2], "expected", s["expected577"], "observed(ComCat M>=5.8 as listed)", len(O), "| M7 expected", s["expected7"], "observed", int((O[:, 4] >= 6.95).sum()), flush=True)
        if len(sys.argv) > 3:                                                      # check cells against the exact formula
            e = np.c_[np.full(5, t + 0.5), GLA[(q := np.argsort(-F5)[[3, 30, 300, 1000, 5000]])], GLO[q], np.zeros((5, 2))]; hr = np.zeros(5)
            for h in np.linspace(0, 30, 121)[:-1] + 0.125: e[:, 0] = t + h; hr += M.trig(etas.Data(P.TRIG[P.TRIG[:, 0] < t], e, -1e9, 1e9), TH) * 0.25
            ex = hr * CELL[q] + mu(30) * 30 * BG[q]; print("cell / exact:", np.round(F5[q] / ex, 3))
    else:
        now = datetime.now(timezone.utc).replace(tzinfo=None, microsecond=0); t = (now - etas.EPOCH).total_seconds() / 86400; trig, txt = recent(t); r = run(trig, t); d = OUT / now.strftime("%Y-%m-%dT%H%MZ"); d.mkdir(parents=True)
        for lab in r: np.savez_compressed(d / f"cells_{lab}.npz", **{f"log2_{n}": np.round(np.log2(np.maximum(r[lab][i], 1e-30)), 2).astype(np.float16) for i, n in ((0, "mw577"), (1, "mw7"))})
        (d / "recent_events.csv.gz").write_bytes(gzip.compress(txt.encode(), mtime=0)); S = dict(issued_utc=now.isoformat() + "Z", windows_days=WIN, grid="0.5 degree cells, rows from 90N, columns from 180W; log2 of expected number per cell", last_event_used=str(etas.EPOCH + timedelta(days=float(trig[-1, 0])))[:19], theta=TH.tolist(), mu_per_day={k: mu(w) for k, w in WIN.items()}, code=subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=etas.ROOT).stdout.strip(), summary={k: v[2] for k, v in r.items()})
        S["sha256"] = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(d.iterdir())}; (d / "summary.json").write_text(json.dumps(S, indent=1)); print(d); print(json.dumps(S["summary"], indent=1)); subprocess.run(["du", "-sh", str(d)])
