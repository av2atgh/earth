"""Global ETAS: fit on 1977-2013, score on 2014-2025 against GEAR1.

Rate of target events (shallow CMT, Mw >= 5.767) per day and km^2:
  mu u(x) + sum_i K 10^(a (m_i-5)) (t-t_i+c)^-p f(r_i; m_i),   t - t_i > 2 minutes
  f = (q-1)/(pi D) (1+r^2/D)^-q, cut and normalised at R(m), D = d^2 10^(g (m-5))
Triggers: ComCat M >= 5 ("aux") or CMT Mw >= 5.5 ("cmt"), depth <= 70 km.
The 2-minute floor keeps an event listed in both catalogues from triggering itself.
Usage: etas.py fit NAME TRIG BACK | synth SEED | score
"""
import csv, glob, gzip, json, math, pathlib, sys
from datetime import datetime, timezone, timedelta
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree

ROOT = pathlib.Path(__file__).resolve().parents[1]; RAW = ROOT / "data/raw"; CACHE = ROOT / "data/cache"
EPOCH = datetime(1970, 1, 1); LAG = 2 / 1440.0
day = lambda y: (datetime(y, 1, 1) - EPOCH).total_seconds() / 86400
T0, T1, T2 = day(1977), day(2014), day(2026)
RE = 6371.0; NLAT, NLON = 1800, 3600
NAMES = ["K", "a", "c", "p", "d", "g", "q"]
START = np.array([math.log(0.01), 0.9, math.log(0.02), 1.1, math.log(8.0), 0.5, math.log(0.6)])   # logs of K,c,d,q-1

def load():
    f = CACHE / "events.npz"
    if not f.exists():
        L = gzip.open(RAW / "cmt/jan76_dec25.ndk.gz", "rt", encoding="latin1").read().split("\n"); ev = []
        for i in range(0, len(L) - 4, 5):
            h, m, s = L[i][16:26].split(":"); c = L[i + 2]
            t = datetime(int(L[i][5:9]), int(L[i][10:12]), int(L[i][13:15])) + timedelta(hours=int(h), minutes=int(m), seconds=float(s))
            m0 = float(L[i + 4][49:56]) * 10.0 ** (int(L[i + 3][:2]) - 7)
            ev.append(((t - EPOCH).total_seconds() / 86400, float(c[22:29]), float(c[34:42]), float(c[47:53]), 2 / 3 * (math.log10(m0) - 9.05)))
        C = np.array(ev); C = C[np.argsort(C[:, 0])]; U = []
        for g in glob.glob(str(RAW / "usgs/m4_*.csv")):
            for r in csv.DictReader(open(g, newline="", encoding="utf-8")):
                if r["type"] == "earthquake" and float(r["mag"]) >= 4.95 and float(r["depth"] or 0) <= 70:
                    t = datetime.fromisoformat(r["time"].replace("Z", "+00:00")).astimezone(timezone.utc).replace(tzinfo=None)
                    U.append(((t - EPOCH).total_seconds() / 86400, float(r["latitude"]), float(r["longitude"]), float(r["depth"] or 0), float(r["mag"])))
        U = np.array(U); np.savez(f, cmt=C, aux=U[np.argsort(U[:, 0])])
    z = np.load(f); return z["cmt"], z["aux"]

lat = 89.95 - 0.1 * np.arange(NLAT)
AREA = np.cos(np.radians(lat)) * math.radians(0.1) * 2 * math.sin(math.radians(0.05)) * RE ** 2            # km^2

def background(name):
    """Density per km^2 integrating to 1 over the globe."""
    H, S = np.load(CACHE / "gear1_5p767.npy"), np.load(CACHE / "smoothed_5p767.npy")
    S = S * (H.sum(1) * AREA).sum() / (S.sum(1) * AREA).sum()
    B = {"gear1": H, "smooth": S, "strain": H ** 2.5 / S ** 1.5, "uniform": np.ones_like(H)}[name]   # H ~ S^0.6 T^0.4
    return B / (B.sum(1) * AREA).sum()

def at(B, e):
    return B[np.clip(((90 - e[:, 1]) / 0.1).astype(int), 0, NLAT - 1), ((e[:, 2] + 180) / 0.1).astype(int) % NLON]

def xyz(e):
    p, l = np.radians(e[:, 1]), np.radians(e[:, 2]); return np.c_[np.cos(p) * np.cos(l), np.cos(p) * np.sin(l), np.sin(p)]

reach = lambda m: np.minimum(300 * 10 ** (0.5 * (m - 5)), 4000.0)      # km, about 100 rupture lengths at M5

class Data:
    def __init__(s, trig, targ, t0, t1, known_until=None):
        """known_until: function giving, for target times, the latest usable trigger time."""
        targ = targ[(targ[:, 0] >= t0) & (targ[:, 0] < t1)]; trig = trig[trig[:, 0] < t1 - LAG]
        s.trig, s.targ, s.t0, s.t1 = trig, targ, t0, t1
        lim = targ[:, 0] - LAG if known_until is None else np.minimum(targ[:, 0] - LAG, known_until(targ[:, 0]))
        X, Z = xyz(trig), xyz(targ); I, J, R = [], [], []
        for lo in np.arange(4.9, 9.6, 0.5):                            # search radius by magnitude class
            k = np.where((trig[:, 4] >= lo) & (trig[:, 4] < lo + 0.5))[0]
            if not len(k): continue
            tree = cKDTree(X[k]); rad = 2 * math.sin(min(reach(lo + 0.5) / RE, math.pi) / 2)
            for a in range(0, len(targ), 500):
                nb = tree.query_ball_point(Z[a:a + 500], rad)
                j = np.repeat(np.arange(a, min(a + 500, len(targ))), [len(n) for n in nb]); i = k[np.concatenate([np.array(n, int) for n in nb])] if len(j) else np.array([], int)
                ok = trig[i, 0] < lim[j]; i, j = i[ok], j[ok]
                r = 2 * RE * np.arcsin(np.minimum(np.linalg.norm(X[i] - Z[j], axis=1) / 2, 1)); ok = r <= reach(trig[i, 4])
                I.append(i[ok]); J.append(j[ok]); R.append(r[ok])
        s.i, s.j, s.r2 = np.concatenate(I), np.concatenate(J), np.concatenate(R) ** 2
        s.dt = targ[s.j, 0] - trig[s.i, 0]; s.dm = trig[:, 4] - 5

    def parts(s, th):
        K, a, c, p, d, g, q = math.exp(th[0]), th[1], math.exp(th[2]), th[3], math.exp(th[4]), th[5], 1 + math.exp(th[6])
        kap = K * 10 ** (a * s.dm); D = d * d * 10 ** (g * s.dm); Rm2 = reach(s.trig[:, 4]) ** 2
        A = kap * (q - 1) / (math.pi * D) / (1 - (1 + Rm2 / D) ** (1 - q))
        return np.bincount(s.j, A[s.i] * (s.dt + c) ** -p * (1 + s.r2 / D[s.i]) ** -q, len(s.targ)), kap, c, p

    @staticmethod
    def omori(x, y, c, p):
        return np.log((y + c) / (x + c)) if abs(p - 1) < 1e-6 else ((y + c) ** (1 - p) - (x + c) ** (1 - p)) / (1 - p)

    def expected(s, kap, c, p):
        t = s.trig[:, 0]; x = np.maximum(s.t0 - t, LAG); y = s.t1 - t
        return float((kap * np.where(y > x, s.omori(x, np.maximum(y, x), c, p), 0)).sum())

def fit(D, u):
    """The best mu for given triggering parameters is found inside, so 7 parameters are searched."""
    T, N = D.t1 - D.t0, len(D.targ)
    def nll(th, full=False):
        if not (0 < th[1] < 3 and 0.3 < th[3] < 3 and -1 < th[5] < 3 and abs(th[6]) < 4 and -12 < th[2] < 4 and -4 < th[4] < 7): return 1e9
        tr, kap, c, p = D.parts(th); mu = max(N * 0.3 / T, 1e-6)
        for _ in range(60):                                             # EM steps for mu, monotone
            new = (mu * u / (mu * u + tr)).sum() / T
            if abs(new - mu) < 1e-9 * mu: break
            mu = new
        f = -(np.log(mu * u + tr).sum() - mu * T - D.expected(kap, c, p))
        return (f, mu) if full else f
    th = START.copy()
    for step in (1e-4, 1e-5):
        r = minimize(nll, th, method="L-BFGS-B", options=dict(maxiter=150, eps=step)); th = r.x
    f, mu = nll(th, True); n = len(th); h = 1e-3; Hs = np.zeros((n, n)); e = np.eye(n) * h
    for a in range(n):
        for b in range(a, n):
            Hs[a, b] = Hs[b, a] = (nll(th + e[a] + e[b]) - nll(th + e[a] - e[b]) - nll(th - e[a] + e[b]) + nll(th - e[a] - e[b])) / (4 * h * h)
    se = np.sqrt(np.abs(np.diag(np.linalg.pinv(Hs)))); tr, kap, c, p = D.parts(th)
    val = [math.exp(th[0]), th[1], math.exp(th[2]), th[3], math.exp(th[4]), th[5], 1 + math.exp(th[6])]
    ser = [val[0] * se[0], se[1], val[2] * se[2], se[3], val[4] * se[4], se[5], (val[6] - 1) * se[6]]
    return dict(theta=th.tolist(), mu_per_year=mu * 365.25, loglik=-f, targets=N, pairs=len(D.i), triggered_fraction=1 - mu * T / N,
                expected=mu * T + D.expected(kap, c, p), par={k: [round(v, 4), round(s, 4)] for k, v, s in zip(NAMES, val, ser)}, message=str(r.message))

def setup(trig):
    C, U = load(); C = C[C[:, 3] <= 70]
    return C[C[:, 4] >= 2 / 3 * 8.65 - 1e-4], (U if trig == "aux" else C[C[:, 4] >= 5.45])

def save(name, d):
    (ROOT / "results").mkdir(exist_ok=True); (ROOT / f"results/etas_{name}.json").write_text(json.dumps(d, indent=1)); print(name, json.dumps(d))

if __name__ == "__main__":
    if sys.argv[1] == "fit":
        name, trig, back = sys.argv[2:5]; targ, tr = setup(trig); D = Data(tr, targ, T0, T1)
        save(name, dict(trig=trig, back=back, **fit(D, at(background(back), D.targ))))
    elif sys.argv[1] == "synth":                                        # targets drawn from known parameters, real triggers
        rng = np.random.default_rng(int(sys.argv[2])); _, tr = setup("aux"); tr = tr[tr[:, 0] < T1]
        K, a, c, p, d, g, q = true = 0.012, 1.0, 0.03, 1.12, 9.0, 0.6, 1.7; mu = 100 / 365.25
        kap = K * 10 ** (a * (tr[:, 4] - 5)); x = np.maximum(T0 - tr[:, 0], LAG); y = T1 - tr[:, 0]
        k = np.repeat(np.arange(len(tr)), rng.poisson(kap * Data.omori(x, y, c, p))); v = rng.random((4, len(k)))
        t = ((x[k] + c) ** (1 - p) * (1 - v[0]) + v[0] * (y[k] + c) ** (1 - p)) ** (1 / (1 - p)) - c
        Dm = d * d * 10 ** (g * (tr[k, 4] - 5)); F = 1 - (1 + reach(tr[k, 4]) ** 2 / Dm) ** (1 - q)
        r = np.sqrt(Dm * ((1 - v[1] * F) ** (1 / (1 - q)) - 1)) / RE; az = 2 * math.pi * v[2]; la = np.radians(tr[k, 1])
        l2 = np.arcsin(np.sin(la) * np.cos(r) + np.cos(la) * np.sin(r) * np.cos(az))
        lo = np.radians(tr[k, 2]) + np.arctan2(np.sin(az) * np.sin(r) * np.cos(la), np.cos(r) - np.sin(la) * np.sin(l2))
        B = background("strain"); nb = rng.poisson(mu * (T1 - T0)); cs = np.cumsum((B * AREA[:, None]).ravel()); z = np.searchsorted(cs, rng.random(nb) * cs[-1])
        bg = np.c_[rng.uniform(T0, T1, nb), 90 - 0.1 * (z // NLON + rng.random(nb)), -180 + 0.1 * (z % NLON + rng.random(nb))]
        E = np.r_[bg, np.c_[tr[k, 0] + t, np.degrees(l2), (np.degrees(lo) + 180) % 360 - 180]]; E = np.c_[E, np.zeros((len(E), 2))]
        D = Data(tr, E, T0, T1); save("synth" + sys.argv[2], dict(true=dict(zip(NAMES, true)), true_mu_per_year=100, **fit(D, at(B, D.targ))))
