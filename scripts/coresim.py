"""Synthetic Earth in daily steps: hidden core C, area states X (earthquakes) and V (eruptions), aftershocks, local
earthquake -> eruption link. Question: what is the weakest core effect that 49 years of data can show?
Usage: coresim.py areas | run TAU G H K SEED | report"""
import csv, json, math, pathlib, sys, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas
CA = etas.CACHE; T = int(etas.day(2026) - etas.day(1977)); R = 120; NB = 98; YR = 365.25; BR = 0.35; TAUA = np.array([1.0, 30.0, 365.0]); WA = np.array([.5, .3, .2]); SX, TX, SV, TV = 0.3, YR, 0.5, 2 * YR
def tile(la, lo, n=24):
    b = np.minimum(((90 - la) / 180 * n).astype(int), n - 1); m = np.maximum(np.round(2 * n * np.sin(np.pi * (b + .5) / n)).astype(int), 1); return b * 1000 + np.minimum(((lo + 180) / 360 * m).astype(int), m - 1)
def areas():
    C, _ = etas.setup("aux"); C = C[(C[:, 0] >= etas.T0) & (C[:, 0] < etas.T2)]; vol = {r["Volcano_Number"]: (float(r["Latitude"]), float(r["Longitude"])) for r in csv.DictReader(open(etas.RAW / "volcano/volcanoes.csv", encoding="utf-8-sig", newline=""))}; E = []; year = {}
    for r in csv.DictReader(open(etas.RAW / "volcano/eruptions.csv", encoding="utf-8-sig", newline="")):
        if not r["Activity_Type"].startswith("Confirmed") or not r["StartDateYear"]: continue
        y = int(float(r["StartDateYear"])); u = float(r["StartDateDayUncertainty"] or 0); v = r["ExplosivityIndexMax"]
        if 1977 <= y < 2026 and u <= 45 and r["StartDateMonth"] not in ("", "0") and r["Volcano_Number"] in vol: E.append((*vol[r["Volcano_Number"]], float(v) if v else -1)); year.setdefault((y - 1977) // 7 * 7 + 1977, []).append(E[-1][2])
    E = np.array(E); a, b = tile(C[:, 1], C[:, 2]), tile(E[:, 0], E[:, 1]); ids = np.unique(np.r_[a, b]); nq = np.array([(a == i).sum() for i in ids]); ne = np.array([(b == i).sum() for i in ids]); np.savez(CA / "coresim_areas.npz", nq=nq, ne=ne)
    print("areas", len(ids), "with earthquakes", (nq > 0).sum(), "with eruptions", (ne > 0).sum(), "| events", nq.sum(), ne.sum(), "| eruptions per 7 years (all, VEI>=2, VEI>=3)", {y: (len(v), sum(x >= 2 for x in v), sum(x >= 3 for x in v)) for y, v in sorted(year.items())})
def simulate(tau, g, h, k, rng):
    """R replicates at once. Returns half-year counts, known aftershock part, C."""
    z = np.load(CA / "coresim_areas.npz"); m = z["nq"] / T * (1 - BR); n = z["ne"] / T; A = len(m); b = np.arange(T) * NB // T; NQ, NE, AF, CB = (np.zeros((NB, R)) for _ in range(4))
    C = rng.normal(size=(R, 1)); X = rng.normal(size=(R, A)) * SX; V = rng.normal(size=(R, A)) * SV; S = np.zeros((3, R, A)); L = np.zeros((R, A)); st = 10; ou = lambda s, sd, ta, sh: s * math.exp(-st / ta) + sd * math.sqrt(1 - math.exp(-2 * st / ta)) * rng.normal(size=sh); dec = np.exp(-1 / TAUA)[:, None, None]
    for t in range(T):
        if t % st == 0: C = ou(C, 1, tau * YR, C.shape); X = ou(X, SX, TX, X.shape); V = ou(V, SV, TV, V.shape); bq = m * np.exp(g * C - g * g / 2 + X - SX ** 2 / 2); bv = n * np.exp(h * C - h * h / 2 + V - SV ** 2 / 2)
        a = S.sum(0); q = rng.poisson(bq + a); e = rng.poisson(bv * (1 + k * L)); i = b[t]; NQ[i] += q.sum(1); NE[i] += e.sum(1); AF[i] += a.sum(1); CB[i] += C[:, 0]; S *= dec; L *= math.exp(-1 / YR)
        r, c = np.nonzero(q)
        if len(r):
            mag = np.minimum(5.77 + rng.exponential(1 / math.log(10), len(r)), 9.0); pr = 10 ** (0.65 * (mag - 5.77)) / 2.72                       # mean 1 for b = 1, cut at 9
            for j in range(3): np.add.at(S[j], (r, c), BR * pr * WA[j] * (1 / dec[j, 0, 0] - 1) * dec[j, 0, 0])
            big = mag >= 7; np.maximum.at(L, (r[big], c[big]), 1.0)
    d = np.bincount(b); return NQ, NE, AF, CB / d[:, None], m.sum() * d, n.sum() * d
t_ = (np.arange(NB) + .5) * 49 / NB; DT = np.abs(t_[:, None] - t_[None])
def tests(NQ, NE, AF, C, BQ, BE, rng):
    """hidden: likelihood ratio for a shared slow signal in both series. seen: best fit to C (measured with noise) over lags 0-6 years, E and V together."""
    rq = NQ - AF; rq = rq / BQ * (BQ.sum() / rq.sum()) - 1; rv = NE / BE * (BE.sum() / NE.sum()) - 1; y = np.r_[rq, rv]; wq = NQ.sum() / NB / BQ.mean() ** 2; wv = 1 / BE.mean(); W = np.diag(np.r_[np.full(NB, wq), np.full(NB, wv)]); J = np.zeros((2 * NB, 2 * NB)); J[:NB, :NB] = 1; J[NB:, NB:] = 1; J *= 10
    def nll(v, rho=None, full=False):
        a, b, ta = np.exp(np.clip(v[:3], -7, 4)); r = math.tanh(v[3]) if rho is None else rho; K = np.exp(-DT / max(ta, .3)); S = W + J * 1e-2 + np.block([[a * a * K, r * a * b * K], [r * a * b * K, b * b * K]])
        try: Lc = np.linalg.cholesky(S)
        except np.linalg.LinAlgError: return 1e9
        x = np.linalg.solve(Lc, y); return (x @ x / 2 + np.log(np.diag(Lc)).sum()) if not full else S
    s0 = np.log([.08, .1, 4.0]); o = dict(maxiter=160, xatol=.02, fatol=.02); r0 = minimize(lambda v: nll(v, 0.0), s0, method="Nelder-Mead", options=o); r1 = min((minimize(nll, np.r_[r0.x, s], method="Nelder-Mead", options=o) for s in (.8, -.8)), key=lambda r: r.fun)
    hidden = max(2 * (r0.fun - r1.fun), 0); Si = np.linalg.inv(nll(r0.x, 0.0, True)); c = C + rng.normal(size=NB) * .3; best = [0, 0, 0]
    for lag in range(0, 13):
        x = np.r_[np.full(lag, np.nan), c[:NB - lag]]; x = np.where(np.isnan(x), 0, x - np.nanmean(x)); D = np.zeros((2 * NB, 2)); D[:NB, 0] = x; D[NB:, 1] = x; F = D.T @ Si @ D; u = D.T @ Si @ y; best = [max(best[0], u @ np.linalg.solve(F, u)), max(best[1], u[0] ** 2 / F[0, 0]), max(best[2], u[1] ** 2 / F[1, 1])]
    return [hidden, *best]
if __name__ == "__main__":
    if sys.argv[1] == "areas": areas()
    elif sys.argv[1] == "run":
        t0 = time.time(); tau, g, h, k = map(float, sys.argv[2:6]); rng = np.random.default_rng(int(sys.argv[6])); s = simulate(tau, g, h, k, rng); t1 = time.time(); r = [tests(*(a[:, j] for a in s[:4]), s[4], s[5], rng) for j in range(R)]
        (CA / f"coresim_{tau:g}_{g:g}_{h:g}_{k:g}_{sys.argv[6]}.json").write_text(json.dumps(dict(tau=tau, g=g, h=h, k=k, stats=r, events=[float(s[0].sum(0).mean()), float(s[1].sum(0).mean())], vmr=[float((s[i].var(0, ddof=1) / s[i].mean(0)).mean()) for i in (0, 1)])))
        print(tau, g, h, k, "events", round(s[0].sum(0).mean()), round(s[1].sum(0).mean()), "seconds", round(t1 - t0), round(time.time() - t1), flush=True)
    elif sys.argv[1] == "report":
        F = [json.load(open(f)) for f in sorted(CA.glob("coresim_*_*.json"))]; N = {}; out = []; lab = ["hidden core, from events alone", "core seen (day length), both", "seen, earthquakes only", "seen, eruptions only"]
        for f in F:
            if f["g"] == f["h"] == f["k"] == 0: N.setdefault(f["tau"], []).extend(f["stats"])
        for f in F:
            nul = np.array(N[f["tau"]]); q = np.quantile(nul, .95, axis=0); p = (np.array(f["stats"]) > q).mean(0); out.append({**{a: f[a] for a in ("tau", "g", "h", "k")}, "null_runs": len(nul), "events": np.round(f["events"]).tolist(), "var_over_mean_half_year": np.round(f["vmr"], 2).tolist(), "power": dict(zip(lab, np.round(p, 2).tolist()))})
        out.sort(key=lambda o: (o["tau"], o["k"], o["g"], o["h"])); (etas.ROOT / "results/coresim.json").write_text(json.dumps(out, indent=1))
        for o in out: print(o["tau"], o["g"], o["h"], o["k"], o["var_over_mean_half_year"], list(o["power"].values()), "null", o["null_runs"])
        # real data: half-year variance/mean, for comparison with the simulated Earth
        z, _ = etas.setup("aux"); z = z[(z[:, 0] >= etas.T0) & (z[:, 0] < etas.T2)]; c = np.histogram(z[:, 0], NB, (etas.T0, etas.T2))[0]; print("real earthquakes, var/mean half-year", round(float(c.var(ddof=1) / c.mean()), 2))
