"""Joint model with regional levels, fitted to the real earthquakes and eruptions. Rules in MODEL.md.
Usage: regionfit.py prep | fit CASE TILING | forward CASE TILING | chance SIZE TIME G S W SEED N | report
CASE: all, vei2, underwater (links of underwater volcanoes only). TILING: 1, 2"""
import csv, json, math, pathlib, sys
import numpy as np
from datetime import date
from scipy.optimize import minimize, minimize_scalar
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, jointsim as J, regionsim as R
from coresim import CA, T
QUIET = 90; FILE = CA / "regionfit.npz"; BD = [(-6, 4), (0, 14), (-.9, 30), (-.9, 30), (math.log(.03), .7), (math.log(.3), math.log(15)), (-2, 3)]; O0 = date(1977, 1, 1).toordinal(); num = lambda x: int(float(x)) if x else 0
def volcanoes(): V = list(csv.DictReader(open(etas.RAW / "volcano/volcanoes.csv", encoding="utf-8-sig", newline=""))); return [v["Volcano_Number"] for v in V], np.array([(float(v["Latitude"]), float(v["Longitude"])) for v in V]), np.array([float(v["Elevation"] or 0) < 0 for v in V])
def eruptions():
    ids, vl, sea = volcanoes(); ix = {v: i for i, v in enumerate(ids)}; E, before = [], []
    for r in csv.DictReader(open(etas.RAW / "volcano/eruptions.csv", encoding="utf-8-sig", newline="")):
        if not r["Activity_Type"].startswith("Confirmed") or not r["StartDateYear"] or r["Volcano_Number"] not in ix: continue
        y, u, mo = num(r["StartDateYear"]), float(r["StartDateDayUncertainty"] or 0), num(r["StartDateMonth"])
        if y < 1900 or y > 2025: continue
        t = date(y, mo or 7, max(num(r["StartDateDay"]), 1)).toordinal() - O0; e = date(num(r["EndDateYear"]), num(r["EndDateMonth"]) or 7, max(num(r["EndDateDay"]), 1)).toordinal() - O0 if r["EndDateYear"] else (t + 30 if y < 2024 else T)
        v = ix[r["Volcano_Number"]]; e = max(e, t + 1)
        if y >= 1977 and mo and u <= 45: E.append([t, v, e, num(r["ExplosivityIndexMax"])])
        elif e > -1500 and y < 1977 or (y >= 1977 and mo): before.append((t, e, v))
    E.sort(); last = {}
    for a in E:                                                                 # a new start closes the previous eruption of the same volcano
        if a[1] in last and last[a[1]][2] >= a[0]: last[a[1]][2] = max(a[0] - 1, last[a[1]][0] + 1)
        last[a[1]] = a
    E = np.array(E); before = [(t, min([e] + [int(x) - 1 for x in E[E[:, 1] == v, 0] if x > t]), v) for t, e, v in before]; return E[:, 0], E[:, 1], np.maximum(E[:, 2] - E[:, 0], 1), E[:, 3], before, vl, sea
def prep():
    C, _ = etas.setup("aux"); D = etas.Data(C, C, etas.T0, etas.T2); f = json.loads((CA / "shiftfit_theta.json").read_text()); B = etas.background("gear1"); u = f["mu"] * etas.at(B, D.targ); tr = D.parts(np.array(f["theta"]))[0]; pb = u / (u + tr); W = f["mu"] * B * etas.AREA[:, None]; o = dict(Qt=(D.targ[:, 0] - etas.T0).astype(int), Qx=etas.xyz(D.targ), Qm=D.targ[:, 4], pb=pb); print("earthquakes", len(pb), "background", round(pb.sum()), "expected", round(f["mu"] * T))
    _, vl, _ = volcanoes(); vx = J.pts(vl); lo = -179.95 + .1 * np.arange(etas.NLON)
    for k in (1, 2):
        ids, rv = np.unique(R.region(vx, k == 1), return_inverse=True); nr = len(ids); reg = np.empty(W.shape, np.int32)
        for i in range(0, etas.NLAT, 100): g = np.stack(np.meshgrid(etas.lat[i:i + 100], lo, indexing="ij"), -1).reshape(-1, 2); t = R.region(J.pts(g), k == 1); j = np.minimum(np.searchsorted(ids, t), nr - 1); reg[i:i + 100] = np.where(ids[j] == t, j, -1).reshape(-1, etas.NLON)
        ok = reg >= 0; o[f"base{k}"] = np.bincount(reg[ok], W[ok], nr); o[f"rv{k}"] = rv; t = R.region(o["Qx"], k == 1); j = np.minimum(np.searchsorted(ids, t), nr - 1); o[f"qr{k}"] = np.where(ids[j] == t, j, -1)
        for Rk in (30., 100.):
            G = np.zeros((len(vx), nr))
            for v, (a, b) in enumerate(vl):
                r = 6.5 * Rk / 111; i = np.arange(max(int((90 - a - r) / .1), 0), min(int((90 - a + r) / .1) + 1, etas.NLAT)); h = min(int(r / max(math.cos(math.radians(a)), .02) / .1) + 1, 1799); c = (int((b + 180) / .1) + np.arange(-h, h + 1)) % etas.NLON; p = J.pts(np.stack(np.meshgrid(etas.lat[i], lo[c], indexing="ij"), -1).reshape(-1, 2)); d = J.km(vx[v:v + 1], p)[0]; q = reg[np.ix_(i, c)].ravel(); w = W[np.ix_(i, c)].ravel() * np.exp(-d / Rk); m = q >= 0; G[v] = np.bincount(q[m], w[m], nr)
            o[f"G{k}_{int(Rk)}"] = G
        print("tiling", k, "regions", nr, "expected background there", round(o[f"base{k}"].sum() * T), "seen", round(pb[o[f"qr{k}"] >= 0].sum()))
    np.savez(FILE, **o)
def build(case, k):
    z = dict(np.load(FILE)); Et, Ev, Ed, Ve, before, vl, sea = eruptions(); vx = J.pts(vl); src = (Ve >= 2) | sea[Ev]
    if case == "underwater": src = sea[Ev]
    keep = Ve >= 2 if case == "vei2" else np.ones(len(Et), bool); before = before + [(int(t), int(t + d), int(v)) for t, d, v in zip(Et[~keep], Ed[~keep], Ev[~keep])]; Et, Ev, Ed, src = Et[keep], Ev[keep], Ed[keep], src[keep]; nr = len(z[f"base{k}"]); G = {30.: z[f"G{k}_30"], 100.: z[f"G{k}_100"]}
    at, I = R.terms(z["Qt"], z["Qx"], z["Qm"], Et, Ev, Ed, vx, before, QUIET); nk = len(R.KV)
    if case == "underwater": at[:, :nk] *= sea[Ev][:, None]; I[4:] *= sea
    qt = R.quake_terms(z["Qt"], z["Qx"], z["pb"], Et, Ev, src, vx, None, None, None, nr, G); return dict(at=at, I=I, Et=Et, Ev=Ev, Ed=Ed, Qt=z["Qt"], pb=z["pb"], qr=z[f"qr{k}"], qt=qt, base=z[f"base{k}"][:, None] * R.DAYS[None] + 1e-12, rv=z[f"rv{k}"], nr=nr, sea=sea)
def model(d, part="both", cut=None):
    """part: both, er (eruptions), eq (earthquakes). cut: only data before this half-year."""
    d = dict(d); d.pop("sea", None); d.pop("Ed", None); c = np.arange(R.NB) < (cut if cut is not None else R.NB); e = c[R.BIN[d["Et"]]]; q = c[R.BIN[d["Qt"]]]; I = d["I"] * c[None, :, None]; base = d["base"] * c; qt = [(s[q], g * c) for s, g in d["qt"]]
    if part == "er": q0 = np.zeros(q.sum(), bool); d["qr"] = np.full(len(d["qr"]), -1); base = base * 0
    if part == "eq": e = e & False; I = I * 0
    F = R.Fit(d["at"][e], I, d["Et"][e], d["Ev"][e], d["Qt"][q], d["pb"][q], d["qr"][q], qt, base, d["rv"], d["nr"]); return F
def ll(F, v, shared=True, **kw): F.g = v[6]; return F.loglik(v[:6], shared=shared, **kw)
X0 = np.array([-2., 5., .3, .3, -1.2, .7, 1.])
def fit(F, free, start=X0, shared=True):
    x = np.array(start, float); free = list(free)
    def f(p): v = x.copy(); v[free] = p; return -ll(F, v, shared)
    p = x[free]
    for eps in (1e-3, 1e-4): r = minimize(f, p, method="L-BFGS-B", bounds=[BD[i] for i in free], options=dict(eps=eps, maxiter=80, ftol=1e-8)); p = r.x
    x[free] = p; return x, -r.fun
def links(F, v, l0):
    o = []
    for i in range(len(R.KV)): r = minimize_scalar(lambda y: -ll(F, v, k=math.exp(y) - 1, ik=i), bounds=(-2.5, 3.5), method="bounded", options=dict(xatol=.02)); o.append((max(2 * (-r.fun - l0), 0), math.exp(r.x) - 1))
    for i in range(len(R.QV)): lo = -.95 / max(F.qt[i][0].max(initial=0), 1); r = minimize_scalar(lambda y: -ll(F, v, q=math.exp(y) - 1, iq=i), bounds=(math.log1p(lo), 3.5), method="bounded", options=dict(xatol=.02)); o.append((max(2 * (-r.fun - l0), 0), math.exp(r.x) - 1))
    return np.array(o)
def allfits(d, cut=None):
    F, Fe, Fq = (model(d, p, cut) for p in ("both", "er", "eq")); b, lb = fit(F, [0, 1], np.r_[X0[:2], 0, 0, X0[4:]], False); m, lm = fit(F, [0, 1, 2, 3], shared=False); e, le = fit(Fe, range(6), np.r_[m[:4], X0[4:]]); q, lq = min((fit(Fq, [4, 5], np.r_[X0[:4], a, .7, 1]) for a in (-1.2, -2.5)), key=lambda r: -r[1]); j, lj = max((fit(F, range(7), np.r_[e[:6], a]) for a in (.3, 1.)), key=lambda r: r[1]); o = links(F, j, lj); return dict(base=(b, lb), memory=(m, lm), er=(e, le), eq=(q, lq), shared=(j, lj), links=o)
def size(v): return dict(memory=round(v[2], 2), neighbours=round(v[3], 2), size=round(math.exp(v[4]), 3), years=round(math.exp(v[5]), 1), g=round(v[6], 2))
if __name__ == "__main__":
    m = sys.argv[1]
    if m == "prep": prep()
    elif m == "fit":
        case, k = sys.argv[2], int(sys.argv[3]); d = build(case, k); A = allfits(d); l = {a: A[a][1] for a in A if a != "links"}; o = dict(case=case, tiling=k, eruptions=len(d["Et"]), regions=d["nr"], gain_memory=round(l["memory"] - l["base"], 1), gain_separate=round(l["er"] + l["eq"] - l["memory"], 1), gain_shared=round(l["shared"] - l["memory"], 1), eruptions_only=size(A["er"][0]), quakes_only={a: size(A["eq"][0])[a] for a in ("size", "years")}, shared=size(A["shared"][0]), k=[dict(rho=a, days=b, LR=round(x[0], 2), k=round(x[1], 2)) for (a, b), x in zip(R.KV, A["links"][:4])], q=[dict(km=a, days=b, LR=round(x[0], 2), q=round(x[1], 2)) for (a, b), x in zip(R.QV, A["links"][4:])]); (CA / f"regionfit_fit_{case}_{k}.json").write_text(json.dumps(o)); print(json.dumps(o), flush=True)
    elif m == "forward":
        case, k = sys.argv[2], int(sys.argv[3]); d = build(case, k); out = []
        for y0 in (1998, 2005, 2012, 2019):
            A = allfits(d, 2 * (y0 - 1977)); L = A["links"]; i, j = int(L[:4, 0].argmax()), int(L[4:, 0].argmax()); ks, qs = L[i, 1], L[4 + j, 1]
            def score(c): F, Fe, Fq = (model(d, p, c) for p in ("both", "er", "eq")); v = A["shared"][0]; return [ll(F, A["base"][0], False), ll(F, A["memory"][0], False), ll(Fe, A["er"][0]) + ll(Fq, A["eq"][0]), ll(F, v), ll(F, v, k=ks, ik=i), ll(F, v, q=qs, iq=j)]
            S = np.array([score(2 * (y - 1977)) for y in range(y0, y0 + 8)]); out += np.diff(S, axis=0).tolist()
        g = np.array(out); g = g[:, 1:] - np.c_[g[:, 0], g[:, 1], g[:, 1], g[:, 3], g[:, 3]]; rng = np.random.default_rng(0); b = g[rng.integers(0, len(g), (4000, len(g)))].sum(1); lab = ["memory_over_base", "separate_over_memory", "shared_over_memory", "k_over_shared", "q_over_shared"]; o = dict(case=case, tiling=k, years=len(g), gain={a: [round(float(x), 1), *np.round(np.quantile(b[:, i], [.025, .975]), 1).tolist(), int((g[:, i] > 0).sum())] for i, (a, x) in enumerate(zip(lab, g.sum(0)))}, events=int((d["Et"] >= R.EDGE[42]).sum())); (CA / f"regionfit_forward_{case}_{k}.json").write_text(json.dumps(o)); print(json.dumps(o), flush=True)
    elif m == "chance":
        sz, yr, g, sm, w, k0, q0 = map(float, sys.argv[2:9]); seed, n = int(sys.argv[9]), int(sys.argv[10]); rng = np.random.default_rng([seed, int(k0 * 10), int(q0 * 10)]); C, E, vl = J.real(); E = E.astype(float); vx = J.pts(vl); bx = etas.xyz(C); ev = E[:, 1].astype(int); N = np.bincount(ev, minlength=len(vx)); busy = np.bincount(ev, np.minimum(E[:, 2], T - E[:, 0]), len(vx)); J.TZ, J.GQ = yr * 365.25, g; res = []; ne = []
        _, all_, _ = volcanoes(); ax = J.pts(all_); emb = np.array([int(np.argmin(((ax - x) ** 2).sum(1))) for x in vx]); f = 1 / (1 + .19 * sm)                      # keeps the number of eruptions near the real one when memory adds some
        for _ in range(n):
            Q, Er, mm = J.simulate(k0, q0, sm, w, sz, rng, (C, E, vx, N * f, np.maximum(T - busy, T / 20), bx)); Qt = np.array([a[0] for a in Q]); Qx = np.array([a[1] for a in Q]); Qm = np.array([a[2] for a in Q]); Er = np.array(Er); Et = np.clip(Er[:, 0] + np.round(rng.uniform(-1, 1, len(Er)) * Er[:, 4]), 0, T - 1).astype(int); pb = J.background_share(Qt, Qx, Qm, bx, mm); F = R.make(Qt, Qx, Qm, pb, Et, emb[Er[:, 1].astype(int)], Er[:, 2].astype(int), Er[:, 3].astype(int), ax, bx, mm, False); v, l = fit(F, range(7), np.r_[-2, 5, .5, .1, math.log(max(sz, .1)), math.log(min(yr, 10)), .3]); o = links(F, v, l); res.append([o[:, 0].tolist(), o[:, 1].tolist(), v.tolist()]); ne.append(len(Et))
        (CA / f"regionfit_chance_k{k0:g}_q{q0:g}_{seed}.json").write_text(json.dumps(dict(k=k0, q=q0, R=res))); a = np.array([[max(r[0][:4]), max(r[0][4:])] for r in res]); print("chance", k0, q0, "eruptions", round(np.mean(ne)), "LR 95% k, q", np.quantile(a, .95, 0).round(1), "memory", round(float(np.median([r[2][2] for r in res])), 2), "size", round(float(np.median([math.exp(r[2][4]) for r in res])), 2), "g", round(float(np.median([r[2][6] for r in res])), 2), flush=True)
    elif m == "report":
        o = {k: {f.stem.split(f"_{k}_")[1]: json.loads(f.read_text()) for f in sorted(CA.glob(f"regionfit_{k}_*.json"))} for k in ("fit", "forward", "chance")}; (etas.ROOT / "results/regionfit.json").write_text(json.dumps(o, indent=1)); print("saved")
