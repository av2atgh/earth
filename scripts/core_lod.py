"""Day length against earthquakes and eruptions. Rules in CORE_TEST.md."""
import json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import corefit as F
rows = [l.split() for l in open(F.etas.RAW / "lod/eopc04.1962-now") if l[:1] != "#" and l.strip()]; yr = np.array([int(r[0]) for r in rows])
hdr = [l for l in open(F.etas.RAW / "lod/eopc04.1962-now") if l.startswith("#")][-2:]; col = 12; lod = np.array([float(r[col]) for r in rows]) * 1e3
Y = np.arange(1962, 2026); a = np.array([lod[yr == y].mean() for y in Y]); assert 0.5 < a[8:15].mean() < 5, a[:15]                 # about 3 ms in the 1970s
det = lambda x: (lambda t: x - np.polyval(np.polyfit(t, x, 1), t))(np.arange(len(x))); s5 = np.array([a[max(i - 2, 0):i + 3].mean() for i in range(len(a))]); V = {"smooth": det(s5), "yearly": det(a), "change": det(np.gradient(s5))}
y, w = F.series(-1); v0, _ = F.fit(y, w, 0); S = F.cov(v0, 0, w); Si = np.linalg.inv(S); LAG = range(7); i0 = 1977 - 1962; names = list(V)
def design(x, lag): z = x[i0 - lag:i0 - lag + F.n]; z = (z - z.mean()) / z.std(); D = np.zeros((len(y), 2)); D[F.ISE, 0] = np.tile(z, 3); D[~F.ISE, 1] = np.tile(z, 2); return D
Ds = {k: [design(V[k], l) for l in LAG] for k in names}; Q = {k: [(D.T @ Si, np.linalg.inv(D.T @ Si @ D)) for D in Ds[k]] for k in names}
def stat(Yv): return np.array([np.max([np.einsum("ij,ik,kj->j", u, Fi, u) for A, Fi in Q[k] for u in [A @ Yv]], 0) for k in names])        # versions x data sets
rng = np.random.default_rng(1); nul = stat(np.linalg.cholesky(S - F.J) @ rng.normal(size=(len(y), 2000))); obs = stat(y[:, None])[:, 0]; p = (1 + (nul >= obs[:, None]).sum(1)) / 2001; nulp = np.array([(nul[i][None] >= nul[i][:, None]).mean(1) for i in range(3)]).min(0); out = {"yearly LOD ms": dict(zip(Y.tolist(), np.round(a, 2).tolist()))}
for i, k in enumerate(names):
    c = [float((A @ y) @ Fi @ (A @ y)) for A, Fi in Q[k]]; l = int(np.argmax(c)); A, Fi = Q[k][l]; b = Fi @ A @ y; e = np.sqrt(np.diag(Fi)); out[k] = dict(chi2=round(float(obs[i]), 2), lag=l, p=round(float(p[i]), 3), strength_quakes=[round(float(b[0]), 3), round(float(e[0]), 3)], strength_eruptions=[round(float(b[1]), 3), round(float(e[1]), 3)], upper95_abs=np.round(np.max([np.abs(Fj @ Aj @ y) + 1.96 * np.sqrt(np.diag(Fj)) for Aj, Fj in Q[k]], 0), 3).tolist())
out["corrected p, best of three"] = round(float((1 + (nulp <= p.min()).sum()) / 2001), 3); k = names[int(p.argmin())]; g = []
for f in range(7):
    o = np.isin(np.tile(F.Y, 5), F.Y[f * 7:f * 7 + 7]); ix, jx = np.where(~o)[0], np.where(o)[0]; vb, _ = F.fit(y, w, 0, ix); Sb = F.cov(vb, 0, w); I = np.linalg.inv(Sb[np.ix_(ix, ix)]); best = max(((lambda u, H: (u @ np.linalg.solve(H, u), np.linalg.solve(H, u), l))(D[ix].T @ I @ y[ix], D[ix].T @ I @ D[ix]) for l, D in enumerate(Ds[k])), key=lambda r: r[0]); r = y - Ds[k][best[2]] @ best[1]; g.append((F.lp(vb, r, w, 0) - F.lp(vb, r, w, 0, ix)) - (F.lp(vb, y, w, 0) - F.lp(vb, y, w, 0, ix)))
out["left-out years, gain with " + k] = [np.round(g, 2).tolist(), round(float(sum(g)), 2)]
C = np.array(json.load(open(F.etas.ROOT / "results/corefit_all.json"))["C"]); out["correlation of blind C with smooth LOD, by lag"] = [round(float(np.corrcoef(C, V["smooth"][i0 - l:i0 - l + F.n])[0, 1]), 2) for l in LAG]
(F.etas.ROOT / "results/core_lod.json").write_text(json.dumps(out, indent=1)); print("".join(hdr)[:700]); [print(a_, json.dumps(b_)) for a_, b_ in out.items()]
