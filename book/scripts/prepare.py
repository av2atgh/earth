"""Numbers the figures need that are not in results/. Writes book/data/*.json|npz. Reads the archived forecast; never writes there."""
import json, pathlib, sys
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; OUT = ROOT / "book/data"; sys.path.insert(0, str(ROOT / "scripts"))
import etas, forecast as F, forecast_year as Y, jointsim as J, regionfit as RF, tsunami as TS
def yearly():
    rng = np.random.default_rng(1); mu = F.mu(365); C, _ = etas.setup("aux"); par, d = Y.params(74); iv, vl, sea = Y.intervals(); vx = J.pts(vl); o = []
    for y in range(2014, 2026):
        t = etas.day(y); w = etas.day(y + 1) - t; f, _ = F.make(F.P.TRIG[F.P.TRIG[:, 0] < t], t, w, mu); c = C[(C[:, 0] >= t) & (C[:, 0] < t + w)]; E, _, _ = Y.eruption_year(y, par, d, iv, vx, rng, n=300); a = (d["Et"] >= t - etas.T0) & (d["Et"] < t + w - etas.T0); o.append([y, float(f.sum()), len(c), float((f * F.SHARE).sum()), int((c[:, 4] >= 6.9999).sum()), float(E.mean(0).sum()), int(a.sum())])
    (OUT / "yearly.json").write_text(json.dumps(o)); print(np.round(o, 1))
def memory():
    """Eruption starts per free volcano-year against the time since the last eruption ended, and what a memoryless volcano would give."""
    Et, Ev, Ed, Ve, before, vl, sea = RF.eruptions(); T = J.T; ed = np.array([0, 60, 120, 240, 365, 545, 730, 1095, 1825]); ob = np.zeros(8); ex = np.zeros(8); N = np.bincount(Ev, minlength=len(vl)); par = RF.fit(RF.model(RF.build("all", 1)), [0, 1, 2, 3], np.r_[RF.X0[:4], RF.X0[4:]], False)[0]
    for v in np.where(N >= 3)[0]:
        i = Ev == v; s, e = Et[i], np.minimum(Et[i] + Ed[i], T); gaps = [(e[k], s[k + 1] if k + 1 < len(s) else T, k + 1 < len(s)) for k in range(len(s))]; free = sum(max(b - a, 0) for a, b, _ in gaps) + s[0]; r = len(s) / max(free, 1)
        for a, b, ev in gaps:
            g = max(b - a, 0); ex += r * np.clip(np.minimum(g, ed[1:]) - ed[:-1], 0, None)
            if ev and g < ed[-1]: ob[np.searchsorted(ed, max(g, .5), "right") - 1] += 1
    (OUT / "memory.json").write_text(json.dumps(dict(edges=ed.tolist(), seen=ob.tolist(), expected=ex.tolist(), par=par.tolist()))); print(ob, ex.round(1), (ob / ex).round(2), par)
def maps():
    z, lon0 = TS.relief(); C, V, hit, H, vol, lost = TS.load(); k = (C[:, 0] >= etas.T0) & (C[:, 0] < etas.T2) & (C[:, 3] <= 70) & (C[:, 4] >= 5.7667); Et, Ev, Ed, Ve, before, vl, sea = RF.eruptions(); t = [(e["year"], e["latitude"], e["longitude"], e.get("maxWaterHeight") or 0, e.get("causeCode") or 0) for e in json.load(open(etas.RAW / "tsunami/tsunamis.json")) if (e.get("eventValidity") or 0) >= 3 and 1977 <= e["year"] < 2026 and e.get("latitude") is not None]; n = np.bincount(Ev, minlength=len(vl)); f = np.load(OUT.parent.parent / "forecasts/year-2027-v2/cells_without_core.npz")
    X = TS.design(C[k], V[k], *(lambda la, lo: (TS.around(z, lon0, la, lo)[0], TS.to_sea(z, lon0, la, lo)))(C[k, 1], C[k, 2])); np.savez_compressed(OUT / "maps.npz", relief=z[::2, ::2].astype(np.float32), lon0=lon0, quakes=C[k], tsunamis=np.array(t, float), volcanoes=vl, starts=n, sea=sea, eyear=1977 + Et / 365.25, vei=Ve, gear=F.H5 / F.CELL, tsH=H[k]); print("quakes", k.sum(), "tsunamis", len(t), "active volcanoes", (n > 0).sum())
{"yearly": yearly, "memory": memory, "maps": maps}[sys.argv[1]]()
