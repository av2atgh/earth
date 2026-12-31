"""Full-year forecast: earthquakes, eruptions, tsunamis, without and with the shifting core. Rules in FORECASTS.md.
Usage: forecast_year.py check | issue YEAR"""
import csv, gzip, hashlib, json, math, pathlib, subprocess, sys
from datetime import date, datetime, timedelta, timezone
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import nbinom
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, forecast as F, jointsim as J, regionfit as RF, regionsim as RS, tsunami as TS
REG = [("Alaska and Aleutians", 48, 72, 165, 215), ("Kamchatka, Kurils, Japan", 30, 62, 128, 165), ("Izu, Marianas, Taiwan, Philippines", 5, 30, 117, 150), ("Indonesia and Andaman", -13, 17, 88, 131), ("New Guinea, Solomons, Vanuatu", -25, 5, 131, 173), ("Tonga, Kermadec, New Zealand", -55, -10, 165, 192), ("Western North America", 24, 50, 225, 256), ("Mexico and Central America", 5, 24, 250, 281), ("Caribbean", 8, 24, 281, 302), ("South America", -58, 8, 274, 300), ("Mediterranean and Middle East", 25, 48, -12, 62), ("Central and South Asia", 5, 56, 62, 117), ("Africa and Red Sea", -36, 25, 10, 58)]
NAMES = [r[0] for r in REG] + ["Ocean ridges and elsewhere"]
def region(la, lo):
    lo = np.asarray(lo); la = np.asarray(la); o = np.full(len(la), len(REG))
    for i in range(len(REG) - 1, -1, -1): _, a, b, c, d = REG[i]; x = (lo - c) % 360; o[(la >= a) & (la < b) & (x <= d - c)] = i
    return o
def nb(mean, ratio, q): r = mean / (ratio - 1); return [int(x) for x in nbinom.ppf(q, r, 1 / ratio)]
def intervals():
    """All confirmed eruptions as (start, end, volcano, dated), days since 1977; end = inf when still going at the last report."""
    ids, vl, sea = RF.volcanoes(); ix = {v: i for i, v in enumerate(ids)}; o = []; num = RF.num
    for r in csv.DictReader(open(etas.RAW / "volcano/eruptions.csv", encoding="utf-8-sig", newline="")):
        if not r["Activity_Type"].startswith("Confirmed") or not r["StartDateYear"] or r["Volcano_Number"] not in ix or num(r["StartDateYear"]) < 1900: continue
        y, m = num(r["StartDateYear"]), num(r["StartDateMonth"]); t = date(y, m or 7, max(num(r["StartDateDay"]), 1)).toordinal() - RF.O0; e = date(num(r["EndDateYear"]), num(r["EndDateMonth"]) or 7, max(num(r["EndDateDay"]), 1)).toordinal() - RF.O0 if r["EndDateYear"] else (np.inf if y >= 2024 else t + 30)
        o.append((t, np.inf if e >= date(2026, 11, 1).toordinal() - RF.O0 else max(e, t + 1), ix[r["Volcano_Number"]], y >= 1977 and m > 0 and float(r["StartDateDayUncertainty"] or 0) <= 45))
    return np.array(o, float), vl, sea
def eruption_year(y, par, d, iv, vx, rng, tilt=None, n=1000):
    """Starts in year y per volcano: n possible years, 5-day steps. Known at the start of y: past counts, who is erupting, recent ends."""
    al, be, s, w = math.exp(par[0]), math.exp(par[1]), par[2], par[3]; cut = min(2 * (y - 1977), RS.NB); I = d["I"][:4, :cut].sum(1); t0 = date(y, 1, 1).toordinal() - RF.O0; days = date(y + 1, 1, 1).toordinal() - date(y, 1, 1).toordinal(); N = np.bincount(d["Ev"][d["Et"] < min(t0, J.T)], minlength=len(vx)); B = be + I[0] + s * I[1] + w * I[2] + s * w * I[3]
    past = iv[iv[:, 0] < t0]; on = past[past[:, 1] >= t0]; go = np.unique(on[:, 2].astype(int)); O = np.zeros(len(vx)); W = np.zeros(len(vx)); done = past[(past[:, 1] < t0) & (past[:, 1] > t0 - 2500)]; np.add.at(O, done[:, 2].astype(int), np.exp((done[:, 1] - t0) / J.TS)); K = np.exp(-J.km(vx, vx) / J.RW); np.fill_diagonal(K, 0); st = past[past[:, 0] > t0 - 2500]; W = K[:, st[:, 2].astype(int)] @ np.exp((st[:, 0] - t0) / J.TW)
    act = np.where((N > 0) | (O > 0))[0]; act = np.union1d(act, go); E = np.zeros((n, len(vx)), np.int16); lam = rng.gamma(N[act] + al, 1 / B[act], (n, len(act))) * (1 if tilt is None else tilt[act]); dur = [d["Ed"][(d["Ev"] == v) & (d["Et"] < t0)] for v in act]; alld = d["Ed"][d["Et"] < t0]; busy = np.zeros((n, len(act))); o = np.repeat(O[act][None], n, 0); q = np.zeros((n, len(act)), np.int16); step = 5.0
    for i, v in enumerate(act):                                                  # how much longer the present eruptions last: durations of all eruptions that lasted at least as long
        if v in go: el = t0 - on[on[:, 2] == v, 0].max(); c = alld[alld > el]; busy[:, i] = (rng.choice(c, n) - el) if len(c) >= 5 else rng.exponential(max(el, 30), n)
    pool = [x if len(x) >= 3 else alld for x in dur]; t = 0.0
    while t < days:
        h = min(step, days - t); free = busy <= 0; r = lam * (1 + s * np.minimum(o, 1)) * (1 + w * np.minimum(W[act] * math.exp(-t / J.TW), 1)) * free; hit = rng.random(r.shape) < 1 - np.exp(-r * h); q += hit; o *= math.exp(-h / J.TS); ending = (busy > 0) & (busy <= h); o += ending; busy = np.maximum(busy - h, 0)
        for i in np.where(hit.any(0))[0]: k = hit[:, i]; busy[k, i] = rng.choice(pool[i], k.sum())
        t += h
    E[:, act] = q; quiet = np.ones(len(vx), bool); quiet[act] = False; lam0 = al / B * days * (1 if tilt is None else tilt); E[:, quiet] = rng.poisson(lam0[quiet], (n, quiet.sum())); return E, go
def params(cut): d = RF.build("all", 1); return RF.fit(RF.model(d, "both", cut), [0, 1, 2, 3], np.r_[RF.X0[:4], RF.X0[4:]], False)[0], d
def core(year):
    """Shift of the core expected for the year, from the fit to 1977-2025, and its two strengths."""
    f = json.loads((etas.ROOT / "results/shiftfit.json").read_text())["fit"]["primary"]; return np.array(f["d"][-1]) * math.exp(-(year - 2025) / f["tau"]), f
def tsunami_cells():
    """Chance of >= 1 m for one Mw >= 5.77 earthquake in each cell: mean of the 5 nearest past earthquakes, magnitudes from the tapered law."""
    z, lon0 = TS.relief(); C, V, hit, H, _, _ = TS.load(); ok = (C[:, 0] >= etas.T0) & (C[:, 0] < etas.T2) & (C[:, 3] <= 70) & (C[:, 4] >= 5.7667); C, V, H = C[ok], V[ok], H[ok]; X = TS.design(C, V, TS.around(z, lon0, C[:, 1], C[:, 2])[0], TS.to_sea(z, lon0, C[:, 1], C[:, 2])); b = TS.logit(X, (H >= 1) * 1.0)[0]; mb, sh = TS.tapered(8.5); p = TS.sig((X @ b - X[:, 1] * b[1])[:, None] + b[1] * (mb - 7)) @ sh; return p[cKDTree(etas.xyz(C)).query(F.X, 5)[1]].mean(1), C
if __name__ == "__main__":
    if sys.argv[1] == "check":
        rng = np.random.default_rng(1); mu = F.mu(365); C, _ = etas.setup("aux"); R = []; par, d = params(2 * 37); iv, vl, sea = intervals(); vx = J.pts(vl); cell = lambda e: np.clip(((90 - e[:, 1]) / .5).astype(int), 0, 359) * 720 + ((e[:, 2] + 180) / .5).astype(int) % 720
        for y in range(2014, 2026):
            t = etas.day(y); w = etas.day(y + 1) - t; f, _ = F.make(F.P.TRIG[F.P.TRIG[:, 0] < t], t, w, mu); o = C[(C[:, 0] >= t) & (C[:, 0] < t + w)]; g = F.BG * f.sum(); c = cell(o); E, go = eruption_year(y, par, d, iv, vx, rng, n=300); a = d["Et"] >= (t - etas.T0); a &= d["Et"] < t + w - etas.T0; k = np.bincount(d["Ev"][a], minlength=len(vx)); p = E.mean(0) + 1e-6; N = np.bincount(d["Ev"][d["Et"] < t - etas.T0], minlength=len(vx)) + .1; b = N / N.sum() * p.sum()
            R.append([f.sum(), len(o), (f * F.SHARE).sum(), (o[:, 4] >= 6.9999).sum(), np.log2(f[c] / g[c]).sum() if len(c) else 0, p.sum(), k.sum(), (k * np.log(p / b)).sum()]); print(y, np.round(R[-1], 1), flush=True)
        R = np.array(R); s = lambda i, j: round(float(((R[:, j] - R[:, i]) ** 2 / R[:, i]).mean()), 2); o = dict(years="2014-2025", quakes=dict(expected=round(R[:, 0].sum()), seen=int(R[:, 1].sum()), spread=s(0, 1), bits_per_event_over_GEAR1=round(R[:, 4].sum() / R[:, 1].sum(), 3)), m7=dict(expected=round(R[:, 2].sum(), 1), seen=int(R[:, 3].sum()), spread=s(2, 3)), eruptions=dict(expected=round(R[:, 5].sum()), seen=int(R[:, 6].sum()), spread=s(5, 6), gain_per_event_over_past_counts=round(R[:, 7].sum() / R[:, 6].sum(), 3))); (etas.ROOT / "results/forecast_year_check.json").write_text(json.dumps(o, indent=1)); print(json.dumps(o))
    else:
        year = int(sys.argv[2]); now = datetime.now(timezone.utc).replace(tzinfo=None, microsecond=0); t = etas.day(year); w = etas.day(year + 1) - t; assert (now - etas.EPOCH).total_seconds() / 86400 < t, "the year has begun"; chk = json.loads((etas.ROOT / "results/forecast_year_check.json").read_text()); trig, txt = F.recent((now - etas.EPOCH).total_seconds() / 86400); F5, _ = F.make(trig, t, w, F.mu(365)); par, d = params(None); iv, vl, sea = intervals(); vx = J.pts(vl); dc, cf = core(year); PT, _ = tsunami_cells(); z, lon0 = TS.relief(); sv = TS.around(z, lon0, vl[:, 0], vl[:, 1])[1]; cls = np.where(sea, "underwater", np.where(sv > .1, "coast_or_island", "inland")); te = json.loads((etas.ROOT / "results/tsunami.json").read_text())["eruptions"]; pe = np.array([(te[c]["1m"]["tsunami_years"] + .5) / (te[c]["eruptions"] + 1) for c in cls])
        names = [r["Volcano_Name"] for r in csv.DictReader(open(etas.RAW / "volcano/volcanoes.csv", encoding="utf-8-sig", newline=""))]; D = etas.ROOT / f"forecasts/year-{year}"; D.mkdir(parents=True); rc, rv = region(F.GLA, F.GLO), region(vl[:, 0], vl[:, 1]); S = dict(issued_utc=now.isoformat() + "Z", window=[f"{year}-01-01T00:00Z", f"{year + 1}-01-01T00:00Z"], last_earthquake_used=str(etas.EPOCH + timedelta(days=float(trig[-1, 0])))[:19], eruption_record_until="2026-11", eruption_parameters=dict(zip(("log_alpha", "log_beta", "own_memory", "neighbours"), np.round(par[:4], 3).tolist())), core=dict(g=cf["g"], h=cf["h"], tau=cf["tau"], shift=np.round(dc, 3).tolist()), past_check=chk, code=subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=etas.ROOT).stdout.strip(), versions={}); arr = {}
        for v in ("without_core", "with_core"):
            a = F.X @ dc if v == "with_core" else np.zeros(len(F.X)); tv = np.exp(cf["h"] * (vx @ dc)) if v == "with_core" else None; f = F5 * np.exp(cf["g"] * a); f7 = f * F.SHARE; E, go = eruption_year(year, par, d, iv, vx, np.random.default_rng(year), tv, 2000); m = E.mean(0); ts = f * PT; tv_ = m * pe; tot = float(ts.sum() + tv_.sum()); q = [.025, .975]; top = np.argsort(-(E > 0).mean(0))[:15]
            S["versions"][v] = dict(earthquakes_577=dict(expected=round(float(f.sum()), 1), range95=nb(f.sum(), max(chk["quakes"]["spread"], 1.05), q)), earthquakes_7=dict(expected=round(float(f7.sum()), 1), range95=nb(f7.sum(), max(chk["m7"]["spread"], 1.05), q)), eruption_starts=dict(expected=round(float(m.sum()), 1), range95=nb(m.sum(), max(chk["eruptions"]["spread"], float(E.sum(1).var() / m.sum()), 1.05), q)), tsunamis_1m=dict(expected=round(tot, 2), from_eruptions=round(float(tv_.sum()), 2), range95=nb(tot, 1.72, q), at_least_one=round(1 - float(nbinom.pmf(0, tot / .72, 1 / 1.72)), 2)),
                regions={nm: dict(quakes_577=round(float(f[rc == i].sum()), 2), chance_M7=round(1 - math.exp(-f7[rc == i].sum()), 3), eruption_starts=round(float(m[rv == i].sum()), 2), chance_tsunami_1m=round(1 - math.exp(-(ts[rc == i].sum() + tv_[rv == i].sum())), 3)) for i, nm in enumerate(NAMES)}, volcanoes_most_likely_to_start=[[names[i], round(float((E[:, i] > 0).mean()), 2)] for i in top], erupting_now=[names[i] for i in go], highest_M7=[{k: float("%.3g" % x) for k, x in y.items()} for y in F.zones(f, f7, w)])
            arr[v] = m; np.savez_compressed(D / f"cells_{v}.npz", **{f"log2_{n}": np.round(np.log2(np.maximum(x, 1e-30)), 3).astype(np.float32 if n == "mw577" else np.float16) for n, x in (("mw577", f), ("mw7", f7), ("tsunami1m", ts))})
        with open(D / "volcanoes.csv", "w", newline="") as fh: wr = csv.writer(fh); wr.writerow(["volcano", "lat", "lon", "expected_starts_without_core", "expected_starts_with_core", "erupting_at_issue"]); [wr.writerow([names[i], *vl[i], "%.5f" % arr["without_core"][i], "%.5f" % arr["with_core"][i], int(i in set(go))]) for i in range(len(vl))]
        (D / "recent_events.csv.gz").write_bytes(gzip.compress(txt.encode(), mtime=0)); S["sha256"] = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(D.iterdir())}; (D / "summary.json").write_text(json.dumps(S, indent=1)); print(json.dumps({k: v for k, v in S.items() if k != "sha256"}, indent=1))
