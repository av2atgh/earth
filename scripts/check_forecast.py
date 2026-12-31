"""Check archived forecasts whose window has ended. Rules in FORECASTS.md.
Usage: check_forecast.py prelim | final CMT_NDK_FILES_ALREADY_IN_CACHE   (final uses the CMT catalogue of etas.load)"""
import csv, io, json, math, pathlib, subprocess, sys
from datetime import datetime, timedelta, timezone
import numpy as np
from scipy.stats import poisson
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas
kind = sys.argv[1]; H = {}
for n, f in (("mw577", "gear1_5p767.npy"), ("mw7", "gear1_7p00.npy")): B = np.load(etas.CACHE / f) * etas.AREA[:, None] * 1e6 * 86400; H[n] = B.reshape(360, 5, 720, 5).sum((1, 3)).ravel()     # per day and cell
def events(a, b):
    if kind == "final":
        C, _ = etas.load(); t = [(x - etas.EPOCH).total_seconds() / 86400 for x in (a, b)]; assert C[-1, 0] > t[1], "CMT does not reach the end of the window"; return [(x[1], x[2], x[4]) for x in C if t[0] <= x[0] < t[1] and x[3] <= 70], (2 / 3 * 8.65 - 1e-4, 6.9999)
    u = f"https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv&minmagnitude=5.8&maxdepth=70&eventtype=earthquake&starttime={a.isoformat()}&endtime={b.isoformat()}"; txt = subprocess.run(["curl", "-sf", "-m", "90", u], capture_output=True, text=True, check=True).stdout
    return [(float(r["latitude"]), float(r["longitude"]), float(r["mag"])) for r in csv.DictReader(io.StringIO(txt))], (5.8, 7.0)
for d in sorted((etas.ROOT / "forecasts").iterdir()):
    if not (d / "summary.json").exists(): continue
    S = json.load(open(d / "summary.json"))
    if "windows_days" not in S: continue                                          # half-year forecasts have their own score
    a = datetime.fromisoformat(S["issued_utc"][:-1])
    for lab, w in S["windows_days"].items():
        out = d / f"check_{kind}_{lab}.json"; b = a + timedelta(days=w)
        if out.exists() or b > datetime.now(timezone.utc).replace(tzinfo=None): print(d.name, lab, "done" if out.exists() else f"window ends {b}"); continue
        E, lim = events(a, b); z = np.load(d / f"cells_{lab}.npz"); r = dict(checked_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"), catalogue=kind, events=E)
        for n, m in zip(("mw577", "mw7"), lim):
            f = 2.0 ** z[f"log2_{n}"].astype(float); g = H[n] * w; X = [(la, lo) for la, lo, mg in E if mg >= m]; c = [min(int((90 - la) / .5), 359) * 720 + int((lo + 180) / .5) % 720 for la, lo in X]; k = len(c)
            r[n] = dict(expected=round(float(f.sum()), 3), observed=k, p_at_most=round(float(poisson.cdf(k, f.sum())), 3), p_at_least=round(float(poisson.sf(k - 1, f.sum())), 3), bits_per_event_over_GEAR1=round(float((np.log2(f[c] / g[c]).sum() - (f.sum() - g.sum()) / math.log(2)) / k), 3) if k else None)
        out.write_text(json.dumps(r, indent=1)); print(d.name, lab, {n: r[n] for n in ("mw577", "mw7")})
