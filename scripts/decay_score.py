"""Log-likelihood of the decay models on a later period, per year, relative to base. Usage: decay_score.py FIT_END Y0 Y1 MODEL..."""
import json, math, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import etas, decay
fe, y0, y1 = map(int, sys.argv[1:4]); names = sys.argv[4:]; targ, trig = etas.setup("aux"); G, S = (etas.background(b) for b in ("gear1", "strain")); rng = np.random.default_rng(1); Ds = [etas.Data(trig, targ, etas.day(y), etas.day(y + 1)) for y in range(y0, y1)]; L = {}; out = {}
for n in names:
    P = json.load(open(etas.CACHE / f"decay_{n}_1977_{fe}.json")); M = decay.Model(n); th = np.array(P["theta"]); r = []
    for D in Ds:
        e = P["mu"] * (D.t1 - D.t0) + M.expected(D, th); lam = P["mu"] * M.u(th, etas.at(G, D.targ), etas.at(S, D.targ)) + M.trig(D, th); r.append((np.log2(lam).sum() - e / math.log(2), e, len(D.targ)))
    L[n] = np.array(r)
cnt = L[names[0]][:, 2]
for n in names:
    x = L[n][:, 0] - L["base"][:, 0]; k = rng.integers(0, len(x), (4000, len(x))); b = x[k].sum(1) / cnt[k].sum(1)
    out[n] = dict(bits_per_event_over_base=round(x.sum() / cnt.sum(), 3), se=round(float(b.std()), 3), years_ahead=f"{int((x > 0).sum())}/{len(x)}", expected=round(L[n][:, 1].sum()), observed=int(cnt.sum()))
if "mix" in names:
    for n in ("taper+mix", "taper+pm+mix"):
        if n in names: x = L[n][:, 0] - L["mix"][:, 0]; k = rng.integers(0, len(x), (4000, len(x))); out[n]["over_mix"] = [round(x.sum() / cnt.sum(), 4), round(float((x[k].sum(1) / cnt[k].sum(1)).std()), 4)]
(etas.ROOT / f"results/decay_{y0}_{y1 - 1}.json").write_text(json.dumps(out, indent=1)); [print(k, json.dumps(v)) for k, v in out.items()]
