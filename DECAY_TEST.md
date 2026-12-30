# Aftershock decay: design fixed before fitting

Written 2026-12-30.

**Problem.** ETAS with the strain-rate background has p = 0.87 and no end to its
aftershocks. It expects too many events in old rupture zones and 10% too many in
2014-2025.

**Two possible causes**
1. The decay itself: aftershocks end, or fade at a rate that depends on magnitude.
2. The background: the strain map does not know which places are more active, and the
   long tail makes up for it.

**Candidates**
- base: the present model.
- taper: decay multiplied by exp(-t / tau).
- pm: exponent p + b (m - 5).
- mix: background = w GEAR1 + (1 - w) strain.
- taper+mix, taper+pm+mix.

**Rule.** Fit on 1977-2004. Choose by log-likelihood on 2005-2013. GEAR1 was built on
1977-2004, so 2005-2013 is new to it too. A richer model must win by more than 2
standard errors (year blocks) over a simpler one. Refit the winner on 1977-2013 and
score on 2014-2025, live and 30 days ahead.

**Caution.** The failure was seen in 2014-2025, so this period is no longer untouched.
It plays no part in the choice.

## First attempt: invalid (2026-12-30)

The rule above says GEAR1 was built on 1977-2004. Wrong: it uses earthquakes through
2013. It had seen the validation years, so the choice was contaminated. The sign was a
gain of 0.68 bits in 2005-2013 and only 0.06 in 2014-2025.

Nothing was gained over the best forecast we already had (GEAR1 background, triggering
fitted with the strain map): 30 days ahead 0.47 bits, against 0.31 and 0.29 for the
refitted models. What stands: with the strain background, a taper or an exponent that
depends on magnitude does not help.

## Second attempt: maps that only know the past (fixed before running)

- Map known at year Y: normalised S^e T^(1-e). S = shallow ComCat M ≥ 5 from 1973 to Y,
  each spread as (r^2 + s^2)^-1.5. T = strain-rate map.
- e is fitted with the triggering. Four versions: s = 15 or 40 km; all events or
  mainshocks only (Gardner-Knopoff).
- Fit on 1995-2004 with the map of 1994. Choose on 2005-2013 with the map of 2004.
  Refit on 1995-2013 with the map of 1994, score once on 2014-2025 with the map of 2013.
- Compared with base (strain only, same years) and with the best forecast above.
- Improvement claimed only if the 95% interval of the 30-day gain over the best
  forecast is above zero.

## Result of the second attempt (2026-12-30)

Choice on 2005-2013, gain over base in bits per event: mainshocks 15 km 0.079 ± 0.014
(9 of 9 years), all events 15 km 0.062, mainshocks 40 km 0.052, all 40 km 0.038.
Chosen: mainshocks, 15 km. e = 0.60, close to the 0.6 of GEAR1. p = 0.93.

Score on 2014-2025, gain over the best forecast so far (strain-fitted triggering on the
GEAR1 map), 95% intervals:

| | Live | 1 day | 30 days |
|---|---|---|---|
| Our past-only map (the chosen model) | 0.070 [0.043, 0.094] | 0.020 [-0.007, 0.046] | -0.042 [-0.073, -0.012] |
| New triggering on the GEAR1 map | 0.073 [0.060, 0.086] | 0.033 [0.021, 0.045] | -0.004 [-0.013, 0.006] |

- **The criterion was the 30-day gain. It is not met.** No improvement is claimed there.
- Live forecasts improve. The second row was not in the design: added as a comparison
  before the scores were seen, but not the chosen model.
- Total number, live: 2,281 expected against 2,198 observed. Before: 2,429.
- Old rupture zones, 2014-2025: 184 observed. Expected 280 (best so far), 212 (chosen
  model), 253 (new triggering on the GEAR1 map). Reduced, not removed.

**Cause.** Mostly the background, not the decay: part of the long tail stood for places
that are always active. With a better map the triggered share falls from 0.79 to 0.62
(same fit years) and p rises from 0.86 to 0.93. p is still below 1, so some of it remains.

**In use from now on.** New triggering on the GEAR1 map: better live and at 1 day, equal
at 30 days. Provisional, since it was picked with 2014-2025 in view. Only forecasts
archived from now on can confirm it.
