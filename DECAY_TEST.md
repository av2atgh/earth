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
