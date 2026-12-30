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
