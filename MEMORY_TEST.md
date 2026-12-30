# Stress memory: design fixed before looking

Written 2026-12-30, before any observed count was computed.

**Question.** After a zone ruptures, is the rate of the next large earthquake there
lower than ETAS expects, and does it recover at the speed of the plates?

**Why past tests failed, and what differs.** They compared gaps with a constant rate
(confirmed in Rong et al. 2003, whose authors ask for clustering to be included).
Triggering raises the rate after an event and hides a deficit. Here triggering is in
the null.

**Model.** In a ruptured zone the rate of Mw ≥ 7 is multiplied by
1 - A exp(-(t - t0) v / D): A the depth of the deficit, v the plate rate at the
place, D the slip to recover. A = 0 is ETAS. A < 0 (more, not fewer) is allowed.

**Expected counts** (`scripts/memory_power.py`), from GEAR1, 1977-2025, zones of
half-length radius around Mw ≥ 7.5:

| Years since rupture | Expected Mw ≥ 7 | Smallest deficit seen with 80% power |
|---|---|---|
| up to 10 | 18 | 55% |
| up to 30 | 52 | 32% |
| up to 75 | 100 | 24% |

These are optimistic: Poisson, no aftershocks, and a perfectly known background.

**Limits known in advance**
- GEAR1 learned from the same earthquakes, so it is too high where they happened
  and would create a false deficit. The strain-rate map is the primary background.
- A strong deficit can be detected. The recovery hardly can: at 50 mm per year,
  3 m of slip take 60 years, longer than the CMT record.
- 2014-2025 alone holds about a quarter of these events. A gain in forecast score
  there will be small even if the effect is real.
- Zones before 1976 come from ISC-GEM 1.05. Version 13 would improve them.

**Primary test.** Zones of Mw ≥ 7.5, radius half the rupture length, 1-30 years,
strain-rate background, one-sided 5% for A > 0. Fit on 1977-2013, score on
2014-2025. All else is secondary.

**Control.** Same test with zones moved along the belt to places of equal
background rate.

**Stop rule.** If A is consistent with zero, we report the bound and the model keeps no
stress memory.

## Details fixed before the run (2026-12-30, still no observed count seen)

- Primary: constant deficit, A = 1 - observed/expected, no recovery term. Expected =
  ETAS rate, updated after every event, times the share of Mw ≥ 7 among targets in
  1977-2013, integrated over the union of zones. A place counts by its latest
  rupture; if that is under 1 year old it is left out.
- Known bias, opposite to GEAR1: the strain map does not know which places are more
  active than their strain rate. Ruptured zones are selected as active, which would
  hide a deficit (A too low). So we also count Mw 5.77-7 in the same zones. Memory of
  large ruptures predicts fewer large events than the small ones suggest:
  A_rel = 1 - (obs/exp for Mw ≥ 7) / (obs/exp for smaller). Secondary, but the one
  to trust if the smaller events are far from 1.
- Control zones: each zone moved 500-2000 km to a place with background within 20%.
- Recovery with plate rates: only if the primary test finds A > 0.

# Result (2026-12-30): no deficit

`results/memory_test.json`, `results/memory_check.json`.

| Zones Mw ≥ 7.5, 1-30 years | Expected | Observed Mw ≥ 7 | p for a deficit |
|---|---|---|---|
| Primary, 1977-2013 | 28.9 | 39 | 0.97 |
| 2014-2025 | 14.3 | 12 | 0.33 |
| Both | 43-48 | 51 | 0.89 |
| Both, local share of large events | 52 | 51 | 0.51 |

- The deficit fitted before 2014 is negative (more events, not fewer). Used as a
  forecast for 2014-2025 it loses 0.02 bits per event.
- Bound: a mean deficit above 23% over 1-30 years is excluded at 95% (one-sided).
  7-14% with other normalisations.
- Radius x2, zones of M7 or M8, GEAR1 background: no deficit in any.
- Weakest window: 1-10 years, 17 observed against 20-22. A deficit up to about 50%
  is allowed there.
- Control zones, moved: 361 observed against 315 expected; for the share of large
  events, -0.02 [-0.14, 0.08]. The ETAS level is good to about 15%, no better.

**The local share was added after seeing the primary result.** It was a check on a
way to miss a deficit: places that had an Mw ≥ 7.5 produce more large events. It
raises the expected number and gives the weakest bound, so that is the one quoted.

**No sign of the opposite either.** The excess in the first table disappears with the
local share.

**Limits**
- Zones are discs around the epicentre or centroid, not the rupture itself. A deficit
  confined to the rupture surface is diluted.
- The first year is left out by design.
- ETAS was fitted to the same events, so it can absorb part of a deficit.
- 1-75 years: the expected number varies from 81 to 114 between runs. Not used.

**Side finding.** Smaller events (Mw 5.77-7) in these zones are 17% fewer than ETAS
expects, 31% fewer in 2014-2025. The aftershock tail (p = 0.87) seems too long. Worth
fixing: it is a defect of our best forecast.

**Decision, by the stop rule.** The model keeps no stress memory. Recovery with plate
rates is not fitted.
