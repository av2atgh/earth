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
