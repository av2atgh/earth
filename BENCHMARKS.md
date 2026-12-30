# Benchmarks

## GEAR1 (`scripts/score_gear1.py`, `results/gear1_scores.json`)

Test: shallow Global CMT earthquakes, 2014-2025, Mw ≥ 5.767. GEAR1 used data to
the end of 2013. Its code was finished in mid-2014, so 2014 is not strictly
prospective. We score it in retrospect; the model itself was fixed beforehand.

Score I1: mean information gain per earthquake over a uniform Earth, in bits.
Intervals resample whole years.

| | Smoothed seismicity | GEAR1 |
|---|---|---|
| I1, all events | 4.21 | **4.40** [4.26, 4.53] |
| Gain over smoothed seismicity | | 0.19 [0.14, 0.23] |
| Years won, of 12 | 0 | 12 |

| | Mw ≥ 5.767 | Mw ≥ 7 |
|---|---|---|
| Events | 2,197 | 119 |
| Predicted per year | 176 | 10.9 |
| Observed per year | 183 | 9.9 |
| Variance/mean of yearly counts | 3.6 | 1.6 |

**Validation.** Yearly scores of both models match Bird's published table
(2014-2023) within 0.03 bits. The 2016 count, 196, is his.
http://peterbird.name/publications/2015_GEAR1/2015_GEAR1.htm

**Where it is good.** Map and total rate. After removing aftershocks
(Gardner-Knopoff windows) the score, 3.82, is what the forecast expects of
itself, 3.79.

**Where it leaves room.** About 40% of the events are aftershocks by that
definition. GEAR1 has no time dependence, and yearly counts vary far more than a
Poisson process allows. This is what ETAS must capture.

**Worst misses.** Isolated events inside plates (Pacific plate off California, Oklahoma,
Arctic Canada, Australia): 80 times less likely than under a uniform Earth.
Among Mw ≥ 7, the 2015 event on the Southeast Indian Ridge flank.

## The bar for our model

4.40 bits per earthquake for a map fixed in time. Any physics we add must beat
GEAR1 on the map, or ETAS on the timing.

## Global ETAS (`scripts/etas.py`, `scripts/score_etas.py`)

Fit on 1977-2013 (6,471 targets), scored on the same 2014-2025 events as GEAR1
(2,198 here: one event moves across the edge because ETAS uses origin times).
Triggers: ComCat M ≥ 5 from 1973. Background in the fit: GEAR1's strain-rate parent,
rebuilt from the published grids; its yearly scores match Bird's within 0.03
bits. Background in the forecast: GEAR1. No test data used in any setting.

Gain over GEAR1, bits per earthquake, wrong totals penalised:

| Forecast issued | Gain | 95% interval | Times likelier |
|---|---|---|---|
| Live, after every event | 2.32 | [2.09, 2.55] | 5.0 |
| Every day | 1.28 | [1.10, 1.45] | 2.4 |
| Every 30 days | 0.47 | [0.39, 0.55] | 1.4 |

Triggers from CMT Mw ≥ 5.5 instead: 2.35, 1.36, 0.52. No event is then in two
catalogues, so self-triggering does not explain the gain.

**Checks.** Two synthetic catalogues with known parameters are recovered
(`results/etas_synth*.json`).

**The gain is concentrated.** At 30 days the median earthquake gains nothing
(-0.02 bits) and a tenth of the events carry 92% of the total. For Mw ≥ 7 that
are not aftershocks the 30-day gain is 0.09 bits (n < 119, no interval).

**Weak points.**
1. The triggered share is not identified: 71% with the strain-rate background,
   32% with GEAR1, which has already seen the training events. With the
   strain-rate map the decay is very slow (p = 0.87), so triggering also acts as
   a memory of where earthquakes occur.
2. The total is 10% too high in the test (2,429 expected, 2,198 observed).
3. Productivity grows slowly with magnitude (a = 0.56). Nandan et al. (2021)
   attribute such low values to round aftershock zones.
4. In the daily and 30-day forecasts, events triggered inside the window are
   treated on average, not simulated.

## The bars

- Map: GEAR1, 4.40 bits.
- Timing: ETAS over GEAR1, 1.28 bits daily and 0.47 bits at 30 days.
- Large isolated events: close to nothing beyond GEAR1. This is the open ground.

**Update 2026-12-30.** Triggering refitted with a past-only background map
(`DECAY_TEST.md`), on the GEAR1 map: gain over GEAR1 2.40 live, 1.31 at 1 day, 0.46 at 30
days. Before: 2.32, 1.28, 0.47. Provisional.
