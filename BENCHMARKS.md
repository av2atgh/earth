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
