# Forecast archive: rules

Each folder in `forecasts/` is one forecast, named by its issue time (UTC). It is
committed when issued and never edited. Errors are noted in this file; the forecast
stays.

- **Target:** earthquakes of depth ≤ 70 km, Mw ≥ 5.77 and Mw ≥ 7, whole Earth.
- **Windows:** 1 day and 30 days from the issue time.
- **Content:** expected number in each 0.5 degree cell (`cells_*.npz`), the events of
  the last 60 days that were used, the parameters, the commit of the code and SHA-256
  of each file (`summary.json`).
- **Model:** GEAR1 map plus ETAS triggering (`DECAY_TEST.md`). The share of Mw ≥ 7 is
  local, from GEAR1. A change of model is written here with its date.
- **What it is:** probabilities. No earthquake is predicted.

## Checks (`scripts/check_forecast.py`)

Run when a window has ended; saved in the same folder in a separate file.
- Preliminary: ComCat, M ≥ 5.8 and M ≥ 7.0 as listed.
- Final: Global CMT with the thresholds above, when published. This one counts.
- Total number against the Poisson expectation, and gain in bits per event over
  GEAR1 alone.
- Every forecast is checked and reported, good or bad.
- 30-day windows that overlap are not independent. The main score uses windows that do
  not overlap, starting with the first forecast.

## Proof of date

Commit dates are set by the author's computer. The date outsiders can trust is the
push to GitHub, so each forecast should be pushed when issued.

## Test before the first issue (2026-12-30)

Twelve 30-day windows in 2026, never used for fitting: 196 expected, 175 observed
(ComCat M ≥ 5.8, a slightly higher threshold than the target, so fewer are due).
Mw ≥ 7: 10.9 expected, 10 observed. Cells agree with the exact formula within 3%.

# The 2027 experiment: full year, two versions (issued 2026-12-31)

Folder `forecasts/year-2027/`, made by `scripts/forecast_year.py`. Window: 2027-01-01 to
2028-01-01, 00:00 UTC. Never edited after issue.

- **without_core:** GEAR1 map plus aftershocks of known earthquakes; eruptions from each
  volcano's past rate, its own memory and who is erupting now; tsunamis >= 1 m from both.
- **with_core:** the same, rates multiplied by exp(g P) and exp(h P), P = d.n, with the
  shift d and strengths of `results/shiftfit.json`, decayed to 2027. The core effect was
  **not** significant in past data. This version is an experiment proposed by A. Vazquez.

**Content.** Expected numbers per 0.5 degree cell (Mw >= 5.77, Mw >= 7, tsunami >= 1 m),
expected eruption starts per volcano, totals with 95% ranges, 14 regions.

**Counted events**
- Earthquakes: Global CMT, depth <= 70 km, Mw >= 5.77 and Mw >= 7.
- Eruptions: GVP, confirmed, start in 2027 known within 45 days, volcano in the list.
- Tsunamis: NCEI, validity >= 3, cause earthquake or volcano, highest water >= 1 m.
- Preliminary score in January 2028; final score a year later, when catalogues settle.

**Scores**
- Totals inside the 95% range or not, for each kind.
- With against without core: difference in log likelihood, sum over events of
  log(rate ratio) minus the difference in expected numbers. Earthquakes by cell,
  eruptions by volcano, reported apart. Above +3 favours the core, below -3 counts
  against it, between them 2027 does not decide.

**2027 cannot decide on the core** (computed at issue, before the year began). The core
version changes eruption rates by at most 7% and earthquake rates by 0.2%. If it were
true, its expected score would be +0.02, with a spread of 0.2. The limit of 3 is out of
reach. The comparison is recorded for transparency and for adding up over years.

**Test before issue** (2014-2025, one year ahead, `results/forecast_year_check.json`):
earthquakes 2,329 expected, 2,198 seen; Mw >= 7 129 and 119; eruptions 384 and 404.
Yearly earthquake numbers spread 4 times more than Poisson, so ranges are wide.
Volcano memory helps little at this range: +0.03 per eruption over past counts.

**Known limits.** Eruptions of late 2026 may be missing from the record. Aftershocks of
2027 earthquakes enter only on average.
Tsunamis may be overestimated: 3.5 expected, against 2.4 per year seen since 1977.
Alaska and Aleutians: none of 1 m or more is paired there since 1977, the model expects one in 6 years.

## Note of 2026-12-31, after the issue and before 2027 began

The archived files are not changed. Three points:

1. **Eruptions, with against without core.** The numbers per volcano in `volcanoes.csv` are means of
   2,000 simulated years. Their scatter gives the score a spread of 1.1, five times that of the core effect
   (0.2), and 28 volcanoes are zero in at least one version. So the with-core rate of each volcano is taken
   as its without-core rate times exp(h P), with h and the shift d from `summary.json`. This factor is exact.
   A volcano with zero in the without-core column adds log(factor) if it erupts and nothing to the expected
   numbers. Limits of +3 and -3 as before.
2. **Error in the water depths.** The relief grid stores half metres and `scripts/tsunami.py` read them as
   metres, so depths are doubled in the fit and in the forecast. With the right depths the tsunamis expected
   from earthquakes are 3.15 instead of 3.17, and no region changes by more than one percentage point. The
   issued numbers are the ones scored.
3. **Past tsunami rate.** The 2.4 per year above counts only those paired with an earthquake of the target
   set. By the scoring rule (earthquake or volcano as cause) it is 2.8 per year, 139 since 1977.

# Second version of the 2027 forecast (issued 2026-12-31, 11:24 UTC, before the year began)

Folder `forecasts/year-2027-v2/`. The first version, `forecasts/year-2027/`, had two errors: doubled water depths,
and a volcano memory that was highest in the three months in which the catalogue lists no restart. Both are
corrected here (`MODEL.md`, second version). **This is the main forecast for 2027.** The first stays as issued and is
scored beside it.

- Same window, events, scores and limits as above.
- Earthquakes: identical. Tsunamis: 3.48 expected (3.49). Eruption starts: 32.5, range 22-44 (31.7, 21-43).
- What changes is single volcanoes that stopped recently or start often: Etna 92% (77%), Klyuchevskoy 79% (64%).
- **First against second version, eruptions:** sum over eruption starts of log(rate second / rate first), minus the
  difference in expected numbers, by volcano. A volcano with zero in the first version counts there as 0.0003 (half a
  start in its 2,000 simulated years, rounded up). Above +3 favours the second, below -3 the first.
- With-core numbers of eruptions are without-core times exp(h P), exact.
