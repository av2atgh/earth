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
