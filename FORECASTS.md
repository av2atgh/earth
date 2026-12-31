# Forecast archive: rules

Each folder in `forecasts/` is one forecast, named by its issue time (UTC). It is
committed when issued and never edited. Errors are noted in this file. A forecast
from faulty code may be withdrawn only before its window begins; the withdrawal is
recorded here. Once the window has begun, the forecast stays.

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

# Half-year forecasts, with and without core (first issue 2026-12-31)

**Schedule.** A forecast is issued by 1 January and by 1 July. Each covers the coming half-year in detail and the
following half-year as an outlook. The issue at the end of June 2027 includes the evaluation of January-June 2027.
Folders are named by the first day covered: `forecasts/2027-01-01/`, then `forecasts/2027-07-01/`. Made by
`scripts/forecast_year.py`. Never edited once the window has begun.

**First issue.** January-June 2027 (detail), July-December 2027 (outlook), and the whole year.
Windows start and end at 00:00 UTC.

**Withdrawn versions.** Two forecasts for 2027 were issued on 2026-12-31 and withdrawn the same day, before the window
began. The first doubled the water depths and gave volcanoes their strongest memory in the three months in which the
catalogue lists no restart. The second took twelve eruptions still under way (Etna among them) as ended, because
the code did not read the catalogue's flag for continuing eruptions. Both remain in the history of the repository
(commits c9f348e and 5d8434c). They are not scored.

- **without_core:** GEAR1 map plus aftershocks of known earthquakes; eruptions from each
  volcano's past rate, its own memory and who is erupting now; tsunamis >= 1 m from both.
- **with_core:** the same, rates multiplied by exp(g P) and exp(h P), P = d.n, with the
  shift d and strengths of `results/shiftfit.json`, decayed to the year. The core effect was
  **not** significant in past data. This version is an experiment proposed by A. Vazquez.

**Content.** For each period: expected numbers per 0.5 degree cell (Mw >= 5.77, Mw >= 7, tsunami >= 1 m), expected
starts and chance per volcano, totals with 95% ranges, 14 regions (limits in `forecast_year.py`).

**Counted events**
- Earthquakes: Global CMT, depth <= 70 km, Mw >= 5.77 and Mw >= 7.
- Eruptions: GVP, confirmed, start in the window known within 45 days, volcano in the list.
- Tsunamis: NCEI, validity >= 3, cause earthquake or volcano, highest water >= 1 m. Counted where the source is.

**Evaluation at the end of June 2027** (January-June, preliminary: catalogues run weeks to months late, so late events
are missing and this is stated with the result). Final score of each half-year one year after it ends.

**Scores**, all for the version without core unless stated; no score is chosen after the fact:
1. Totals: inside the 95% range or not, for each of the four kinds.
2. Places of earthquakes: bits per event over GEAR1, by cell, with GEAR1 scaled to the same total, Mw >= 5.77 and >= 7.
3. Volcanoes: log likelihood over the count of past starts of each volcano (plus 0.1), scaled to the same total.
4. Regions: Brier score of the chances of Mw >= 7 and of a tsunami in the 14 regions, against constant rates since 1977.
5. Half-year chances of 20% or more in the archive (regions and volcanoes): number that happened against the sum of the
   chances, in the classes 20-40, 40-70 and above 70%.
6. With against without core: sum over events of log(rate ratio) minus the difference in expected numbers, earthquakes
   by cell and eruptions by volcano. Above +3 favours the core, below -3 counts against it, added up over years.
7. Value of the update: July-December 2027 is forecast twice, on 1 January and on 1 July. Both are scored on the
   same events with 2 and 3.

**Test before issue** (2014-2025, `results/forecast_half_check.json` and `forecast_year_check.json`).
- January-June: 1,192 earthquakes expected and 1,050 seen; Mw >= 7 66 and 57; eruptions 198 and 204.
- July-December from 1 January: 1,137 and 1,148; 63 and 62; 200 and 200.
- **Update of 1 July over the January outlook,** same events: eruptions +0.22 units of log likelihood each (0.12 to 0.33),
  better in 11 of 12 years; earthquakes +0.02 bits each (0.001 to 0.043), better in 8 of 12.
- These tests know the end dates of past eruptions, which a forecast issued at the time would know only in part.

**Known limits.** Eruptions of late 2026 may be missing from the record. Aftershocks of earthquakes still to come enter
only on average. Tsunamis may be overestimated: about 3.5 expected in the year, against 2.8 per year since 1977, and in 2019-2025
the model expected 20 from earthquakes where 8 were seen. 2027 cannot decide on the core: it changes eruption rates by at
most 7.4% and earthquake rates by 0.2%.

## Weekly supplement (2026-12-31, before the window began)

`forecasts/2027-01-01-weekly/`, made by `scripts/forecast_weekly.py`: the issued forecast without core, divided into 52 weeks
from 1 January (the last has 8 days), for the 14 regions and for each volcano. Same model, same recent earthquakes. The
sums over the year are those of the issued forecast. A region's chance is 1 - exp(-expected number).
Score, added to the seven above: for each kind of event, number of region-weeks with an event against the sum of their chances,
by class of chance, and the log likelihood over the same yearly numbers spread evenly over the weeks. The second tells whether
the weeks carry any information of their own.
