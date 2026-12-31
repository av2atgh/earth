# Earth: coupled forecasts of earthquakes, eruptions and tsunamis

One global model of the crust that explains the recorded patterns of
earthquakes, volcanic eruptions and tsunamis, and forecasts them worldwide.

## Goal

1. A model of the Earth's crust on the real plate boundaries.
2. A link to the core, entered as a hypothesis with an amplitude to estimate.
   Zero is a valid answer.
3. Earthquakes, eruptions and tsunamis connected in the same model.
4. Forecasts as probabilities by place, time window and size.
5. A public web tool with a worldwide forecast and a scorecard.
6. Papers that document the validity of the model.

## Rules

- Every parameter and every link needs a data test.
- Benchmarks and scoring come before our own model.
- Forecasts are timestamped, archived before the events, and never edited.
- Stop rule: if the coupled model does not beat the benchmarks on held-out
  years, we publish the bounds and do not launch a new forecast.

## Files

- `PRIOR_ART.md`: what exists, what is open, what was not checked.
- `PLAN.md`: stages, tests and benchmarks.
- `DATA.md`: sources, complete windows, traps.
- `BENCHMARKS.md`: scores to beat.
- `LINKS.md`: tests of couplings, with bounds.
- `MODEL.md`: our model, step by step, with tests.
- `MEMORY_TEST.md`: stress-memory test, design fixed in advance.
- `FORECASTS.md`, `forecasts/`: dated forecasts, rules and checks.
- `LOG.md`: dated record of work and observations.

## Licences

- Code (`scripts/`, `book/scripts/`, `book/build.sh`): MIT, see `LICENSE`.
- Book (`book/`: text, figures, tables and PDFs): CC BY 4.0, see `book/LICENSE`.
- The source catalogues and the GEAR1 map belong to their providers and keep their own terms.
  `DATA.md` lists them.

## Status

2026-12-31: one model of earthquakes, eruptions and tsunamis fitted and tested on past
years. The core and the direct links between earthquakes and eruptions are not supported by
the data. The 2027 forecast is `forecasts/2027-01-01/` (January-June, July-December as an outlook,
and the year); schedule, rules and scores are in `FORECASTS.md`. `book/` is the technical report.

Next: the test with smaller earthquakes near volcanoes on real eruptions; a script that
scores a half-year; at the end of June 2027, the evaluation of January-June and the forecast from
1 July; the web tool.
