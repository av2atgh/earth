# Log

## 2026-12-30

- Project started. Origin: a look back at Sotolongo-Costa et al. (2000), Levy
  flights and earthquakes, https://doi.org/10.1029/2000GL011394.
- Prior-art search done (`PRIOR_ART.md`).
- Observation: a public worldwide ETAS forecast exists (RichterX, 2021 papers).
  The web map alone is not new. The joint forecast and the bounds on distant and
  core coupling were not found.
- Observation: published tests of global clustering have low power, about 40% in
  one example (arXiv:1204.1131). Report upper bounds, not only p-values.
- Stage 0 done: catalogues frozen (`DATA.md`), completeness estimated.
- Observation: CMT Mw ≥ 7, 1976-2025: no change point, yearly counts have
  variance/mean = 1.0. Consistent with a constant-rate Poisson process at the
  yearly scale. Weak test; says nothing yet about bounds.
- Observation: ComCat M ≥ 7 shows a step in 1990 that CMT does not. Likely a
  change of scale: the two agree in the 1980s (about 11 per year) and differ in
  the 1990s (15.4 against 12.9). Not proven, since CMT covers only 50 years and
  its test is weaker. Studies of day length against M ≥ 7 counts since 1900 may
  be affected.
- Observation: year-only eruption dates are coded as 2 July.
- Observation: CMT Mw ≥ 7.5 rises from 3.2 to 5.4 per year in 2000 (p = 0.005),
  one of many tests. Not claimed.
- GEAR1 scored on 2014-2025 (`BENCHMARKS.md`): 4.40 bits per earthquake, 0.19
  over smoothed seismicity, ahead in all 12 years.
- Correction: the `GL_HAZTBLT` file is GEAR1's smoothed-seismicity parent, not
  the forecast. The finished grids are on Bird's site and are now used.
- Bug found by comparing with Bird's table: CMT longitudes were cut to one
  decimal, which cost up to 0.11 bits in a year. Fixed, with a check in the code.
- Global ETAS fitted on 1977-2013 and scored on 2014-2025 (`BENCHMARKS.md`).
  Gain over GEAR1: 2.32 bits live, 1.28 daily, 0.47 at 30 days.
- Observation: the triggered share depends on the background map (32% to 71%).
  Any claim about distant coupling or a core term must be tested under both.
- Observation: at 30 days ETAS adds about 0.1 bits for isolated Mw ≥ 7 events.
- Distant coupling: none found, bounds in `LINKS.md`.
- Model proposal recorded in `MODEL.md`. Observation: communities of the
  proximity network are a tiling; a random sphere gives the same reproducibility.
- Areas rebuilt from interactions (`MODEL.md`). Observation: they beat a tiling on
  2014-2025 links, by about 5 in 100 beyond 100 km. Shuffling event times gives
  nearly the same areas' worth, so the information is in the geometry of the belts.
- Observation: no evidence for large interacting areas. Coarse levels of the block
  model join unrelated places.
- Local growth of the node set tested (`MODEL.md`). Observation: 77% of new cells
  appear within 85 km of a known one; a random-parent rule beats GEAR1 there by
  0.48 bits. Large events explain about 6 in 100 new nodes beyond chance.
- Prior art on stress memory (`PRIOR_ART.md` 7) and test design fixed before
  looking (`MEMORY_TEST.md`). Observation: global gap forecasts failed in three
  tests. The null was a constant rate, confirmed in the full text of the 2003 one.
- Stress memory tested as fixed in advance (`MEMORY_TEST.md`). Observation: 51 Mw ≥ 7
  events in zones ruptured 1-30 years before, 43-52 expected. No deficit; above 23%
  excluded. Dropped from the model.
- Observation: ETAS overpredicts smaller events in old rupture zones by 17%. Its
  aftershock tail is probably too long.
- Aftershock decay (`DECAY_TEST.md`). First attempt invalid: GEAR1 uses data through
  2013 and I had written 2004. Second attempt, with maps built only from the past: live
  gain 0.07 bits, none at 30 days. The long tail partly stood for a poor background.
- Year-ahead check for 2027 written, not finished (`scripts/year_check.py`).
- Coupled system written (`MODEL.md`) and simulated. Observation: 49 years can show a
  core effect of about 13% with the day length, 20% from events alone (core time 10
  years). A direct link does not imitate a core.
- Hidden core fitted to real data, blind to the day length (`CORE_TEST.md`).
  Observation: no shared signal (p = 0.49); above 12-20% excluded. Ridge and continental
  rates are steady; only subduction zones vary beyond aftershocks.
- Day length compared with earthquakes and eruptions. Observation: not significant
  (p = 0.15 after correction). Weak hint: 6% fewer earthquakes 6 years after long days.
  Nothing in eruptions. Core term left out of the forecast.
- Core as a shifting point (idea of A. Vazquez), written in `MODEL.md` and simulated.
  Observation: a 14% effect would be found 4 times in 5, against about 1 in 5 with global
  counts. Noise shared across 30 degrees imitated a shift; chance level now uses 30 degree
  blocks. Not yet run on real data.
- Shifting core fitted to real data (`MODEL.md`, Results). Observation: not found (p = 0.33),
  bound 10-15%. A false 8% shift came from my weighting of years; corrected after seeing
  real data and declared.
- Scope restated by A. Vazquez: one model of seismic and volcanic activity. Joint model
  written, simulated twice, fitted. Observation: the first version took shared regional
  change for a direct link in 55% of runs; a hidden regional level cures it.
- Joint fit. Observation: a volcano's own past improves the forecast in 27 of 28 years.
  Shared level and direct links between earthquakes and eruptions do not.
- Underwater volcanism and tsunamis (points by A. Vazquez). Observation: underwater
  eruptions are quiet, 1 tsunami in 118. Tsunami >= 1 m follows magnitude, depth, vertical
  movement and distance to the sea.
- Full-year 2027 forecast issued on 2026-12-31 in two versions, without and with the
  shifting core (`FORECASTS.md`). Observation: they differ by at most 7% in eruption rates,
  so 2027 alone cannot tell them apart.
- Two errors found and corrected the same day (`MODEL.md`, second version): water depths doubled,
  and volcano memory highest in the three months in which the catalogue lists no restart.
  Observation: with 90 quiet days the own memory rises from 2.6 to 6.1, and the year-ahead gain
  from 0.03 to 0.18 per eruption. Part of it is the rule of the catalogue. Left over: too few starts
  expected 2 to 5 years after an end.
- Observation: links k and q tested again, p = 0.10 and 0.11, not accepted. The chance level comes
  from synthetic Earths without the quiet days.
- Chances of single volcanoes hold on 2014-2025 (`results/volcano_calibration.json`).
- The first 2027 forecast was withdrawn before the year began and replaced by a second.
- Review of code and book by four independent readers. Observation: the second forecast took twelve
  eruptions under way as ended (Etna 92% instead of 33%). Withdrawn too. The forecast is `forecasts/2027-01-01/`.
- Half-year schedule proposed by A. Vazquez: issue by 1 January and 1 July, evaluation of January-June 2027
  with the update at the end of June. Observation: on 2014-2025 a July update helps eruptions (+0.22 each,
  11 of 12 years) and hardly helps earthquakes (+0.02 bits).
- Weekly supplement of the 2027 forecast (`scripts/forecast_weekly.py`, `forecasts/2027-01-01-weekly/`, 52 weeks, 14 regions, each
  volcano), pushed before the year began. The book shows it to the end of August, one appendix per region. Observation: the
  weekly chances of a region are almost flat; only fading aftershocks and recently stopped volcanoes move them.
