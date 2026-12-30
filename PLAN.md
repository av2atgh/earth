# Plan

Revised after the prior-art search of 2026-12-30.

## What is ours

A web map of worldwide earthquake probabilities already exists (RichterX), and
so do tests for global clustering. The contribution has to be one of:

- **A.** Bounds: how strong can distant coupling and a core term be, given the
  data? Published tests ask whether Poisson is rejected. They have low power,
  so an upper bound says more than a non-rejection.
- **B.** A threshold model on the real plate boundaries, loaded by measured
  plate rates, with volcanoes attached.
- **C.** One forecast for earthquakes, eruptions and tsunamis, scored in public.

## Stages

### 0. Catalogues
Earthquakes, eruptions, tsunamis, day length, plate boundaries. Magnitude of
completeness by period. Licence of each source.
*Done when:* each catalogue has a stated complete window.

### 1. Benchmarks and scoring
Smoothed seismicity, GEAR1 if obtainable, global ETAS. Poisson rate by volcano.
Tsunami rate by region. Information gain per event on held-out years.
*Done when:* our global ETAS is consistent with Nandan et al. (2021).

### 2. Links (paper 1)
Null: independent regions with local triggering. Add one coupling at a time:
distant boundaries, earthquake to eruption, day length. For each: estimate,
upper bound, and power measured on synthetic catalogues.
*Stop:* a link whose interval includes zero stays out of the forecast.

### 3. Threshold model (paper 2)
Segments of Bird's boundaries, measured loading, stress transfer.
*Test:* patterns not used in the fit, and tsunami rates by region.

### 4. Forecast (papers 3 and 4)
Retrospective test with the protocol fixed in advance, then prospective.
Archive benchmark forecasts as soon as stage 1 is done.

### 5. Web tool
Private first. Public only once it matches the benchmarks, labelled as research
and not as a warning service, with links to the official agencies.
