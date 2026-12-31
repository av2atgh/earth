# The model: seismic areas around a shared core

Proposed by A. Vazquez, 2026-12-30.

1. Nodes: all places with reported events.
2. Links: nodes closer than r on the surface.
3. Communities by nested block model (graph-tool): the seismic areas.
4. Each area is a hyperedge. The set of areas is a hypergraph.
5. Core variables, which act on every area: a hub that makes the hypergraph
   small-world.
6. Each area carries intensities for earthquakes and for eruptions, under water
   included.
7. Goal: the dynamics of these variables.

## Test of steps 1-3 (`scripts/areas.py`, `scripts/areas_compare.py`)

14,799 nodes (50 km cells) from 85,973 events before 2014. r = 150, 200, 300 km.
Control: as many random points on a sphere with the same mean degree.

| Adjusted mutual information, about 100 areas | |
|---|---|
| Two runs, same r | 0.80-0.85 |
| Two runs, random sphere | 0.80 |
| r = 150 against 200 / 300 km | 0.78 / 0.77 |
| Block model (r = 200) against a plain tiling | 0.75 |
| Two plain tilings | 0.79 |

**The areas are a tiling of the seismic belts, not a discovery.** Links by
distance alone hold no information on where one area ends, and the block model
finds as many levels on a random sphere. The areas are usable as units. Their
borders carry no physical meaning, so results must not depend on them.

## Step 2 changed: links from interactions (`scripts/interact.py`, `scripts/interact_test.py`)

Agreed 2026-12-30. Events: 227,396 shallow, M ≥ 4.5, 1973-2025. Each event gets a
parent, or none, drawn from the ETAS probabilities. A link joins the cells of
parent and child. Areas from links before 2014. Three draws. Eruptions are not in
yet: too few pairs to shape the areas.

The network is local: half of the links are shorter than 19 km, and it falls into
about 970 separate pieces, the largest with 7-9% of the cells.

Held-out test: are 2014-2025 links inside one area more often than other active
places at the same distance? Excess, for links longer than 100 km (757 links):

| Areas from (finest level) | Excess | 95% interval |
|---|---|---|
| Interactions | 0.054 | [0.035, 0.068] |
| Same, event times shuffled | 0.039 | [0.026, 0.050] |
| Distance only | 0.014 | [0.001, 0.027] |
| Plain tiling | 0.002 | [-0.009, 0.013] |

Over all links the order is 0.057, 0.058, 0.032, 0.027. The tiling is not at zero
there, because distance matching is coarse at the size of a cell.

**Reading**
- Borders from interactions carry real information, but little: about 5 links in
  100.
- Nearly all of it survives shuffling the times. It comes from where earthquakes
  happen, the shape of the belts, not from which event followed which.
- Areas are meaningful only when small, about 80 km in radius. At 100 areas or
  fewer the block model joins places thousands of km apart that do not interact.
- Overlapping areas (a place in several hyperedges) not tested.

**Decision to take.** Stop refining the areas. Use small areas, split into
connected pieces, and repeat every result with a second partition. A result that
depends on the partition is not a result.

## The network grows (`scripts/growth.py`, `results/growth.json`)

Point raised by A. Vazquez, 2026-12-30: forecasts must include places with no
recorded activity. Under local growth, a new node is a shift of an existing node or
a new one created nearby, probably linked to large events.

Test: 50 km cells with their first shallow M ≥ 5 event in 2014-2025. There are 1,378,
against 10,781 cells known before; 8% of all events open a new cell.

- **Local: yes.** 77% appear within 85 km of a known node, 91% within 170 km. Of
  all empty cells only 10% are that close. 1% appear beyond 500 km.
- **Rule.** Pick an existing node at random and step away from it. The step kernel
  is learned on 2004-2013: 68% of steps below 120 km, 2% of new nodes unrelated to
  any node. On 2014-2025 it beats GEAR1 on new cells by 0.48 bits per node
  [0.39, 0.56]. GEAR1 was not built for this target.
- **Large events: a small part.** 8% of new nodes come within a year and three
  rupture lengths of an Mw ≥ 7 event, against 1.7% by chance (p = 0.001). For
  events in old nodes it is 23% against 6%. So large events do open new nodes, but
  most new nodes appear without one.
- **Large events in new places.** 23 of 119 shallow Mw ≥ 7 events struck a cell
  with no earlier M ≥ 5 event. 95% were within 85 km of a node known in 2013.

Caution: location errors of 10-20 km move some events into the next cell and count
as growth. The record starts in 1973, so "new" means not seen since then. Smaller
events (M 6) as openers are not tested.

**In the model.** The node set is not fixed. New nodes enter at a rate
(1 - e) sum over nodes of f(r) + e (uniform), and join the area of the parent node.
Forecasts are made on the whole surface, never only on known nodes.

## The coupled system (2026-12-30, replaces the first form)

Aim, set by A. Vazquez: a coupled dynamical system in daily steps, for long-term
forecasts, that infers the coupling through the core and between eruptions and
earthquakes. Eruptions may reflect core shifts. ETAS is one component, not the model.

**States**
- C(t): the core. One or two slow global variables, never seen directly.
- X_i(t): earthquake activity of area i. V_i(t): volcanic activity of area i,
  underwater areas included.

**Dynamics, per day**
- dC   = -C / tau_C + noise
- dX_i = -X_i / tau_X + noise
- dV_i = -V_i / tau_V + noise

**Events**
- earthquakes in i: m_i exp(g_i C + X_i) + aftershocks (ETAS, neighbours included)
  + q (recent eruptions in i)
- eruptions in i: n_i exp(h_i C + V_i) + k (recent large earthquakes in i)
- tsunamis: drawn from underwater events, given size and depth.

m_i from the GEAR1 map, n_i from the eruption record. g and h depend on the type of
area (subduction, ridge, continent), not on each area. A lag between C and the
events is allowed.

**What separates the core from direct links.** Direct coupling is local and ordered:
one event, then the other. The core acts on distant areas together, with no decay with
distance. C inferred from eruptions alone must match the day length and help forecast
earthquakes.

**Fixed by the data so far.** No stress release term (`MEMORY_TEST.md`). No direct
coupling beyond 1,000 km (`LINKS.md`).

## Order of work
1. Simulate with a known core effect: what is the weakest one our data could show?
   (`scripts/coresim.py`)
2. Fit with and without the core, compare on years left out.
3. Infer C from eruptions alone, compare with the day length.
4. Forecast 2027 from the version that wins.

Prior work is consulted for methods to fit dynamic models only. Published claims about
the core are not used to shape the model or the tests (decision of A. Vazquez,
2026-12-30, to avoid bias). They are read before a paper is written.

## Step 1 result: what can 49 years show? (`scripts/coresim.py`, `results/coresim.json`)

Synthetic Earth, 1977-2025, daily steps, 329 areas of about 7.5 degrees with the real
rates: 8,669 earthquakes Mw ≥ 5.77, 1,643 eruptions with a start date known within 45
days. The core acts with the same strength on both (g = h: relative change of the rate
for one standard deviation of C). 120 synthetic Earths per case, 5% false alarms.

Share of synthetic Earths in which the core effect is found:

| Strength | Core time | Hidden core, events only | Core seen through day length |
|---|---|---|---|
| 5% | 10 years | 0.08 | 0.19 |
| 10% | 10 years | 0.31 | 0.67 |
| 15% | 10 years | 0.64 | 0.85 |
| 20% | 10 years | 0.82 | 0.93 |
| 10% | 3 years | 0.57 | 0.94 |
| 20% | 3 years | 0.97 | 1.00 |

- Weakest effect found 4 times in 5: about 13% with the day length, 20% without it, for
  a core time of 10 years. A faster core is easier.
- Strong effect on eruptions (30%), weak on earthquakes (10%): hidden core found in
  0.78, against 0.31 when both are 10%.
- Direct link only, no core (eruption rate up to 4 times higher after an Mw ≥ 7 in the
  same area): false alarms stay at 1-6%. The two couplings can be told apart.

**Optimistic assumptions**
- Aftershocks removed with the true parameters; statistical noise known.
- Same sign of the effect everywhere. Opposite signs in different areas would cancel.
- The day length follows C, with noise of 0.3 standard deviations. In reality the
  atmosphere and tides must be removed first.
- Eruption reports are complete and steady. Real 7-year counts go from 206 to 270.
- Assumed, not fitted: local noise of 30% (earthquakes) and 50% (eruptions).

**Observation.** Half-year counts of real earthquakes vary more than in a synthetic
Earth without core: variance/mean 3.3 against 2.4. Stronger aftershock sequences or a
common driver could both do it. Step 2 must decide.

## The core as a shifting point (proposed by A. Vazquez, 2026-12-31)

Replaces the single global number C(t). The core is a point that moves away from the
centre of the Earth. It presses more on the areas it gets closer to.

**State.** Shift d(t) = (d_x, d_y, d_z). Each component is slow and random, with the same
size and the same memory time tau_C:
- dd = -d / tau_C + noise

**Pressure on area i.** n_i is the direction from the centre to the area. For a point
source at distance R_i the pressure depends on |R n_i - d|. For d much smaller than R
only the first term is left:
- P_i(t) = d(t) . n_i

Highest on the side the core moves to, zero at 90 degrees, negative on the far side.

**Events**
- earthquakes in i: m_i exp(g P_i + X_i) + aftershocks + q (recent eruptions in i)
- eruptions in i: n_i exp(h P_i + V_i) + k (recent large earthquakes in i)

Two strengths only, g and h, each of either sign. d has unit size, so g is the usual
relative change of the rate in any one area. The event data alone give g d, not metres.

**Pressure or its rate of change.** Faults may answer to dP/dt. The map is then the same,
with the velocity of the core in place of d. Events alone cannot tell the two apart, so
one test covers both. The difference matters when d is compared with other measurements.

**Why the earlier test missed this.** It used global counts by type. A shift raises one
side and lowers the other, so much of it cancels there. (Measured after writing this:
about 40% survives, because the areas are not spread evenly.)

**Rough size, not used in the fit.** Inner core as a point with its excess mass (density
step about 600 kg/m3, 4.6e21 kg): about 250 Pa at the base of the mantle, and 0.8 mm of
shift of the Earth's centre of mass, per metre of core shift. The answer of the mantle
is ignored.

### Test, fixed before running (`scripts/shiftsim.py`)

- Yearly residual of each 7.5 degree area: count - expected aftershocks - mean.
- Score for a shift: residuals summed over areas, weighted by inverse noise and by n_i,
  after removing the part common to all areas. A global rise or a drift of the whole
  catalogue does not enter.
- Statistic: power of that vector series, for tau_C = 1, 3, 10, 30 years and all ratios
  g : h of either sign. The largest standardised value is kept.
- Chance level: each 15 degree block of areas gets its own random circular shift in time,
  199 times. This keeps local bursts and the local link, and breaks what distant blocks
  share. Earthquakes and eruptions of a block move together.
- Simulated cases: no core; shift with g = h from 5% to 30% and tau_C = 3, 10, 20 years;
  one series only; opposite signs; local link only; same-sign global core;
  local noise shared across 30 degrees (hardest false alarm).
- For comparison, the same test on global counts.
- Also: how well d(t) is recovered.

### Result: what can 49 years show? (`results/shiftsim.json`, 2026-12-31)

329 areas with the real rates, 200 to 800 synthetic Earths per case, 5% false alarms aimed
at. Share in which the shift is found, g = h, 15 degree blocks:

| Strength | tau_C 3 y | 10 y | 20 y | Global counts, 10 y | Recovery of d(t), 10 y |
|---|---|---|---|---|---|
| 5% | 0.19 | 0.14 | - | 0.05 | 0.45 |
| 10% | 0.59 | 0.56 | 0.44 | 0.13 | 0.67 |
| 15% | 0.96 | 0.86 | 0.82 | 0.23 | 0.78 |
| 20% | 0.99 | 0.99 | 0.92 | 0.30 | 0.82 |

Recovery: correlation of the inferred path with the true one, strengths known.

- A shift effect of about 14% is found 4 times in 5. Global counts would miss it most of
  the time.
- Earthquakes carry the signal. At 15%: quakes only 0.81, eruptions only 0.33, opposite
  signs 0.85.
- False alarms: no core 5%, local link only 6%, same-sign global core 2%.
- **One control failed.** Slow local noise shared across 30 degrees gives 31% false
  alarms. Changed because of this, before any real data: the chance level now shifts
  blocks of 30 degrees.

| 30 degree blocks, 10 y | Found |
|---|---|
| No core | 0.06 |
| Shared noise, tiles equal to the blocks | 0.06 |
| Shared noise, tiles not aligned with the blocks | 0.07 |
| Shift 10% / 15% / 20% | 0.54 / 0.84 / 0.99 |

**Still optimistic.** Aftershocks are removed with the true parameters and stay inside
their area. Noise shared beyond 30 degrees is not covered. The local noise level is
assumed, not fitted.

### Real data: fixed before running
- Same test, 30 degree blocks, 1,999 shifts, one p value. All eruptions first; VEI >= 2
  as a sensitivity run.
- Aftershocks from the ETAS fit of `CORE_TEST.md`, spread over the areas around each
  trigger.
- Repeat without 2004-2005 and without 2011-2012, and with a second partition into areas.
- Years left out, seven blocks: does the shift predict better than no shift?
- Supported only if p < 0.05 and left-out years improve. Otherwise a bound is given.
- d(t) is committed before it is compared with any measurement of the Earth's centre.

# The joint model of earthquakes and eruptions (2026-12-31)

Scope, restated by A. Vazquez: one model that integrates seismic and volcanic activity.
Every event, of either kind, can change the rate of both kinds. The core is an optional
extra term. Daily steps.

**Earthquakes** (shallow, Mw >= 5.77), at place x and day t:

  rate(x,t) = mu u(x) [1 + q E(x,t)] + aftershocks(x,t)

**Eruption starts** at volcano v, only on days when v is not already erupting:

  rate(v,t) = n_v [1 + k Q(v,t)] [1 + s O(v,t)] [1 + w W(v,t)]

with Q, O, W capped at 1. (First written as one sum; changed before any result, because
negative links could push a rate below zero and break the likelihood.)

| Term | Source | Fades with |
|---|---|---|
| E, link q | eruptions before t, VEI >= 2 or >= 3 | distance R = 30, 100 km; time 30 d, 1 y |
| Q, link k | earthquakes before t | distance / (rho L), rho = 1, 3; time 30 d, 1 y, 5 y |
| O, link s | the volcano's own last eruptions, from their end | time 1 y |
| W, link w | eruptions of other volcanoes | distance 100 km; time 1 y |

- All decays are exponential. Sums over past events. L = 10^(0.59 M - 2.44) km is the
  rupture length: 49 km for M 7, 190 km for M 8.
- k = 1 means: the eruption rate doubles right beside an earthquake, just after it.
  Links can be negative (events that calm the other system).
- A link multiplies the usual local rate: an earthquake cannot make a dead place erupt.

**Fit.** Given the past, the two rates have separate likelihoods, so each is maximised
with all its terms in. n_v is removed by conditioning on the number of eruptions of each
volcano: only their timing counts.

**What could imitate a link, and the control**
- A slow local change that raises both kinds of event. Control: the same link with time
  reversed (eruptions before earthquakes, in the k test). A true effect of one on the
  other is stronger forwards. Statistic: forward minus reversed.
- Eruptions of one volcano that cluster in time: terms s and w are in the null model.
- Aftershocks: in the null model.

**Simulation, fixed before running** (`scripts/jointsim.py`)
- Real volcanoes, their real rates, durations, VEI and date errors; earthquakes at the
  real places, with aftershocks; 1977-2025.
- Cases: no link; k alone; q alone; both; own memory only; shared slow local change.
- Two results per link: the forward test (best over its variants) and the directional
  one (forward minus reversed). 5% false alarms, from Earths without links.
- Reported: weakest k and q found 4 times in 5, and how many extra events they mean.

## Underwater volcanism (2026-12-31)

Record since 1977: 120 of 1,672 dated eruptions are under water, from 36 volcanoes; 14 on
oceanic ridges and rifts. Observation by A. Vazquez: underwater events that lead to
tsunamis are recorded. So the hidden ones are the quiet ones.

**1. Own group.** Underwater volcanoes get their own links k_u and q_u. All their
eruptions count as sources, whatever the VEI: water suppresses explosions, so VEI does
not measure size there.

**2. Hidden eruptions on ridges.** Ridge segment j, spreading rate v_j, length l_j:

  rate_j = c v_j l_j      (c: eruptions per area of new sea floor, one unknown)

Each eruption is seen through three channels:

| Channel | Chance |
|---|---|
| Listed as an eruption | p, small, unknown |
| Earthquake swarm: 3 or more M >= 4.5 in 15 days within 30 km, first not the largest | sigma, unknown |
| Tsunami | 1 if it makes one: always recorded (NCEI, 672 reliable since 1977, 29 volcanic) |

An underwater eruption without a tsunami record made no notable tsunami. That is
information, not a gap.

**3. Tsunamis as an output.** Every underwater earthquake or eruption gets a chance to
make a tsunami, by size and depth, fitted on the record. Causes in the record: earthquake,
volcano, landslide. Not simulated here.

**How the hidden number could be found.** Two channels that see the same events: among
the listed eruptions, the share with a swarm gives sigma. Then

  N = (swarms - tectonic swarms) / sigma

**Simulation, fixed before running** (`scripts/hiddensim.py`)
- N = 100, 300, 1000 ridge eruptions in 49 years; sigma = 0.1, 0.3, 0.6; 14 listed.
- Tectonic swarms known within 30%.
- Hard case: eruptions are listed because a swarm was noticed, three times more often.
- Reported: error of N, and how often its 95% interval holds the truth.
- Useful if N comes within a factor of 2. Otherwise hidden eruptions stay out of the
  forecast and are given as a range only.

## Joint model, first simulation and what it changed (`results/jointsim.json`, 2026-12-31)

240 Earths without links, 80-120 per other case. 5% false alarms aimed at. "Directional":
forward minus time-reversed.

| Case | k found | k directional | q found | q directional |
|---|---|---|---|---|
| k = 0.5 / 1 / 2 / 4 | 0.28 / 0.64 / 1.00 / 1.00 | 0.26 / 0.62 / 0.95 / 1.00 | - | - |
| q = 0.5 / 1 / 2 / 4 | - | - | 0.02 / 0.11 / 0.42 / 0.95 | 0.09 / 0.18 / 0.44 / 0.90 |
| Own memory 2, neighbours 1 | 0.08 | 0.05 | 0.01 | 0.00 |
| **Shared slow regional change, 50%** | **0.55** | **0.27** | **0.38** | **0.21** |

- Weakest link found 4 times in 5: k about 1.4, q about 3.4.
- **Failed control:** a region that slowly gets more active in both kinds imitates a
  direct link, and time reversal does not cure it.
- Own memory is underestimated: 1.4 for a true 2. Cause: conditioning on the number of
  eruptions of each volcano, which depends on the memory itself.

### Second version, fixed before running (`scripts/regionsim.py`)

- **Regional level** Z_r(t), one per area of 7.5 degrees, slow and random (size S_Z, time
  tau_Z, both fitted). It multiplies both kinds of event: exp(Z_r). Aftershocks excluded.
- **Base rate of each volcano:** drawn from one gamma distribution, fitted, instead of
  conditioned away. Integrated out exactly.
- Z is integrated out by the Laplace approximation, in steps of half a year.
- Links tested on top of the fitted regional level, forward only. Variants: k with rho = 1
  and 30 d, 1 y, 5 y, or rho = 3 and 1 y; q with R = 30, 100 km and 30 d, 1 y.
- Hard case: the true regions are not the regions of the fit.
- Asked: false alarms with a shared change; strength of k and q still found; size of the
  regional level found; memory without bias.

### Second simulation: result (`results/regionsim.json`, 2026-12-31)

75 to 200 Earths per case. Share found, 5% false alarms aimed at:

| Case | k | q | Regional level | Median estimates |
|---|---|---|---|---|
| No links, no regional change | 0.05 | 0.05 | 0.05 | - |
| Regional 25% | 0.07 | 0.04 | 1.00 | level 18% |
| Regional 50% | 0.07 | 0.07 | 1.00 | level 42% |
| Regional 50%, wrong regions | 0.09 | **0.23** | 1.00 | level 36% |
| k = 1 / 2 on regional 50% | 0.65 / 1.00 | - | 1.00 | 1.0 / 1.9 |
| q = 2 / 4 on regional 50% | - | 0.69 / 0.96 | 1.00 | 2.2 / 4.2 |
| Own memory 2, neighbours 1 | 0.05 | 0.04 | 0.15 | 1.85 / 1.05 |

### Fit to the real data: rules fixed before running (`scripts/regionfit.py`)

- Earthquakes: CMT, 1977-2025; share of aftershocks from the fitted ETAS, base rate from
  GEAR1. Eruptions: confirmed, start known within 45 days. All Holocene volcanoes, also
  those without eruptions. A volcano already erupting in 1977 counts as busy.
- Eruptions as sources for q: VEI >= 2, and all underwater ones.
- **Shared level.** The regional level acts on earthquakes with a loading g: g = 1 same
  effect on both, g = 0 no sharing. Compared with separate levels for the two.
- **Links accepted** only if p < 0.05 in both sets of regions. p from 100+ synthetic Earths
  with the regional size, time and memory fitted to the real data, with wrong regions.
- **Forecast test**, decides whether integration is worth it: parameters fitted on the
  past only (refitted in 1998, 2005, 2012, 2019), each year 1998-2025 scored given all
  events before each day. Compared: base rates; + memory and neighbours; + separate
  regional levels; + shared regional level; + links.
- Repeats: VEI >= 2 eruptions only (reporting); links of underwater volcanoes only.

## Tsunamis: rules fixed before fitting (`scripts/tsunami.py`, 2026-12-31)

An output of the model: tsunamis do not act back on earthquakes or eruptions.

- Record: NCEI, validity >= 3, 1977-2025. Relief: 15-minute global grid.
- Each earthquake tsunami is paired with the CMT earthquake within 300 km and 30 minutes.
- **Earthquakes** (Mw >= 5.77, depth <= 70 km). Chance of a tsunami, logistic in:
  magnitude; depth; vertical part of the movement |M_rr|/M0; water depth, mean within
  about 40 km; distance to the sea (added after the first fit, which gave inland
  earthquakes the chance of coastal ones). Two targets: any tsunami recorded; highest water >= 1 m.
- Compared with magnitude alone, on years left out (seven blocks of 7 years).
- Calibration: expected against observed, by chance level.
- Steadiness: a time trend is added; if it matters, that target is not used to forecast.
- **Rate forecast.** Each past earthquake place, with its depth, movement and water,
  gets magnitudes from the tapered Gutenberg-Richter law. Rate = background and
  aftershocks x chance. Test: places up to year Y give the expected number and the map of
  the following 7 years.
- **Eruptions.** Tsunamis with a volcanic cause (codes 4-7), paired with the nearest
  volcano. Rates per eruption by setting: underwater; coast or island (sea within about
  40 km); inland. Intervals, no fine fit: too few.
- Not covered: landslides alone, weather.

# Results on real data (2026-12-31)

## Shifting core (`scripts/shiftfit.py`, `results/shiftfit.json`)

| Check | Result |
|---|---|
| Chance test, 30 degree blocks | p = 0.33; 0.22-0.66 in the variants |
| Likelihood ratio 4.7 against blocks moved in time | p = 0.76 |
| Left-out years, shift minus none | -2.6; negative in all variants |
| Best strength, earthquakes / eruptions | 0.4% / -15% |
| Eruptions alone, years 1997-2025 from the past | +1.1, chance does as well in 52% |

- **No shift found.** 95% bound, equal strength in both: about 10% (tau_C 3 y), 12% (10 y),
  15% (20 y).
- **Correction made after seeing real data.** The first fit gave a slow 8% shift that
  predicted left-out years. It was a constant offset: residuals were weighted by year but
  the usual rate was a plain mean. Fixed; simulations repeated. Main test p = 0.33 before
  and after. With the corrected code a 15% effect is found in 72% (not 84%), 20% in 91%.
- Not covered: slower than 20 years, a constant offset, other pressure patterns.

## Joint model (`scripts/regionfit.py`, `results/regionfit.json`)

1,643 eruptions, 6,058 background earthquakes. Forecast test: each year 1998-2025,
parameters from the past only, 1,010 eruptions. Gain in natural-log likelihood.

| Added | Gain (95%) | Years better |
|---|---|---|
| Volcano memory and neighbours | **+91.6 (73, 112)** | 27 of 28 |
| Regional level shared with earthquakes | +1.5 (-0.7, 4.0) | 20 |
| Link k, earthquake to eruption | +0.5 (-2.7, 4.0) | 11 |
| Link q, eruption to earthquake | +1.1 (-1.7, 3.9) | 12 |

- **Own memory 2.3:** a new eruption is 3.3 times as likely just after one ends, fading
  over a year. 3.0 for VEI >= 2. Part may be long eruptions split in the catalogue.
- **No sharing:** loading of the regional level on earthquakes 0.01 (-0.17 with the other
  regions); chance spread 0.23.
- **k:** p = 0.29. **q:** p = 0.12 (VEI >= 2: 0.08), from about 8 earthquakes within a month
  and near an eruption. Neither accepted. 150 synthetic Earths for the chance level.
- Power, 30 Earths each: k = 1 found in 60%, q = 2 in 63%.
- Bug fixed on the way: 32 eruptions with uncertain dates were marked as under way from
  day 0. First results discarded.
- Open: only earthquakes of Mw >= 5.77 were used. Magma mostly makes smaller ones.

## Hidden ridge eruptions (`scripts/hiddensim.py`, `results/hiddensim.json`)

Their number is found within a factor of 2 in 82% of runs if 30% come with a swarm, 40% if
10% do (300 eruptions, 14 listed). If swarms are why eruptions get listed, the number is
biased low (56%, 17%). Use as a lower limit only.

## Tsunamis (`scripts/tsunami.py`, `results/tsunami.json`)

448 earthquake tsunamis paired, 119 of them >= 1 m.

- Chance of >= 1 m, thrust at sea: 10% at Mw 7, 46% at 7.5, 87% at 8. Strike-slip: 4%, 23%,
  70%. Inland Mw 8 (300 km): 21%, still too high.
- Better than magnitude alone in all 7 left-out blocks. Highest class: 61 expected, 56 seen.
- Number: 2.4 per year seen, about 2.9 from the model. 7-year tests: 16 expected / 30 seen
  (1991), 22/18, 20/19, 20/20, 20/8 (2019). Yearly variance/mean 1.7.
- "Any tsunami" grows with time (better detection): not used to forecast.
- Eruptions, any tsunami: underwater 1 of 118, coast or island 19 of 932, inland 4 of 593.

# Smaller earthquakes near volcanoes: test fixed before running (2026-12-31)

Magma mostly makes earthquakes too small for the Mw >= 5.77 set. Question: do they carry
the link between the two systems?

**Data.** ComCat, depth <= 70 km, magnitude below 5.77, two sets: M >= 4.5 from 1995
(complete from about then) and M >= 5 from 1977. Each counts with u = its chance of not
being an aftershock of an M >= 5.77 earthquake.

**Before.** Eruption starts at volcano v, only when it is not erupting:

  rate = n_v [1 + k min(S,1)] [1 + s O] [1 + w W] [1 + z Z]

- S(v,t) = sum over past small earthquakes of u exp(-r/R) exp(-dt/tau).
  R = 15, 50 km; tau = 7, 30, 180 days: six variants.
- O, W: own memory and neighbours, as in the joint model.
- Z: local earthquake activity over two years against its usual level, capped at 1. In the
  null model, so that a slow shared change is not taken for a warning.

**After.** Earthquakes near a volcano after an eruption starts, same six kernels:
q = weighted count after starts / count expected from the volcano's own average - 1.

**Judgement**
- Chance level: synthetic eruptions, drawn from the null model, on the real earthquakes.
  This keeps swarms, aftershocks and changes in detection.
- Main test on real data: gain of the eruption forecast on years not used in the fit
  (M >= 5: 1998-2025; M >= 4.5: 2005-2025), given all earthquakes before each day.
- Accepted: p < 0.05 for the best of six variants, and a forecast gain with a 95% range
  above zero. Underwater volcanoes reported apart.
- Finding nothing means "not visible at M >= 4.5", not "no link".

**Simulation** (`scripts/smallsim.py`): real earthquakes, synthetic eruptions. Cases: no
link; k = 3, 10, 30; q = 1, 3, 10; eruption rates that follow slow local earthquake
activity (hard case). The real eruptions are not compared with the earthquakes.

# Second version for 2027: two corrections, written before the refit (2026-12-31)

1. **Water depth.** `tsunami.py` now applies the scale of the relief file (half metres). The sea begins at 50 m,
   as first intended.
2. **Three quiet months.** The catalogue files a restart within about three months as the same eruption. So a
   volcano cannot start for 90 days after an eruption ends, in the fit and in the forecast. The memory still
   fades from the end of the eruption, with one year. 90 days is the rule of the catalogue, seen in the gaps
   (8 of 1,357 are shorter), not fitted.

Also: the expected starts with the core are now the without-core numbers times exp(h P), and the simulated
years go from 2,000 to 20,000, so that no volcano is zero.

Checks: refit; forward test 1998-2025; year-ahead check 2014-2025; links k and q again, against the chance level of
the first version. The second version is issued whatever the change in these scores, because both corrections
remove errors. Earthquake numbers do not depend on either.

## Result of the second version (2026-12-31, before the issue)

| | First | Second |
|---|---|---|
| Own memory s, forecast model / with regional level | 2.6 / 2.3 | 6.1 / 5.6 |
| Forward gain of memory, 1998-2025 | 91.6 (73, 112), 27 of 28 years | 216.5 (185, 250), 28 of 28 |
| Starts seen / expected, 90-730 days after an end | 1.29-1.79 | 0.83-1.15 |
| Gain per eruption over past counts, a year ahead, 2014-2025 | 0.03 | 0.18 |
| Eruptions 2014-2025, expected / 404 seen | 384 | 391 |

- Second minus first on the same eruptions, 1998-2025: +238 (217, 261), better in all years; +211 when the 6
  starts inside the quiet days are charged a chance of 1%. Part of this gain is a rule of the catalogue, not of
  the volcanoes (`scripts/memory_shape.py`, `results/memory_shape.json`).
- Left over: too few starts expected 2 to 5 years after an end (seen / expected 1.25-1.50). One year of memory
  is too short for them.
- Links, against the chance level of the first version: k p = 0.10, q p = 0.11 and 0.15 (VEI >= 2: 0.35 and 0.08).
  Still not accepted. No sharing of the regional level (loading -0.01).
- Tsunamis, true depths: coefficients in `results/tsunami.json`; 105 earthquakes in the top class, 61 expected, 54
  seen. 7-year tests as before.
- `results/regionfit.json`, `tsunami.json` and `forecast_year_check.json` now hold the second version. The first is
  in the history (commit c9f348e).

# Third version for 2027: eruptions under way, half-years (2026-12-31)

**Error.** The end date of a continuing eruption in the GVP list is the last report. The list marks these
eruptions with ">" (`EndDateYearModifier`). The code did not read the mark and took as under way only those reported
since 1 November. Twelve were taken as just ended and got the strongest memory (Etna, Poas, Ol Doinyo Lengai,
Langila, Kanlaon, Saunders, Nyiragongo, Taal, Bagana, Tofua, Krasheninnikov, Stromboli). Yasur, erupting since 1270,
was missing. Found by two independent reviews of the code. The checks on past years could not see it, because they
know the end dates. No refit: the fit ends in 2025.

| 2027 | Before | After |
|---|---|---|
| Volcanoes under way at issue | 36 | 49 |
| Eruption starts | 32.5 (22-44) | 27.6 (18-39) |
| Etna, chance of a start | 0.92 | 0.33 |
| Tsunamis >= 1 m | 3.48 | 3.43 |

**Half-years** (proposed by A. Vazquez). A forecast is issued by 1 January and by 1 July, for the coming half-year and,
as an outlook, for the next. Same simulated years, counted in two parts. Spreads from 24 half-years of 2014-2025.

**Test** (`forecast_year.py check_halves`, `results/forecast_half_check.json`), July-December of 2014-2025 forecast on 1 January and
again on 1 July:
- Eruptions: update better by 0.22 per eruption (0.12, 0.33), 11 of 12 years.
- Earthquakes: by 0.02 bits per event (0.001, 0.043), 8 of 12 years.
- Limit: the end dates of past eruptions are the final ones, so the gain for eruptions may be too high.
