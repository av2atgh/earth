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
