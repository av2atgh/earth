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

## Dynamics, first form

For area a, with stress s_a and core variable C(t):

- ds_a/dt = v_a - (release by events in a) + sum_b J_ab (events in b) + g_a C(t)
- earthquake rate  = m_a F(s_a) + local triggering
- eruption rate    = n_a [1 + k (recent earthquakes in a)] + e_a C(t)

v_a comes from plate rates, not from a fit. J_ab cannot be free for each pair:
100 areas give 9,900 pairs for 8,669 earthquakes. It must follow a rule: local
  triggering, as in ETAS.

What the data already say
- J between distant areas: consistent with zero, bounds in `LINKS.md`.
- C(t): yearly counts of Mw ≥ 7 have variance/mean = 1.0 over 50 years. A shared
  modulation that changes from year to year is then below about 16% (rough
  estimate, one standard deviation of the rate, 95%). Slow modulation over decades
  is not covered.
- C needs a measured series: day length first, magnetic field second.

## Order of tests
1. Areas from interactions, against shuffled times. Done.
2. Stress memory F(s): does the rate fall after release and recover with v_a?
   Scored against ETAS. This is the main bet.
3. Earthquake to eruption, k.
4. Core term, g and e, with day length.
