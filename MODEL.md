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

## Proposed change to step 2

Link two places by how much their events interact, not only by distance: the
probability, under the fitted ETAS, that one event triggered the other, plus
earthquake-eruption pairs. Control: the same with shuffled times. Then an area is
a set of places that act together, and a place may belong to more than one area.

## Dynamics, first form

For area a, with stress s_a and core variable C(t):

- ds_a/dt = v_a - (release by events in a) + sum_b J_ab (events in b) + g_a C(t)
- earthquake rate  = m_a F(s_a) + local triggering
- eruption rate    = n_a [1 + k (recent earthquakes in a)] + e_a C(t)

v_a comes from plate rates, not from a fit. J_ab cannot be free for each pair:
100 areas give 9,900 pairs for 8,669 earthquakes. It must follow a rule.

What the data already say
- J between distant areas: consistent with zero, bounds in `LINKS.md`.
- C(t): yearly counts of Mw ≥ 7 have variance/mean = 1.0 over 50 years. A shared
  modulation that changes from year to year is then below about 16% (rough
  estimate, one standard deviation of the rate, 95%). Slow modulation over decades
  is not covered.
- C needs a measured series: day length first, magnetic field second.

## Order of tests
1. Areas from interactions, against shuffled times.
2. Stress memory F(s): does the rate fall after release and recover with v_a?
   Scored against ETAS. This is the main bet.
3. Earthquake to eruption, k.
4. Core term, g and e, with day length.
