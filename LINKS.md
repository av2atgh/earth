# Links

## Distant coupling between earthquakes (`scripts/distant.py`)

Question: after a large earthquake, does the rate of shallow Mw ≥ 5.767
earthquakes change more than 1000 km away? One term is added to the ETAS, with
free background and free local triggering, 1977-2025, 8,669 targets. The null
shifts the dates of all large events together, 400 times. Run under both
background maps. 16 variants: two sizes, two distance ranges, four decay times.

**Result: nothing significant.** Largest deviation 2.1 (strain-rate map) and 2.4
(GEAR1 map) standard deviations; p = 0.28 and 0.17 over the 16 variants.

Upper bounds, extra events beyond 1000 km per large earthquake, 95%. The larger of
the two backgrounds, and never tighter than the test's sensitivity (1.645 sd):

| Large event | Decay time | Extra distant events | Usual number in that time |
|---|---|---|---|
| Mw ≥ 7.5 (197) | 10 days | ≤ 0.3 | about 5 |
| Mw ≥ 7.5 | 100 days | ≤ 2 | about 48 |
| Mw ≥ 8 (35) | 10 days | ≤ 1.4 | about 5 |
| Mw ≥ 8 | 100 days | ≤ 5 | about 48 |

Notes
- The largest deviation in both runs is a deficit within a day of Mw ≥ 7.5. Not
  significant over the 16 variants. Events hidden in the waves of the large one
  would give the same sign.
- Under GEAR1, Mw ≥ 8 at 100 days is +2.1 sd; under the strain-rate map -0.7.
- GEAR1's map has seen the events to 2013, so its run is less independent.
- Slow, distance-ordered effects (Pollitz et al. 1998) are not covered: decades
  exceed the catalogue.
