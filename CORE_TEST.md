# Hidden core in real data: design fixed before running

Written 2026-12-30. The day length is not opened until the hidden signal is committed.

**Data, 1977-2025, yearly counts**
- Earthquakes: CMT, Mw ≥ 5.77, depth ≤ 70 km, in three types by nearest PB2002 plate
  boundary step: subduction (SUB, OCB), ocean ridge and transform (OSR, OTF), continent
  (CTF, CRB, CCB).
- Eruptions: confirmed, start known within 45 days, in two types by GVP tectonic
  setting: subduction zone, other.

**Aftershocks.** ETAS refitted with the same CMT events as triggers, so that changes in
the ComCat network cannot enter. The yearly series is (count - expected aftershocks) /
usual rate - 1. Its counting noise is known.

**Models** (Gaussian, slow parts with exponential memory)
- M0: each series has its own slow variation. No sharing.
- M1, core: M0 + one hidden C(t), with a free loading, of either sign, for each of the
  five series.
- M2, no core: M0 + one common factor for earthquakes and a separate one for eruptions.
  Same number of parameters as M1. Stands for catalogue drifts.

**Decision**
- Years left out: seven blocks of 7 years, each predicted from the others. The core is
  supported if M1 predicts better than both M0 and M2.
- Likelihood ratio M1 against M0, p from 200 synthetic data sets drawn from M0.
- M1 against M2 decides whether the shared part joins earthquakes and eruptions.
- One sensitivity run: eruptions with VEI ≥ 2.
- Then: the inferred C(t) is committed, and only after that compared with day length.

# Result 1, blind (2026-12-30; day length not opened)

8,669 earthquakes and 1,643 eruptions, yearly, 1977-2025. `results/corefit_all.json`,
`corefit_vei2.json`, `corefit_cv_*.json`, `core_bound.json`.

| | All eruptions | VEI ≥ 2 |
|---|---|---|
| Likelihood ratio, core against none | 6.9 (p = 0.49) | 9.0 (without a core, 95% stay below 12) |
| Years left out, core minus none | -1.3 | -4.6 |
| Core minus separate factors, likelihood | 0.5 | 0.5 |

- **No hidden core is supported.** The model without it predicts left-out years better
  in 6 of 7 blocks (all eruptions).
- Bound (95%, same strength in all five series): 12% for a core time of 3 years, 14% for
  5, 16% for 10, 20% for 20. Best values 6-8%, not different from zero.
- Power of this test: a strength of 15% is found 75% of the time, 25% 98%.
- The inferred C(t) is stored in `results/corefit_all.json`. It is slow, highest around
  2005-2015, and its error (0.8) is as large as the signal.
- What varies: subduction earthquakes, variance/mean 1.8 after removing aftershocks.
  Ridges and continents 1.0: steady rates.
- Bound assumes one sign everywhere. With free signs it would be weaker.

# Comparison with the day length: fixed before opening the file

- Yearly mean LOD from IERS C04 (1962-2025). Three versions: (a) 5-year running mean,
  primary: removes most of the atmosphere; (b) yearly; (c) yearly change of (a), since a
  torque on the mantle changes the rotation rate.
- Straight line removed. Lag 0 to 6 years, LOD first.
- Free strength for earthquakes and for eruptions, noise from M0. Statistic: best
  chi-square over lags. p from 2,000 synthetic data sets of M0 with the real LOD.
- Corrected p for the best of the three versions. A result counts below 0.05.
- Years left out: gain of the best version over M0, lag chosen without the block.

# Result 2, day length (`scripts/core_lod.py`, `results/core_lod.json`)

| Version | p | Lag | Strength, earthquakes | Strength, eruptions |
|---|---|---|---|---|
| 5-year mean (primary) | 0.10 | 6 y | -0.056 ± 0.021 | -0.006 ± 0.032 |
| Yearly | 0.24 | 6 y | -0.046 ± 0.020 | -0.017 ± 0.031 |
| Change per year | 0.60 | 1 y | 0.030 ± 0.020 | 0.019 ± 0.030 |

- Corrected p for the best of three: 0.15. **By the rule, it does not count.**
- Hint to follow, not evidence: fewer earthquakes about 6 years after long days, by 6%.
  The lag is the largest one allowed. Years left out: +2.3 in total, but uneven, from
  -2.1 to +3.1 per block.
- Eruptions show nothing. An effect that follows the day length is below about 10% for
  earthquakes and 9% for eruptions (95%, any lag from 0 to 6 years).
- The errors in the table are for the best lag, so they are too small.

**Decision.** The core term is not in the forecast. It stays in the equations with its
bound, and is tested again when there is a new observable or a longer record.

**What this does not exclude**
- A core effect of opposite sign in different regions inside one type.
- An effect much slower than 20 years: 49 years cannot show it.
- An effect on sizes or places, not on rates.
