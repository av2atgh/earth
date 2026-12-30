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
