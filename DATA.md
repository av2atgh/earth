# Data

Frozen on 2026-12-30. `python3 scripts/download.py` fetches everything to
`data/raw` (168 MB, not in git). Sizes and checksums: `data/manifest.json`.
`python3 scripts/completeness.py` writes `results/completeness.json`.

| Folder | Source | Content |
|---|---|---|
| `usgs` | USGS ComCat | 549,367 events: M ≥ 5.5 from 1900, M ≥ 4 from 1973 |
| `cmt` | Global CMT | 70,044 events, 1976-2025, moment magnitude and mechanism |
| `volcano` | Smithsonian GVP | 9,944 confirmed Holocene eruptions; volcano list |
| `tsunami` | NOAA NCEI | 3,146 events, 1,706 with validity ≥ 3 |
| `lod` | IERS / Paris Observatory | Daily from 1962; combined from 1830; two other long series |
| `plates` | Bird (2003) PB2002 | Boundaries, plates, poles, 5,819 steps with plate rates |
| `gear1` | Bird et al. (2015) | GEAR1 finished grids (Mw ≥ 5.767, Mw ≥ 7), smoothed-seismicity parent, code |

Licences: to be checked source by source before any redistribution. ISC-GEM is
CC BY-SA 3.0.

Not downloaded: ISC-GEM version 13. Its form asks for name, email and a captcha.
ComCat already carries many ISC-GEM events before 1976. The copy in
`iscgem` is the old version 1.05 (2014, events to 2009).

## Windows to use

Change point in yearly counts, permutation test at 1%. A real rise in the rate
cannot be told apart from better recording.

| Catalogue | Use | Events per year |
|---|---|---|
| CMT Mw ≥ 7 | 1976-2025 | 13.4 |
| CMT Mw ≥ 6.5 | 1976-2025 | 42.5 |
| CMT Mw ≥ 5.5 | 2004-2025 (step also in 1983) | 473 |
| ComCat M ≥ 8 | 1900-2025, magnitudes uncertain early | 0.79 |
| ComCat M ≥ 5 | from about 1975 by magnitude of completeness | |
| Eruptions VEI ≥ 3 | 1953-2025 | 5.4 |
| Eruptions, all | 1948-2025 | 34 |
| Tsunamis ≥ 1 m | 1994-2025 | 5.3 |

## Traps

1. **ComCat mixes magnitude scales.** Its M ≥ 7 rate steps up in 1990
   (11.8 to 15.0 per year). CMT Mw ≥ 7, on one scale, has no step since 1976.
   Probably a change of scale; CMT is shorter, so its test is weaker.
   Rate tests on large events must use CMT, or a homogenised catalogue.
2. **Unknown eruption dates are stored as 2 July**, uncertainty 182 days. July
   has 813 of 4,491 entries since 1900. Filter on `StartDateDayUncertainty`.
   For VEI ≥ 3 since 1976 the problem is negligible.
3. **VEI ≥ 4 steps up in 2008** on 27 events. Not explained. Treat as unreliable.
4. **Recent eruptions lack a size**: 14% in the 2020s.
5. **ComCat magnitude of completeness is about 4.5-5.0** and varies with time,
   although the download goes down to M4.
6. **Long day-length series are smoothed** and errors are about 0.5 ms in the
   1830s. The combined series is labelled experimental by its authors.

Added 2026-12-31: `relief/earth_relief_15m_p.grd`, global relief at 15 minutes (GMT data server), used for water depth and distance to the sea.
