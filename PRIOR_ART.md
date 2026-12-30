# Prior art

Search date: 2026-12-30. Web searches, not a systematic review.

Reading level: **[T]** text consulted (parts, not cover to cover);
**[A]** abstract, search summary or secondary source only.
DOIs marked with a tick were resolved in Crossref on the search date.

## Verdict

| Component | Exists? | Consequence |
|---|---|---|
| Global short-term earthquake forecast, public web | **Yes**: RichterX | Not a novelty; it is the benchmark |
| Global long-term earthquake forecast | **Yes**: GEAR1, WHEEL | Benchmark |
| Test for global clustering of large earthquakes | **Yes**, many | Not a novelty; add power and upper bounds |
| Earthquake to eruption statistics | **Yes** | Reuse as the coupling to reproduce |
| Global tsunami hazard from earthquakes | **Yes**, time-independent | Benchmark; time dependence looks open |
| Synchronization of great earthquakes | **Yes**, as an idea | Cite; the threshold model is not new in spirit |
| Threshold model on the real global plate-boundary network | Not found | Candidate contribution |
| Joint global forecast of all three hazards | Not found | Candidate contribution |
| Upper bound on a core term in seismicity | Not found | Candidate contribution |

"Not found" means not found by these searches.

## 1. Global earthquake forecasts

- Nandan, Kamer, Ouillon, Hiemer, Sornette (2021), EPJ ST 230, 425.
  https://doi.org/10.1140/epjst/e2020-000259-3 ✓ **[T]**
  Global ETAS. Catalogue 1981 to October 2019. Targets M ≥ 5 and M ≥ 6.
  362 pseudo-prospective windows of 30 days from 1990. Equal-area mesh.
  A magnitude-dependent Omori law beats the tapered Omori law. Lowering the
  auxiliary cutoff from M5 to M4 improves skill. The authors list as open:
  anisotropic kernels, and parameters that vary in space and depth.
- Kamer et al. (2021), EPJ ST 230, 451 (RichterX platform).
  https://doi.org/10.1140/epjst/e2020-000260-2 ✓ **[A]**
  Public platform with real-time global ETAS probabilities for user-defined
  windows of up to 30 days. Site https://www.richterx.com.
- Bird et al. (2015), BSSA 105, 2538 (GEAR1).
  https://doi.org/10.1785/0120150058 ✓ **[A]**
  Smoothed seismicity combined with geodetic strain rate.
- Bayona et al. (2020), GJI 224, 1945 (WHEEL).
  https://doi.org/10.1093/gji/ggaa554 ✓ **[A]**
  GEAR1 and WHEEL the most informative over 2014-2019, pseudo-prospective.
- Rundle, Holliday et al.: Natural Time Weibull forecasts, openhazards.com
  (site online). **[A]** Global verification not found.
- Neural point processes do not beat ETAS in the EarthquakeNPP benchmark,
  California. https://arxiv.org/abs/2410.08226 **[A]**

## 2. Are distant large earthquakes linked?

- Michael (2011), GRL 38. https://doi.org/10.1029/2011GL049443 ✓ **[A]**
  Global clustering explained by a Poisson process.
- Shearer & Stark (2012), PNAS 109, 717.
  https://doi.org/10.1073/pnas.1118525109 ✓ **[A]** Same conclusion.
- Dimer de Oliveira (2012), https://arxiv.org/abs/1204.1131 **[T]**
  **Low power.** For a process clustered by construction (3 clusters per
  century, 4 events per decade in each), one test rejects Poisson at the 5%
  level only about 40% of the time. Not rejecting Poisson is weak evidence of
  no link.
- Daub, Trugman, Johnson (2015), JGR 120, 5693.
  https://doi.org/10.1002/2014JB011777 ✓ **[A]** Compares the power of tests.
- Parsons, Segou, Marzocchi (2014), Tectonophysics 618, 1.
  https://doi.org/10.1016/j.tecto.2014.01.038 ✓ **[A]**
  Remote triggering is uncommon.
- Pollitz, Bürgmann, Romanowicz (1998), Science 280, 1245.
  https://doi.org/10.1126/science.280.5367.1245 ✓ **[A]**
  Slow stress diffusion through the asthenosphere, over decades and thousands
  of km. A physical mechanism for distant coupling.
- "The collective synchronization of great earthquakes", SCEC publication 1668
  https://central.scec.org/publication/1668 **[A]**
  Great earthquakes as coupled relaxation oscillators. Closest idea to our
  threshold model. **Full citation still to be checked.**

## 3. Core, rotation and seismicity

- Bendick & Bilham (2017), GRL 44, 8320.
  https://doi.org/10.1002/2017GL074934 ✓ **[A]**
  Decadal changes in day length correlate with M ≥ 7 counts. The mechanism is
  left open.
- Dumont et al. (2025), https://arxiv.org/abs/2503.01759 **[T]**
  M ≥ 6 since 1900 decomposed into pseudo-cycles that match day length and sea
  level. A keyword search of the text found no declustering, no surrogate test
  and no null model.
- No published bound on the amplitude of a core or rotation term was found.

## 4. Eruptions

- Jenkins, Rust, Biggs (2024), Volcanica 7, 165.
  https://doi.org/10.30909/vol.07.01.165179 ✓ **[A]**
  Eruption rate about 1.25 times average within 750 km and one year of
  Mw ≥ 7. An earlier conference abstract reports fairly low significance.
- Sawi & Manga (2018), Bull. Volcanol. 80, 57.
  https://doi.org/10.1007/s00445-018-1232-2 ✓ **[A]**
  No excess within days; 5-12% more explosive eruptions from two months to two
  years.
- Papale, Garg, Marzocchi (2022), Front. Earth Sci. 10, 922160.
  https://doi.org/10.3389/feart.2022.922160 ✓ **[A]**
  Global eruptions as a Poisson process by size. Benchmark for the global rate.
- Bebbington (2013), Bull. Volcanol. 75, 783.
  https://doi.org/10.1007/s00445-013-0783-5 ✓ **[A]**
  How to score eruption forecasts.
- Completeness: published dates differ (VEI ≥ 3 since about 1960 in one study,
  1985 for the database in another). We must estimate our own.

## 5. Tsunamis

- Davies et al. (2018), Geol. Soc. Spec. Publ. 456, 219.
  https://doi.org/10.1144/SP456.5 ✓ **[A]**
  Global hazard from earthquake sources, time-independent.
- About 80% of recorded tsunamis since 1900 are attributed to earthquakes.
  https://doi.org/10.1007/s00024-022-03057-1 **[A]**

## 6. Mechanics of the plates

- Stadler et al. (2010), Science 329, 1033.
  https://doi.org/10.1126/science.1191223 ✓ **[A]**
  Global mantle flow with resolved plate margins. No earthquakes.
- Bird (2003), G3 4, 1027. https://doi.org/10.1029/2001GC000252 ✓ **[A]**
  Plate boundaries: the geometry for our model.
- Regional simulators (RSQSim, MCQsim) work on mapped fault systems. No
  whole-Earth version found.

## 7. Stress memory (checked 2026-12-30)

**Against, at global scale**
- McCann et al. (1979): map of seismic gaps, the origin of the global version.
  https://doi.org/10.1007/978-3-0348-6430-5_2 ✓ **[A]**
- Kagan & Jackson (1991), JGR 96. https://doi.org/10.1029/91JB02210 ✓ **[A]**
  Ten years later: places with recent earthquakes were more active, not less.
- Kagan & Jackson (1995), JGR 100. https://doi.org/10.1029/94JB03014 ✓ **[A]**
  The version with recurrence times forecast too many earthquakes.
- Rong, Jackson, Kagan (2003), JGR 108. https://doi.org/10.1029/2002JB002334 ✓ **[T]**
  Same conclusion with more data. The null is Poisson with smoothed seismicity, no
  triggering. The authors say so and ask for both short- and long-term clustering in
  future tests (paragraph 48). Critics: a uniform rule ignores the slip history
  of each segment.
- Nandan, Ouillon, Sornette (2022), JGR 127. https://doi.org/10.1029/2022JB024380 **[T]**
  In ETAS forecasts, large events preferentially trigger large ones. This pushes the
  opposite way, and must be in the model we compare with.

**For, close to the rupture or on single faults**
- van der Elst & Shaw (2015), GRL 42. https://doi.org/10.1002/2015GL064734 ✓ **[T]**
  Larger aftershocks happen farther away: consistent with a local deficit. California
  only, not global.
- Field et al. (2017), BSSA 107 (UCERF3-ETAS). https://doi.org/10.1785/0120160173 ✓ **[T]**
  ETAS plus elastic rebound for California. Without rebound, a large primary
  aftershock has a 77% chance of overlapping more than half of the parent rupture;
  not seen in nature. (The 85% quoted earlier came from a project web page.) **Closest to our idea.**
- Salditch et al. (2020), Tectonophysics 774.
  https://doi.org/10.1016/j.tecto.2019.228289 ✓ **[A]** Long-term fault memory: a
  rupture need not release all the stress.
- Michel et al., preprint, https://eartharxiv.org/repository/object/12057/download/21639/
  **[T]** Time-dependent forecast for the Chilean megathrust from slip deficit.
- Bebbington & Harte (2003), GJI. https://doi.org/10.1046/j.1365-246X.2003.02015.x ✓ **[T]**
  Linked stress release model: regions with stress, loading and transfer. **The same
  equations as our area dynamics**, applied to regions, not the globe.

**Not found:** a global model with triggering and stress memory together, loaded by
measured plate rates and scored against ETAS.

## Not checked

- Full text of most papers above, GEAR1 and Jenkins et al. first.
- What RichterX displays, its record so far, and its terms of use.
- Global viscoelastic stress models after 1998.
- Any joint forecast in the insurance industry (catastrophe models).
- Work published in languages other than English.
