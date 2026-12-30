# conjuctionscreening
# Conjunction screening and TLE consistency on a real public catalogue

## Question
How many close approaches does public element data predict in low Earth orbit, how consistent is that data over a few days, and can consistency checks expose altered elements?

## Data
CelesTrak element sets mirrored by [satvisorcom/satvisor-data](https://github.com/satvisorcom/satvisor-data). Newer commit `93d481ce0b`, older commit `dd68cc343e`. Unique objects: 18913. Screened (perigee below 2000 km, epoch under 3 days old or newer): 14209.

## Method
SGP4 propagation, k-d tree search every 20 s, linear-motion filter, then iterative refinement of closest approach. Pairs closing below 0.1 km/s are excluded.

## Results
Screening window: 12 h from 2026-12-30 06:56 UTC. **11237 approaches under 5 km**, of which 179 under 1 km, in 40 s on one CPU core (screening only).

Step-size check over 1 h: a 5 s step found 914 events, the 20 s step found 914, recovering 100.0% of the finer set.

### Consistency of element sets (median gap 3.19 days)
| Altitude / type | Objects | Median (km) | 90th percentile (km) |
|---|---|---|---|
| below 450 km / debris | 17 | 42.899 | 1223.429 |
| below 450 km / other | 1916 | 218.042 | 1240.568 |
| 450-650 km / debris | 235 | 3.119 | 20.5 |
| 450-650 km / other | 9394 | 16.4 | 61.162 |
| above 650 km / debris | 2107 | 0.628 | 2.949 |
| above 650 km / other | 582 | 0.486 | 2.955 |

![Residuals](residuals.png)

### Altered-element check
Thresholds (99th percentile per altitude band) were set on even catalogue numbers and tested on odd ones. False-positive rate: 1.03%. Along-track errors were deliberately injected into the real elements' positions:

| Injected offset | Detected |
|---|---|
| 0.1 deg | 1.3% |
| 0.5 deg | 19.8% |
| 1 deg | 20.5% |
| 5 deg | 86.1% |

A simple threshold misses most small alterations, because normal variation in some bands is large.

### Highest-ranked approaches
| Objects | Hours after start | Miss (km) | Pc proxy |
|---|---|---|---|
| UNKNOWN (82043) and FENGYUN 1C DEB (29890) | 8.072 | 0.386 | 2.5e-04 |
| FENGYUN 1C DEB (30977) and FENGYUN 1C DEB (37928) | 11.822 | 0.461 | 2.4e-04 |
| COSMOS 2251 DEB (34615) and FENGYUN 1C DEB (36719) | 6.26 | 0.562 | 2.2e-04 |
| COSMOS 2251 DEB (40228) and FENGYUN 1C DEB (30619) | 3.533 | 0.661 | 2.0e-04 |
| SARAL (39086) and COSMOS 2251 DEB (33924) | 6.977 | 0.749 | 1.9e-04 |
| UNKNOWN (87884) and FENGYUN 1C DEB (31836) | 8.47 | 0.813 | 1.7e-04 |
| COSMOS 2251 DEB (34023) and IRIDIUM 33 DEB (33853) | 3.552 | 0.83 | 1.7e-04 |
| UNKNOWN (87334) and FENGYUN 1C DEB (30989) | 5.431 | 0.843 | 1.7e-04 |

## Limitations
- A newer element set is a fitted estimate, not ground truth. Manoeuvres are not separated from model error.
- Public element sets carry no covariance. The Pc value uses each band's median residual as an isotropic uncertainty, so it is a ranking aid, **not** an operational probability.
- The step-size check is a convergence test, not an independent validation against conjunction messages.
- The history covers only a few days, so space-weather effects were not studied.
- Not implemented: GPU/CUDA, Monte Carlo covariance propagation, knowledge-graph or vector RAG, manoeuvre planning, authenticated ingestion. Nothing here proves a manoeuvre safe.

## Reproduce
```bash
git clone --shallow-since=2026-12-22 https://github.com/satvisorcom/satvisor-data
pip install sgp4 scipy numpy matplotlib
git -C satvisor-data checkout 93d481ce0bb48eadb909de8962d424078187d5e1
python study.py satvisor-data
python report.py
```
The older snapshot is the oldest commit in your clone. The mirror may remove old history, so archive the two snapshots with your results.

The two exact TLE snapshots used are saved as `snapshot-newer.tar.gz` and `snapshot-older.tar.gz`.

## What was done
Loaded two real catalogue snapshots, screened low Earth orbit for close approaches, ranked them, measured how element sets differ over time and tested a tamper detector.

## Problems and solutions
| Problem | What was done |
|---|---|
| No GPU available | k-d tree search and a linear-motion filter on one CPU core |
| Screening started at a future element epoch | Start time now comes from the data snapshot |
| One threshold per altitude missed altered data | Added object type, data age and drag groups |
| Step-size check was not independent | Added all-pairs search on 1000 random objects for 1 h: 9 of 9 events found |
| No uncertainty in public element sets | **Not solved.** Median residual is used only as a ranking proxy |

## How detection changed
| Detector | False alarms % | 0.5° | 1° | 5° |
|---|---|---|---|---|
| altitude only | 1.03 | 19.8 | 20.5 | 86.1 |
| altitude + object type + data age + drag | 1.45 | 23.9 | 28.6 | 86.1 |

Detection of 1° alterations rose from 20.5% to 28.6%, while false alarms rose from 1.03% to 1.45%. It was not compared at an identical false-alarm rate, and most 0.5° and 1° alterations are still missed. This result concerns tamper detection only, not orbit prediction accuracy.

The brute-force check contains only 9 events, so it is limited evidence.

## References
Background and related work. The first two were checked online; confirm the others against the originals before citing.
1. Hoots and Roehrich (1980), *Spacetrack Report No. 3*. SGP4 models.
2. Vallado, Crawford, Hujsak and Kelso (2006), *Revisiting Spacetrack Report #3*, AIAA 2006-6753. SGP4 implementation.
3. Hoots, Crawford and Roehrich (1984), *An analytic method to determine future close approaches between satellites*, Celestial Mechanics 33. Conjunction screening.
4. Bentley (1975), *Multidimensional binary search trees used for associative searching*, CACM 18(9). k-d trees.
5. Alfano (2005), *A numerical implementation of spherical object collision probability*, Journal of the Astronautical Sciences 53(1). Collision probability.
6. Flohrer, Krag and Klinkrad (2008), *Assessment and categorization of TLE orbit errors for the US SSN catalogue*, AMOS Conference. Element-set error.

<img width="1200" height="800" alt="image" src="https://github.com/user-attachments/assets/be914172-831f-4257-83b0-2ff86b81f2ac" />


https://github.com/user-attachments/assets/22c150d5-8db5-4b9c-bc86-8b2fa44dfe0b

<img width="1200" height="800" alt="image" src="https://github.com/user-attachments/assets/f73907f5-0441-43e5-a8cc-2a30afd72ade" />


## Run the extra checks
```bash
python improve.py satvisor-data
pip install playwright && playwright install chromium   # also needs ffmpeg
python finish.py
```
