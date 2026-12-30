import json,csv,datetime,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
r=json.load(open('results.json'));rows=list(csv.reader(open('conjunctions.csv')))[1:]
when=datetime.datetime.fromtimestamp((r['start_jd']-2440587.5)*86400,datetime.timezone.utc).strftime('%Y-%m-%d %H:%M UTC')
res={k:v for k,v in r['residuals'].items() if v['n']}
plt.figure(figsize=(9,4.5));plt.barh(list(res),[v['median_km'] for v in res.values()],color='#4f46e5');plt.xscale('log');plt.xlabel('median difference, km (log scale)');plt.title('Older TLE propagated vs newer TLE');plt.tight_layout();plt.savefig('residuals.png',dpi=160)
t=r['tamper'];c=r['convergence']
md=f"""# Conjunction screening and TLE consistency on a real public catalogue

## Question
How many close approaches does public element data predict in low Earth orbit, how consistent is that data over a few days, and can consistency checks expose altered elements?

## Data
CelesTrak element sets mirrored by [satvisorcom/satvisor-data](https://github.com/satvisorcom/satvisor-data). Newer commit `{r['data_commit'][:10]}`, older commit `{r['older_commit'][:10]}`. Unique objects: {r['catalogue']}. Screened (perigee below 2000 km, epoch under 3 days old or newer): {r['screened_leo']}.

## Method
SGP4 propagation, k-d tree search every 20 s, linear-motion filter, then iterative refinement of closest approach. Pairs closing below 0.1 km/s are excluded.

## Results
Screening window: {r['hours']} h from {when}. **{r['events']} approaches under 5 km**, of which {r['under_1km']} under 1 km, in {r['runtime_s']} s on one CPU core (screening only).

Step-size check over 1 h: a 5 s step found {c['fine_events']} events, the 20 s step found {c['coarse_events']}, recovering {c['fine_found_by_coarse_%']}% of the finer set.

### Consistency of element sets (median gap {r['median_gap_days']} days)
| Altitude / type | Objects | Median (km) | 90th percentile (km) |
|---|---|---|---|
"""+''.join(f"| {k} | {v['n']} | {v['median_km']} | {v['p90_km']} |\n" for k,v in res.items())+f"""
![Residuals](residuals.png)

### Altered-element check
Thresholds (99th percentile per altitude band) were set on even catalogue numbers and tested on odd ones. False-positive rate: {t['false_positive_%']}%. Along-track errors were deliberately injected into the real elements' positions:

| Injected offset | Detected |
|---|---|
"""+''.join(f"| {k} | {v}% |\n" for k,v in t['detected_%'].items())+"""
A simple threshold misses most small alterations, because normal variation in some bands is large.

### Highest-ranked approaches
| Objects | Hours after start | Miss (km) | Pc proxy |
|---|---|---|---|
"""+''.join(f"| {x[0]} ({x[1]}) and {x[2]} ({x[3]}) | {x[4]} | {x[5]} | {float(x[6]):.1e} |\n" for x in rows[:8])+"""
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
git -C satvisor-data checkout """+r['data_commit']+"""
python study.py satvisor-data
python report.py
```
The older snapshot is the oldest commit in your clone. The mirror may remove old history, so archive the two snapshots with your results.
"""
open('README.md','w').write(md)
