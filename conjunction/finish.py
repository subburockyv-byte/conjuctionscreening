"""Builds results.html, screenshots, the video and the README sections from the result files."""
import json,csv,html,subprocess,glob,os,tempfile
from playwright.sync_api import sync_playwright
r=json.load(open('results.json'));m=json.load(open('improve.json'));rows=list(csv.reader(open('conjunctions.csv')))[1:9];t=m['tamper'];c=m['brute_check'];A,B=list(t)
def table(head,body): return '<table><tr>'+''.join(f'<th>{h}' for h in head)+''.join('<tr>'+''.join(f'<td>{html.escape(str(x))}' for x in row) for row in body)+'</table>'
cards=[('Objects screened',r['screened_leo']),('Approaches < 5 km',r['events']),('Under 1 km',r['under_1km']),('Runtime (1 core)',f"{r['runtime_s']} s"),('Brute-force recall',f"{c['found_by_fast']}/{c['brute_force_events']}")]
imp=table(['Detector','False alarms %','0.5°','1°','5°'],[[k,*v.values()] for k,v in t.items()])
open('results.html','w').write('<!doctype html><meta charset=utf-8><title>Results</title><style>body{margin:0;padding:30px;font:15px system-ui;color:#e8efff;background:linear-gradient(135deg,#0b1030,#1d1454 50%,#052e3a)}h1{font-size:30px}section{background:#ffffff0f;border:1px solid #ffffff22;border-radius:18px;padding:18px;margin:16px 0}.g{display:flex;gap:12px;flex-wrap:wrap}.g section{margin:0;flex:1}b{display:block;font-size:26px;color:#67e8f9}table{width:100%;border-collapse:collapse}td,th{padding:7px;border-bottom:1px solid #fff2;text-align:left}img{max-width:100%;border-radius:12px}</style>'
 '<h1>Conjunction screening on real CelesTrak data</h1><div class=g>'+''.join(f'<section>{a}<b>{x}</b></section>' for a,x in cards)+'</div>'
 '<section><h2>Highest-ranked approaches (Pc is a ranking proxy)</h2>'+table(['Object A','Object B','Hours','Miss km','Pc proxy'],[[x[0],x[2],x[4],x[5],f'{float(x[6]):.1e}'] for x in rows])+'</section>'
 '<section><h2>Consistency of element sets</h2><img src=residuals.png></section><section><h2>Tamper detection, before and after (held-out objects)</h2>'+imp+'</section>')
with sync_playwright() as p:
    b=p.chromium.launch();tmp=tempfile.mkdtemp();x=b.new_context(viewport={'width':1200,'height':800},record_video_dir=tmp,record_video_size={'width':1200,'height':800});g=x.new_page()
    g.goto('file://'+os.path.abspath('results.html'));g.wait_for_timeout(5000);g.screenshot(path='screenshots/1-summary.png')
    for n,i in enumerate(range(3),2):
        g.locator('section h2').nth(i).evaluate("e=>e.scrollIntoView({behavior:'smooth'})");g.wait_for_timeout(6000);g.screenshot(path=f'screenshots/{n}.png')
    v=g.video.path();x.close()
subprocess.run(['ffmpeg','-y','-loglevel','error','-i',v,'-pix_fmt','yuv420p','demo.mp4'],check=True)
s=open('README.md').read().split('\n## What was done')[0]
s+=f"""
## What was done
Loaded two real catalogue snapshots, screened low Earth orbit for close approaches, ranked them, measured how element sets differ over time and tested a tamper detector.

## Problems and solutions
| Problem | What was done |
|---|---|
| No GPU available | k-d tree search and a linear-motion filter on one CPU core |
| Screening started at a future element epoch | Start time now comes from the data snapshot |
| One threshold per altitude missed altered data | Added object type, data age and drag groups |
| Step-size check was not independent | Added all-pairs search on {c['objects']} random objects for 1 h: {c['found_by_fast']} of {c['brute_force_events']} events found |
| No uncertainty in public element sets | **Not solved.** Median residual is used only as a ranking proxy |

## How detection changed
| Detector | False alarms % | 0.5° | 1° | 5° |
|---|---|---|---|---|
"""+''.join(f"| {k} | "+' | '.join(map(str,v.values()))+' |\n' for k,v in t.items())+f"""
Detection of 1° alterations rose from {t[A]['1 deg']}% to {t[B]['1 deg']}%, while false alarms rose from {t[A]['false_positive_%']}% to {t[B]['false_positive_%']}%. It was not compared at an identical false-alarm rate, and most 0.5° and 1° alterations are still missed. This result concerns tamper detection only, not orbit prediction accuracy.

The brute-force check contains only {c['brute_force_events']} events, so it is limited evidence.

## References
Background and related work. The first two were checked online; confirm the others against the originals before citing.
1. Hoots and Roehrich (1980), *Spacetrack Report No. 3*. SGP4 models.
2. Vallado, Crawford, Hujsak and Kelso (2006), *Revisiting Spacetrack Report #3*, AIAA 2006-6753. SGP4 implementation.
3. Hoots, Crawford and Roehrich (1984), *An analytic method to determine future close approaches between satellites*, Celestial Mechanics 33. Conjunction screening.
4. Bentley (1975), *Multidimensional binary search trees used for associative searching*, CACM 18(9). k-d trees.
5. Alfano (2005), *A numerical implementation of spherical object collision probability*, Journal of the Astronautical Sciences 53(1). Collision probability.
6. Flohrer, Krag and Klinkrad (2008), *Assessment and categorization of TLE orbit errors for the US SSN catalogue*, AMOS Conference. Element-set error.

## Screenshots
![Summary](screenshots/1-summary.png)
![Approaches](screenshots/2.png)
![Residuals](screenshots/3.png)
![Detector](screenshots/4.png)

## Run the extra checks
```bash
python improve.py satvisor-data
pip install playwright && playwright install chromium   # also needs ffmpeg
python finish.py
```
"""
open('README.md','w').write(s)
