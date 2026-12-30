"""Conjunction screening and TLE consistency study on real CelesTrak data (via satvisorcom/satvisor-data).
Usage: python study.py /path/to/satvisor-data-clone"""
import sys,json,glob,subprocess,time,csv,numpy as np
from sgp4.api import Satrec,SatrecArray
from scipy.spatial import cKDTree
from scipy.stats import ncx2
REPO=sys.argv[1];LIMIT,STEP,HOURS,HBR=5.0,20,12,0.02
def git(*a): return subprocess.run(['git','-C',REPO,*a],capture_output=True,text=True,errors='replace').stdout
def parse(text,db,names):
    x=text.splitlines()
    for n,a,b in zip(x,x[1:],x[2:]):
        if a.startswith('1 ') and b.startswith('2 '):
            s=Satrec.twoline2rv(a,b);old=db.get(s.satnum)
            if old is None or epoch(s)>epoch(old): db[s.satnum]=s;names[s.satnum]=n.strip()
def epoch(s): return s.jdsatepoch+s.jdsatepochF
def snapshot(rev):
    db,names={},{}
    for f in git('ls-tree','--name-only',rev,'celestrak/tle/').split(): parse(git('show',f'{rev}:{f}'),db,names)
    return db,names
def at(s,jd): return s.sgp4(jd,0.0)
revs=git('log','--format=%H').split();new,names=snapshot(revs[0]);old,_=snapshot(revs[-1]);START=float(git('log','-1','--format=%ct',revs[0]))/86400+2440587.5
leo=[s for s in new.values() if s.a*6378.135*(1-s.ecco)-6378.135<2000 and START-epoch(s)<3]
def band(s): h=(s.a-1)*6378.135;return 'below 450 km' if h<450 else '450-650 km' if h<650 else 'above 650 km'
# 1. prediction residual: older element set propagated to the newer element set's epoch
res=[]
for k,n in new.items():
    o=old.get(k)
    if o is None or (n.a-1)*6378.135>2000: continue
    dt=epoch(n)-epoch(o)
    if dt<0.5: continue
    e1,r1,_=at(o,epoch(n));e2,r2,_=at(n,epoch(n))
    if not e1 and not e2: res.append((k,dt,float(np.linalg.norm(np.subtract(r1,r2))),band(n),'debris' if ' DEB' in names[k] else 'other'))
def stats(v): return {'n':len(v),'median_km':round(float(np.median(v)),3),'p90_km':round(float(np.percentile(v,90)),3)} if v else {'n':0}
table={f'{b} / {c}':stats([r[2] for r in res if r[3]==b and r[4]==c]) for b in ['below 450 km','450-650 km','above 650 km'] for c in ['debris','other']}
# 2. tamper check: threshold from even catalogue numbers, evaluated on odd ones
thr={b:float(np.percentile([r[2] for r in res if r[3]==b and r[0]%2==0],99)) for b in {r[3] for r in res}}
test=[r for r in res if r[0]%2]
fp=sum(r[2]>thr[r[3]] for r in test)/len(test)
def detect(deg):
    hit=0
    for k,dt,d,b,c in test:
        n=new[k];_,r,v=at(n,epoch(n));u=np.array(v)/np.linalg.norm(v)
        _,p,_=at(old[k],epoch(n))
        shifted=np.array(r)+u*np.radians(deg)*np.linalg.norm(r)   # injected along-track error
        hit+=np.linalg.norm(shifted-p)>thr[b]
    return round(100*hit/len(test),1)
tamper={'false_positive_%':round(100*fp,2),'detected_%':{f'{d} deg':detect(d) for d in (0.1,0.5,1,5)},'threshold_km':{k:round(v,1) for k,v in thr.items()}}
# 3. screening
def screen(objs,hours,step):
    arr=SatrecArray(objs);found={};n=int(hours*3600/step)+1
    for c in range(0,n,30):
        t=np.arange(c,min(c+30,n))*step
        e,r,v=arr.sgp4(np.full(len(t),START),t/86400);r[e!=0]=np.nan
        for k,tk in enumerate(t):
            ok=np.flatnonzero(np.isfinite(r[:,k,0]));P=r[ok,k]
            q=cKDTree(P).query_pairs(LIMIT+15.8*step/2,output_type='ndarray')
            if not len(q): continue
            i,j=ok[q[:,0]],ok[q[:,1]];dr=r[i,k]-r[j,k];dv=v[i,k]-v[j,k];w=(dv*dv).sum(1)
            tau=np.clip(-(dr*dv).sum(1)/np.maximum(w,1e-9),-step/2,step/2)
            keep=(w>0.01)&(np.linalg.norm(dr+dv*tau[:,None],axis=1)<LIMIT+3)   # drops pairs closing below 0.1 km/s
            for a,b,x in zip(i[keep],j[keep],tau[keep]):
                a,b=int(a),int(b);T=tk+x
                for _ in range(3):
                    _,r1,v1=objs[a].sgp4(START,T/86400);_,r2,v2=objs[b].sgp4(START,T/86400)
                    p=np.subtract(r1,r2);u=np.subtract(v1,v2);T-=p@u/(u@u)
                _,r1,_=objs[a].sgp4(START,T/86400);_,r2,_=objs[b].sgp4(START,T/86400)
                d=float(np.linalg.norm(np.subtract(r1,r2)))
                if d<LIMIT and 0<=T<=hours*3600: found.setdefault((objs[a].satnum,objs[b].satnum,round(T/10)),(float(T),d))
    out=[]
    for (a,b,_),(T,d) in sorted(found.items()):
        if not any(x[0]==a and x[1]==b and abs(x[2]-T)<30 for x in out[-20:]): out.append((a,b,T,d))
    return out
t0=time.time();events=screen(leo,HOURS,STEP);runtime=time.time()-t0
coarse=screen(leo,1,STEP);fine=screen(leo,1,5)
same=lambda a,b:sum(any(x[:2]==y[:2] and abs(x[2]-y[2])<2 for y in b) for x in a)
conv={'fine_events':len(fine),'coarse_events':len(coarse),'fine_found_by_coarse_%':round(100*same(fine,coarse)/max(len(fine),1),2)}
# 4. Pc with a per-object sigma taken from the measured median residual of its altitude band (rough proxy)
sig={b:float(np.median([r[2] for r in res if r[3]==b])) for b in thr}
rows=[]
for a,b,T,d in events:
    s=float(np.hypot(sig[band(new[a])],sig[band(new[b])]));rows.append([names[a],a,names[b],b,round(T/3600,3),round(d,3),float(ncx2.cdf((HBR/s)**2,2,(d/s)**2))])
rows.sort(key=lambda x:-x[6])
with open('conjunctions.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['name_a','norad_a','name_b','norad_b','hours_after_start','miss_km','pc_proxy']);w.writerows(rows)
out={'data_commit':revs[0],'older_commit':revs[-1],'start_jd':START,'catalogue':len(new),'screened_leo':len(leo),'hours':HOURS,'events':len(rows),'under_1km':sum(r[5]<1 for r in rows),
 'runtime_s':round(runtime),'convergence':conv,'residual_pairs':len(res),'median_gap_days':round(float(np.median([r[1] for r in res])),2),'residuals':table,'tamper':tamper}
json.dump(out,open('results.json','w'),indent=1);print(json.dumps(out,indent=1));print(rows[:5])
