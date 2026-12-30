"""Held-out tamper-detector improvement and brute-force check. Usage: python improve.py satvisor-data"""
import json,numpy as np
exec(open('study.py').read().split('t0=time.time();events=')[0])      # reuse data loading, residuals and screen()
def family(k): return 'starlink' if names[k].startswith('STARLINK') else 'debris' if ' DEB' in names[k] else 'other'
def key(k,dt): return (band(new[k]),family(k),int(dt>2),int(dt>4),int(new[k].bstar>1e-3))
groups={}
for r in res:
    if r[0]%2==0: groups.setdefault(key(r[0],r[1]),[]).append(r[2])
base={b:float(np.percentile([r[2] for r in res if r[3]==b and r[0]%2==0],99)) for b in {r[3] for r in res}}
def limit(k,dt,b,better):
    g=groups.get(key(k,dt),[])
    return float(np.percentile(g,99)) if better and len(g)>=100 else base[b]
test=[r for r in res if r[0]%2]
def evaluate(better):
    out={'false_positive_%':round(100*sum(d>limit(k,dt,b,better) for k,dt,d,b,c in test)/len(test),2)}
    for deg in (0.5,1,5):
        hit=0
        for k,dt,d,b,c in test:
            _,r,v=at(new[k],epoch(new[k]));_,p,_=at(old[k],epoch(new[k]))
            x=np.array(r)+np.array(v)/np.linalg.norm(v)*np.radians(deg)*np.linalg.norm(r)
            hit+=np.linalg.norm(x-p)>limit(k,dt,b,better)
        out[f'{deg} deg']=round(100*hit/len(test),1)
    return out
improve={'altitude only':evaluate(False),'altitude + object type + data age + drag':evaluate(True)}
# independent check: every pair, every second, on a random set of real objects in the 450-600 km shell
shell=[s for s in leo if 450<(s.a-1)*6378.135<600];rng=np.random.default_rng(0)
sub=[shell[i] for i in rng.choice(len(shell),1000,replace=False)];truth=[]
arr=SatrecArray(sub)
for c in range(0,3600,300):
    t=np.arange(c-1,c+301)
    e,r,v=arr.sgp4(np.full(len(t),START),t/86400);r[e!=0]=np.nan;r=r.astype(np.float32);v=v.astype(np.float32)
    for a in range(len(sub)-1):
        d=np.linalg.norm(r[a+1:]-r[a],axis=2)
        low=(d[:,1:-1]<=d[:,:-2])&(d[:,1:-1]<d[:,2:])&(d[:,1:-1]<LIMIT+8)
        for j,k in zip(*np.nonzero(low)):
            b=a+1+j;dr=r[b,k+1]-r[a,k+1];dv=v[b,k+1]-v[a,k+1];w=float(dv@dv)
            if w<0.01: continue
            tau=float(np.clip(-(dr@dv)/w,-1,1));m=float(np.linalg.norm(dr+dv*tau));T=float(t[k+1])+tau
            if m<LIMIT-0.01 and 1<T<3599: truth.append((sub[a].satnum,sub[b].satnum,T))
fast=screen(sub,1,STEP)
hit=sum(any({x[0],x[1]}=={y[0],y[1]} and abs(x[2]-y[2])<3 for y in fast) for x in truth)
check={'objects':len(sub),'brute_force_events':len(truth),'found_by_fast':hit,'recall_%':round(100*hit/max(len(truth),1),2)}
json.dump({'tamper':improve,'brute_check':check},open('improve.json','w'),indent=1);print(improve,check)
