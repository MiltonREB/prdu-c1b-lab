"""Public candidate recovery for the nine LB08 blockers at .151.
Only the public Bal2026f reference and published supplemental choices are used.
A positive heuristic score is not a global proof; explicit choices are replayed.
"""
import argparse
import base64
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time
import zlib

for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lb04'))
sys.path.insert(0,str(ROOT/'evidence'/'LB04'))
import refined_replay as r
from refined_replay import np

TARGET='0.380760151'
JOBS={4574,6537,7688,10431,19928,21169,21703,25163,30800}

def require(condition,message):
    if not condition: raise ValueError(message)

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def canonical(y,ct,choice):
    if isinstance(choice,dict):
        return (np.asarray(choice.get('y',y),float).copy(),float(choice.get('dl',0)),
                np.asarray(choice.get('delta',np.zeros(480)),float).copy(),r.product_indices(choice,ct).copy())
    if isinstance(choice,list):
        shift,mu,packed=choice[:3]
        vec=y.copy();vec[-2:]+=float(mu)*1e-6
        if len(choice)==5: vec[337:385]=choice[4]
        delta=np.frombuffer(zlib.decompress(base64.b64decode(packed,validate=True)),dtype='<i2').astype(float)*1e-7 if packed else np.asarray(choice[3] if len(choice)>=4 else np.zeros(480),float).copy()
        return vec,float(shift),delta,ct.copy()
    return y.copy(),float(choice)*1e6,np.zeros(480),ct.copy()

def encode(state):
    y,dl,d,ct=state
    return {'y':y.tolist(),'dl':float(dl),'delta':d.tolist(),'ct':ct.tolist()}

def score(lo,up,B,ct,y,state,T):
    vec,dl,d,indices=state
    # Use the same public rounding-bounded checker as the reference for every score.
    v=r.vt.v
    P=v.prep(y,{'y':vec,'dl':dl,'delta':d})
    if not np.isfinite(P[4]) or P[4]<=0: return (-1,-1e100)
    original=v.eigcheck; gaps=[]
    def diagnostic(H,EH,sn):
        ok,gap=original(H,EH,sn)
        if not ok:
            eig=np.linalg.eigvalsh(H); n=int((sn<0).sum()); boundaries=[]
            if n: boundaries.append(-eig[n-1])
            if n<len(eig): boundaries.append(eig[n])
            # Ranking only; not a certificate.
            gaps.append(float(min(boundaries)-np.max(np.sum(np.abs(EH),axis=1))))
        return ok,gap
    v.eigcheck=diagnostic
    try:
        val,_=v.evenval(lo,up,indices,P,T)
        *_,sn,H,EH=v.oddmat(B,P)
        ok,_=diagnostic(H,EH,sn)
    finally: v.eigcheck=original
    if ok and np.isfinite(val): return (1,float(val/P[4]))
    return (0,min(gaps,default=-1e100))

def candidate_proof(state,structure):
    atomic=[encode(state)]
    if structure is None: return atomic
    return {'bound':structure['bound'],'before':structure['before'],'after':atomic}

def save(out,job,score,trial,proof,status,margin=None):
    data={'job':job,'target':TARGET,'status':status,'heuristic':[score[0],score[1]],'trial':trial,'margin':margin,'choice':proof}
    tmp=out.with_suffix('.tmp');tmp.write_text(json.dumps(data,allow_nan=False,indent=2)+'\n');tmp.replace(out)

def main():
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('job',type=int,choices=sorted(JOBS));p.add_argument('out',type=Path);p.add_argument('--seconds',type=int,default=1800);a=p.parse_args()
    src=a.source.resolve();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);job=a.job;dest=out/f'leaf_{job}.json';T=r.threshold(TARGET)
    pending=ROOT/'lb05/pending.ndjson';suppfile=ROOT/'evidence/LB04/supplements.b64'
    require(sha(pending)=='10bf4cdc0860019e334e3bf5404addcb70aa33fee7b58fe8373057f8a391cca2','pending mismatch')
    supp,h=r.load_patches(suppfile);require(h=='ee0f40d613facee860a38cc9a336cc8f5497b26e9a4d520bd45c7cd7bac5d956','supplement mismatch')
    row=next(x for x in map(json.loads,pending.read_text().splitlines()) if x[0]==job)
    _,jobs=r.load_tree(src,use_ldl=True,fast_gram=True);kind,node,arrays=jobs[job];require((kind,node)==tuple(row[1:3]),'identity mismatch')
    lo,up,_,ct,y=arrays;B=r.finite_vector(row[5],(121,),'archived bound');require((B>0).all(),'invalid bound')
    # Each structure retains its public tightening transcript. An adjusted goal
    # is rounded upward and replayed as part of the final explicit certificate.
    seeds=[]
    for choice in supp[job]:
        if isinstance(choice,dict) and 'bound' in choice:
            goal=np.minimum(B,np.asarray(choice['bound'],float));before=choice['before'];excluded=[]
            actual,_=r.tighten(lo,up,B,ct,y,T,list(before)*4,goal,iterations=80,exclusions=excluded)
            if excluded:
                val=r.check_leaf(lo,up,B,ct,y,T,choice)
                if val is not None:
                    save(dest,job,(1,float(val)),0,choice,'LOCAL_PASS',float(val));print('FINAL',job,'LOCAL_PASS',val,flush=True);return 0
            bound=np.minimum(B,np.maximum(actual,goal)*(1+1e-10)+1e-20)
            verified,_=r.tighten(lo,up,B,ct,y,T,list(before)*4,bound,iterations=80)
            if not (verified<=bound).all(): continue
            effective=np.maximum(bound,np.minimum(B,1e-6*B))
            structure={'bound':bound.tolist(),'before':before}
            seeds.extend((canonical(y,ct,o),effective,structure) for o in choice['after'])
        elif isinstance(choice,list): seeds.extend((canonical(y,ct,o),B,None) for o in choice)
    require(seeds,'no usable certificate seed')
    rng=np.random.default_rng(151000+job);start=time.monotonic();best=None;best_value=(-2,-1e100);trials=0
    # Deterministic scalar feasibility scan around each candidate.
    for seed,bb,struct in seeds:
        for shift in [0,0.01,-0.01,0.1,-0.1,0.3,-0.3,1,-1,3,-3,10,30,100]:
            state=(seed[0].copy(),seed[1]+shift,seed[2].copy(),seed[3].copy());value=score(lo,up,bb,ct,y,state,T);trials+=1
            if value>best_value: best=(state,bb,struct);best_value=value
    require(best is not None,'no scored seed');print('BASE',job,best_value,flush=True)
    last=time.monotonic();stale=0
    scales=[3e-6,1e-6,3e-7,1e-7,3e-8,1e-8,3e-9]
    groups=[np.arange(0,240),np.arange(240,337),np.arange(337,385),np.arange(385,445),np.arange(445,447)]
    while True:
        state,bb,structure=best
        if best_value[0]==1 and best_value[1]>0:
            proof=candidate_proof(state,structure);margin=r.check_leaf(lo,up,B,ct,y,T,proof)
            if margin is not None and margin>0:
                save(dest,job,best_value,trials,proof,'LOCAL_PASS',float(margin));print('FINAL',job,'LOCAL_PASS',margin,'trials',trials,flush=True);return 0
        if time.monotonic()-start>=a.seconds: break
        vec,dl,delta,indices=state;vec=vec.copy();delta=delta.copy();indices=indices.copy();amp=scales[(trials//100)%len(scales)]
        if stale>500: amp*=min(15,1+stale//500)
        mode=trials%7
        if mode<5:
            g=groups[mode];n=min(len(g),int(rng.choice([1,2,4,8,16])));ix=rng.choice(g,n,replace=False);vec[ix]+=rng.normal(size=n)*np.maximum(np.abs(vec[ix]),1e-5)*amp
        elif mode==5:
            n=int(rng.choice([1,2,4,8,16,32]));ix=rng.choice(480,n,replace=False);delta[ix]+=rng.normal(size=n)*np.maximum(np.abs(delta[ix]),1e-4)*amp*10
        else: dl+=float(rng.normal()*amp*1e3)
        cand=(vec,dl,delta,indices);value=score(lo,up,bb,ct,y,cand,T);trials+=1
        if value>best_value:
            best=(cand,bb,structure);best_value=value;stale=0
        else: stale+=1
        if time.monotonic()-last>60:
            save(dest,job,best_value,trials,candidate_proof(best[0],best[2]),'OPEN');print('CHECKPOINT',job,trials,best_value,flush=True);last=time.monotonic()
    save(dest,job,best_value,trials,candidate_proof(best[0],best[2]),'OPEN');print('FINAL',job,'OPEN',best_value,'trials',trials,flush=True);return 0

if __name__=='__main__': raise SystemExit(main())
