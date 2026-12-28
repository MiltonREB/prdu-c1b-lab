import sys
import json
import time
import argparse
import importlib
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "lb09"))

import recover151 as m
m.TARGET = '0.38076020'
r = m.r
np = m.np

p = argparse.ArgumentParser()
p.add_argument("source", type=Path)
p.add_argument("job", type=int)
p.add_argument("mode", choices=["A", "B"])
p.add_argument("out", type=Path)
p.add_argument("--seconds", type=int, default=3000)
a = p.parse_args()
a.source = a.source.resolve()
a.out = a.out.resolve()

a.out.mkdir(parents=True, exist_ok=True)
dest = a.out / f"leaf_{a.job}.json"
T = r.threshold(m.TARGET)
start = time.monotonic()
deadline = start + a.seconds
trials = 0

row = next(
    x for x in map(json.loads,
        (ROOT / "lb05/pending.ndjson").read_text().splitlines())
    if x[0] == a.job
)

_, jobs = r.load_tree(
    a.source.resolve(),
    use_ldl=True,
    fast_gram=True
)

kind, node, arrays = jobs[a.job]
assert (kind, node) == tuple(row[1:3])
lo, up, _, ct, y = arrays
v = r.vt.v
B = r.finite_vector(row[5], (121,), "incoming")

audit_path = ROOT / "prior12" / "checks.ndjson"
audit_row = next(x for x in map(json.loads, audit_path.read_text().splitlines()) if x["job"] == a.job)
assert audit_row["target"] == m.TARGET
B = np.minimum(B, r.finite_vector(audit_row["incoming"], (121,), "recomputed incoming"))
choices = []
for f in [ROOT/"evidence/LB04/supplements.b64", ROOT/"lb04/candidates.b64", ROOT/"lb03/multipliers.b64"]:
    patches, _ = r.load_patches(f)
    raw = patches.get(a.job, [])
    if f.name == "multipliers.b64":
        choices.append(raw)
    else:
        choices.extend(raw)
for f in (ROOT/"prior11").rglob(f"leaf_{a.job}.json"):
    data = json.loads(f.read_text())
    if data.get("choice") is not None:
        choices.insert(0, data["choice"])
choices = [c for c in choices if (isinstance(c,list) and c) or (isinstance(c,dict) and "bound" in c)]
choices.append([0.0])
for f in (ROOT/"priorB").rglob(f"leaf_{a.job}.json"):
    data = json.loads(f.read_text())
    if data.get("choice") and data.get("target")==m.TARGET:
        choices.insert(0,data["choice"])
choices = [choices[int(os.environ.get("LB12_SEED_INDEX","0")) % len(choices)]]
seed = {"choice": choices[0]}


# Diagnostic only: no certificate claims.
import hashlib
records=[]
def inspect(l,u,proof,origin,path):
    structured=isinstance(proof,dict) and "bound" in proof
    options=proof["after"] if structured else proof
    if not isinstance(options,list) or not options: return
    bb=B if not structured else np.maximum(np.minimum(B,np.asarray(proof["bound"])),np.minimum(B,1e-6*B))
    state=m.canonical(y,ct,options[0])
    def score(s,L=l,U=u,threshold=T):
        return m.score(L,U,bb,ct,y,s,threshold)
    initial=score(state)
    vec,dl,d,ix=state
    probes=[]
    for group,arr in [('y',vec),('delta',d),('dl',np.array([dl]))]:
        for i in range(len(arr)):
            if time.monotonic()>deadline: break
            step=max(abs(float(arr[i])),1e-5)*1e-4
            vals=[]
            for sign in [-1,1]:
                vv,dd=vec.copy(),d.copy()
                scalar=dl
                if group=='y': vv[i]+=sign*step
                elif group=='delta': dd[i]+=sign*step
                else: scalar+=sign*step
                vals.append(score((vv,scalar,dd,ix)))
            probes.append({'group':group,'index':i,'step':step,'minus':vals[0],'plus':vals[1]})
    dims=[]
    for i in range(48):
        if time.monotonic()>deadline: break
        cut=(l[i]+u[i])/2
        if not l[i]<cut<u[i]: continue
        lu,rl=u.copy(),l.copy()
        lu[i]=rl[i]=cut
        dims.append({'dim':i,'left':score(state,l,lu),'right':score(state,rl,u)})
    continuation=[]
    for target in ['0.380760151','0.380760160','0.380760170','0.380760180','0.380760190','0.380760200']:
        continuation.append({'target':target,'score':score(state,threshold=r.threshold(target))})
    rec={'origin':origin,'path':path,'lo':l.tolist(),'up':u.tolist(),'seed':proof,'initial':initial,'probes':probes,'splits':dims,'continuation':continuation}
    records.append(rec)
    tmp=a.out/'diagnostic.tmp'
    tmp.write_text(json.dumps({'job':a.job,'diagnostic_only':True,'records':records},allow_nan=False))
    tmp.replace(a.out/'diagnostic.json')
    print('DIAGNOSTIC',a.job,origin,path,initial,'probes',len(probes),'splits',len(dims),flush=True)

inspect(lo,up,seed['choice'],'root',[])
for f in sorted((ROOT/'priorH').rglob(f'partial_{a.job}.json')):
    data=json.loads(f.read_text())
    if data.get('target')!=m.TARGET: continue
    for item in data.get('pending',[])[:2]:
        if time.monotonic()>deadline: break
        if item.get('seed') is None: continue
        l,u=np.asarray(item['lo']),np.asarray(item['up'])
        if l.shape!=lo.shape or u.shape!=up.shape or not np.all(l>=lo) or not np.all(u<=up) or not np.all(l<=u): continue
        inspect(l,u,item['seed'],str(f.relative_to(ROOT)),item['path'])
print('FINAL_DIAGNOSTIC',a.job,len(records),flush=True)
