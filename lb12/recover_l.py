import sys
import json
import time
import argparse
import hashlib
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

diagnostics=[]
for f in (ROOT/"priorI").rglob("diagnostic.json"):
    data=json.loads(f.read_text())
    if data["job"]==a.job: diagnostics.extend(data["records"])
assert diagnostics, "Missing LB12-I diagnostic"
rootrec=next(x for x in diagnostics if x["origin"]=="root")
choices.append(rootrec["seed"])
# Only public prior artifacts. A child multiplier can be a seed on the root
# but the root score is recomputed; a child score is never reused.
partial_seeds = []
for f in sorted((ROOT/"priorK").rglob(f"leaf_{a.job}.json")):
    data = json.loads(f.read_text())
    if data.get("job")==a.job and data.get("target")==m.TARGET and data.get("choice") is not None:
        choices.append(data["choice"])
for f in sorted((ROOT/"priorK").rglob(f"partial_{a.job}.json")):
    data = json.loads(f.read_text())
    if data.get("job")!=a.job or data.get("target")!=m.TARGET: continue
    for item in data.get("pending",[]):
        if item.get("seed") is not None:
            partial_seeds.append((item["lo"],item["up"],item["seed"]))
            choices.append(item["seed"])
    for node in data.get("nodes",[]):
        for key in ("seed","proof"):
            if node.get(key) is not None: choices.append(node[key])
rng = np.random.default_rng(2026122800+a.job+100000*int(os.environ.get("LB12_SLOT","0")))
def unique(cs):
    seen=set()
    for c in cs:
        if c is None: continue
        k=hashlib.sha256(json.dumps(c,sort_keys=True).encode()).hexdigest()
        if k not in seen:
            seen.add(k)
            yield c

def seed_score(l,u,c):
    global trials
    try:
        structured=isinstance(c,dict) and "bound" in c
        options=c["after"] if structured else c
        if not isinstance(options,list) or not options: return None
        bb=B if not structured else np.maximum(np.minimum(B,np.asarray(c["bound"])),np.minimum(B,1e-6*B))
        state=m.canonical(y,ct,options[0])
        val=m.score(l,u,bb,ct,y,state,T)
        trials+=1
        return val if np.isfinite(val[1]) else None
    except (ValueError,TypeError,KeyError,IndexError,np.linalg.LinAlgError):
        return None

def select(l,u,cs,limit=160):
    scored=[]
    for i,c in enumerate(unique(cs)):
        if i>=limit or time.monotonic()>=deadline: break
        val=seed_score(l,u,c)
        if val is not None: scored.append((val,i,c))
    scored.sort(key=lambda x:x[0],reverse=True)
    return scored

# Try root choices, fresh re-scoring. Child seed ranking is scope-specific.
for f in sorted((ROOT/"priorK").rglob("root_best.json")):
    data=json.loads(f.read_text())
    if data.get("job")==a.job and data.get("target")==m.TARGET and data.get("choice") is not None:
        choices.append(data["choice"])
choices = list(unique(choices))
root_rank=select(lo,up,choices,1000)
assert root_rank, "No usable public candidate"
seed_idx=min(int(os.environ.get("LB12_SEED_INDEX","0")),len(root_rank)-1)
seed={"choice":root_rank[seed_idx][2]}
choices=[seed["choice"]]
print("ROOT_RANK",a.job,len(root_rank),root_rank[0][0],"selected",root_rank[seed_idx][0],flush=True)

def matched(l,u):
    return [x for x in diagnostics if np.array_equal(l,x["lo"]) and np.array_equal(u,x["up"])]
def ranked(rec):
    return sorted(rec["probes"],key=lambda p:max(tuple(p["minus"]),tuple(p["plus"])),reverse=True)



def check(l, u, proof):
    global trials
    trials += 1
    try:
        value = r.check_leaf(l, u, B, ct, y, T, proof)
        if value is not None and np.isfinite(value) and value > 0:
            return float(value)
    except (ValueError, TypeError, KeyError,
            IndexError, np.linalg.LinAlgError):
        pass
    return None

def optimize(l, u, proof, until):
    global trials

    margin = check(l, u, proof)
    if margin is not None:
        return proof, margin

    structured = isinstance(proof, dict) and "bound" in proof
    options = proof["after"] if structured else proof

    if not isinstance(options, list) or not options:
        return None, None

    bb = B
    if structured:
        bound = np.minimum(B, np.asarray(proof["bound"]))
        bb = np.maximum(bound, np.minimum(B, 1e-6 * B))

    state = m.canonical(y, ct, options[0])
    matches=matched(l,u)
    guide=ranked(matches[0] if matches else rootrec)[:64]


    def pack(s):
        atomic = [m.encode(s)]
        if structured:
            return {
                "bound": proof["bound"],
                "before": proof["before"],
                "after": atomic
            }
        return atomic

    best = m.score(l, u, bb, ct, y, state, T)


    scale = float(os.environ.get("LB11_SCALE","1")) * 1e-4
    policy = os.environ.get("LB12_POLICY","hybrid")
    control = False
    print("BASE",a.job,best,flush=True)
    epoch = 0
    # Dynamic, locally re-evaluated coordinate directions; old diagnostic
    # probes only provide candidates and never substitute for validation.
    dynamic = []
    while time.monotonic() < until:
        accepted = 0
        attempted = 0
        if epoch % 8 == 0 and policy != "random":
            dynamic=[]
            groups=[("y",len(state[0])),("delta",len(state[2])),("dl",1)]
            # Sample fresh directions against the *current* region and state.
            pool=[(g,int(i)) for g,n in groups for i in rng.choice(n,min(20,n),replace=False)]
            for g,i in pool:
                if time.monotonic()>=until: break
                base=state[0][i] if g=="y" else state[2][i] if g=="delta" else state[1]
                mag=scale*(max(abs(base),1e-5) if g=="y" else max(abs(base),1e-4) if g=="delta" else 1000)
                for sign in (-1,1):
                    vv,dl,d,ix=state[0].copy(),state[1],state[2].copy(),state[3]
                    step=mag*sign
                    if g=="y": vv[i]+=step
                    elif g=="delta": d[i]+=step
                    else: dl+=step
                    val=m.score(l,u,bb,ct,y,(vv,dl,d,ix),T); trials+=1
                    if val>best: dynamic.append((val,{"group":g,"index":i,"step":abs(step),"sign":sign}))
            dynamic=[q[1] for q in sorted(dynamic,key=lambda q:q[0],reverse=True)[:24]]
        # Joint direction from freshly improving coordinates, with acceptance
        # against the original objective and rigorous check for every closure.
        if dynamic and policy=="hybrid":
            vv,dl,d,ix=state[0].copy(),state[1],state[2].copy(),state[3].copy()
            for p in dynamic[:12]:
                step=p["sign"]*p["step"]
                if p["group"]=="y": vv[p["index"]]+=step
                elif p["group"]=="delta": d[p["index"]]+=step
                else: dl+=step
            for factor in (0.125,0.25,0.5,1.,2.,4.):
                if time.monotonic()>=until: break
                probe=(state[0]+factor*(vv-state[0]),state[1]+factor*(dl-state[1]),state[2]+factor*(d-state[2]),ix)
                val=m.score(l,u,bb,ct,y,probe,T); trials+=1
                if val>best:
                    state,best=probe,val
                    if best[0]==1 and best[1]>0:
                        result=pack(state)
                        margin=check(l,u,result)
                        if margin is not None: return result,margin
                    break
        for _ in range(128):
            if time.monotonic() >= until: break
            vv, dl, d, ix = state
            vv, d, ix = vv.copy(), d.copy(), ix.copy()
            n = int(rng.choice([1,2,4,8,16,32]))
            vi = rng.choice(len(vv), min(n,len(vv)), replace=False)
            di = rng.choice(len(d), min(n,len(d)), replace=False)
            vv[vi] += rng.normal(size=len(vi))*np.maximum(np.abs(vv[vi]),1e-5)*scale
            d[di] += rng.normal(size=len(di))*np.maximum(np.abs(d[di]),1e-4)*scale
            dl += float(rng.normal()*scale*1000)
            active=dynamic if dynamic and rng.random()<0.8 else guide
            if policy!="random" and active and rng.random()<0.65:
                vv,dl,d,ix=state[0].copy(),state[1],state[2].copy(),state[3].copy()
                for k in rng.choice(len(active),size=min(n,len(active)),replace=False):
                    p=active[int(k)]
                    sign=p["sign"] if "sign" in p else (1 if tuple(p["plus"])>tuple(p["minus"]) else -1)
                    step=sign*p["step"]*float(rng.choice([0.5,1.,2.,8.]))
                    if p["group"]=="y": vv[p["index"]]+=step
                    elif p["group"]=="delta": d[p["index"]]+=step
                    else: dl+=step
            candidate = (vv,dl,d,ix)
            score = m.score(l,u,bb,ct,y,candidate,T)
            trials += 1
            # Paired directional probe, followed by a bounded line search.
            if time.monotonic() < until:
                opposite = (2*state[0]-vv,2*state[1]-dl,2*state[2]-d,ix)
                other = m.score(l,u,bb,ct,y,opposite,T)
                trials += 1
                if other > score: candidate,score = opposite,other
            if score > best:
                direction = (candidate[0]-state[0],candidate[1]-state[1],candidate[2]-state[2])
                for factor in (2.,4.,0.5):
                    if time.monotonic() >= until: break
                    probe = (state[0]+factor*direction[0],state[1]+factor*direction[1],state[2]+factor*direction[2],ix)
                    val = m.score(l,u,bb,ct,y,probe,T)
                    trials += 1
                    if val > score: candidate,score = probe,val
            attempted += 1
            if score > best:
                state,best = candidate,score
                accepted += 1
                if best[0] == 1 and best[1] > 0:
                    result = pack(state)
                    margin = check(l,u,result)
                    if margin is not None: return result,margin
        epoch += 1
        if control:
            scale = max(1e-10, scale * 0.95)
        elif attempted:
            scale = min(0.1,max(1e-10,scale*(1.3 if accepted/attempted>0.15 else 0.7 if accepted==0 else 1.0)))
            if epoch%20==0: scale=min(0.1,scale*5)
            if policy=="coordinate" and epoch%6==0: scale=max(1e-10,scale*0.5)
        if epoch%5==0:
            cp = a.out / ("root_best.json" if np.array_equal(l,lo) and np.array_equal(u,up) else "child_best.json")
            tmp = cp.with_suffix(".tmp")
            tmp.write_text(json.dumps({"job":a.job,"target":m.TARGET,"mode":a.mode,"status":"OPEN","margin":None,"trials":trials,"choice":pack(state)},allow_nan=False))
            tmp.replace(cp)
            print("ADAPT",a.job,trials,best,scale,accepted,flush=True)

    if np.array_equal(l,lo) and np.array_equal(u,up):
        (a.out/"root_best.json").write_text(json.dumps({"job":a.job,"target":m.TARGET,"status":"OPEN","choice":pack(state),"heuristic":list(best)},allow_nan=False))
    return pack(state), None

def subdivide(l, u, proof, depth=0, until=None):
    import heapq
    until = deadline if until is None else until
    queue = []
    nodes = {}
    serial = 0
    heapq.heappush(queue, (0, serial, (), l, u, proof))
    resume=os.environ.get("LB12_RESUME","")
    if resume:
        paths=sorted((ROOT/"priorK"/resume).rglob(f"partial_{a.job}.json"))
        if paths:
            prior=json.loads(paths[0].read_text())
            assert prior["job"]==a.job and prior["target"]==m.TARGET
            archived={tuple(x["path"]):x for x in prior["nodes"]}
            frontier={tuple(x["path"]):x for x in prior["pending"]}
            queue.clear()
            def restore(path,ll,uu,parent_seed):
                nonlocal serial
                n=archived.get(path,{})
                pp=n.get("seed",parent_seed)
                if "split" in n:
                    dim,cut=n["split"]
                    assert 0<=dim<len(ll) and ll[dim]<cut<uu[dim]
                    lu,rl=uu.copy(),ll.copy()
                    lu[dim]=rl[dim]=cut
                    nodes[path]={"split":[dim,cut],"seed":pp}
                    restore(path+(0,),ll,lu,pp)
                    restore(path+(1,),rl,uu,pp)
                    return
                if "proof" in n:
                    margin=check(ll,uu,n["proof"])
                    if margin is not None:
                        nodes[path]={"proof":n["proof"],"margin":margin}
                        return
                    pp=n["proof"]
                if path in frontier:
                    f=frontier[path]
                    assert np.array_equal(ll,f["lo"]) and np.array_equal(uu,f["up"])
                    pp=f["seed"]
                serial+=1
                heapq.heappush(queue,(len(path),serial,path,ll,uu,pp))
            restore((),l,u,proof)
            print("RESUME",a.job,resume,"verified",sum("proof" in n for n in nodes.values()),"pending",len(queue),flush=True)
    # Rank every restored frontier region before optimization.
    report=[]
    for dep,serial0,path,ll,uu,pp in queue:
        val=seed_score(ll,uu,pp)
        report.append({"path":list(path),"depth":dep,"score":list(val) if val is not None else None})
    (a.out/"frontier_diagnostic.json").write_text(json.dumps(report,allow_nan=False))
    print("FRONTIER",a.job,len(report),flush=True)
    if os.environ.get("LB12_FRONTIER","")=="best":
        queue=[((-(v["score"][0]) if v["score"] else 2, -(v["score"][1]) if v["score"] else float("inf")),q[1],q[2],q[3],q[4],q[5]) for q,v in zip(queue,report)]
        heapq.heapify(queue)
    checkpoint = a.out / f"partial_{a.job}.json"
    while queue and time.monotonic() < until:
        _, _, path, ll, uu, pp = heapq.heappop(queue)
        dep=len(path)
        scoped=[p for l0,u0,p in partial_seeds if np.array_equal(ll,l0) and np.array_equal(uu,u0)]
        if scoped:
            rr=select(ll,uu,[pp]+scoped,100)
            if rr: pp=rr[0][2]
        candidate, margin = optimize(ll, uu, pp, min(until, time.monotonic()+float(os.environ.get("LB12_REGION_SECONDS","240"))))
        if margin is not None:
            nodes[path] = {"proof":candidate,"margin":margin}
        else:
            pp = candidate if candidate is not None else pp
            widths = uu[:48]-ll[:48]
            order = np.argsort(-widths)
            rank = int(os.environ.get("LB12_SPLIT_RANK","0"))
            dim = int(order[min(rank,len(order)-1)])
            # Compare both children on the current state, not merely width.
            options=pp["after"] if isinstance(pp,dict) and "bound" in pp else pp
            if isinstance(options,list) and options:
                s=m.canonical(y,ct,options[0])
                bb=B if not isinstance(pp,dict) else np.maximum(np.minimum(B,np.asarray(pp["bound"])),np.minimum(B,1e-6*B))
                ranks=[]
                for k in order[:12]:
                    if time.monotonic()>=until: break
                    c=(ll[k]+uu[k])/2
                    if not ll[k]<c<uu[k]: continue
                    lu,rl=uu.copy(),ll.copy()
                    lu[k]=rl[k]=c
                    ranks.append((min(m.score(ll,lu,bb,ct,y,s,T),m.score(rl,uu,bb,ct,y,s,T)),int(k)))
                if ranks: dim=sorted(ranks,reverse=True)[min(rank,len(ranks)-1)][1]

            cut = float((ll[dim]+uu[dim])/2)
            if os.environ.get("LB12_NO_SPLIT","")=="1" or dep >= 24 or not ll[dim] < cut < uu[dim]:
                nodes[path] = {"open":True,"seed":pp}
            else:
                nodes[path] = {"split":[dim,cut],"seed":pp}
                lu, rl = uu.copy(), ll.copy()
                lu[dim], rl[dim] = cut, cut
                for bit, cl, cu in [(0,ll,lu),(1,rl,uu)]:
                    serial += 1
                    if os.environ.get("LB12_FRONTIER","")=="best":
                        val=seed_score(cl,cu,pp)
                        priority=(-val[0],-val[1]) if val is not None else (2,float("inf"))
                    else: priority=dep+1
                    heapq.heappush(queue,(priority,serial,path+(bit,),cl,cu,pp))
        tmp = checkpoint.with_suffix(".tmp")
        tmp.write_text(json.dumps({"job":a.job,"target":m.TARGET,"nodes":[{"path":list(k),**v} for k,v in nodes.items()],"pending":[{"path":list(q[2]),"lo":q[3].tolist(),"up":q[4].tolist(),"seed":q[5]} for q in queue]},allow_nan=False))
        tmp.replace(checkpoint)
        print("TREE",a.job,"closed",sum("proof" in v for v in nodes.values()),"pending",len(queue),flush=True)
        def assemble(path):
            n=nodes.get(path,{})
            if "proof" in n: return n["proof"]
            if "split" not in n: return None
            left,right=assemble(path+(0,)),assemble(path+(1,))
            if left is None or right is None: return None
            return {"split":n["split"],"left":left,"right":right}
        result=assemble(())
        if result is not None:
            margin=check(l,u,result)
            if margin is not None: return result,margin
            break
    return None,None

if a.mode == "A":
    proof, margin = None, None
    for i, choice in enumerate(choices):
        until = min(deadline, time.monotonic() + max(1, (deadline-time.monotonic())/(len(choices)-i)))
        proof, margin = optimize(lo, up, choice, until)
        if margin is not None or time.monotonic() >= deadline: break
else:
    proof, margin = subdivide(
        lo, up, seed["choice"]
    )

if margin is not None:
    margin = check(lo, up, proof)

status = "LOCAL_PASS" if margin is not None else "OPEN"

result = {
    "job": a.job,
    "target": m.TARGET,
    "mode": a.mode,
    "status": status,
    "margin": margin,
    "trials": trials,
    "choice": proof
}

dest.write_text(
    json.dumps(result, indent=2, allow_nan=False)
)

print("FINAL", a.job, a.mode,
      status, margin, "trials", trials, flush=True)

