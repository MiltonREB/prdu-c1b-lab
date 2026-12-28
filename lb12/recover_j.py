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
diagnostics=[]
for f in (ROOT/"priorI").rglob("diagnostic.json"):
    data=json.loads(f.read_text())
    if data["job"]==a.job: diagnostics.extend(data["records"])
assert diagnostics, "Missing LB12-I diagnostic"
rootrec=next(x for x in diagnostics if x["origin"]=="root")
seed={"choice":rootrec["seed"]}
choices=[seed["choice"]]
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
    for rec in matches:
        opt=rec["seed"]["after"] if isinstance(rec["seed"],dict) else rec["seed"]
        if not isinstance(opt,list) or not opt: continue
        if rec["seed"] != proof: continue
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

    rng = np.random.default_rng(a.job + 100000 * int(os.environ.get("LB12_SLOT","0")))
    scale = float(os.environ.get("LB11_SCALE","1")) * 1e-4
    control = False
    print("BASE",a.job,best,flush=True)
    epoch = 0
    while time.monotonic() < until:
        accepted = 0
        attempted = 0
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
            if guide and rng.random()<0.75:
                vv,dl,d,ix=state[0].copy(),state[1],state[2].copy(),state[3].copy()
                for k in rng.choice(len(guide),size=min(n,len(guide)),replace=False):
                    p=guide[int(k)]
                    sign=1 if tuple(p["plus"])>tuple(p["minus"]) else -1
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
            if epoch%20==0: scale=min(0.1,scale*10)
        if epoch%5==0:
            tmp = dest.with_suffix(".tmp")
            tmp.write_text(json.dumps({"job":a.job,"target":m.TARGET,"mode":a.mode,"status":"OPEN","margin":None,"trials":trials,"choice":pack(state)},allow_nan=False))
            tmp.replace(dest)
            print("ADAPT",a.job,trials,best,scale,accepted,flush=True)

    return pack(state), None

def subdivide(l, u, proof, depth=0, until=None):
    import heapq
    until = deadline if until is None else until
    queue = []
    nodes = {}
    serial = 0
    heapq.heappush(queue, (0, serial, (), l, u, proof))
    checkpoint = a.out / f"partial_{a.job}.json"
    while queue and time.monotonic() < until:
        dep, _, path, ll, uu, pp = heapq.heappop(queue)
        candidate, margin = optimize(ll, uu, pp, min(until, time.monotonic()+180))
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
            if dep >= 24 or not ll[dim] < cut < uu[dim]:
                nodes[path] = {"open":True,"seed":pp}
            else:
                nodes[path] = {"split":[dim,cut]}
                lu, rl = uu.copy(), ll.copy()
                lu[dim], rl[dim] = cut, cut
                for bit, cl, cu in [(0,ll,lu),(1,rl,uu)]:
                    serial += 1
                    heapq.heappush(queue,(dep+1,serial,path+(bit,),cl,cu,pp))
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
