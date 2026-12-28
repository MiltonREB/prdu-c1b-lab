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
v = importlib.reload(r.vt.v)
v.prep = r.prepare(v.prep)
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
    for scale in [float(os.environ.get("LB11_SCALE", "1")) * x for x in [1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7, 3e-8, 1e-8]]:
        improved = True

        while improved and time.monotonic() < until:
            improved = False

            for _ in range(128):
                if time.monotonic() >= until: break
                v, dl, d, ix = state
                v, d, ix = v.copy(), d.copy(), ix.copy()
                n = int(rng.choice([2,4,8,16,32]))
                vi = rng.choice(len(v), n, replace=False)
                di = rng.choice(len(d), n, replace=False)
                v[vi] += rng.normal(size=n)*np.maximum(np.abs(v[vi]),1e-5)*scale
                d[di] += rng.normal(size=n)*np.maximum(np.abs(d[di]),1e-4)*scale
                dl += float(rng.normal()*scale*1000)
                candidate = (v,dl,d,ix)
                score = m.score(l,u,bb,ct,y,candidate,T)
                trials += 1
                if score > best:
                    state,best = candidate,score
                    improved = True
                    if best[0] == 1 and best[1] > 0:
                        result = pack(state)
                        margin = check(l,u,result)
                        if margin is not None: return result,margin
            for group in range(3):
                count = [len(state[0]), 1, len(state[2])][group]

                for i in range(count):
                    if time.monotonic() >= until:
                        return pack(state), None

                    for sign in [-1, 1]:
                        v, dl, d, ix = state
                        v, d, ix = v.copy(), d.copy(), ix.copy()

                        if group == 0:
                            v[i] += sign * scale * max(abs(v[i]), 1e-5)
                        elif group == 1:
                            dl += sign * scale * 1000
                        else:
                            d[i] += sign * scale * max(abs(d[i]), 1e-4)

                        candidate = (v, dl, d, ix)
                        score = m.score(l, u, bb, ct, y, candidate, T)
                        trials += 1

                        if score > best:
                            state, best = candidate, score
                            improved = True

                            if best[0] == 1 and best[1] > 0:
                                result = pack(state)
                                margin = check(l, u, result)
                                if margin is not None:
                                    return result, margin

            tmp = dest.with_suffix(".tmp")
            tmp.write_text(json.dumps({"job":a.job,"target":m.TARGET,"mode":a.mode,"status":"OPEN","margin":None,"trials":trials,"choice":pack(state)},allow_nan=False))
            tmp.replace(dest)
            print("CHECKPOINT", a.job, a.mode,
                  trials, best, flush=True)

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
        candidate, margin = optimize(ll, uu, pp, min(until, time.monotonic()+90))
        if margin is not None:
            nodes[path] = {"proof":candidate,"margin":margin}
        else:
            pp = candidate if candidate is not None else pp
            widths = uu[:48]-ll[:48]
            order = np.argsort(-widths)
            rank = int(os.environ.get("LB12_SPLIT_RANK","0"))
            dim = int(order[min(rank,len(order)-1)])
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
