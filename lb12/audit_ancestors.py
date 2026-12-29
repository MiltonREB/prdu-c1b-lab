"""LB12-N: verification-only ancestor tightening replay.
No private engine. Every returned bound comes from the public rounding-bounded
tighten routine. The complete downstream audit remains mandatory.
"""
from collections import defaultdict
import hashlib
import json
import os
from pathlib import Path
import sys

import audit_intermediate as audit
rp=audit.path_replay
r=audit.replay
np=r.np

MODE=os.environ.get("LB12_N_MODE","repeat")
assert MODE in {"repeat","deep","deepest","shift"}
out=Path(sys.argv[4]).resolve()
out.mkdir(parents=True,exist_ok=True)
trace=out/"ancestor_trace.ndjson"

def paths(E):
    parents={int(x[k]):int(x["id"]) for x in E["spl"] for k in ("a","b")}
    jobs=defaultdict(list)
    for j,(_,node,_) in enumerate(rp.JOBS):
        jobs[node].append(j)
    needed=set()
    for j in rp.PATH_LEAVES:
        node=rp.JOBS[j][1]
        while node not in needed:
            needed.add(node)
            if node==0: break
            node=parents[node]
    if not needed: return {}
    children=defaultdict(list)
    for node in sorted(needed-{0}):
        children[parents[node]].append(node)
    big={int(x["id"]) for x in E["big"]}
    bounds={}
    stack=[(0,r.vt.root()[2])]
    with trace.open("w",buffering=1) as file:
        while stack:
            node,B=stack.pop()
            for i in jobs[node]:
                kind,_,data=rp.JOBS[i]
                if kind=="leaf":
                    if i in rp.PATH_LEAVES:
                        bounds[i]=np.maximum(B,data[2]) if node in big else B.copy()
                        file.write(json.dumps({"job":i,"kind":"leaf","node":int(node),"B":bounds[i].tolist()})+"\n")
                        print("N_LEAF",i,"max",float(bounds[i].max()),"sum",float(bounds[i].sum()),flush=True)
                    continue
                lo,hi,original,ct,y,target=data
                original_goal=np.minimum(B,target)
                options=list(rp.OVERLAY.get(i,rp.OLD[i]))+list(rp.OLD[i])+r.IMP_SHIFTS
                # Goals are requests, not asserted results. Only actual bounds
                # computed by tighten are propagated, rounded upward if enlarged.
                goal=original_goal
                rounds=3
                if MODE in ("deep","deepest"):
                    goal=np.maximum(1e-30,original_goal*(0.85 if MODE=="deep" else 0.55))
                if MODE=="shift":
                    options += [2e-7,5e-7,1e-6,2e-6,4e-6,8e-6,1.5e-5,3e-5,6e-5,
                                1.5e-4,4e-4,7e-4,2e-3,5e-3,2e-2]
                    rounds=4
                before=B.copy()
                actual=B.copy()
                histories=[]
                for round_id in range(rounds):
                    if (actual<=goal).all(): break
                    old=actual.copy()
                    order=options if round_id%2==0 else list(reversed(options))
                    candidate,used=r.tighten(lo,hi,actual,ct,y,rp.T,order,goal,iterations=80)
                    assert np.isfinite(candidate).all() and (candidate>=0).all() and (candidate<=actual).all()
                    actual=candidate
                    histories.append({"round":round_id,"used":used,"after":actual.tolist()})
                    if float(np.max(old-actual))<=1e-11*float(old.max()): break
                B=np.maximum(np.maximum(goal,actual),1e-30)
                # B may intentionally be enlarged from actual; it never assumes
                # that a proposed goal was attained. Keep the explicit replay.
                assert (B>=actual).all() and np.isfinite(B).all() and (B>0).all()
                file.write(json.dumps({"kind":"imp","job":i,"node":int(node),
                    "before":before.tolist(),"goal":goal.tolist(),"after":B.tolist(),
                    "goal_attained":bool((actual<=goal).all()),"rounds":histories},
                    allow_nan=False)+"\n")
                print("N_ANCESTOR",MODE,i,"node",int(node),"sum",float(B.sum()),
                      "reached",bool((actual<=goal).all()),flush=True)
            stack.extend((child,B.copy()) for child in children[node])
    assert set(bounds)==rp.PATH_LEAVES
    return bounds

if __name__=="__main__":
    rp.compute_paths=paths
    status=audit.main()
    p=out/"summary.json"
    summary=json.loads(p.read_text())
    summary["ancestor_mode"]=MODE
    summary["ancestor_trace_sha256"]=hashlib.sha256(trace.read_bytes()).hexdigest()
    p.write_text(json.dumps(summary,sort_keys=True,indent=2)+"\n")
    raise SystemExit(status)
