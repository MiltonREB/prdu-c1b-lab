"""Complete the fixed 0.38076014 replay, including five tighter ancestor paths."""
from collections import Counter, defaultdict
import json
from multiprocessing import Pool
from pathlib import Path
import sys

import complete_replay as receipt
import refined_replay as replay
from refined_replay import np

TARGET="0.38076014"
PATH_LEAVES={7409,7412,7413,7416,7417}

def check_terminal(row):
    j,_,node,_,_,incoming=row
    lo,up,_,ct,y=JOBS[j][2]
    bound=np.array(incoming)
    if j in PATH_LEAVES:
        bound=np.minimum(bound,PATH_BOUNDS[j])
    for choice in PATCHES[j]:
        margin=replay.check_leaf(lo,up,bound,ct,y,T,choice)
        if margin is not None:
            return j,float(margin)
    return j,None

def compute_paths(E):
    parents={int(x[k]):int(x["id"]) for x in E["spl"] for k in ("a","b")}
    jobs=defaultdict(list)
    for j,(_,node,_) in enumerate(JOBS):
        jobs[node].append(j)
    required=set()
    for j in PATH_LEAVES:
        node=JOBS[j][1]
        while node not in required:
            required.add(node)
            if node==0:
                break
            node=parents[node]
    children=defaultdict(list)
    for node in sorted(required-{0}):
        children[parents[node]].append(node)
    big={int(x["id"]) for x in E["big"]}
    bounds={}
    stack=[(0,replay.vt.root()[2])]
    while stack:
        node,B=stack.pop()
        for i in jobs[node]:
            kind,_,data=JOBS[i]
            if kind=="leaf":
                if i in PATH_LEAVES:
                    bounds[i]=np.maximum(B,data[2]) if node in big else B
                continue
            lo,hi,original,ct,y,target=data
            goal=np.minimum(B,target)
            options=OVERLAY.get(i,OLD[i])+list(OLD[i])+replay.IMP_SHIFTS
            actual,_=replay.tighten(lo,hi,B,ct,y,T,options,goal,iterations=35)
            B=np.maximum(np.maximum(goal,actual),1e-30)
        stack.extend((child,B) for child in children[node])
    assert set(bounds)==PATH_LEAVES
    return bounds

if __name__=="__main__":
    source,archive,supplement,out=(Path(s).resolve() for s in sys.argv[1:])
    root=Path(__file__).resolve().parents[2]
    T=replay.threshold(TARGET)
    PATCHES,patch_sha=replay.load_patches(supplement)
    OLD,base_sha=replay.load_patches(root/"lb03/multipliers.b64")
    OVERLAY,overlay_sha=replay.load_patches(root/"lb04/candidates.b64")
    E,JOBS=replay.load_tree(source,use_ldl=True,fast_gram=True)
    receipt.JOBS=JOBS
    rows,plan_sha,digests=receipt.validate(archive)
    accepted=[r for r in rows.values() if r[3] is not None]
    pending=[r for r in rows.values() if r[3] is None]
    assert len(pending)==63 and all(r[1]=="leaf" and r[0] in PATCHES for r in pending)
    PATH_BOUNDS=compute_paths(E)
    import importlib
    v=importlib.reload(replay.vt.v)
    v.prep=replay.prepare(v.prep)
    with Pool(8) as pool:
        result=dict(pool.imap_unordered(check_terminal,pending))
    missing=sorted(j for j,m in result.items() if m is None)
    counts=Counter(r[1] for r in accepted)
    counts["leaf"]+=sum(m is not None for m in result.values())
    summary={"target":TARGET,"strict":True,"counts":dict(counts),"complete":not missing,
             "unresolved":missing,"rechecks":result,"tightened_paths":sorted(PATH_LEAVES),
             "source_run":receipt.RUN_ID,"plan_sha256":plan_sha,"partition_digests":digests,
             "multipliers_sha256":patch_sha,"overlay_sha256":overlay_sha,"baseline_sha256":base_sha}
    out.write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    print({k:v for k,v in summary.items() if k not in ("rechecks","partition_digests")},flush=True)
    raise SystemExit(bool(missing))
