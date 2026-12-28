"""LB12-M: structural diagnostics using only public candidates and verifier.
Scores and proposed local bounds are not mathematical certificates.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"lb09"))
import recover151 as m
r,np=m.r,m.np
TARGET="0.38076020"
JOBS=(7409,7412,7413,7416,7417)

def read(p):
    return json.loads(p.read_text())

def finite(x):
    return float(x) if np.isfinite(x) else None

def save(path,obj):
    temp=path.with_suffix(".tmp")
    temp.write_text(json.dumps(obj,allow_nan=False,indent=2)+"\n")
    temp.replace(path)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("source",type=Path)
    p.add_argument("job",type=int,choices=JOBS)
    p.add_argument("out",type=Path)
    p.add_argument("--seconds",type=int,default=900)
    a=p.parse_args()
    source,out=a.source.resolve(),a.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    deadline=time.monotonic()+a.seconds
    T=r.threshold(TARGET)
    receipt=ROOT/"priorKreceipt"/"checks.ndjson"
    summary=read(receipt.parent/"summary.json")
    digest=hashlib.sha256(receipt.read_bytes()).hexdigest()
    assert digest==summary["checks_sha256"]=="8de8782ab69585413847e441208db4f502c718da3534bad3d1ff0e7f6955d5a7"
    assert summary["target"]==TARGET and sorted(summary["unresolved"])==list(JOBS)
    row=next(q for q in map(json.loads,receipt.read_text().splitlines()) if q["job"]==a.job)
    assert row["status"]=="OPEN" and row["path_recomputed"]
    _,jobs=r.load_tree(source,use_ldl=True,fast_gram=True)
    kind,node,(lo,up,_,ct,y)=jobs[a.job]
    assert kind=="leaf" and int(node)==int(row["node"])
    B=r.finite_vector(row["incoming"],(121,),"K receipt incoming")
    assert (B>0).all()
    v=r.vt.v
    report={"job":a.job,"target":TARGET,"diagnostic_only":True,
            "incoming_sha256":digest,"node":int(node),"root_candidates":[],
            "root_splits":[],"thresholds":[],"frontiers":[],"errors":[]}
    dest=out/"structural.json"

    def profile(l,u,option,bb,threshold=T):
        # Inertia check is the upstream check. Signed gaps are only ranking data.
        state=m.canonical(y,ct,option)
        vec,dl,d,ix=state
        P=v.prep(y,{"y":vec,"dl":dl,"delta":d})
        if not np.isfinite(P[4]) or P[4]<=0:
            raise ValueError("normalization")
        original=v.eigcheck
        captures=[]
        def inspect(H,EH,sn):
            ok,margin=original(H,EH,sn)
            eig=np.linalg.eigvalsh(H)
            n=int((sn<0).sum())
            signs=[]
            if n: signs.append(-eig[n-1])
            if n<len(eig): signs.append(eig[n])
            captures.append({"ok":bool(ok),"checker_margin":finite(margin),
               "expected_negative":n,"actual_negative":int((eig<0).sum()),
               "signed_gap_heuristic":finite(min(signs)-np.max(np.sum(np.abs(EH),axis=1)))})
            return ok,margin
        v.eigcheck=inspect
        try:
            val,_=v.evenval(l,u,ix,P,threshold)
            even=captures[-1]
            *_,sn,H,EH=v.oddmat(bb,P)
            inspect(H,EH,sn)
            odd=captures[-1]
        finally:
            v.eigcheck=original
        margin=finite(val/P[4])
        return {"even":even,"odd":odd,"normalized_even_margin":margin,
                "class":("BOTH_FAIL" if not even["ok"] and not odd["ok"] else
                         "EVEN_INERTIA" if not even["ok"] else
                         "ODD_INERTIA" if not odd["ok"] else
                         "MARGIN" if margin is None or margin<=0 else "POSITIVE")}

    def rank(p):
        e,o=p["even"],p["odd"]
        if e["ok"] and o["ok"]:
            return (2,p["normalized_even_margin"] if p["normalized_even_margin"] is not None else -1e100)
        gaps=[x["signed_gap_heuristic"] for x in (e,o) if not x["ok"]]
        return (1,min(g if g is not None else -1e100 for g in gaps))

    def atomic(choice):
        if isinstance(choice,dict) and "bound" in choice:
            bb=np.maximum(np.minimum(B,r.finite_vector(choice["bound"],B.shape,"bound")),np.minimum(B,1e-6*B))
            for opt in choice["after"]:
                yield opt,bb,{"bound":choice["bound"],"before":choice["before"],"after":[opt]}
        elif isinstance(choice,list):
            for opt in choice:
                yield opt,B,[opt]

    def score_choice(l,u,choice,label,limit=16):
        result=[]
        try:
            for opt,bb,proof in atomic(choice):
                if len(result)>=limit or time.monotonic()>deadline: break
                p=profile(l,u,opt,bb)
                p.update({"origin":label,"uses_proposed_bound":not np.array_equal(bb,B)})
                if p["uses_proposed_bound"]:
                    p["inherited_bound_profile"]=profile(l,u,opt,B)
                if p["class"]=="POSITIVE":
                    val=r.check_leaf(l,u,B,ct,y,T,proof)
                    p["local_recheck_margin"]=finite(val) if val is not None else None
                result.append((p,opt,bb,proof))
        except (ValueError,TypeError,KeyError,IndexError,ArithmeticError,np.linalg.LinAlgError) as exc:
            report["errors"].append({"origin":label,"error":str(exc)})
        return result

    candidates=[]
    for f in sorted((ROOT/"priorK").rglob("root_best.json")):
        q=read(f)
        if q.get("job")==a.job and q.get("target")==TARGET and q.get("choice") is not None:
            candidates.append((str(f.relative_to(ROOT)),q["choice"]))
    for f in sorted((ROOT/"priorK").rglob(f"leaf_{a.job}.json")):
        q=read(f)
        if q.get("target")==TARGET and q.get("choice") is not None:
            candidates.append((str(f.relative_to(ROOT)),q["choice"]))
    for f in sorted((ROOT/"priorI").rglob("diagnostic.json")):
        q=read(f)
        if q.get("job")==a.job:
            candidates.extend((str(f.relative_to(ROOT)),x["seed"]) for x in q["records"] if x["origin"]=="root")
    for f in (ROOT/"evidence/LB04/supplements.b64",ROOT/"lb04/candidates.b64",ROOT/"lb03/multipliers.b64"):
        pp,_=r.load_patches(f)
        choices=pp.get(a.job,[])
        if f.name=="multipliers.b64": choices=[choices]
        candidates.extend((str(f.relative_to(ROOT)),c) for c in choices)
    candidates.append(("default",[0.0]))
    ranked=[]
    seen=set()
    for label,choice in candidates:
        key=hashlib.sha256(json.dumps(choice,sort_keys=True).encode()).hexdigest()
        if key in seen: continue
        seen.add(key)
        ranked.extend(score_choice(lo,up,choice,label))
    ranked.sort(key=lambda q:rank(q[0]),reverse=True)
    assert ranked,"No usable root candidates"
    report["root_candidates"]=[q[0] for q in ranked]
    best,opt,bb,proof=ranked[0]
    report["best_root_choice"]=proof
    print("M_ROOT",a.job,best["class"],best["normalized_even_margin"],best["even"],best["odd"],flush=True)
    if best.get("local_recheck_margin",0) and best["local_recheck_margin"]>0:
        save(out/f"leaf_{a.job}.json",{"job":a.job,"target":TARGET,"status":"LOCAL_PASS","margin":best["local_recheck_margin"],"choice":proof})
    # Bound-dependent feasibility: independently replay a proposed tightening,
    # not simply assuming the archived local bound is attainable.
    if isinstance(proof,dict) and "bound" in proof:
        goal=np.minimum(B,np.asarray(proof["bound"],float))
        excluded=[]
        try:
            actual,used=r.tighten(lo,up,B,ct,y,T,list(proof["before"])*4,goal,exclusions=excluded)
            report["tightening"]={"reached":bool((actual<=goal).all()),"steps":len(used),
                "largest_ratio":finite(np.max(actual/goal)),
                "exclusion_margin":excluded[0] if excluded else None,
                "actual_bound_profile":profile(lo,up,opt,np.maximum(actual,np.minimum(B,1e-6*B)))}
        except (ValueError,TypeError,KeyError,IndexError,ArithmeticError,np.linalg.LinAlgError) as exc:
            report["errors"].append({"origin":"tightening","error":str(exc)})
    for target in ("0.380760151","0.380760160","0.380760170","0.380760180","0.380760190",TARGET):
        if time.monotonic()>deadline: break
        report["thresholds"].append({"target":target,"profile":profile(lo,up,opt,bb,r.threshold(target))})
    for dim in range(48):
        if time.monotonic()>deadline: break
        cut=float((lo[dim]+up[dim])/2)
        if not lo[dim]<cut<up[dim]: continue
        lu,rl=up.copy(),lo.copy()
        lu[dim]=rl[dim]=cut
        lp,rp=profile(lo,lu,opt,bb),profile(rl,up,opt,bb)
        report["root_splits"].append({"dim":dim,"cut":cut,"left":lp,"right":rp,
                                       "worst_rank":min(rank(lp),rank(rp))})
    report["root_splits"].sort(key=lambda q:q["worst_rank"],reverse=True)
    save(dest,report)
    # Reconstruct every K frontier from its parent splits. Never compare a child
    # margin as if it excluded the entire original leaf.
    for f in sorted((ROOT/"priorK").rglob(f"partial_{a.job}.json")):
        if time.monotonic()>deadline: break
        q=read(f)
        assert q["job"]==a.job and q["target"]==TARGET
        nodes={tuple(n["path"]):n for n in q["nodes"]}
        pending={tuple(n["path"]):n for n in q["pending"]}
        item={"origin":str(f.relative_to(ROOT)),"regions":[]}
        def visit(path,l,u,seed):
            if time.monotonic()>deadline: return
            n=nodes.get(path,{})
            seed=n.get("seed",seed)
            if "split" in n:
                dim,cut=n["split"]
                assert len(path)<24 and 0<=dim<48 and l[dim]<cut<u[dim]
                lu,rl=u.copy(),l.copy()
                lu[dim]=rl[dim]=cut
                visit(path+(0,),l,lu,seed)
                visit(path+(1,),rl,u,seed)
                return
            if path in pending:
                pp=pending[path]
                assert np.array_equal(l,pp["lo"]) and np.array_equal(u,pp["up"])
                seed=pp["seed"]
            if "proof" in n:
                margin=r.check_leaf(l,u,B,ct,y,T,n["proof"])
                if margin is not None and margin>0:
                    item["regions"].append({"path":path,"status":"LOCAL_PASS","margin":float(margin)})
                    return
                seed=n["proof"]
            if seed is None: seed=proof
            rr=score_choice(l,u,seed,item["origin"],4)
            if rr:
                qp=max(rr,key=lambda x:rank(x[0]))[0]
                item["regions"].append({"path":path,"status":"OPEN","profile":qp})
            else:
                item["regions"].append({"path":path,"status":"UNSCORED"})
        visit((),lo,up,proof)
        report["frontiers"].append(item)
        print("M_FRONTIER",a.job,item["origin"],len(item["regions"]),flush=True)
        save(dest,report)
    report["deadline_reached"]=time.monotonic()>deadline
    save(dest,report)
    print("M_FINAL",a.job,"root",best["class"],"splits",len(report["root_splits"]),
          "frontiers",len(report["frontiers"]),"errors",len(report["errors"]),flush=True)

if __name__=="__main__":
    main()
