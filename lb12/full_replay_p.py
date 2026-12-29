"""Complete-from-root replay of the LB12-N deep certificate.
Recompute all baseline implications and leaves; replay the explicit N ancestor
transcript independently and use its certified bounds only for its five leaves.
No archived job verdict is imported.
"""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"lb04"))
import campaign as c
sys.path.insert(0,str(ROOT/"evidence"/"LB04"))
import refined_replay as r
c.r=r
np=r.np
TARGET="0.3807602"
CHECKS_SHA="65a859689b91ed29c83002851af6b47b475cc38f996ba249d5f82b8e0b7c571b"
TRACE_SHA="861138f8e026f8c0e876ddd64bea5c45cc29ddea5935e282b2498becc8d84f12"
LEAVES={7409,7412,7413,7416,7417}
CHOICES={}
BOUNDS={}
original_read=c.read_input
original_terminal=c.check_terminal

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read_input(args):
    original_read(args)
    folder=ROOT/"priorN"
    meta=json.loads((folder/"summary.json").read_text())
    r.require(Fraction(meta["target"])==Fraction(TARGET) and meta["complete"] and
              meta["counts"]==r.EXPECTED and not meta["unresolved"],"Unexpected N receipt")
    checks,trace=folder/"checks.ndjson",folder/"ancestor_trace.ndjson"
    r.require(digest(checks)==meta["checks_sha256"]==CHECKS_SHA and
              digest(trace)==meta["ancestor_trace_sha256"]==TRACE_SHA,"N evidence hash")
    CHOICES.clear()
    BOUNDS.clear()
    for line in checks.read_text().splitlines():
        row=json.loads(line)
        j=row["job"]
        r.require(j not in CHOICES and row["status"]=="PASS" and
                  Fraction(row["target"])==Fraction(TARGET) and
                  row["choice"] is not None and c.JOBS[j][:2]==("leaf",row["node"]),"Invalid N choice")
        CHOICES[j]=row["choice"]
    r.require(len(CHOICES)==100 and LEAVES.issubset(CHOICES),"Unexpected N candidate set")
    rows=[json.loads(x) for x in trace.read_text().splitlines()]
    tr={q["job"]:q for q in rows}
    r.require(len(tr)==len(rows)==38 and {q["job"] for q in rows if q["kind"]=="leaf"}==LEAVES,"Invalid N path trace")
    parents={child:node for node,children in c.SPLITS.items() for child in children}
    needed=set()
    for j in LEAVES:
        node=c.JOBS[j][1]
        while node not in needed:
            needed.add(node)
            if node==0: break
            node=parents[node]
    stack=[(0,r.vt.root()[2])]
    seen=set()
    while stack:
        node,B=stack.pop()
        for j in c.BY_NODE[node]:
            kind,_,data=c.JOBS[j]
            if kind=="leaf":
                if j in LEAVES:
                    row=tr[j]
                    r.require(row["kind"]=="leaf" and row["node"]==node,"Trace leaf mismatch")
                    BOUNDS[j]=np.maximum(B,data[2]) if node in c.LARGE else B.copy()
                    seen.add(j)
                continue
            row=tr[j]
            r.require(row["kind"]=="imp" and row["node"]==node,"Trace implication mismatch")
            seen.add(j)
            lo,up,_,ct,y,_=data
            goal=r.finite_vector(row["goal"],(121,),"trace goal")
            before=r.finite_vector(row["before"],(121,),"trace before")
            after=r.finite_vector(row["after"],(121,),"trace after")
            r.require((goal>0).all() and (before>0).all() and (after>0).all(),"Trace nonpositive")
            # Enlarging an independently proven bound is safe. Never assume
            # trace before/after to be valid merely because it was recorded.
            B=np.maximum(B,before)
            for sweep in row["rounds"]:
                B,_=r.tighten(lo,up,B,ct,y,c.T[0],sweep["used"],goal,iterations=80)
            B=np.maximum(np.maximum(B,after),1e-30)
        stack.extend((child,B.copy()) for child in c.SPLITS.get(node,()) if child in needed)
    r.require(seen==set(tr) and set(BOUNDS)==LEAVES,"Incomplete transcript coverage")
    print("P_ANCESTOR_TRANSCRIPT",len(seen)-len(LEAVES),"leaves",sorted(BOUNDS),flush=True)

def terminal(j,arrays,incoming):
    if j in BOUNDS:
        incoming=np.minimum(incoming,BOUNDS[j])
    if j in CHOICES:
        lo,up,_,ct,y=arrays
        val=r.check_leaf(lo,up,incoming,ct,y,c.T[0],CHOICES[j])
        if val is not None and np.isfinite(val) and val>0:
            return TARGET,float(val)
    return original_terminal(j,arrays,incoming)

c.read_input=read_input
c.check_terminal=terminal

def main():
    p=argparse.ArgumentParser()
    sub=p.add_subparsers(dest="command",required=True)
    make=sub.add_parser("plan")
    make.add_argument("source")
    make.add_argument("out")
    run=sub.add_parser("replay")
    run.add_argument("source")
    run.add_argument("plan")
    run.add_argument("shard",type=int)
    run.add_argument("out")
    run.add_argument("--workers",type=int,default=4)
    agg=sub.add_parser("aggregate")
    agg.add_argument("artifacts")
    agg.add_argument("out")
    args=p.parse_args()
    if args.command=="plan":
        c.make_plan(args)
        path=Path(args.out).resolve()/"plan.json"
        # load_tree changes cwd; campaign.OUT is the absolute output path.
        path=c.OUT/"plan.json"
        q=json.loads(path.read_text())
        q["n_checks_sha256"]=CHECKS_SHA
        q["n_trace_sha256"]=TRACE_SHA
        path.write_text(json.dumps(q,separators=(",",":"),allow_nan=False)+"\n")
        print("P_PLAN_SHA256",digest(path),flush=True)
        return 0
    if args.command=="replay":
        q=json.loads(Path(args.plan).read_text())
        r.require(q.get("n_checks_sha256")==CHECKS_SHA and q.get("n_trace_sha256")==TRACE_SHA,"Plan source mismatch")
        c.check_partition(args)
        return 0
    q=json.loads((Path(args.artifacts)/"lb04-plan"/"plan.json").read_text())
    r.require(q.get("n_checks_sha256")==CHECKS_SHA and q.get("n_trace_sha256")==TRACE_SHA,"Plan source mismatch")
    result=c.aggregate(args)
    summary_path=Path(args.out)/"summary.json"
    summary=json.loads(summary_path.read_text())
    summary["n_checks_sha256"]=CHECKS_SHA
    summary["n_trace_sha256"]=TRACE_SHA
    summary["scope"]="full new root-to-leaf replay, no archived verdicts"
    summary["complete"]=result==TARGET
    summary_path.write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    return 0 if result==TARGET else 1

if __name__=="__main__":
    raise SystemExit(main())
