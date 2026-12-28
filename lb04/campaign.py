"""Reproduce both fixed-target sweeps of the pinned C1b split tree.

The input contains explicit multiplier choices, never numerical search
code. An intermediate bound is propagated only after the upstream
quadratic improvement inequality has certified it.
"""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
from multiprocessing import Pool
import sys

import replay as r
from replay import np

TARGETS=("0.3807602","0.38076014")
SHARDS=16
FRONTIER_COUNT=632
JOBS=()
BY_NODE={}
SPLITS={}
LARGE=set()
SIZES={}
OLD={}
OVERLAY={}
T=()
OUT=Path(".")
BASE_SHA=""
OVERLAY_SHA=""


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_input(args):
    global JOBS,BY_NODE,SPLITS,LARGE,T,OLD,OVERLAY,BASE_SHA,OVERLAY_SHA,OUT
    OUT=Path(args.out).resolve()
    OUT.mkdir(parents=True,exist_ok=True)
    root=Path(__file__).resolve().parent.parent
    old_path=root/"lb03"/"multipliers.b64"
    overlay_path=root/"lb04"/"candidates.b64"
    OLD,BASE_SHA=r.load_patches(old_path)
    r.require(BASE_SHA=="9f882fbcfae1edd5e269f5c7756566e65df8f7038759eb6e5b7b2a717aabbd06","Changed base multipliers")
    OVERLAY,OVERLAY_SHA=r.load_patches(overlay_path)
    T=tuple(r.threshold(t) for t in TARGETS)
    E,JOBS=r.load_tree(args.source,use_ldl=True,fast_gram=True)
    BY_NODE=defaultdict(list)
    for j,(kind,node,_) in enumerate(JOBS):
        BY_NODE[node].append(j)
    SPLITS={int(row["id"]):(int(row["a"]),int(row["b"])) for row in E["spl"]}
    LARGE={int(row["id"]) for row in E["big"]}
    nodes=[]
    stack=[0]
    while stack:
        node=stack.pop()
        nodes.append(node)
        stack.extend(SPLITS.get(node,()))
    r.require(len(nodes)==len(set(nodes))==r.RECORDS["spl"]+r.RECORDS["leaf"],"Invalid node coverage")
    for node in reversed(nodes):
        SIZES[node]=len(BY_NODE[node])+sum(SIZES[x] for x in SPLITS.get(node,()))
    r.require(SIZES[0]==sum(r.EXPECTED.values()),"Invalid tree size")


def check_terminal(j,arrays,incoming):
    lo,up,original,ct,y=arrays
    old=OLD.get(j,[])
    possibilities=OVERLAY.get(j,[])+[old]
    # One union of ordinary multiplier options avoids repeating the
    # defaults every time a different atomic certificate is tried.
    atomics=[]
    structured=[]
    for option in possibilities:
        if isinstance(option,list):
            atomics.extend(x for x in option if x not in atomics)
        else:
            structured.append(option)
    for threshold,text in zip(T,TARGETS):
        best=r.check_leaf(lo,up,incoming,ct,y,threshold,atomics)
        if best is not None:
            return text,float(best)
        for option in structured:
            value=r.check_leaf(lo,up,incoming,ct,y,threshold,option)
            if value is not None:
                return text,float(value)
    return None,None


def check_node(node,B):
    rows=[]
    for j in BY_NODE[node]:
        kind,_,arrays=JOBS[j]
        lo,up,original,ct,y,*extra=arrays
        if kind=="leaf":
            incoming=np.maximum(B,original) if node in LARGE else B
            best,margin=check_terminal(j,arrays,incoming)
            row=[j,kind,node,best,margin]
            if best!=TARGETS[0]:
                row.append(incoming.tolist())
            rows.append(row)
            continue
        desired=np.minimum(B,extra[0])
        if not (B<=desired).all():
            options=list(OVERLAY.get(j,OLD[j]))
            certified,_=r.tighten(lo,up,B,ct,y,T[0],options,desired,iterations=32)
            if not (certified<=desired).all():
                additional=r.IMP_SHIFTS+[1e-5,2e-5,5e-5,1e-4]
                certified,_=r.tighten(lo,up,certified,ct,y,T[0],additional,desired,iterations=25)
            B=np.minimum(B,np.maximum(desired,certified))
        rows.append([j,kind,node,TARGETS[0],0.])
    return B,rows


def make_plan(args):
    read_input(args)
    work=[(0,r.vt.root()[2])]
    prefix=OUT/"prefix.ndjson"
    with prefix.open("w",buffering=1) as f:
        while len(work)<FRONTIER_COUNT:
            node,B=max(work,key=lambda pair:SIZES[pair[0]] if pair[0] in SPLITS else -1)
            if node not in SPLITS:
                break
            work=[pair for pair in work if pair[0]!=node]
            B,rows=check_node(node,B)
            for row in rows:
                f.write(json.dumps(row,allow_nan=False,separators=(",",":"))+"\n")
            work.extend((child,B) for child in SPLITS[node])
    bins=[[] for _ in range(SHARDS)]
    sizes=[0]*SHARDS
    for node,B in sorted(work,key=lambda pair:(-SIZES[pair[0]],pair[0])):
        k=min(range(SHARDS),key=sizes.__getitem__)
        bins[k].append([node,B.tolist()])
        sizes[k]+=SIZES[node]
    plan={"targets":TARGETS,"order_sha256":r.ORDER_SHA256,"input_sha256":r.INPUT_SHA256,
          "base_sha256":BASE_SHA,"overlay_sha256":OVERLAY_SHA,
          "prefix_sha256":digest(prefix),"sizes":sizes,"frontier":bins}
    path=OUT/"plan.json"
    path.write_text(json.dumps(plan,separators=(",",":"),allow_nan=False)+"\n")
    print("PLAN",sizes,"PREFIX",sum(r.EXPECTED.values())-sum(sizes),"SHA256",digest(path),flush=True)


def walk(initial):
    root,starting=initial
    stack=[(root,np.array(starting,dtype=float))]
    output=[]
    while stack:
        node,B=stack.pop()
        certified,rows=check_node(node,B)
        output.extend(rows)
        stack.extend((child,certified) for child in SPLITS.get(node,()))
    r.require(len(output)==SIZES[root],"Incomplete subtree")
    return output


def check_partition(args):
    plan_path=Path(args.plan).resolve()
    read_input(args)
    plan=json.loads(plan_path.read_text())
    r.require(plan["base_sha256"]==BASE_SHA and plan["overlay_sha256"]==OVERLAY_SHA and plan["order_sha256"]==r.ORDER_SHA256 and plan["targets"]==list(TARGETS),"Plan does not match inputs")
    r.require(0<=args.shard<SHARDS,"Invalid partition")
    tasks=plan["frontier"][args.shard]
    c=Counter()
    count=0
    with (OUT/"checks.ndjson").open("w",buffering=1) as f,Pool(args.workers) as pool:
        for rows in pool.imap_unordered(walk,tasks,chunksize=1):
            for row in rows:
                f.write(json.dumps(row,separators=(",",":"),allow_nan=False)+"\n")
                c[row[3]]+=1
                if row[3] is None:
                    print("OPEN",row[0],row[2],flush=True)
            count+=len(rows)
            print("PART",args.shard,count,"/",plan["sizes"][args.shard],dict(c),flush=True)
    r.require(count==plan["sizes"][args.shard],"Incomplete partition")
    stamp={"shard":args.shard,"plan_sha256":digest(plan_path),"rows":count,
           "results_sha256":digest(OUT/"checks.ndjson")}
    (OUT/"meta.json").write_text(json.dumps(stamp,sort_keys=True)+"\n")


def aggregate(args):
    artifacts=Path(args.artifacts)
    supplied=artifacts/"lb04-plan"
    path=supplied/"plan.json"
    plan=json.loads(path.read_text())
    r.require(plan["targets"]==list(TARGETS) and plan["order_sha256"]==r.ORDER_SHA256,"Wrong target or tree")
    expected_digest=digest(path)
    prefix=supplied/"prefix.ndjson"
    r.require(digest(prefix)==plan["prefix_sha256"],"Wrong prefix")
    rows={}
    counts=Counter()
    def take(file,shard):
        prior=len(rows)
        for line in file.read_text().splitlines():
            idx,kind,node,status,margin,*extra=json.loads(line)
            r.require(type(idx)==int and 0<=idx<47539 and idx not in rows,"Duplicate or invalid job identifier")
            r.require(kind in r.EXPECTED and status in (None,*TARGETS),"Invalid row")
            if kind=="imp":
                r.require(status==TARGETS[0] and margin==0.,"Invalid intermediate proof result")
            elif status is not None:
                r.require(isinstance(margin,(int,float)) and r.math.isfinite(margin) and margin>0.,"Invalid leaf margin")
            rows[idx]=[idx,kind,node,status,margin,*extra]
            counts[kind]+=1
        return len(rows)-prior
    take(prefix,None)
    for shard in range(SHARDS):
        directory=artifacts/f"lb04-case-{shard}"
        meta=json.loads((directory/"meta.json").read_text())
        p=directory/"checks.ndjson"
        r.require(meta=={"shard":shard,"plan_sha256":expected_digest,"rows":plan["sizes"][shard],
                         "results_sha256":digest(p)},"Mismatched partition metadata")
        r.require(take(p,shard)==plan["sizes"][shard],"Wrong number of archived checks")
    r.require(counts==r.EXPECTED and set(rows)==set(range(47539)),"Incomplete tree coverage")
    order=hashlib.sha256()
    for j in range(47539):
        _,k,n,*_=rows[j]
        order.update(f"{j}:{k}:{n}\n".encode())
    r.require(order.hexdigest()==r.ORDER_SHA256,"Tree job identity mismatch")
    excluded=[row for row in rows.values() if row[1]=="leaf"]
    hits={target:sum(row[3] in TARGETS[:i+1] for row in excluded) for i,target in enumerate(TARGETS)}
    strongest=next((target for target,passed in hits.items() if passed==r.EXPECTED["leaf"]),None)
    incomplete={target:sorted(row[0] for row in excluded if row[3] not in TARGETS[:i+1]) for i,target in enumerate(TARGETS)}
    data={"checks":dict(counts),"targets":TARGETS,"leaf_successes":hits,"best_complete_threshold":strongest,
          "unresolved_leaf_indices":incomplete,"plan_sha256":expected_digest}
    out=Path(args.out)
    out.mkdir(parents=True,exist_ok=True)
    (out/"summary.json").write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")
    with (out/"pending.ndjson").open("w") as file:
        for row in sorted(excluded):
            if row[3]!=TARGETS[0]:
                file.write(json.dumps(row,separators=(",",":"),allow_nan=False)+"\n")
    print(json.dumps(data,sort_keys=True),flush=True)
    return strongest


if __name__=="__main__":
    p=argparse.ArgumentParser()
    subs=p.add_subparsers(dest="command",required=True)
    make=subs.add_parser("plan")
    make.add_argument("source")
    make.add_argument("out")
    run=subs.add_parser("replay")
    run.add_argument("source")
    run.add_argument("plan")
    run.add_argument("shard",type=int)
    run.add_argument("out")
    run.add_argument("--workers",type=int,default=4)
    ag=subs.add_parser("aggregate")
    ag.add_argument("artifacts")
    ag.add_argument("out")
    args=p.parse_args()
    if args.command=="plan":
        make_plan(args)
    elif args.command=="replay":
        check_partition(args)
    else:
        raise SystemExit(0 if aggregate(args) is not None else 1)
