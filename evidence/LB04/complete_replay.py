"""Merge the pinned LB04 CI partitions with rigorous terminal rechecks."""
import argparse
from collections import Counter
import hashlib
import json
from multiprocessing import Pool
from pathlib import Path
import sys
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"lb04"))
import refined_replay as replay
from refined_replay import np

RUN_ID=52201577316
PRIOR_TARGETS=("0.3807602","0.38076014")
CHECK_TARGETS=("0.3807602","0.380760151","0.38076014")
SHARDS=16
JOBS=()
REPAIR={}
EXTRA={}
BASE={}
THRESHOLDS=()


def bytes_from(path,entry):
    if path.is_dir():
        return (path/entry).read_bytes()
    with ZipFile(path) as archive:
        return archive.read(entry)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def require(ok,message):
    if not ok:
        raise ValueError(message)


def locate(path,name):
    zipped=path/(name+".zip")
    return zipped if zipped.is_file() else path/name


def recheck(job):
    index,_,node,best,margin,B_data=job
    kind,n,arrays=JOBS[index]
    require(kind=="leaf" and n==node,"Expected a terminal job")
    lo,up,_,ct,y=arrays
    B=replay.finite_vector(B_data,(121,),"verified incoming odd bound")
    require((B>0.).all(),"Invalid incoming odd bound")
    options=list(REPAIR.get(index,[]))+list(EXTRA.get(index,[]))+[BASE.get(index,[])]
    for name,T in zip(CHECK_TARGETS,THRESHOLDS):
        if name==best:
            return index,best,margin
        for option in options:
            value=replay.check_leaf(lo,up,B,ct,y,T,option)
            if value is not None:
                return index,name,float(value)
    return index,best,margin


def validate(path):
    plan_archive=locate(path,"lb04-plan")
    plan_raw=bytes_from(plan_archive,"plan.json")
    plan=json.loads(plan_raw)
    dig=sha(plan_raw)
    require(plan["order_sha256"]==replay.ORDER_SHA256 and plan["input_sha256"]==replay.INPUT_SHA256,"Wrong pinned tree")
    require(plan["targets"]==list(PRIOR_TARGETS),"Wrong targets")
    raws=[]
    prefix=bytes_from(plan_archive,"prefix.ndjson")
    require(sha(prefix)==plan["prefix_sha256"],"Invalid checked-prefix digest")
    raws.append(prefix)
    signatures={}
    for shard in range(SHARDS):
        arc=locate(path,f"lb04-case-{shard}")
        meta=bytes_from(arc,"meta.json")
        stamp=json.loads(meta)
        results=bytes_from(arc,"checks.ndjson")
        require(stamp=={"shard":shard,"plan_sha256":dig,"rows":plan["sizes"][shard],"results_sha256":sha(results)},"Inconsistent shard receipt")
        require(len(results.splitlines())==stamp["rows"],"Incorrect partition size")
        signatures[shard]={"metadata_sha256":sha(meta),"results_sha256":sha(results)}
        raws.append(results)
    rows={}
    for raw in raws:
        for line in raw.splitlines():
            row=json.loads(line)
            index,kind,node,best,margin=row[:5]
            require(type(index)==int and 0<=index<len(JOBS) and index not in rows,"Invalid or duplicate index")
            require((kind,node)==JOBS[index][:2],"Certificate order mismatch")
            require(best in (None,*PRIOR_TARGETS),"Invalid claimed threshold")
            if kind=="imp":
                require(best==PRIOR_TARGETS[0] and margin==0.,"Unverified tightening")
            elif best is not None:
                require(isinstance(margin,(int,float)) and np.isfinite(margin) and margin>0.,"No positive leaf margin")
            if kind=="leaf" and best!=PRIOR_TARGETS[0]:
                require(len(row)==6,"Missing verified incoming odd bound")
            rows[index]=row
    require(set(rows)==set(range(len(JOBS))),"Incomplete coverage")
    return rows,dig,signatures


def main():
    global JOBS,REPAIR,EXTRA,BASE,THRESHOLDS
    parser=argparse.ArgumentParser()
    parser.add_argument("source")
    parser.add_argument("archives")
    parser.add_argument("output")
    parser.add_argument("--repair")
    parser.add_argument("--workers",type=int,default=4)
    args=parser.parse_args()
    src,archives,out=(Path(p).resolve() for p in (args.source,args.archives,args.output))
    out.mkdir(parents=True,exist_ok=True)
    if args.repair:
        repair=Path(args.repair).resolve()
        REPAIR,repair_sha=replay.load_patches(repair)
    else:
        repair_sha=None
    EXTRA,extra_sha=replay.load_patches(ROOT/"lb04"/"candidates.b64")
    BASE,base_sha=replay.load_patches(ROOT/"lb03"/"multipliers.b64")
    THRESHOLDS=tuple(replay.threshold(t) for t in CHECK_TARGETS)
    _,JOBS=replay.load_tree(src)
    rows,plan_sha,signatures=validate(archives)
    tests=[row for row in rows.values() if row[1]=="leaf" and row[3]!=PRIOR_TARGETS[0]]
    proposed=set(row[0] for row in tests)
    improved=[]
    untouched=[]
    with Pool(args.workers) as pool:
        for j,best,margin in pool.imap_unordered(recheck,tests,chunksize=1):
            if best!=rows[j][3]:
                rows[j][3:5]=[best,margin]
                improved.append(j)
            else:
                untouched.append(j)
            print("RECHECK",j,best,margin,flush=True)
    leaves=[r for r in rows.values() if r[1]=="leaf"]
    threshold_counts={t:sum(r[3] in CHECK_TARGETS[:i+1] for r in leaves) for i,t in enumerate(CHECK_TARGETS)}
    best=next((t for t,n in threshold_counts.items() if n==len(leaves)),None)
    unresolved={t:sorted(r[0] for r in leaves if r[3] not in CHECK_TARGETS[:i+1]) for i,t in enumerate(CHECK_TARGETS)}
    data={"source_run_id":RUN_ID,"targets":CHECK_TARGETS,"best_complete_threshold":best,
          "counts":dict(Counter(r[1] for r in rows.values())),"leaf_threshold_counts":threshold_counts,
          "tried_supplements":sorted(proposed),"improved":sorted(improved),
          "still_open":unresolved,"plan_sha256":plan_sha,"partition_digests":signatures,
          "base_sha256":base_sha,"overlay_sha256":extra_sha,"supplements_sha256":repair_sha}
    (out/"summary.json").write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")
    print(json.dumps({k:v for k,v in data.items() if k!="partition_digests"},sort_keys=True),flush=True)
    return 0 if best else 1


if __name__=="__main__":
    raise SystemExit(main())
