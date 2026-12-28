"""Complete LB03 from its pinned Actions shards and repeat any missing checks."""
import argparse
import base64
from collections import Counter
import hashlib
import importlib
import json
import math
import os
from pathlib import Path
from multiprocessing import Pool
import sys
from zipfile import ZipFile
import zlib

import numpy as np
import replay as checker

TARGET="0.3807601"
FROZEN_SHA256="9f882fbcfae1edd5e269f5c7756566e65df8f7038759eb6e5b7b2a717aabbd06"
RUN_ID=52197279941
SUPPLEMENTAL_SHIFTS=(1e-6, 3e-6, 4e-6, 8e-6, 1e-5, -5e-7, -1e-6, -2e-6, -3e-6, -5e-6, -1e-5)


def check(condition,message):
    if not condition:
        raise ValueError(message)


def load(source):
    source=Path(source).resolve()
    os.chdir(source/"verify")
    sys.path.insert(0,str(source/"verify"))
    vt=importlib.import_module("ver1t")
    checker.np=np
    checker.vt=vt
    checker.ORIGINAL_SHIFTS=vt.DL
    vt.v.prep=checker.make_prep(vt.v.prep)

    # Any positive cell weight is allowed under the same two quadratic
    # inequalities. Adding shifts repeats the same rigorous checker.
    original_leaf=vt.v.leaf
    def leaf(*args,DL):
        return original_leaf(*args,DL=tuple(DL)+SUPPLEMENTAL_SHIFTS)
    vt.v.leaf=leaf

    path=Path(__file__).resolve().with_name("multipliers.b64")
    raw=path.read_bytes()
    check(hashlib.sha256(raw).hexdigest()==FROZEN_SHA256,"Unrecognized LB03 data")
    pairs=json.loads(zlib.decompress(base64.b64decode(raw)))
    checker.PATCHES=dict(pairs)
    check(len(checker.PATCHES)==len(pairs),"Duplicate multiplier selector")
    E=vt.load(str(source/"tree"))
    check({k:len(es) for k,es in E.items()}==checker.EXPECTED,"Incorrect input counts")
    for records in E.values():
        check(all(np.isfinite(val).all() for row in records for val in row.values()),"Nonfinite upstream record")
    jobs,open_nodes,bad=vt.cover(E,*vt.root())
    check(not open_nodes and not bad,"Incomplete upstream coverage")
    check(Counter(k for k,_,_ in jobs)==checker.EXPECTED_CHECKS,"Incorrect number of checks")
    h=hashlib.sha256()
    for kind,node,arrays in jobs:
        h.update(f"{kind}:{node}:".encode())
        for arr in arrays:
            a=np.ascontiguousarray(arr)
            h.update(f"{a.dtype.str}:{a.shape}:".encode())
            h.update(a.tobytes())
    check(h.hexdigest()=="59758d53db57d5336f4e7396e955e30ccdcc74fff292538107478e08588f2e79","Unexpected data/order")
    h.update(raw)
    return jobs,h.hexdigest()


def read_shard(path):
    if path.is_dir():
        return ((path/"meta.json").read_bytes(),(path/"results.ndjson").read_bytes())
    with ZipFile(path) as archive:
        return archive.read("meta.json"),archive.read("results.ndjson")


def validate(rows,jobs,shard,rows_seen):
    count=0
    for line in rows.splitlines():
        row=json.loads(line)
        idx,kind,node,status,margin=row[:5]
        check(type(idx)==int and 0<=idx<len(jobs) and idx%16==shard and idx not in rows_seen,"Invalid check identifier")
        check((kind,node)==jobs[idx][:2],"Row does not match the tree")
        check(status in (None,TARGET),"Unexpected target")
        if status is not None:
            check(isinstance(margin,(int,float)) and math.isfinite(margin) and (margin>0. if kind=="leaf" else margin==0.),"Invalid accepted margin")
        yield row
        count+=1
    check(count==len(range(shard,len(jobs),16)),"Incomplete archived partition")


def complete(source,evidence,out,workers):
    jobs,fingerprint=load(source)
    rows={}
    artifacts={}
    archives=sorted(list(evidence.glob("lb03-shard-*.zip"))+[x for x in evidence.glob("lb03-shard-*") if x.is_dir()])
    for path in archives:
        raw_meta,raw_rows=read_shard(path)
        meta=json.loads(raw_meta)
        shard=meta["shard"]
        check(type(shard)==int and 0<=shard<16 and shard not in artifacts,"Duplicate or unknown partition")
        check(meta["fingerprint"]==fingerprint and meta["targets"]==[TARGET] and meta["shards"]==16,"Wrong partition campaign")
        check(meta["upstream"]==checker.UPSTREAM and meta["checks"]==checker.EXPECTED_CHECKS and meta["records"]==checker.EXPECTED,"Wrong tree metadata")
        check(meta["planned"]==len(range(shard,len(jobs),16)),"Incorrect partition size")
        for row in validate(raw_rows,jobs,shard,rows):
            rows[row[0]]=row
        artifacts[shard]={"meta_sha256":hashlib.sha256(raw_meta).hexdigest(),
                          "results_sha256":hashlib.sha256(raw_rows).hexdigest(),
                          "numpy":meta["numpy"]}
    missing=[i for i in range(len(jobs)) if i not in rows]
    repairs=sorted(i for i,row in rows.items() if row[3] is None)
    print("ARCHIVED",len(rows),"MISSING",len(missing),"REPEATING",repairs,flush=True)
    check(not missing,"Waiting for all 16 archived partitions")
    confirmed=set()
    with Pool(workers) as pool:
        for row in pool.imap_unordered(checker.verify_one,[(i,jobs[i]) for i in repairs]):
            print("RECHECK",row,flush=True)
            if row[3]==TARGET:
                confirmed.add(row[0])
                rows[row[0]]=row
    passed=Counter(row[1] for row in rows.values() if row[3]==TARGET)
    unresolved=sorted(set(repairs)-confirmed)
    summary={"target_decimal":TARGET,"strict":True,"source_run_id":RUN_ID,
             "upstream_commit":checker.UPSTREAM,"fingerprint":fingerprint,
             "candidate_sha256":FROZEN_SHA256,"source_partitions":artifacts,
             "passed":dict(passed),"checks":len(rows),"rechecked":repairs,
             "resolved":sorted(confirmed),"unresolved":unresolved,"numpy_recheck":np.__version__,
             "complete":passed==checker.EXPECTED_CHECKS}
    if summary["complete"]:
        summary["minimum_leaf_margin"]=min((row for row in rows.values() if row[1]=="leaf"),key=lambda row:row[4])
    out.mkdir(parents=True,exist_ok=True)
    (out/"summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    with (out/"checks.ndjson").open("w") as file:
        for i in sorted(rows):
            file.write(json.dumps(rows[i],separators=(",",":"),allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in summary.items() if k!="source_partitions"},sort_keys=True),flush=True)
    return summary["complete"]


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("source",type=Path)
    p.add_argument("evidence",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--workers",type=int,default=4)
    args=p.parse_args()
    raise SystemExit(0 if complete(args.source.resolve(),args.evidence.resolve(),args.out.resolve(),args.workers) else 1)
