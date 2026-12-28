"""Uncached C1b replay at 0.3807601 with explicit multiplier corrections to Bal2026f."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
from multiprocessing import Pool

TARGETS = ("0.3807601",)
SHARDS = 16
EXPECTED = {"imp": 29733, "leaf": 19980, "spl": 19979, "big": 441}
EXPECTED_CHECKS = {"leaf": 19980, "imp": 27559}
UPSTREAM = "6a0bf74d79830d0b9ed72b30482403d09d63932c"
def check(condition, message):
    if not condition:
        raise RuntimeError(message)

import base64
import zlib
from math import fsum

def unpack(choice):
    if not choice:
        return None
    vec = np.frombuffer(zlib.decompress(base64.b64decode(choice,validate=True)), dtype="<i2")
    check(vec.shape == (480,), "lambda corrections require exactly 480 cells")
    return vec.astype(float) * 1e-7

def make_prep(original):
    def prepare(y, option=0.0):
        if not isinstance(option, list):
            return original(y, option)
        dl, dm, binary = option[:3]
        vec = y.copy()
        vec[-2:] += float(dm) * 1e-6
        if len(option) == 5:
            vec[337:385] = np.array(option[4], dtype=float)
        check(np.isfinite(vec).all(), "non-finite multipliers")
        p = original(vec, float(dl)*1e-6)
        if len(option) == 3 and not binary:
            return p
        ka, lam, sm, ta, ks, mu, d, _, _, _ = p
        delta = unpack(binary) if binary else np.asarray(option[3], dtype=float)
        check(delta.shape == (480,) and np.isfinite(delta).all(), "invalid lambda vector")
        lam = np.maximum(lam+delta, 1e-7)
        check(np.isfinite(lam).all() and (lam>0).all(), "invalid lambda")
        g = 1.0/lam
        M = np.array([fsum(g*vt.v.J[k]) for k in range(241)])
        return ka,lam,sm,ta,ks,mu,d,g,M,4*vt.v.u*M[0]
    return prepare

def verify_one(task):
    idx, (kind, node, arrays) = task
    target = TARGETS[0]
    threshold = float(np.nextafter(float(target), np.inf))
    try:
        options = PATCHES.get(idx, [])
        if kind == "leaf":
            if isinstance(options, dict):
                l,u,B,ct,y = arrays
                smaller = B * float(options["factor"])
                check(np.isfinite(smaller).all() and (smaller>0).all() and (smaller<=B).all(), "invalid tightening")
                vt.DL = tuple(options["before"])
                check(vt.improve(l,u,B,ct,y,smaller,threshold), "local tightening failed")
                arrays = (l,u,smaller,ct,y)
                options = options["after"]
            margin, ok, _, _ = vt.v.leaf(*arrays, threshold, DL=(options or [0.0]) + [0.0, 5e-7, 2e-6, 6e-6, 1.5e-5, 4e-5])
            if ok and math.isfinite(margin) and margin > 0:
                return [idx,kind,node,target,float(margin)]
        else:
            check(options, "missing tightening multipliers")
            vt.DL = tuple(options)
            if vt.improve(*arrays,threshold):
                return [idx,kind,node,target,0.0]
            vt.DL = tuple(options) + (1e-5,2e-5,5e-5,1e-4,3e-4,1e-3,3e-3,1e-2)
            if vt.improve(*arrays,threshold):
                return [idx,kind,node,target,0.0]
            # If numerical details differ, also permit Bal's standard shifts.
            vt.DL = tuple(options) + ORIGINAL_SHIFTS
            if vt.improve(*arrays,threshold):
                return [idx,kind,node,target,0.0,"extended"]
    except Exception as exc:
        return [idx,kind,node,None,None,repr(exc)]
    return [idx,kind,node,None,None]

def run(source, shard, out, workers):
    global np, vt, PATCHES, ORIGINAL_SHIFTS
    import numpy as np
    import importlib
    source = source.resolve()
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    os.chdir(source / "verify")
    sys.path.insert(0, str(source / "verify"))
    vt = importlib.import_module("ver1t")
    ORIGINAL_SHIFTS = vt.DL
    vt.v.prep = make_prep(vt.v.prep)
    raw = Path(__file__).resolve().with_name("multipliers.b64").read_text()
    data = json.loads(zlib.decompress(base64.b64decode(raw)))
    PATCHES = {int(j): choices for j, choices in data}
    check(len(PATCHES) == len(data), "duplicate job index")
    E = vt.load(str(source / "tree"))
    counts = {k: len(v) for k, v in E.items()}
    check(counts == EXPECTED, f"Unexpected records: {counts}")
    leaves = {int(x["id"]) for x in E["leaf"]}
    splits = {int(x["id"]) for x in E["spl"]}
    both = leaves | splits
    check(len(leaves) == EXPECTED["leaf"] and len(splits) == EXPECTED["spl"] and not leaves & splits, "Ambiguous terminal nodes")
    check(all(int(x["id"]) in both for x in E["imp"]), "Improvement outside tree")
    big = [int(x["id"]) for x in E["big"]]
    check(len(set(big)) == len(big) and set(big) <= leaves, "Invalid larger boxes")
    for records in E.values():
        for record in records:
            for value in record.values():
                check(bool(np.all(np.isfinite(value))), "Nonfinite input")
    jobs, opened, bad = vt.cover(E, *vt.root())
    check(not opened and not bad, f"Coverage errors: {opened[:5]} / {bad[:5]}")
    totals = {k: sum(j[0] == k for j in jobs) for k in EXPECTED_CHECKS}
    check(totals == EXPECTED_CHECKS, f"Unexpected checks: {totals}")
    check({j[1] for j in jobs if j[0]=="leaf"} == leaves, "Missing leaves")
    # All workers independently reconstruct the same ordered job list.
    h = hashlib.sha256()
    for kind, node, arrays in jobs:
        h.update(f"{kind}:{node}:".encode())
        for arr in arrays:
            a = np.ascontiguousarray(arr)
            h.update(f"{a.dtype.str}:{a.shape}:".encode())
            h.update(a.tobytes())
    check(h.hexdigest()=="59758d53db57d5336f4e7396e955e30ccdcc74fff292538107478e08588f2e79", "unexpected input tree or job order")
    check(all(0 <= i < len(jobs) for i in PATCHES), "unknown job index")
    h.update(raw.encode())
    fingerprint = h.hexdigest()
    tasks = [(i, j) for i,j in enumerate(jobs) if i % SHARDS == shard]
    meta = dict(upstream=UPSTREAM, targets=TARGETS, shard=shard, shards=SHARDS,
                fingerprint=fingerprint, checks=totals, records=counts,
                planned=len(tasks), numpy=np.__version__)
    (out / "meta.json").write_text(json.dumps(meta, sort_keys=True, indent=2)+"\n")
    print(json.dumps(meta, sort_keys=True), flush=True)
    failed = completed = 0
    with (out / "results.ndjson").open("w", buffering=1) as f, Pool(workers) as p:
        for result in p.imap_unordered(verify_one, tasks, chunksize=1):
            f.write(json.dumps(result, allow_nan=False)+"\n")
            completed += 1
            failed += result[3] is None
            if result[3] != TARGETS[0]:
                print("FAILED", result, flush=True)
            if completed % 100 == 0:
                print(f"shard {shard}: {completed}/{len(tasks)}, failures={failed}", flush=True)
    check(completed == len(tasks), "Incomplete shard")
    print(f"SHARD COMPLETE {shard}: {completed} checks, {failed} failures", flush=True)
    if failed:
        sys.exit(1)

def aggregate(root):
    metas = {}
    rows = {}
    fingerprints = set()
    for path in sorted(root.rglob("meta.json")):
        meta = json.loads(path.read_text())
        s = meta["shard"]
        check(0 <= s < SHARDS and s not in metas, f"Duplicate or invalid shard {s}")
        check(meta["upstream"] == UPSTREAM and meta["targets"] == list(TARGETS) and meta["shards"] == SHARDS, "Inconsistent campaign")
        check(meta["checks"] == EXPECTED_CHECKS and meta["records"] == EXPECTED, "Inconsistent coverage")
        fingerprints.add(meta["fingerprint"])
        metas[s] = meta
        p = path.parent / "results.ndjson"
        count = 0
        if p.exists():
            for line in p.read_text().splitlines():
                r = json.loads(line)
                idx, kind, node, t, margin = r[:5]
                check(isinstance(idx, int) and 0 <= idx < sum(EXPECTED_CHECKS.values()) and idx % SHARDS == s and idx not in rows, "Missing/duplicate/wrong-shard check ID")
                check(kind in EXPECTED_CHECKS and (t is None or t in TARGETS), "Invalid result")
                check(t is None or kind != "leaf" or (math.isfinite(margin) and margin > 0), "Invalid leaf margin")
                rows[idx] = r
                count += 1
        print(f"shard {s}: {count}/{meta['planned']}")
    total = sum(EXPECTED_CHECKS.values())
    observed = {k: sum(r[1] == k for r in rows.values()) for k in EXPECTED_CHECKS}
    complete = len(metas)==SHARDS and len(fingerprints)==1 and len(rows)==total and observed==EXPECTED_CHECKS
    if complete:
        order = hashlib.sha256()
        for idx in range(total):
            _, kind, node = rows[idx][:3]
            order.update(f"{idx}:{kind}:{node}\n".encode())
        check(order.hexdigest()=="bcdbc2bc71f0dbb904387770aa1ffc42fe451590f9327661ff8b35599a5fbc14", "job identity mismatch")
    best = None
    hits = {}
    for i,t in enumerate(TARGETS):
        hits[t] = sum(r[3] in TARGETS[:i+1] for r in rows.values())
        if complete and hits[t]==total and best is None:
            best = t
    summary = dict(complete=complete, observed=observed, expected=EXPECTED_CHECKS,
                   passed=hits, strongest_replayed_threshold=best, upstream=UPSTREAM)
    summary["failed_indices"] = sorted(j for j,row in rows.items() if row[3] is None)
    summary["extended_indices"] = sorted(j for j,row in rows.items() if row[-1]=="extended")
    summary["fingerprints"] = sorted(fingerprints)
    if best:
        summary["smallest_leaf_margin_row"] = min((row for row in rows.values() if row[1]=="leaf"),key=lambda x:x[4])
    print(json.dumps(summary, indent=2, sort_keys=True))
    Path("lb03-summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True)+"\n")
    check(complete, "INCOMPLETE: no global claim")
    check(best is not None, "Threshold replay did not pass")
    print("ALL PARTITIONED CHECKS PASSED AT", best)

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="mode", required=True)
    r = sub.add_parser("run")
    r.add_argument("source", type=Path)
    r.add_argument("shard", type=int, choices=range(SHARDS))
    r.add_argument("out", type=Path)
    r.add_argument("--workers", type=int, default=4)
    a = sub.add_parser("aggregate")
    a.add_argument("root", type=Path)
    args = p.parse_args()
    if args.mode == "run":
        run(args.source, args.shard, args.out, args.workers)
    else:
        aggregate(args.root)
