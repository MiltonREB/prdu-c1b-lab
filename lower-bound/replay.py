"""Partitioned, uncached replay of Bal2026f using the upstream Python checker."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
from multiprocessing import Pool

TARGETS = ("0.380760001", "0.3807600001", "0.38076000001", "0.38076")
SHARDS = 16
EXPECTED = {"imp": 29733, "leaf": 19980, "spl": 19979, "big": 441}
EXPECTED_CHECKS = {"leaf": 19980, "imp": 27559}
UPSTREAM = "6a0bf74d79830d0b9ed72b30482403d09d63932c"
def check(condition, message):
    if not condition:
        raise RuntimeError(message)

def verify_one(task):
    idx, (kind, node, arrays) = task
    for target in TARGETS:
        try:
            threshold = float(np.nextafter(float(target), np.inf))
            _, _, ok, margin = vt.job((kind, node, arrays, threshold))
            if bool(ok) and (kind != "leaf" or (math.isfinite(margin) and margin > 0)):
                return [idx, kind, node, target, float(margin)]
        except Exception as exc:
            return [idx, kind, node, None, None, repr(exc)]
    return [idx, kind, node, None, None]

def run(source, shard, out, workers):
    global np, vt
    import numpy as np
    import importlib
    source = source.resolve()
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    os.chdir(source / "verify")
    sys.path.insert(0, str(source / "verify"))
    vt = importlib.import_module("ver1t")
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
                print("FALLBACK", result, flush=True)
            if completed % 100 == 0:
                print(f"shard {shard}: {completed}/{len(tasks)}, baseline failures={failed}", flush=True)
    check(completed == len(tasks), "Incomplete shard")
    print(f"SHARD COMPLETE {shard}: {completed} checks, {failed} baseline failures", flush=True)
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
    best = None
    hits = {}
    for i,t in enumerate(TARGETS):
        hits[t] = sum(r[3] in TARGETS[:i+1] for r in rows.values())
        if complete and hits[t]==total and best is None:
            best = t
    summary = dict(complete=complete, observed=observed, expected=EXPECTED_CHECKS,
                   passed=hits, strongest_replayed_threshold=best, upstream=UPSTREAM)
    print(json.dumps(summary, indent=2, sort_keys=True))
    Path("lb-summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True)+"\n")
    check(complete, "INCOMPLETE: no global claim")
    check(best is not None, "Baseline replay did not pass")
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
