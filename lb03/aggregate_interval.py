"""Check that all 16 Rust logs cover the exact ordered Bal2026f job list."""
import hashlib
import json
import math
from pathlib import Path
from collections import Counter

rows = {}
failures = []
extended = []
for shard in range(16):
    p = Path("evidence")/f"lb03i-shard-{shard}"/"run.log"
    lines = p.read_text().splitlines() if p.exists() else []
    print(f"Partition {shard}, {len(lines)} log lines")
    if not lines or lines[-1] != f"COMPLETE {shard}":
        failures.append(f"incomplete shard {shard}")
    for line in lines:
        if line.startswith("FAILED "):
            failures.append(line)
        if line.startswith("EXTENDED "):
            extended.append(int(line.split()[1]))
        if not line.startswith("PASS "):
            continue
        _,i,kind,node,record,margin = line.split()
        i = int(i)
        margin = float(margin)
        if i%16!=shard or i in rows or not math.isfinite(margin) or (kind=="leaf" and margin<=0):
            raise ValueError(line)
        rows[i] = kind,int(node),int(record),margin
counts = Counter(r[0] for r in rows.values())
if counts != {"leaf":19980,"imp":27559} or set(rows)!=set(range(47539)):
    failures.append("coverage")
if len({r[:3] for r in rows.values()})!=47539:
    failures.append("record identities")
h = hashlib.sha256()
for idx in sorted(rows):
    kind,node,_,_=rows[idx]
    h.update(f"{idx}:{kind}:{node}\n".encode())
if h.hexdigest()!="bcdbc2bc71f0dbb904387770aa1ffc42fe451590f9327661ff8b35599a5fbc14":
    failures.append("job order")
result = dict(target="0.3807601", counts=counts, failures=failures, extended=extended, complete=not failures)
if not failures:
    result["smallest_leaf_margin_row"] = min((r for r in rows.values() if r[0]=="leaf"), key=lambda x:x[3])
Path("lb03i-summary.json").write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
if failures:
    raise SystemExit("Incomplete interval replay")
