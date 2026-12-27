from pathlib import Path
from decimal import Decimal
from collections import Counter
import math, json
rows = {}
blocks = []
seen = set()
for path in Path("evidence").glob("lb02-shard-*/run.log"):
    shard = int(path.parent.name.split("-")[-1])
    lines = path.read_text().splitlines()
    if not lines or lines[-1] != f"COMPLETE {shard}":
        raise RuntimeError(f"Incomplete shard {shard}")
    seen.add(shard)
    for line in lines:
        if line.startswith("BLOCK "):
            blocks.append(line)
        if not line.startswith("PASS "):
            continue
        _, i, kind, node, record, target, margin = line.split()
        i = int(i)
        if i in rows or i%16 != shard or not math.isfinite(float(margin)) or (kind=="leaf" and float(margin)<=0):
            raise ValueError(line)
        rows[i]=(kind,node,record,Decimal(target))
if seen != set(range(16)) or set(rows)!=set(range(47539)) or Counter(r[0] for r in rows.values()) != {"leaf":19980,"imp":27559} or len({r[:3] for r in rows.values()})!=47539:
    raise RuntimeError("Incomplete or duplicated coverage")
t = min(r[-1] for r in rows.values())
summary=dict(checks=len(rows), common_target=str(t), gain=str(t-Decimal("0.38076")), first_obstructions=sorted(blocks))
print(json.dumps(summary,indent=2))
Path("lb02-summary.json").write_text(json.dumps(summary,indent=2))
