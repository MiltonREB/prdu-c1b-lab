import os
import sys
import json
import hashlib
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

for key in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS"
):
    os.environ[key] = "1"

sys.path.insert(0, str(ROOT / "lb04"))

import campaign as c
import replay as r
import numpy as np

target = os.environ.get("LB_TARGET", "0.38076014")
shard = int(os.environ.get("LB_SHARD", "0"))
shards = int(os.environ.get("LB_SHARDS", "16"))

assert 0 <= shard < shards

p = ROOT / "lb05/pending.ndjson"
digest = hashlib.sha256(p.read_bytes()).hexdigest()

assert digest == (
    "10bf4cdc0860019e334e3bf5404addcb70"
    "aa33fee7b58fe8373057f8a391cca2"
)

rows = [
    json.loads(line)
    for line in p.read_text().splitlines()
]

assert len(rows) == 100
assert len({x[0] for x in rows}) == 100

rows = [
    x for x in rows
    if x[3] is None or float(x[3]) < float(target)
]

rows.sort(key=lambda x: x[0])
rows = rows[shard::shards]

c.read_input(SimpleNamespace(
    source=str(ROOT / "bal-reference"),
    out=str(OUT)
))

T = r.threshold(target)

def search(lo, up, B, ct, y, depth):
    options = [
        float(x) for x in
        np.linspace(-0.0001, 0.0001, 81)
    ]

    margin = r.check_leaf(
        lo, up, B, ct, y, T, options
    )

    if margin is not None:
        return options

    if depth == 0:
        return None

    for d in np.argsort(up-lo)[::-1][:4]:
        d = int(d)
        cut = float(lo[d] + (up[d]-lo[d])/2)

        if not lo[d] < cut < up[d]:
            continue

        lu = up.copy()
        rl = lo.copy()

        lu[d] = cut
        rl[d] = cut

        left = search(lo, lu, B, ct, y, depth-1)

        if left is None:
            continue

        right = search(rl, up, B, ct, y, depth-1)

        if right is not None:
            return {
                "split": [d, cut],
                "left": left,
                "right": right
            }

    return None

for row in rows:
    j, kind, node, old, margin, incoming = row
    k, n, arrays = c.JOBS[j]

    assert k == kind == "leaf"
    assert n == node

    lo, up, original, ct, y = arrays

    B = r.finite_vector(
        incoming, original.shape, "incoming"
    )

    assert (B > 0).all()

    print("START", j, node, flush=True)

    cert = search(lo, up, B, ct, y, 2)

    checked = None

    if cert is not None:
        checked = r.check_leaf(
            lo, up, B, ct, y, T, cert
        )

    status = (
        "RECOVERED"
        if checked is not None and checked > 0
        else "OPEN"
    )

    record = {
        "job": j,
        "node": node,
        "target": target,
        "status": status,
        "margin": (
            float(checked)
            if checked is not None else None
        ),
        "certificate": cert,
        "incoming_sha256": digest
    }

    path = OUT / f"job_{j}.json"
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(record, allow_nan=False))
    tmp.replace(path)

    print(status, j, checked, flush=True)

print("SHARD COMPLETE", shard, flush=True)
