import os
import sys
import json
import time
from pathlib import Path
from types import SimpleNamespace

for key in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS"
):
    os.environ[key] = "1"

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results_lb07"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "lb04"))

import numpy as np
import campaign as c
import replay as r

rows = [
    json.loads(line)
    for line in
    (ROOT / "lb05/pending.ndjson")
    .read_text().splitlines()
]

c.read_input(SimpleNamespace(
    source=str(ROOT / "bal-reference"),
    out=str(OUT)
))

import ver1 as v

T = r.threshold("0.38076014")

def evaluate(lo, up, B, ct, y):
    P = v.prep(y, 0.)

    if P[4] <= 0:
        return -np.inf

    val, me = v.evenval(lo, up, ct, P, T)

    if not np.isfinite(val) or me <= 0:
        return -np.inf

    _, _, _, sn, H, EH = v.oddmat(B, P)
    ok, mo = v.eigcheck(H, EH, sn)

    if not ok or mo <= 0:
        return -np.inf

    return float(val / P[4])

def optimize(j, lo, up, B, ct, y):

    rng = np.random.default_rng(j + 70001)

    seed = ROOT / "lb07/seeds" / f"leaf_{j}.json"

    best = y.copy()

    if seed.exists():
        saved = json.loads(seed.read_text())
        assert saved["job"] == j
        assert saved["target"] == "0.38076014"
        assert np.array_equal(saved["incoming"], B)

        candidate = np.asarray(saved["y"], dtype=float)
        assert candidate.shape == y.shape
        assert np.isfinite(candidate).all()

        if evaluate(lo, up, B, ct, candidate) > evaluate(
            lo, up, B, ct, best
        ):
            best = candidate

    score = evaluate(lo, up, B, ct, best)
    initial = score

    print("BASE", j, score, flush=True)

    groups = [
        np.arange(240,337),
        np.arange(337,385),
        np.arange(385,445),
        np.arange(0,240),
        np.arange(445,447)
    ]

    scales = [
        1e-5, 3e-6, 1e-6,
        3e-7, 1e-7, 3e-8
    ]

    start = time.monotonic()
    budget = float(os.environ.get("LB_SECONDS", "180"))

    trials = accepted = 0
    window = hits = 0
    adaptive = 1.0
    weights = np.ones(447)

    while time.monotonic()-start < budget:

        if score > 0:
            break

        g = groups[trials % len(groups)]
        step = scales[(trials//100) % len(scales)] * adaptive

        count = min(
            len(g),
            int(rng.choice([1,2,4,8,16]))
        )

        probabilities = weights[g] / weights[g].sum()
        idx = rng.choice(
            g, size=count, replace=False,
            p=probabilities
        )

        cand = best.copy()

        amplitude = np.maximum(
            np.abs(best[idx]), 1e-5
        )

        cand[idx] += (
            rng.normal(size=count)
            * amplitude * step
        )

        value = evaluate(
            lo, up, B, ct, cand
        )

        trials += 1
        window += 1

        if window >= 200:
            rate = hits / window

            if rate > 0.30:
                adaptive *= 1.4
            elif rate < 0.15:
                adaptive *= 0.7

            adaptive = float(np.clip(adaptive, 0.01, 100))
            weights = 1 + (weights - 1) * 0.95

            print("ADAPT", j, rate, adaptive, flush=True)
            window = hits = 0

        if value > score:

            best = cand
            score = value
            accepted += 1
            hits += 1
            weights[idx] = np.minimum(
                weights[idx] * 1.05, 20
            )

            print(
                "IMPROVED", j,
                "trial", trials,
                "margin", score,
                flush=True
            )

    checked = evaluate(
        lo, up, B, ct, best
    )

    status = (
        "LOCAL_PASS"
        if checked > 0 else "OPEN"
    )

    result = {
        "job": j,
        "target": "0.38076014",
        "initial": float(initial),
        "final": float(checked),
        "trials": trials,
        "accepted": accepted,
        "status": status,
        "y": best.tolist(),
        "incoming": B.tolist()
    }

    path = OUT / f"leaf_{j}.json"
    path.write_text(
        json.dumps(result, indent=2)
    )

    print(
        "FINAL", j, status,
        "initial", initial,
        "final", checked,
        "trials", trials,
        "accepted", accepted,
        flush=True
    )

import hashlib

pending = ROOT / "lb05/pending.ndjson"

assert hashlib.sha256(pending.read_bytes()).hexdigest() == (
    "10bf4cdc0860019e334e3bf5404addcb70aa33fee7b58fe8373057f8a391cca2"
)

rows = sorted(
    [row for row in rows if row[3] is None],
    key=lambda row: row[0]
)

assert len(rows) == 63
assert len({row[0] for row in rows}) == 63

shard = int(os.environ.get("LB_SHARD", "0"))
shards = int(os.environ.get("LB_SHARDS", "16"))

assert 0 <= shard < shards

rows = rows[shard::shards]

os.environ["LB_SECONDS"] = str(
    3000 // max(1, len(rows))
)

print("LB07 SHARD", shard, "LEAVES", len(rows), flush=True)

for row in rows:
    j, kind, node, old, margin, incoming = row

    k, n, arrays = c.JOBS[j]
    assert k == kind == "leaf"
    assert n == node

    lo, up, original, ct, y = arrays
    B = np.asarray(incoming, dtype=float)

    assert B.shape == original.shape
    assert np.isfinite(B).all()
    assert (B > 0).all()

    optimize(j, lo, up, B, ct, y)

print("LB07 SHARD COMPLETE", shard, flush=True)
