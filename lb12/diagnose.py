import sys
import json
import time
import argparse
import importlib
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "lb09"))

import recover151 as m
m.TARGET = '0.38076020'
r = m.r
np = m.np

p = argparse.ArgumentParser()
p.add_argument("source", type=Path)
p.add_argument("job", type=int)
p.add_argument("mode", choices=["A", "B"])
p.add_argument("out", type=Path)
p.add_argument("--seconds", type=int, default=3000)
a = p.parse_args()
a.source = a.source.resolve()
a.out = a.out.resolve()

a.out.mkdir(parents=True, exist_ok=True)
dest = a.out / f"leaf_{a.job}.json"
T = r.threshold(m.TARGET)
start = time.monotonic()
deadline = start + a.seconds
trials = 0

row = next(
    x for x in map(json.loads,
        (ROOT / "lb05/pending.ndjson").read_text().splitlines())
    if x[0] == a.job
)

_, jobs = r.load_tree(
    a.source.resolve(),
    use_ldl=True,
    fast_gram=True
)

kind, node, arrays = jobs[a.job]
assert (kind, node) == tuple(row[1:3])
lo, up, _, ct, y = arrays
v = importlib.reload(r.vt.v)
v.prep = r.prepare(v.prep)
B = r.finite_vector(row[5], (121,), "incoming")

audit_path = ROOT / "prior12" / "checks.ndjson"
audit_row = next(x for x in map(json.loads, audit_path.read_text().splitlines()) if x["job"] == a.job)
assert audit_row["target"] == m.TARGET
B = np.minimum(B, r.finite_vector(audit_row["incoming"], (121,), "recomputed incoming"))
choices = []
for f in [ROOT/"evidence/LB04/supplements.b64", ROOT/"lb04/candidates.b64", ROOT/"lb03/multipliers.b64"]:
    patches, _ = r.load_patches(f)
    raw = patches.get(a.job, [])
    if f.name == "multipliers.b64":
        choices.append(raw)
    else:
        choices.extend(raw)
for f in (ROOT/"prior11").rglob(f"leaf_{a.job}.json"):
    data = json.loads(f.read_text())
    if data.get("choice") is not None:
        choices.insert(0, data["choice"])
choices = [c for c in choices if (isinstance(c,list) and c) or (isinstance(c,dict) and "bound" in c)]
choices.append([0.0])
report = []
for k, choice in enumerate(choices):
    try:
        structured = isinstance(choice,dict)
        options = choice["after"] if structured else choice
        bb = B
        if structured:
            bound = np.minimum(B,np.asarray(choice["bound"]))
            bb = np.maximum(bound,np.minimum(B,1e-6*B))
        for index, option in enumerate(options):
            state = m.canonical(y,ct,option)
            score = m.score(lo,up,bb,ct,y,state,T)
            report.append({"seed":k,"option":index,"score":[float(x) if np.isfinite(x) else None for x in score]})
    except Exception as exc:
        report.append({"seed":k,"error":str(exc)})
result={"job":a.job,"node":str(node),"target":m.TARGET,"widths":(up[:48]-lo[:48]).tolist(),"incoming_min":float(B.min()),"incoming_max":float(B.max()),"seeds":report}
dest.write_text(json.dumps(result,allow_nan=False,indent=2))
print("DIAGNOSTIC",json.dumps(result,allow_nan=False),flush=True)
