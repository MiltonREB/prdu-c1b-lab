import sys
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "lb08"))

import audit_thresholds as audit

original = audit.choose_options
extra = {}

expected = {
    4574, 7688, 21703, 21169, 25163,
    30800, 10431, 6537, 19928
}

files = [
    ROOT / "lb10/seeds/leaf_4574.json"
]

files += sorted(
    (ROOT / "lb10-results").rglob("leaf_*.json")
)

for path in files:
    data = json.loads(path.read_text())

    if (
        data["job"] in expected
        and data["target"] == "0.380760151"
        and data["status"] == "LOCAL_PASS"
        and data.get("choice") is not None
    ):
        extra.setdefault(
            data["job"], []
        ).append(data["choice"])

        print("CANDIDATE", data["job"], path, flush=True)

def choose_options(job):
    return extra.get(job, []) + original(job)

audit.choose_options = choose_options

if __name__ == "__main__":
    raise SystemExit(audit.main())
