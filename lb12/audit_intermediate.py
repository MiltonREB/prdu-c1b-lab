"""Replay the LB04 receipt and explicit supplemental certificates at a fixed target.

This is a public verification-only campaign, not a search motor. Incoming
bounds come from the archived .20 replay or rigorously recomputed paths.
A candidate is accepted only by the upstream verifier with rounding bounds.
"""
import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import importlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import sys

for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[key] = '1'
ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / 'evidence' / 'LB04'
sys.path.insert(0, str(ROOT / 'lb04'))
sys.path.insert(0, str(EVIDENCE))
import complete_replay as receipt
import refined_replay as replay
import verify_014 as path_replay
from refined_replay import np

TARGETS = ('0.38076014', '0.380760151', '0.380760152', '0.380760160', '0.380760175', '0.380760190', '0.38076020')
REFERENCE = '6a0bf74d79830d0b9ed72b30482403d09d63932c'
PENDING_SHA = '10bf4cdc0860019e334e3bf5404addcb70aa33fee7b58fe8373057f8a391cca2'
PATH_LEAVES = {7409, 7412, 7413, 7416, 7417}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def archive_proves(row, target):
    return row[3] is not None and Fraction(row[3]) >= Fraction(target)


def choose_options(job):
    # Each entry is a complete alternative as consumed by check_leaf;
    # never flatten structured tightening or split certificates.
    return list(EXTRA.get(job, [])) + list(SUPPLEMENT.get(job, [])) + list(OVERLAY.get(job, [])) + [OLD.get(job, [])]


def check_leaf_row(row):
    job, kind, node, old_status, old_margin, incoming = row
    require((kind, node) == JOBS[job][:2] and kind == 'leaf', 'Job identity mismatch')
    lo, up, _, ct, y = JOBS[job][2]
    B = replay.finite_vector(incoming, (121,), 'archived odd bound')
    require((B > 0).all(), 'Nonpositive archived odd bound')
    if job in PATH_BOUNDS:
        B = np.minimum(B, PATH_BOUNDS[job])
    options = choose_options(job)
    errors = []
    for i, choice in enumerate(options):
        try:
            margin = replay.check_leaf(lo, up, B, ct, y, T, choice)
        except (ValueError, TypeError, IndexError, KeyError, np.linalg.LinAlgError) as exc:
            errors.append({'option': i, 'error': f'{type(exc).__name__}: {exc}'})
            continue
        if margin is not None and np.isfinite(margin) and margin > 0:
            return {'job': job, 'node': node, 'target': TARGET, 'status': 'PASS',
                    'margin': float(margin), 'option': i, 'choice': choice,
                    'incoming': B.tolist(), 'path_recomputed': job in PATH_BOUNDS,
                    'rejected_options': errors}
    return {'job': job, 'node': node, 'target': TARGET, 'status': 'OPEN',
            'margin': None, 'incoming': B.tolist(), 'path_recomputed': job in PATH_BOUNDS,
            'rejected_options': errors}


def main():
    global JOBS, SUPPLEMENT, OLD, OVERLAY, T, TARGET, PATH_BOUNDS, EXTRA
    p = argparse.ArgumentParser()
    p.add_argument('source', type=Path)
    p.add_argument('archives', type=Path)
    p.add_argument('target', choices=TARGETS)
    p.add_argument('out', type=Path)
    p.add_argument('--workers', type=int, default=4)
    args = p.parse_args()
    source, archive, out = (x.resolve() for x in (args.source, args.archives, args.out))
    require(1 <= args.workers <= 8, 'Invalid worker count')
    out.mkdir(parents=True, exist_ok=True)
    TARGET = args.target
    T = replay.threshold(TARGET)
    expected = json.loads((EVIDENCE / 'summary.json').read_text())
    require(expected['complete'] and expected['target'] == TARGETS[0]
            and expected['strict'] and expected['unresolved'] == [], 'Invalid baseline receipt')
    require(digest(ROOT / 'lb05' / 'pending.ndjson') == PENDING_SHA, 'Pending file changed')
    SUPPLEMENT, patch_sha = replay.load_patches(EVIDENCE / 'supplements.b64')
    OLD, old_sha = replay.load_patches(ROOT / 'lb03' / 'multipliers.b64')
    OVERLAY, overlay_sha = replay.load_patches(ROOT / 'lb04' / 'candidates.b64')
    require(patch_sha == expected['multipliers_sha256'] and old_sha == expected['baseline_sha256']
            and overlay_sha == expected['overlay_sha256'], 'Certificate hash mismatch')
    EXTRA = {}
    # Receipts supply explicit candidates only, never inherited verdicts.
    for folder, expected_target, expected_digest in [
        ("priorKreceipt", "0.38076020", "8de8782ab69585413847e441208db4f502c718da3534bad3d1ff0e7f6955d5a7"),
        ("prior11receipt", "0.380760151", "5e1cea4513a1c93de3bf75faa66817c46e82f689748e70c2ce04adc01c632d9b"),
    ]:
        base = ROOT / folder
        meta = json.loads((base / "summary.json").read_text())
        checks = base / "checks.ndjson"
        require(meta["target"] == expected_target and digest(checks) == meta["checks_sha256"] == expected_digest, "Receipt integrity")
        if folder == "prior11receipt":
            require(meta["complete"] and meta["counts"] == replay.EXPECTED and not meta["unresolved"], "Invalid LB11 fallback")
        for line in checks.read_text().splitlines():
            q = json.loads(line)
            require(q["target"] == expected_target, "Receipt target mismatch")
            if q["status"] == "PASS" and q.get("choice") is not None:
                EXTRA.setdefault(q["job"], []).append(q["choice"])
    # Public K root candidate checkpoints, even those that remained OPEN at .200.
    # Their local margin is ignored. They are strictly rechecked at this target.
    for path in sorted((ROOT / "priorK").rglob("root_best.json")):
        q = json.loads(path.read_text())
        if q.get("target") == "0.38076020" and q.get("job") in PATH_LEAVES and q.get("choice") is not None:
            EXTRA.setdefault(q["job"], []).append(q["choice"])
    for job, choices in EXTRA.items():
        seen = set()
        unique = []
        for choice in choices:
            h = hashlib.sha256(json.dumps(choice, sort_keys=True).encode()).hexdigest()
            if h not in seen:
                seen.add(h)
                unique.append(choice)
        EXTRA[job] = unique
    print('LOAD', TARGET, flush=True)
    E, JOBS = replay.load_tree(source, use_ldl=True, fast_gram=True)
    receipt.JOBS = JOBS
    rows, plan_sha, digests = receipt.validate(archive)
    require(plan_sha == expected['plan_sha256'], 'Archived plan changed')
    require({str(k): v for k,v in digests.items()} == expected['partition_digests'], 'Archived partition digest mismatch')
    plan = json.loads(receipt.bytes_from(receipt.locate(archive, 'lb04-plan'), 'plan.json'))
    require(plan['base_sha256'] == old_sha and plan['overlay_sha256'] == overlay_sha,
            'Plan/certificate mismatch')
    archived = [row for row in rows.values() if archive_proves(row, TARGET)]
    pending = sorted((row for row in rows.values() if not archive_proves(row, TARGET)), key=lambda r: r[0])
    require(all(row[1] == 'leaf' and len(row) == 6 for row in pending), 'Missing archived bound or intermediate proof')
    require(63 <= len(pending) <= 100, 'Unexpected candidate count')
    print('ARCHIVE', len(archived), 'PENDING', len(pending), flush=True)
    path_replay.JOBS, path_replay.OLD, path_replay.OVERLAY = JOBS, OLD, OVERLAY
    path_replay.T = T
    path_replay.PATH_LEAVES = PATH_LEAVES.intersection(row[0] for row in pending)
    PATH_BOUNDS = path_replay.compute_paths(E)
    print('PATHS', sorted(PATH_BOUNDS), flush=True)
    # Repeat terminal checks with the upstream residual and moment routines,
    # instead of the faster bounded Gram/LDL path used for ancestor tightening.
    v = importlib.reload(replay.vt.v)
    v.prep = replay.prepare(v.prep)
    results = {}
    with (out / 'checks.ndjson').open('w', buffering=1) as f:
        with mp.get_context('fork').Pool(args.workers) as pool:
            for result in pool.imap_unordered(check_leaf_row, pending, chunksize=1):
                job = result['job']
                require(job not in results, 'Duplicate result')
                results[job] = result
                f.write(json.dumps(result, allow_nan=False, separators=(',', ':')) + '\n')
                print('RECHECK', job, result['status'], result['margin'], flush=True)
    require(set(results) == {row[0] for row in pending}, 'Incomplete supplemental replay')
    unresolved = sorted(j for j,r in results.items() if r['status'] != 'PASS')
    counts = Counter(row[1] for row in archived)
    counts['leaf'] += len(results) - len(unresolved)
    complete = not unresolved and dict(counts) == replay.EXPECTED
    margins = [r['margin'] for r in results.values() if r['status'] == 'PASS']
    summary = {'target': TARGET, 'strict': True, 'complete': complete,
               'scope': 'archived full-tree LB04 receipt plus fresh supplemental checks',
               'reference_commit': REFERENCE, 'source_run': receipt.RUN_ID,
               'counts': dict(counts), 'rechecked': len(results), 'unresolved': unresolved,
               'min_fresh_margin': min(margins) if margins else None,
               'checks_sha256': digest(out / 'checks.ndjson'),
               'plan_sha256': plan_sha, 'partition_digests': {str(k):v for k,v in digests.items()},
               'baseline_sha256': old_sha, 'overlay_sha256': overlay_sha, 'supplements_sha256': patch_sha}
    (out / 'summary.json').write_text(json.dumps(summary, allow_nan=False, indent=2, sort_keys=True) + '\n')
    print('SUMMARY', json.dumps({k:v for k,v in summary.items() if k != 'partition_digests'}, sort_keys=True), flush=True)
    # OPEN is a valid research result at the two aspirational targets, not a crash.
    return int(TARGET == TARGETS[0] and not complete)


if __name__ == '__main__':
    raise SystemExit(main())
