# C1b lower-bound replay (LB01)

This branch is dedicated to lower-bound work, not upper-bound witness optimization.
The public workflow independently reruns the public checker from BalAlperen/erdos36-1b-lb-038076 at commit `6a0bf74d79830d0b9ed72b30482403d09d63932c` (MIT). Credit for the analytic framework goes to Eren Ercan; credit for the tree, multipliers and product constraints goes to Alperen Bal. No private PRDU optimization engine is included.

LB01 checks the same certificate at a sequence of exact decimal target thresholds: 0.380760001, 0.3807600001, 0.38076000001, 0.38076. Each threshold is rounded upwards for the checker as in the original code. At each node, passing a stronger target implies the same logical implication at a weaker target. Fallback is only a numerical replay strategy, not a new tree or multiplier search.

The 16 jobs reconstruct the entire tree independently, check its coverage and verify disjoint subsets of the 19,980 leaf and 27,559 substantive improvement checks. There is no previously accepted check cache. The aggregate rejects missing, duplicated or inconsistent partitions, and reports the strongest threshold passed by every check. The campaign uses the original Python numerical proof routines, not an independent mathematical proof review. A second checker and proof review are still necessary before claiming independent certification or submitting a new bound.

Evidence: each shard writes its coverage metadata, complete per-check records and log; the aggregate emits lb-summary.json. A timeout or missing result is not success. 70 minute maximum per replay job; soft computation limit 60 minutes. Source data hashes are checked against the upstream manifest before replay. No result is claimed until the run completes.

Run: [Actions](https://github.com/MiltonREB/prdu-c1b-lab/actions).
