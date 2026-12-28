# C1b lower-bound campaign LB03

Target: strictly greater than the decimal `0.3807601` for the C1b minimum-overlap constant, as defined in the [optimizationproblems catalogue](https://github.com/teorth/optimizationproblems/blob/main/constants/1b.md). This improves the published Bal2026f decimal threshold of `0.38076` by `1e-7`, and the preceding LB02 campaign threshold of `0.38076000151` by `9.849e-8`. **The complete Python replay passed all 47,539 checks.** The [completed evidence](completed/README.md) includes the original partitions and the seven successful supplementary rechecks. External peer review remains pending.

## Provenance and scope

This is a certificate refinement on the tree and mathematical method of [Bal Alperen and Eren Ercan's lower-bound work](https://github.com/BalAlperen/erdos36-1b-lb-038076), with upstream pinned to `6a0bf74d79830d0b9ed72b30482403d09d63932c`. All 47 upstream data files are SHA-256 checked against the pinned manifest. Their branch-and-bound coverage and mathematical certificate conditions are retained. The additional data in `multipliers.b64` are explicit proposed multipliers, plus local tightening targets where applicable, from the Milton Roberto Escobar Brunaud LB03 campaign. The private search engine is not included.

## Replay

- Python: `python lb03/replay.py run bal-reference SHARD evidence --workers 4`, for each shard 0–15, with pinned numpy and mpmath; `python lb03/replay.py aggregate evidence` on the collected shard directories.
- Rust: from the repository root, use the pinned upstream `verify/export.py` to export the tree, then `python lb03/interval.py` and `rustc --edition 2021 -C opt-level=3 -o trial check_interval.rs`; run `./trial tree.bin 0.3807601 4 SHARD` for each shard and aggregate the logs with `lb03/aggregate_interval.py`.

Both replays reconstruct the tree rather than trust cached successes, check a binary64 threshold strictly above the target decimal, and require exactly 19,980 leaf and 27,559 tightening checks (47,539 total) with complete partition coverage. The Rust replay uses upstream interval arithmetic; the Python replay uses upstream rounding bounds. These are two implementations of the same underlying argument, not independent peer review. The numerical search itself is not evidence of the inequality. See the Actions workflows and their aggregate artifacts for actual outcomes.
