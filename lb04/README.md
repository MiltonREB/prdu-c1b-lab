# C1b lower-bound replay at 0.38076014 and 0.3807602

The two decimals are experimental thresholds for the Erdős minimum-overlap
constant. The aggregate in GitHub Actions reports a threshold only when
every branch and terminal check supports it. The preceding completed
Python replay is [LB03 at 0.3807601](../lb03/completed/README.md).

The geometry, Fourier identities and quadratic inequalities are those
of [Bal2026f and Eren Ercan's method](https://github.com/BalAlperen/erdos36-1b-lb-038076/blob/6a0bf74d79830d0b9ed72b30482403d09d63932c/PROOF.md).
The replay pins the 47 upstream data files and checks the complete
ordered list of 47,539 obligations. This repository contributes explicit
refined multipliers and tests separately at two higher thresholds. If an
old intermediate target cannot be reached at the higher threshold, the
replay propagates the componentwise bounds it has actually verified.
These same bounds also apply to the lower threshold.

The compressed Gram tables reproduce the zero and constant portions of
the tent cells. The replay checks the table identities before using them
and enlarges the dot-product error allowances to cover the reordered
sums. The alternate inertia test uses an LDL factorization to propose
a change of basis and verifies the congruence with an explicit residual
enclosure. If this test is inconclusive, it calls the upstream eigenvalue
enclosure. The final check requires the exact tree coverage, a positive
margin at every leaf and a consistent partition plan.

The higher thresholds are pre-review. The candidate file contains proof
multipliers and local tightening targets. The workflow assembles and
checks those objects using the fixed upstream inequalities.

## Reproduce

Check out the upstream repository as `bal-reference` at
`6a0bf74d79830d0b9ed72b30482403d09d63932c`. Verify the data manifests and
install `numpy==2.2.6 scipy==1.15.3 mpmath==1.3.0`.
Run `python lb04/campaign.py plan bal-reference evidence/lb04-plan`.
For every shard from 0 to 15, run
`python lb04/campaign.py replay bal-reference evidence/lb04-plan/plan.json SHARD evidence/lb04-case-SHARD --workers 4`.
Then run `python lb04/campaign.py aggregate evidence result`.
