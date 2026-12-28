# Completed Python replay of LB03

The reconstructed Bal2026f tree gives a computer-assisted strict lower bound
(C_{1b}>0.3807601). The complete Python evidence covers 19,980 terminal boxes
and 27,559 odd-moment tightening checks. The smallest positive reported leaf
margin over the verified binary64 threshold was 7.217051814154837e-10.

The [initial GitHub Actions replay](https://github.com/MiltonREB/prdu-c1b-lab/actions/runs/52197279941)
produced all 47,539 rows. Seven terminal checks required additional shifts
in the cell weights. All seven passed when rerun against the same tree
with the original rounding bounds, so the completed replay combines the
16 original partitions with seven explicit successful rechecks. The
summary gives the partition digests, the exact set of repeated jobs,
and the final counts. The independent Rust interval replay is tracked
separately.

## Reproduce

Clone [Bal Alperen's repository](https://github.com/BalAlperen/erdos36-1b-lb-038076)
into `bal-reference` and check out `6a0bf74d79830d0b9ed72b30482403d09d63932c`.
Verify the 47 upstream SHA-256 entries and the two manifests in this branch.
Install NumPy and mpmath, then run the following from the project root.

```bash
unzip lb03/completed/source_partitions.zip -d lb03-input-partitions
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python lb03/complete_replay.py \
  bal-reference lb03-input-partitions lb03-result --workers 4
```

The archive preserves the results of the initial Actions run. For a fresh
calculation of a partition, run `lb03/replay.py` with that partition number.
The tree and proof framework come from Bal2026f and the underlying work of
Eren Ercan. Milton Roberto Escobar Brunaud's refinements are the additional
multiplier and tightening data in LB03.
