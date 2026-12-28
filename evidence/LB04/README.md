# Supplemental replay at 0.38076014

The [original LB04 Actions run](https://github.com/MiltonREB/prdu-c1b-lab/actions/runs/52201577316)
covered all 47,539 obligations on the pinned Bal2026f tree, with 63 terminal
obligations open at 0.38076014. This supplemental replay checks those 63
terminal obligations against the archived incoming bounds. For five leaves,
it first recomputes the ancestor path at 0.38076014 and intersects two
independently established vectors of upper bounds for the odd moments.

The supplement contains explicit multipliers and a replay verifier. Download
the plan and the sixteen case artifacts from the original run into a
directory, keeping the artifact names. Clone the upstream reference at
6a0bf74d79830d0b9ed72b30482403d09d63932c, check the upstream SHA-256
manifest, and run:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python evidence/LB04/verify_014.py \
  bal-reference lb04-artifacts evidence/LB04/supplements.b64 summary.json
```

The final summary records artifact digests, replay margins and remaining
obligations. The upstream argument and split tree are due to Bal Alperen,
building on Eren Ercan's method.
