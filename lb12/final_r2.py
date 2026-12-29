"""LB12-FINAL-R2. Retry inconclusive N choices with identical contiguous tables."""
import final_replay as final

p = final.p
r, np = p.r, p.np
original_terminal = p.c.check_terminal
dense = None


def terminal(j, arrays, incoming):
    global dense
    result = original_terminal(j, arrays, incoming)
    if result[0] == p.TARGET or j not in p.CHOICES:
        return result

    # Each fork worker processes one terminal at a time. Preserve the
    # reference layout for every ancestor and restore it before returning.
    v = r.vt.v
    raw = (v.WS, v.WW, v.AWS)
    if dense is None:
        dense = tuple(np.ascontiguousarray(a) for a in raw)
        r.require(all(a.dtype == b.dtype and np.array_equal(a, b)
                      for a, b in zip(raw, dense)), "Table values changed")
    try:
        v.WS, v.WW, v.AWS = dense
        # Same N proof, inherited bounds and strict threshold.
        lo, up, _, ct, y = arrays
        B = np.minimum(incoming, p.BOUNDS[j]) if j in p.BOUNDS else incoming
        val = r.check_leaf(lo, up, B, ct, y, p.c.T[0], p.CHOICES[j])
    finally:
        v.WS, v.WW, v.AWS = raw
    print("R2_CONTIGUOUS", j, "original", result, "margin", val, flush=True)
    if val is not None and np.isfinite(val) and val > 0:
        return p.TARGET, float(val)
    return result


p.c.check_terminal = terminal
if __name__ == "__main__":
    raise SystemExit(p.main())
