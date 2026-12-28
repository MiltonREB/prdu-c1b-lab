"""Check matrix inertia through a residual-bounded congruence.

The LDL factorization only proposes a binary64 change of basis. Its
rounding errors do not enter the proof because the congruence is checked
directly against the entrywise enclosure for the original matrix.
"""
import numpy as np
from scipy.linalg import eigh, ldl, solve_triangular


def checked_congruence(center, radius, signs):
    """Return (proved, lower bound for the smallest absolute eigenvalue)."""
    n = len(center)
    if not 0 < n <= 256:
        return False, 0.
    if not np.isfinite(center).all() or not np.isfinite(radius).all():
        return False, 0.
    if (radius < 0).any() or np.max(np.abs(center)) > 1e30 or np.max(radius) > 1e30:
        return False, 0.

    # The rows of transform are exact dyadic numbers even when the
    # untrusted factorization or triangular solve is inaccurate.
    try:
        lu, diagonal, order = ldl(center, lower=True, check_finite=False)
        permuted_identity = np.eye(n)[order]
        transform = solve_triangular(
            lu[order], permuted_identity, lower=True,
            unit_diagonal=True, check_finite=False,
        )
        signature = np.empty(n)
        i = 0
        while i < n:
            if i+1 < n and diagonal[i+1,i] != 0.:
                pivots, vectors = eigh(diagonal[i:i+2,i:i+2], check_finite=False)
                if np.any(pivots == 0.):
                    return False, 0.
                transform[i:i+2] = (vectors.T / np.sqrt(np.abs(pivots))[:,None]) @ transform[i:i+2]
                signature[i:i+2] = np.sign(pivots)
                i += 2
            else:
                pivot = diagonal[i,i]
                if pivot == 0.:
                    return False, 0.
                transform[i] /= np.sqrt(abs(pivot))
                signature[i] = np.sign(pivot)
                i += 1
    except (ValueError, np.linalg.LinAlgError, FloatingPointError):
        return False, 0.
    magnitude = np.abs(transform)
    if not np.isfinite(magnitude).all() or np.max(magnitude) > 1e30:
        return False, 0.
    if np.count_nonzero(signature < 0.) != np.count_nonzero(signs < 0.):
        return False, 0.

    # The positive matrix products overestimate their exact results after
    # multiplication by 1+1e-10. With n <= 256, 16*n*u dominates errors
    # from both matrix products and subtraction of the signature. The
    # additive 1e-180 also covers gradual underflow under the magnitude caps.
    diagonal_indices = np.diag_indices(n)
    enclosure = magnitude @ radius @ magnitude.T
    abs_product = magnitude @ np.abs(center) @ magnitude.T
    residual = transform @ center @ transform.T
    residual[diagonal_indices] -= signature
    scale = 16*n*2.**-53
    entry_bound = (
        np.abs(residual) * (1+1e-10)
        + scale * abs_product
        + enclosure * (1+1e-10)
        + 1e-180
    )
    # The exact congruence is symmetric. The row sum therefore bounds
    # its spectral distance from diag(signature).
    eps = float(entry_bound.sum(axis=1).max()) * (1+1e-10)
    if not np.isfinite(eps) or eps >= .5:
        return False, 0.
    one_inf = float(magnitude.sum(axis=0).max() * magnitude.sum(axis=1).max())
    frobenius_squared = float(np.sum(magnitude*magnitude))
    norm_squared = min(one_inf,frobenius_squared) * (1+1e-10)
    if norm_squared <= 0. or not np.isfinite(norm_squared):
        return False, 0.
    # If WHW^T is invertible, W is invertible. By Sylvester's law it has
    # the inertia of H. H^-1 = W^T (WHW^T)^-1 W gives this spectral gap.
    gap = (1.-eps) / norm_squared * (1-1e-10)
    return bool(np.isfinite(gap) and gap > 0.), gap


def with_fallback(original):
    """Use the original eigenvalue residual test on marginal matrices."""
    def check(center, radius, signs):
        ok, gap = checked_congruence(center, radius, signs)
        return (ok, gap) if ok else original(center, radius, signs)
    return check
