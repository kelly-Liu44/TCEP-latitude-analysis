"""Multiple-testing adjustment for the six basin-total Mann–Kendall tests."""

import numpy as np


def benjamini_hochberg(p_values):
    """Return adjusted p values in input order for a prespecified test family."""
    p = np.asarray(p_values, dtype=float)
    if p.ndim != 1 or not np.isfinite(p).all() or ((p < 0) | (p > 1)).any():
        raise ValueError("p values must be a finite vector between zero and one")
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    result = np.empty_like(p)
    result[order] = np.minimum(q, 1)
    return result
