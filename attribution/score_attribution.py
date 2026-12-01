"""Single-sample score functions and two-component attribution in Python."""

import numpy as np
from scipy.stats import rankdata


METHODS = ("rank_score", "equal_weight", "ssgsea_raw", "singscore", "aucell_top5", "fixed_reference_percentile")


def score_profiles(matrix, members, reference):
    """Score genes-by-profile log abundances with explicit stable tie handling."""
    matrix = np.asarray(matrix, dtype=float)
    members = np.asarray(members, dtype=bool)
    reference = np.asarray(reference, dtype=float)
    n, _ = matrix.shape
    k = int(sum(members))
    if len(members) != n or not 0 < k < n or reference.shape != (n,) or not np.isfinite(matrix).all():
        raise ValueError("Expected complete shared assay data and a nonempty proper gene set")
    rank = rankdata(matrix, axis=0, method="average")
    inside = rank[members]
    weights = inside ** .25
    outside_mean = (n*(n+1)/2 - inside.sum(axis=0)) / (n-k)
    integrated = (inside*weights).sum(axis=0)/weights.sum(axis=0) - outside_mean
    singscore = (inside.mean(axis=0)-(k+1)/2)/(n-k)-.5
    low = n+1-rankdata(matrix, axis=0, method="max")[members]
    high = n+1-rankdata(matrix, axis=0, method="min")[members]
    top = max(1, int(np.ceil(.05*n)))
    end = np.minimum(high, top)
    count = np.maximum(0, end-low+1)
    priority = count*(top+1-(low+end)/2)/(high-low+1)
    maximum = min(top,k)*(top+1-(min(top,k)+1)/2)
    fixed = np.sort(reference[~members])
    low_cdf = np.searchsorted(fixed, matrix[members], side="left")
    high_cdf = np.searchsorted(fixed, matrix[members], side="right")
    fixed_rank = ((low_cdf+high_cdf)/(2*len(fixed))).mean(axis=0)-.5
    return np.vstack([integrated/n, matrix[members].mean(axis=0), integrated, singscore,
                      priority.sum(axis=0)/maximum, fixed_rank])


def decompose(reference, exposed, members):
    """Return exact member and background allocations, plus factorial interaction."""
    a, b = np.asarray(reference), np.asarray(exposed)
    if a.shape != b.shape or a.ndim != 1:
        raise ValueError("Reference and exposed must share one gene universe")
    member_only = np.where(members, b, a)
    background_only = np.where(members, a, b)
    s, m, c, both = score_profiles(np.column_stack([a, member_only, background_only, b]), members, a).T
    interaction = both-m-c+s
    member = m-s+interaction/2
    background = c-s+interaction/2
    total = both-s
    assert np.allclose(total, member+background, atol=1e-10)
    return np.column_stack([member, background, interaction, total, m-s, c-s])
