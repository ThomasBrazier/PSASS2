"""Maximum-likelihood site frequency spectrum of a pool (two-level sampling).

A pool of ``n`` chromosomes carries an allele on ``j`` of them (1 <= j < n). Each read shows it with
probability ``p_j = (j/n)(1 - e) + (1 - j/n) e``, so the allele count among ``d`` reads is
``Binomial(d, p_j)``. A site is only seen if both alleles reach the minimum count and fraction, and
the likelihood is conditioned on that. The class probabilities are estimated by EM, which adds
back the sites expected to have been missed at each depth.
"""

from __future__ import annotations

import numpy as np

MAX_ITERATIONS = 10_000
TOLERANCE = 1e-7  # largest change of a class probability at which the EM stops


def min_reads(depth: np.ndarray, min_count: int, min_fraction: float) -> np.ndarray:
    """Reads an allele needs at each depth to be detected (count and fraction thresholds)."""
    by_fraction = np.ceil(min_fraction * np.asarray(depth) - 1e-9)
    return np.maximum(min_count, by_fraction).astype(np.int64)


def detected(k: np.ndarray, depth: np.ndarray, min_count: int, min_fraction: float) -> np.ndarray:
    """Sites where both the allele (``k`` reads) and the rest of the reads pass the thresholds."""
    return np.minimum(k, depth - k) >= min_reads(depth, min_count, min_fraction)


def pool_sfs(
    k: np.ndarray,
    depth: np.ndarray,
    sites: np.ndarray,
    n: int,
    min_count: int,
    min_fraction: float,
    error: float,
) -> np.ndarray:
    """Share of the pool's polymorphic sites carrying the allele on 1..n-1 chromosomes.

    ``sites[i]`` sites have ``k[i]`` allele reads out of ``depth[i]``; all must be detected
    (see :func:`detected`). Return zeros without sites.
    """
    if len(k) == 0:
        return np.zeros(n - 1)
    freq = np.arange(1, n) / n
    p = freq * (1 - error) + (1 - freq) * error
    log_p, log_q = np.log(p), np.log1p(-p)
    log_fact = np.concatenate([[0.0], np.cumsum(np.log(np.arange(1, depth.max() + 1)))])

    def pmf(x: np.ndarray, d: np.ndarray) -> np.ndarray:  # (len(x), n - 1)
        log_choose = log_fact[d] - log_fact[x] - log_fact[d - x]
        return np.exp(log_choose[:, None] + np.outer(x, log_p) + np.outer(d - x, log_q))

    likelihood = pmf(k, depth)
    depths, of_depth = np.unique(depth, return_inverse=True)
    sites_at_depth = np.bincount(of_depth, weights=sites)
    # probability that a site of each class is detected at each depth
    seen = np.empty((len(depths), n - 1))
    thresholds = min_reads(depths, min_count, min_fraction)
    for i, (d, m) in enumerate(zip(depths, thresholds, strict=True)):
        x = np.arange(m, d - m + 1)
        seen[i] = pmf(x, np.full(len(x), d)).sum(axis=0)

    pi = np.full(n - 1, 1 / (n - 1))
    for _ in range(MAX_ITERATIONS):
        # E step: classes of the observed sites, plus those of the missed ones
        observed = pi * ((sites / (likelihood @ pi)) @ likelihood)
        missed = pi * ((sites_at_depth / (seen @ pi)) @ (1 - seen))
        new = observed + missed
        new /= new.sum()
        change = np.abs(new - pi).max()
        pi = new
        if change < TOLERANCE:
            break
    return pi


def fold(unfolded: np.ndarray) -> np.ndarray:
    """Fold a spectrum over 1..n-1 copies to the minor allele, 1..n//2 copies."""
    n = len(unfolded) + 1
    folded = (unfolded + unfolded[::-1])[: n // 2]
    if n % 2 == 0:
        folded[-1] /= 2  # the middle class was counted twice
    return folded
