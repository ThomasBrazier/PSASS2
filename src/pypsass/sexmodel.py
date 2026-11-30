"""Allele-frequency model of sex-linkage for one female and one male pool (SDpop adapted to pools).

The method is described in ``modelling_sex_linked_sites.md``; section numbers below refer to it.
Each SNP is a mixture of an autosomal type (A) and the XY and ZW gametologous types, each with
four subtypes. The plug-in allele frequency ``f`` of a site and subtype follows from the read
counts, and the type proportions and the share ``rho`` of X-polymorphic sites are fitted by EM
over all sites.

The over-dispersion of the pools is not fitted by the EM: with two pools per site and a plug-in
``f``, the likelihood estimate is about half the truth, which makes autosomal sites look
sex-linked. :func:`calibrate` estimates it from the squared difference of the pool frequencies.

ZW is always computed as XY with the two pools swapped, so that swapping the pools exchanges the
two systems exactly.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import betaln, gammaln, logsumexp, xlog1py, xlogy

from .counts import ContigCounts

log = logging.getLogger("pypsass")

SYSTEMS = ("xy", "zw")
TYPES = ("a", "xy", "zw")
# column of each (type, subtype) in the (n, 9) likelihood arrays
SUBTYPES = ("A", "XY1", "XY2", "XY3", "XY4", "ZW1", "ZW2", "ZW3", "ZW4")
COLUMNS = {"a": slice(0, 1), "xy": slice(1, 5), "zw": slice(5, 9)}

MODELS: dict[str, tuple[str, ...]] = {"m0": (), "xy": ("xy",), "zw": ("zw",), "both": SYSTEMS}

MAX_ITERATIONS = 1000
TOLERANCE = 1e-4  # relative change of the parameters (S1)
STABLE_ITERATIONS = 10
PHI_BOUNDS = (0.0, 0.5)
ERROR_BOUNDS = (1e-5, 0.05)
NUMERIC_MAX_ROWS = 50_000  # distinct sites used by the numerical M-step (e)
NUMERIC_TOLERANCE = 1e-3  # relative change under which e is no longer updated
BLOCK_SITES = 200  # sites per block of the over-dispersion estimate
MIN_BLOCKS = 5  # fewer blocks: one estimate over all sites
MAX_EFFECTIVE_SIZE = 10_000.0  # individuals; no detectable pool-sampling variance
_BINOMIAL_BELOW = 1e-6  # over-dispersion under which the beta-binomial is a binomial
_BLOCK = 100_000  # distinct sites handled at once
EXACT_MAX_SIZE = 200  # largest pool for which the "auto" likelihood is the exact one
_EXACT_CELLS = 2_000_000  # distinct sites x chromosome numbers handled at once


@dataclass(frozen=True)
class PoolModel:
    """What is known about the pools: sizes in diploid individuals and the likelihood used."""

    size_female: float | None = None  # effective sizes need not be whole numbers
    size_male: float | None = None
    likelihood: str = "auto"  # "exact", "betabinomial" or "auto"

    def exact(self) -> bool:
        """Whether to sum over the chromosomes of the pools (section 3.3 a)."""
        if self.likelihood == "betabinomial" or self.size_female is None or self.size_male is None:
            return False
        return self.likelihood == "exact" or self.largest() <= EXACT_MAX_SIZE

    def largest(self) -> float:
        """The size of the larger pool (0 when no size is known)."""
        return max(self.size_female or 0, self.size_male or 0)

    def swapped(self) -> PoolModel:
        return replace(self, size_female=self.size_male, size_male=self.size_female)


@dataclass
class ModelSites:
    """The biallelic reduction of the SNP sites of one contig (section 2.1)."""

    contig: str
    pos: np.ndarray  # 1-based
    allele_a: np.ndarray  # the more frequent allele over both pools
    allele_b: np.ndarray
    kf: np.ndarray  # reads carrying b in the female pool
    nf: np.ndarray  # reads carrying a or b in the female pool
    km: np.ndarray
    nm: np.ndarray

    def __len__(self) -> int:
        return len(self.pos)

    def subset(self, keep: np.ndarray) -> ModelSites:
        return ModelSites(
            self.contig,
            *(
                x[keep]
                for x in (
                    self.pos, self.allele_a, self.allele_b, self.kf, self.nf, self.km, self.nm,
                )
            ),
        )  # fmt: skip

    def counts(self) -> np.ndarray:
        """(n, 4) integer array: kf, nf, km, nm."""
        return np.column_stack([self.kf, self.nf, self.km, self.nm]).astype(np.int64)


def model_sites(counts: ContigCounts, min_depth: int, min_minor_reads: int) -> ModelSites:
    """Keep the two most-read alleles of the sites deep enough in both pools.

    ``a`` is the more frequent allele over both pools, ``b`` the second one. Sites where ``b`` has
    fewer than ``min_minor_reads`` reads over both pools are left out.
    """
    c = counts.sorted()
    ok = (c.female_depth >= min_depth) & (c.male_depth >= min_depth)
    total = c.female + c.male
    if total.shape[1] < 2 or len(c) == 0:
        ok = np.zeros(len(c), dtype=bool)
        top = np.zeros((len(c), 2), dtype=np.int64)
    else:
        top = np.argsort(-total, axis=1, kind="stable")[:, :2]
    rows = np.arange(len(c))
    a, b = top[:, 0], top[:, 1]
    kf, km = c.female[rows, b] if len(c) else a, c.male[rows, b] if len(c) else a
    nf = (c.female[rows, a] if len(c) else a) + kf
    nm = (c.male[rows, a] if len(c) else a) + km
    minor = np.minimum(kf + km, nf + nm - kf - km)
    keep = ok & (nf >= 2) & (nm >= 2) & (minor >= min_minor_reads)
    alleles = c.alleles()
    return ModelSites(
        c.contig,
        c.pos[keep],
        alleles[rows[keep], a[keep]],
        alleles[rows[keep], b[keep]],
        kf[keep],
        nf[keep],
        km[keep],
        nm[keep],
    )


# --- likelihoods (section 3) ---


def _effective_copies(chromosomes: float | None, reads: np.ndarray) -> np.ndarray:
    """Expected number of distinct chromosomes seen by ``reads`` reads (section 3.4)."""
    if chromosomes is None:
        return reads
    return chromosomes * reads / (chromosomes + reads - 1)


def _autosomal_frequency(
    kf: np.ndarray, nf: np.ndarray, km: np.ndarray, nm: np.ndarray, error: float, pools: PoolModel
) -> np.ndarray:
    pf = (kf / nf - error) / (1 - 2 * error)
    pm = (km / nm - error) / (1 - 2 * error)
    wf = _effective_copies(_copies(pools.size_female, 2), nf)
    wm = _effective_copies(_copies(pools.size_male, 2), nm)
    # symmetric in the pools, term by term, so that swapping them is exact
    return np.clip((wf * pf + wm * pm) / (wf + wm), 0.0, 1.0)


def _copies(size: float | None, per_individual: int) -> float | None:
    return None if size is None else per_individual * size


def _xy_frequencies(
    kf: np.ndarray, nf: np.ndarray, km: np.ndarray, nm: np.ndarray, error: float, pools: PoolModel
) -> np.ndarray:
    """(n, 4) plug-in ``f`` of the XY subtypes, the female pool being the homogametic one."""
    pf = (kf / nf - error) / (1 - 2 * error)
    pm = (km / nm - error) / (1 - 2 * error)
    wf = _effective_copies(_copies(pools.size_female, 2), nf)
    wm = _effective_copies(_copies(pools.size_male, 1), nm / 2)  # X reads of the males
    f1 = (wf * pf + wm * 2 * pm) / (wf + wm)
    f2 = (wf * (1 - pf) + wm * 2 * (1 - pm)) / (wf + wm)
    return np.clip(np.stack([f1, f2, 2 * pm, 2 * (1 - pm)], axis=1), 0.0, 1.0)


def _pool_configurations(
    subtype: int, f: np.ndarray, size_homo: float, size_hetero: float
) -> tuple[tuple[np.ndarray, float, np.ndarray], tuple[np.ndarray, float, np.ndarray]]:
    """Chromosomes carrying ``b`` in each pool, as ``shift + Binomial(size, q)``.

    ``subtype`` is 0 for autosomal and 1..4 for the XY subtypes, ``size_homo`` and
    ``size_hetero`` the individuals of the homogametic and heterogametic pools. Each pool holds
    ``2 * size`` chromosomes. Return ``(shift, size, q)`` of both pools.
    """
    zero = np.zeros_like(f)
    homo, het = 2 * size_homo, size_hetero
    if subtype == 0:
        return (zero, homo, f), (zero, 2 * het, f)
    if subtype == 1:  # X polymorphic (b), Y fixed a
        return (zero, homo, f), (zero, het, f)
    if subtype == 2:  # X polymorphic (a), Y fixed b
        return (zero, homo, 1 - f), (zero + het, het, 1 - f)
    if subtype == 3:  # Y polymorphic (b), X fixed a
        return (zero, 0, zero), (zero, het, f)
    return (zero + homo, 0, zero), (zero + het, het, 1 - f)  # Y polymorphic (a), X fixed b


def _log_choose(n: np.ndarray, k: np.ndarray) -> np.ndarray:
    return gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)


def _log_reads(k: np.ndarray, n: np.ndarray, p: np.ndarray, phi: np.ndarray | float) -> np.ndarray:
    """log P(k | n) of the (beta-)binomial with mean ``p`` and intra-class correlation ``phi``."""
    k, n, p, phi = np.broadcast_arrays(k, n, p, np.asarray(phi, dtype=float))
    out = _log_choose(n, k) + xlogy(k, p) + xlog1py(n - k, -p)
    over = phi > _BINOMIAL_BELOW
    if over.any():
        k, n, p, phi = k[over], n[over], p[over], phi[over]
        scale = (1 - phi) / phi
        a, b = p * scale, (1 - p) * scale
        out = np.array(out)
        out[over] = _log_choose(n, k) + betaln(k + a, n - k + b) - betaln(a, b)
    return out


def _log_pool(
    k: np.ndarray,
    n: np.ndarray,
    configuration: tuple[np.ndarray, float, np.ndarray],
    size: float | None,
    error: float,
    phi0: float,
    exact: bool,
) -> np.ndarray:
    """log P(k reads of b | n) of one pool for one subtype (section 3.3)."""
    shift, n_binomial, q = configuration
    chromosomes = 2 * (size or 1)  # without a size, only the expected frequency matters
    if exact:
        # sum over the number of chromosomes carrying b
        n_binomial = int(n_binomial)  # exact sums need whole pool sizes
        j = np.arange(n_binomial + 1)
        weight = (
            _log_choose(np.array(n_binomial), j)
            + xlogy(j, q[:, None])
            + xlog1py(n_binomial - j, -q[:, None])
        )
        x = (shift[:, None] + j) / chromosomes
        reads = _log_reads(k[:, None], n[:, None], error + x * (1 - 2 * error), phi0)
        return logsumexp(weight + reads, axis=1)
    mu = (shift + n_binomial * q) / chromosomes
    mean = error + mu * (1 - 2 * error)
    phi: np.ndarray | float = phi0
    if size is not None:
        variance = n_binomial * q * (1 - q) / chromosomes**2
        phi = (1 - 2 * error) ** 2 * variance / (mean * (1 - mean)) + phi0
    return _log_reads(k, n, mean, np.minimum(phi, 1 - 1e-6))


def _log_subtype(
    subtype: int,
    f: np.ndarray,
    homo: tuple[np.ndarray, np.ndarray],
    hetero: tuple[np.ndarray, np.ndarray],
    sizes: tuple[float | None, float | None],
    error: float,
    phi0: float,
    exact: bool,
) -> np.ndarray:
    configurations = _pool_configurations(subtype, f, sizes[0] or 1, sizes[1] or 1)
    terms = [
        _log_pool(k, n, configuration, size, error, phi0, exact)
        for (k, n), configuration, size in zip((homo, hetero), configurations, sizes, strict=True)
    ]
    return terms[0] + terms[1]


def log_likelihoods(
    counts: np.ndarray, error: float, phi0: float, pools: PoolModel
) -> tuple[np.ndarray, np.ndarray]:
    """``log M`` and plug-in ``f``, both (n, 9) in the order of :data:`SUBTYPES`.

    ``counts`` is (n, 4): kf, nf, km, nm.
    """
    exact = pools.exact()
    block_size = _BLOCK
    if exact:
        chromosomes = 2 * int(pools.largest()) + 1
        block_size = max(1000, _EXACT_CELLS // chromosomes)
    log_m = np.empty((len(counts), len(SUBTYPES)))
    freq = np.empty_like(log_m)
    for start in range(0, len(counts), block_size):
        block = slice(start, start + block_size)
        kf, nf, km, nm = counts[block].T.astype(float)
        f_a = _autosomal_frequency(kf, nf, km, nm, error, pools)
        freq[block, 0] = f_a
        log_m[block, 0] = _log_subtype(
            0, f_a, (kf, nf), (km, nm), (pools.size_female, pools.size_male), error, phi0, exact
        )
        for system, first in (("xy", 1), ("zw", 5)):
            if system == "xy":
                homo, hetero, view = (kf, nf), (km, nm), pools
            else:
                homo, hetero, view = (km, nm), (kf, nf), pools.swapped()
            f = _xy_frequencies(*homo, *hetero, error, view)
            sizes = (view.size_female, view.size_male)
            for subtype in range(1, 5):
                column = first + subtype - 1
                freq[block, column] = f[:, subtype - 1]
                log_m[block, column] = _log_subtype(
                    subtype, f[:, subtype - 1], homo, hetero, sizes, error, phi0, exact
                )
    return log_m, freq


def _log_alpha(rho: float) -> np.ndarray:
    """Subtype weights (rho/2, rho/2, (1-rho)/2, (1-rho)/2), as logs."""
    with np.errstate(divide="ignore"):
        return np.log(np.array([rho, rho, 1 - rho, 1 - rho]) / 2)


def log_types(log_m: np.ndarray, rho: dict[str, float]) -> np.ndarray:
    """``log B`` (n, 3): autosomal, XY and ZW likelihoods, summed over the subtypes."""
    return np.stack(
        [log_m[:, 0]]
        + [logsumexp(log_m[:, COLUMNS[s]] + _log_alpha(rho[s]), axis=1) for s in SYSTEMS],
        axis=1,
    )


def type_posteriors(
    log_b: np.ndarray, systems: tuple[str, ...], pi: dict[str, float] | None = None
) -> np.ndarray:
    """(n, 3) posteriors over A and ``systems`` (NaN for the others).

    Without ``pi`` they are the prior-free posteriors of S1-Eq. 4, with it those of Eq. 3.
    """
    active = [0] + [TYPES.index(s) for s in systems]
    out = np.full(log_b.shape, np.nan)
    values = log_b[:, active]
    if pi is not None:
        with np.errstate(divide="ignore"):
            values = values + np.log([pi[TYPES[i]] for i in active])
    out[:, active] = np.exp(values - logsumexp(values, axis=1, keepdims=True))
    return out


# --- EM (section 4) and model choice (section 5) ---


@dataclass
class Fit:
    """One fitted model."""

    systems: tuple[str, ...]
    pi: dict[str, float]
    rho: dict[str, float]
    error: float
    phi0: float
    log_likelihood: float
    n_params: int
    bic: float
    iterations: int
    converged: bool

    def as_dict(self) -> dict[str, Any]:
        return {
            "systems": list(self.systems),
            "pi": self.pi,
            "rho": {s: self.rho[s] for s in self.systems},
            "error": self.error,
            "phi0": self.phi0,
            "log_likelihood": self.log_likelihood,
            "n_params": self.n_params,
            "bic": self.bic,
            "iterations": self.iterations,
            "converged": self.converged,
        }


@dataclass(frozen=True)
class FitOptions:
    error: float = 0.001
    phi0: float | None = None  # None: estimated by calibrate()
    estimate_error: bool = False
    shared_params: int = 0  # parameters estimated before the EM, counted in the BIC


# --- over-dispersion of the pools ---


def pool_overdispersion(counts: np.ndarray, error: float) -> float:
    """Total intra-class correlation of the reads of a pool, assuming autosomal sites.

    With ``d`` the difference of the pool frequencies, ``H`` the unbiased estimate of
    ``p(1-p)`` from the two independent pools and ``c = 1/nf + 1/nm``,
    ``E[d^2] = H (c + phi (2 - c))``. The estimate is the median over blocks of consecutive
    sites of ``sum(d^2 - H c) / sum(H (2 - c))``, so that sex-linked regions, a minority of the
    genome, barely move it. ``counts`` are (n, 4) in genome order.
    """
    if len(counts) == 0:
        return 0.0
    kf, nf, km, nm = counts.T.astype(float)
    pf, pm = kf / nf, km / nm
    h = (pf * (1 - pm) + pm * (1 - pf)) / 2
    c = 1 / nf + 1 / nm
    top = (pf - pm) ** 2 - h * c
    bottom = h * (2 - c)
    n_blocks = len(counts) // BLOCK_SITES
    if n_blocks < MIN_BLOCKS:
        estimate = top.sum() / bottom.sum() if bottom.sum() > 0 else 0.0
    else:
        parts = np.array_split(np.arange(len(counts)), n_blocks)
        ratios = [top[i].sum() / bottom[i].sum() for i in parts if bottom[i].sum() > 0]
        estimate = np.median(ratios) if ratios else 0.0
    # miscalls shrink the frequency differences between chromosomes by (1 - 2e)
    return float(np.clip(estimate / (1 - 2 * error) ** 2, 0.0, PHI_BOUNDS[1]))


def calibrate(
    counts: np.ndarray, pools: PoolModel, options: FitOptions
) -> tuple[PoolModel, FitOptions, dict[str, Any]]:
    """Settle the over-dispersion shared by all models, before the EM.

    With pool sizes, ``phi0`` is what the data show beyond the sampling of ``2N`` chromosomes.
    Without them, the whole over-dispersion is turned into an effective pool size
    ``1 / (2 phi)``, so that each subtype gets its own pool-sampling variance. A ``phi0`` given
    by the user is used as it is.
    """
    info: dict[str, Any] = {"effective_pool_size": None, "total_overdispersion": None}
    if options.phi0 is not None:
        return pools, options, info
    total = pool_overdispersion(counts, options.error)
    info["total_overdispersion"] = total
    if pools.size_female is None or pools.size_male is None:
        size = int(round(float(np.clip(1 / (2 * max(total, 1e-12)), 1.0, MAX_EFFECTIVE_SIZE))))
        info["effective_pool_size"] = size
        pools = replace(
            pools,
            size_female=size if pools.size_female is None else pools.size_female,
            size_male=size if pools.size_male is None else pools.size_male,
        )
        phi0 = 0.0
    else:
        sampled = (1 / (2 * pools.size_female) + 1 / (2 * pools.size_male)) / 2
        phi0 = max(0.0, total - sampled)
    return pools, replace(options, phi0=phi0, shared_params=1), info


def _numeric_step(
    value: float,
    bounds: tuple[float, float],
    objective: Any,
) -> float:
    """The value maximising ``objective``, never worse than the current one."""
    result = minimize_scalar(
        lambda x: -objective(x), bounds=bounds, method="bounded", options={"xatol": 1e-5}
    )
    candidates = [value, float(result.x), bounds[0]]
    return max(candidates, key=objective)


def fit_model(
    counts: np.ndarray,
    weights: np.ndarray,
    systems: tuple[str, ...],
    pools: PoolModel,
    options: FitOptions,
    initial: np.ndarray | None = None,
) -> Fit:
    """EM of one model over the distinct sites ``counts`` (n, 4), seen ``weights`` times each.

    ``options.phi0`` is fixed here (see :func:`calibrate`); None means 0. ``initial`` are the
    sites' ``log M`` at ``options.error`` and ``phi0``, shared between models.
    """
    total = float(weights.sum())
    active = [0] + [TYPES.index(s) for s in systems]
    pi = np.zeros(3)
    pi[0] = 0.98 if systems else 1.0
    for i in active[1:]:
        pi[i] = 0.02 / len(systems)
    rho = {s: 0.5 for s in SYSTEMS}
    error = options.error
    phi0 = options.phi0 or 0.0
    n_params = 2 * len(systems) + options.shared_params + options.estimate_error

    # e is fitted on a subset of the distinct sites, to bound the cost
    if len(counts) > NUMERIC_MAX_ROWS:
        subset = np.random.default_rng(0).choice(len(counts), NUMERIC_MAX_ROWS, replace=False)
        subset.sort()
    else:
        subset = np.arange(len(counts))
    numeric = options.estimate_error
    log_m = log_likelihoods(counts, error, phi0, pools)[0] if initial is None else initial

    def responsibilities(log_m: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
        """Posteriors of the types and, within each type, of the subtypes, and log L."""
        log_b = log_types(log_m, rho)
        with np.errstate(divide="ignore"):
            joint = log_b[:, active] + np.log(pi[active])
        norm = logsumexp(joint, axis=1, keepdims=True)
        s = np.zeros((len(log_m), 3))
        s[:, active] = np.exp(joint - norm)
        within = np.zeros_like(log_m)
        within[:, 0] = 1.0
        for name in systems:
            column = COLUMNS[name]
            within[:, column] = np.exp(
                log_m[:, column] + _log_alpha(rho[name]) - log_b[:, [TYPES.index(name)]]
            )
        return s, within, float(weights @ norm[:, 0])

    stable = 0
    iterations = 0
    converged = False
    previous = None
    while iterations < MAX_ITERATIONS and not converged:
        iterations += 1
        s, within, _ = responsibilities(log_m)
        pi = weights @ s / total
        for name in systems:
            i = TYPES.index(name)
            mass = weights @ s[:, i]
            if mass > 0:
                x_polymorphic = within[:, COLUMNS[name]][:, :2].sum(axis=1)
                share = weights @ (s[:, i] * x_polymorphic) / mass
                rho[name] = float(np.clip(share, 1e-6, 1 - 1e-6))
        if numeric:
            full = np.zeros_like(log_m)
            full[:, 0] = s[:, 0]
            for name in systems:
                full[:, COLUMNS[name]] = s[:, [TYPES.index(name)]] * within[:, COLUMNS[name]]
            q_weights = full[subset] * weights[subset, None]
            used = q_weights.any(axis=0)

            def expected(e: float, q: np.ndarray = q_weights, cols: np.ndarray = used) -> float:
                values, _ = log_likelihoods(counts[subset], e, phi0, pools)
                return float((q[:, cols] * values[:, cols]).sum())

            old = error
            error = _numeric_step(error, ERROR_BOUNDS, expected)
            if error != old:
                log_m, _ = log_likelihoods(counts, error, phi0, pools)
            if iterations > 2 and abs(error - old) / old < NUMERIC_TOLERANCE:
                numeric = False  # settled: only the closed-form updates remain
        current = np.array([*pi[active], *(rho[n] for n in systems), error])
        if previous is not None:
            change = np.abs(current - previous) / np.maximum(np.abs(previous), 1e-3)
            stable = stable + 1 if change.max() < TOLERANCE else 0
            converged = stable >= STABLE_ITERATIONS
        previous = current

    log_likelihood = responsibilities(log_m)[2]
    return Fit(
        systems=systems,
        pi={name: float(pi[i]) for i, name in enumerate(TYPES)},
        rho=dict(rho),
        error=float(error),
        phi0=float(phi0),
        log_likelihood=log_likelihood,
        n_params=int(n_params),
        bic=float(-2 * log_likelihood + n_params * np.log(total)),
        iterations=iterations,
        converged=converged,
    )


def distinct_sites(counts: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Distinct rows of ``counts``, how often each occurs, and the row of each site."""
    rows, inverse, number = np.unique(counts, axis=0, return_inverse=True, return_counts=True)
    return rows, number.astype(float), inverse.ravel()


def fit_all(
    counts: np.ndarray, pools: PoolModel, options: FitOptions, models: tuple[str, ...]
) -> dict[str, Fit]:
    rows, number, _ = distinct_sites(counts)
    initial = log_likelihoods(rows, options.error, options.phi0 or 0.0, pools)[0]
    fits = {}
    for name in models:
        fits[name] = fit_model(rows, number, MODELS[name], pools, options, initial)
        if not fits[name].converged:
            log.warning("sex model %s: the EM did not converge", name)
    return fits


def models_for(mode: str) -> tuple[str, ...]:
    """The models fitted for a ``--sex-model`` value."""
    return {"auto": ("m0", "xy", "zw", "both"), "both": ("m0", "xy", "zw", "both"),
            "xy": ("m0", "xy"), "zw": ("m0", "zw")}[mode]  # fmt: skip


def select_model(fits: dict[str, Fit], mode: str) -> str:
    """The reported model: lowest BIC in ``auto`` (XY+ZW is a diagnostic), else the one asked."""
    if mode != "auto":
        return mode
    return min(("m0", "xy", "zw"), key=lambda name: fits[name].bic)


@dataclass
class Posteriors:
    """Which parameters the site and window posteriors use."""

    systems: tuple[str, ...]  # the systems shown
    rho: dict[str, float]
    error: float
    phi0: float
    pi: dict[str, float]  # of the selected model, for the prior-weighted posteriors


def posterior_settings(fits: dict[str, Fit], mode: str, selected: str) -> Posteriors:
    """In ``auto`` both systems are shown, each with the rho of its own fit."""
    systems = SYSTEMS if mode in ("auto", "both") else (mode,)
    rho = {s: fits[s].rho[s] for s in systems}
    if mode == "both":
        rho = dict(fits["both"].rho)
    for system in SYSTEMS:
        rho.setdefault(system, 0.5)
    chosen = fits[selected]
    return Posteriors(systems, rho, chosen.error, chosen.phi0, chosen.pi)


@dataclass
class SitePosteriors:
    """Per-site results, in the order of the sites."""

    log_b: np.ndarray  # (n, 3)
    prior_free: np.ndarray  # (n, 3)
    prior: np.ndarray  # (n, 3)
    f_auto: np.ndarray
    best: np.ndarray  # most probable (type, subtype), as a column of SUBTYPES
    copies: dict[str, tuple[np.ndarray, np.ndarray]]  # system -> (f_X, f_Y) or (f_Z, f_W)


def _copy_frequencies(within: np.ndarray, f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Frequency of ``b`` on the homogametic and on the sex-limited copy (section 6.3)."""
    a1, a2, a3, a4 = within.T
    f1, f2, f3, f4 = f.T
    shared = a1 * f1 + a2 * (1 - f2) + a4
    limited = a2 + a3 * f3 + a4 * (1 - f4)
    return shared, limited


def site_posteriors(counts: np.ndarray, settings: Posteriors, pools: PoolModel) -> SitePosteriors:
    rows, _, inverse = distinct_sites(counts)
    log_m, freq = log_likelihoods(rows, settings.error, settings.phi0, pools)
    log_b = log_types(log_m, settings.rho)
    prior_free = type_posteriors(log_b, settings.systems)
    prior = type_posteriors(log_b, settings.systems, settings.pi)

    # most probable type (prior-free), then its most probable subtype
    best_type = np.nanargmax(prior_free, axis=1) if len(rows) else np.zeros(0, dtype=int)
    best = np.zeros(len(rows), dtype=np.int64)
    copies = {}
    for system in settings.systems:
        column = COLUMNS[system]
        log_within = log_m[:, column] + _log_alpha(settings.rho[system])
        within = np.exp(log_within - log_b[:, [TYPES.index(system)]])
        here = best_type == TYPES.index(system)
        best[here] = column.start + np.argmax(within[here], axis=1)
        shared, limited = _copy_frequencies(within, freq[:, column])
        copies[system] = (shared[inverse], limited[inverse])
    return SitePosteriors(
        log_b=log_b[inverse],
        prior_free=prior_free[inverse],
        prior=prior[inverse],
        f_auto=freq[inverse, 0],
        best=best[inverse],
        copies=copies,
    )


# --- windows (section 6) ---


def _window_sums(values: np.ndarray, i: np.ndarray, j: np.ndarray) -> np.ndarray:
    total = np.concatenate([[0.0], np.cumsum(values)])
    return total[j] - total[i]


def window_posteriors(
    starts: np.ndarray,
    ends: np.ndarray,
    callable_both: np.ndarray,
    pos: np.ndarray,
    sites: SitePosteriors,
    settings: Posteriors,
    pools: PoolModel,
    min_sites: int,
) -> dict[str, np.ndarray]:
    """Window columns of one contig, from its sorted site positions.

    ``starts``/``ends`` are the 1-based inclusive window limits. The window posterior is the
    normalised geometric mean of the site likelihoods (S1-Eq. 5), and NaN below ``min_sites``.
    """
    i, j = np.searchsorted(pos, starts, "left"), np.searchsorted(pos, ends, "right")
    n = j - i
    enough = n >= max(min_sites, 1)
    mean_log_b = np.full((len(starts), 3), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        for t in range(3):
            mean_log_b[enough, t] = (_window_sums(sites.log_b[:, t], i, j) / n)[enough]
    post = np.full_like(mean_log_b, np.nan)
    if enough.any():
        post[enough] = type_posteriors(mean_log_b[enough], settings.systems)
    out: dict[str, np.ndarray] = {
        "n_sites_model": n.astype(int),
        "post_freq_a": post[:, 0],
        "post_freq_xy": post[:, 1],
        "post_freq_zw": post[:, 2],
    }
    for system in SYSTEMS:
        t = TYPES.index(system)
        shown = system in settings.systems
        out[f"log10_bf_{system}"] = (
            (mean_log_b[:, t] - mean_log_b[:, 0]) / np.log(10) if shown
            else np.full(len(starts), np.nan)
        )  # fmt: skip
    for system, (shared_name, limited_name) in (("xy", ("x", "y")), ("zw", ("z", "w"))):
        names = (f"d_{shared_name}", f"d_{limited_name}", f"d{shared_name}{limited_name}")
        if system not in settings.systems:
            out.update({name: np.full(len(starts), np.nan) for name in names})
            continue
        shared, limited = sites.copies[system]
        sizes = (pools.size_female, pools.size_male)
        if system == "zw":
            sizes = sizes[::-1]
        # sampled copies: 2 N_homo + N_hetero of the shared one, N_hetero of the limited one
        homo, hetero = sizes
        n_shared, n_limited = None, None
        if homo is not None and hetero is not None:
            n_shared, n_limited = 2 * homo + hetero, hetero
        values = (
            2 * shared * (1 - shared) * _correction(n_shared),
            2 * limited * (1 - limited) * _correction(n_limited),
            shared * (1 - limited) + limited * (1 - shared),
        )
        for name, value in zip(names, values, strict=True):
            total = _window_sums(value, i, j)
            with np.errstate(divide="ignore", invalid="ignore"):
                out[name] = np.where(enough & (callable_both > 0), total / callable_both, np.nan)
    return out


def _correction(copies: float | None) -> float:
    """Sample-size correction C / (C - 1), only when the number of copies is known."""
    return copies / (copies - 1) if copies is not None and copies > 1 else 1.0


# --- thinning and parametric bootstrap (section 5) ---


def thin_sites(contig: np.ndarray, pos: np.ndarray, size: int, seed: int = 0) -> np.ndarray:
    """Indices of one random site per ``size`` bp block of each contig."""
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(pos))
    keys = np.column_stack([contig[order], (pos[order] - 1) // size])
    _, first = np.unique(keys, axis=0, return_index=True)
    return np.sort(order[first])


def simulate_null(
    counts: np.ndarray, fit: Fit, pools: PoolModel, rng: np.random.Generator
) -> np.ndarray:
    """Autosomal read counts drawn from the fitted null model at the observed depths."""
    kf, nf, km, nm = counts.T
    f = _autosomal_frequency(kf, nf, km, nm, fit.error, pools)
    drawn = []
    for n, size in ((nf, pools.size_female), (nm, pools.size_male)):
        x = f if size is None else rng.binomial(int(2 * size), f) / int(2 * size)
        p = fit.error + x * (1 - 2 * fit.error)
        if fit.phi0 > _BINOMIAL_BELOW:
            scale = (1 - fit.phi0) / fit.phi0
            p = rng.beta(p * scale, (1 - p) * scale)
        drawn.append(rng.binomial(n, p))
    return np.column_stack([drawn[0], nf, drawn[1], nm])
