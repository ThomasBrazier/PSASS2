"""Per-site statistics (Fst, pool-specific SNPs) and sliding-window summaries."""

from __future__ import annotations

import json
import logging
import math
import multiprocessing
from collections import Counter
from collections.abc import Callable, Iterable, Iterator
from concurrent.futures import Executor, ProcessPoolExecutor, as_completed
from contextlib import AbstractContextManager, nullcontext
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any, TypeVar

import numpy as np
import pandas as pd
from tqdm.contrib.logging import logging_redirect_tqdm

from .bam import (
    BaseMapq,
    ReadCounts,
    contig_lengths,
    count_reads_in,
    parse_region,
    scan_bam,
)
from .counts import INDEL, MULTIALLELIC_SNP, OTHER, ContigCounts, InputError, RecordKinds
from .depthmodel import limited_pool
from .figures import IgvInfo, check_r, render_dashboard, render_figures
from .mask import BedMask
from .poolsfs import detected, fold, pool_sfs
from .progress import Progress
from .segregation import FREQ_BINS, frequency_histogram, psass_bands, segregation_summary
from .sexmodel import FitOptions, ModelSites, PoolModel, model_sites
from .sexrun import SexOptions, run_sex_models
from .sexsystem import infer_sex_system
from .vcf import read_vcf_counts, vcf_contigs
from .view import DASHBOARD_NAME, FILES_NAME, write_dashboard_files

R = TypeVar("R")

log = logging.getLogger("pypsass")


@dataclass(frozen=True)
class Params:
    """Analysis parameters (defaults follow PSASS)."""

    min_depth: int = 10
    indel_size_weight: str = "off"  # on: a specific indel counts its size in bp
    window_size: int = 100_000
    output_resolution: int = 10_000
    freq_het: float = 0.5
    range_het: float | tuple[float, float] = 0.15
    freq_hom: float = 1.0
    range_hom: float | tuple[float, float] = 0.05
    min_fst: float = 0.1
    min_map_quality: int = 20  # of the reads counted in depth
    figure_contigs: int = 20
    sfs_samples: int = 30
    pool_size_female: int | None = None  # diploid individuals
    pool_size_male: int | None = None
    min_alternate_count: int = 2  # FreeBayes defaults
    min_alternate_fraction: float = 0.05
    sequencing_error: float = 0.001
    sex_model: str = "auto"  # off, auto, xy, zw or both
    sex_likelihood: str = "auto"  # exact, betabinomial or auto
    overdispersion: float | None = None  # phi0; None: estimated
    estimate_error: bool = False
    min_minor_reads: int = 2
    min_model_sites: int = 5
    posterior_threshold: float = 0.5  # calibrated on simulated null windows
    bootstrap: int = 0
    sex_min_block: int | None = None  # None: twice the window size

    def __post_init__(self) -> None:
        if self.min_depth < 2:
            raise InputError("--min-depth must be at least 2")
        if self.indel_size_weight not in ("off", "on"):
            raise InputError("--indel-size-weight must be off or on")
        if self.window_size < 1 or self.output_resolution < 1:
            raise InputError("--window-size and --output-resolution must be positive")
        if self.output_resolution > self.window_size:
            raise InputError(
                "--output-resolution must not exceed --window-size "
                "(windows would leave parts of the genome uncovered)"
            )
        for name in ("freq_het", "freq_hom", "range_het", "range_hom"):
            value = getattr(self, name)
            values = value if isinstance(value, tuple) else (value,)
            if not all(0 <= v <= 1 for v in values):
                raise InputError(f"--{name.replace('_', '-')} must be between 0 and 1")
            if isinstance(value, tuple) and (len(value) != 2 or value[0] > value[1]):
                raise InputError(f"--{name.replace('_', '-')} must be MIN,MAX with MIN not above MAX")
        if self.min_map_quality < 0:
            raise InputError("--min-map-quality must not be negative")
        if self.sfs_samples < 2:
            raise InputError("--sfs-samples must be at least 2")
        for pool in ("female", "male"):
            size = getattr(self, f"pool_size_{pool}")
            if size is not None and size < 1:
                raise InputError(f"--pool-size-{pool} must be at least 1")
        if self.min_alternate_count < 1:
            raise InputError("--min-alternate-count must be at least 1")
        if not 0 <= self.min_alternate_fraction < 0.5:
            raise InputError("--min-alternate-fraction must be at least 0 and below 0.5")
        if not 0 < self.sequencing_error < 0.5:
            raise InputError("--sequencing-error must be above 0 and below 0.5")
        if self.figure_contigs < 0:
            raise InputError("--figure-contigs must not be negative")
        self._check_sex_model()

    def _check_sex_model(self) -> None:
        if self.sex_model not in ("off", "auto", "xy", "zw", "both"):
            raise InputError("--sex-model must be off, auto, xy, zw or both")
        if self.sex_likelihood not in ("auto", "betabinomial", "exact"):
            raise InputError("--sex-likelihood must be auto, betabinomial or exact")
        if self.overdispersion is not None and not 0 <= self.overdispersion <= 0.5:
            raise InputError("--overdispersion must be between 0 and 0.5")
        if self.min_minor_reads < 1:
            raise InputError("--min-minor-reads must be at least 1")
        if self.min_model_sites < 1:
            raise InputError("--min-model-sites must be at least 1")
        if not 0.5 <= self.posterior_threshold <= 1:
            raise InputError("--posterior-threshold must be between 0.5 and 1")
        if self.bootstrap < 0:
            raise InputError("--bootstrap must not be negative")
        if self.sex_min_block is not None and self.sex_min_block < 1:
            raise InputError("--sex-min-block must be positive")

    def sex_options(self) -> SexOptions:
        return SexOptions(
            mode=self.sex_model,
            pools=PoolModel(self.pool_size_female, self.pool_size_male, self.sex_likelihood),
            fit=FitOptions(self.sequencing_error, self.overdispersion, self.estimate_error),
            min_sites=self.min_model_sites,
            threshold=self.posterior_threshold,
            bootstrap=self.bootstrap,
            window_size=self.window_size,
            output_resolution=self.output_resolution,
        )


@dataclass
class SiteStats:
    """Statistics for the sites of one contig (ordered by position)."""

    contig: str
    pos: np.ndarray  # 1-based
    alleles: np.ndarray  # (n, K) allele strings, "" where absent
    n_alleles: np.ndarray  # (n,) number of alleles of each site (REF + ALTs)
    freq_f: np.ndarray  # (n, K) allele frequencies in the female pool (nan below min depth)
    freq_m: np.ndarray  # (n, K)
    fst: np.ndarray  # per-site Fst, nan where undefined
    hw: np.ndarray  # within-pool diversity, nan where the site is not usable
    hb: np.ndarray  # between-pool diversity, nan where the site is not usable
    het_f: np.ndarray  # unbiased heterozygosity of the female pool, nan below min depth
    het_m: np.ndarray  # same for the male pool (each pool's depth is tested on its own)
    female_specific: np.ndarray  # bool: some allele is specific to the female pool
    male_specific: np.ndarray
    spec: dict[tuple[str, int], np.ndarray]  # (pool, allele column) -> bool mask


def site_stats(counts: ContigCounts, p: Params) -> SiteStats:
    """Allele frequencies, Fst and pool-specific SNP calls from VCF allele counts.

    Every allele of a (possibly multiallelic) site is treated separately. With allele
    frequencies ``p1_i`` / ``p2_i`` in the two pools, per-site Fst is Hudson-like:
    ``1 - Hw / Hb`` with ``Hw`` the mean of the pools' unbiased heterozygosities
    ``(1 - sum p_i^2) n/(n-1)`` and ``Hb = 1 - sum p1_i p2_i``. Window Fst is the ratio of
    sums ``1 - sum(Hw) / sum(Hb)``, in the spirit of Karlsson et al. (2007).

    An allele is specific to a pool when it is at ``freq_het`` (+/- ``range_het``) in that
    pool and at ``freq_hom`` (+/- ``range_hom``) in the other one. A range given as a
    ``(min, max)`` pair is the frequency interval itself, and its ``freq_*`` is not used.
    """
    c = counts.sorted()
    alleles = c.alleles()
    nf = c.female_depth.astype(float)
    nm = c.male_depth.astype(float)
    ok = (nf >= p.min_depth) & (nm >= p.min_depth)

    def pool_het(allele_counts: np.ndarray, depth: np.ndarray) -> np.ndarray:
        freq = allele_counts / depth[:, None]
        het = (1 - (freq**2).sum(axis=1)) * depth / (depth - 1)
        return np.where(depth >= p.min_depth, het, np.nan)

    with np.errstate(divide="ignore", invalid="ignore"):
        het_f, het_m = pool_het(c.female, nf), pool_het(c.male, nm)
        pf = np.where(ok[:, None], c.female / nf[:, None], np.nan)
        pm = np.where(ok[:, None], c.male / nm[:, None], np.nan)
        hw = (het_f + het_m) / 2
        hb = 1 - (pf * pm).sum(axis=1)
        usable = ok & (hb > 1e-9)
        fst = np.where(usable, 1 - hw / hb, np.nan)

    def near(freq: np.ndarray, centre: float, rng: float | tuple[float, float]) -> np.ndarray:
        with np.errstate(invalid="ignore"):
            if isinstance(rng, tuple):  # explicit MIN,MAX frequencies: the centre is not used
                return (freq >= rng[0]) & (freq <= rng[1])
            return np.abs(freq - centre) <= rng

    spec: dict[tuple[str, int], np.ndarray] = {}
    for k in range(alleles.shape[1]):
        present = alleles[:, k] != ""
        spec[("female", k)] = (
            present
            & near(pf[:, k], p.freq_het, p.range_het)
            & near(pm[:, k], p.freq_hom, p.range_hom)
        )
        spec[("male", k)] = (
            present
            & near(pm[:, k], p.freq_het, p.range_het)
            & near(pf[:, k], p.freq_hom, p.range_hom)
        )
    n = len(c)

    def any_specific(pool: str) -> np.ndarray:
        masks = [m for (name, _), m in spec.items() if name == pool]
        return np.any(masks, axis=0) if masks else np.zeros(n, dtype=bool)

    return SiteStats(
        contig=c.contig,
        pos=c.pos,
        alleles=alleles,
        n_alleles=(alleles != "").sum(axis=1),
        freq_f=pf,
        freq_m=pm,
        fst=fst,
        hw=np.where(usable, hw, np.nan),
        hb=np.where(usable, hb, np.nan),
        het_f=het_f,
        het_m=het_m,
        female_specific=any_specific("female"),
        male_specific=any_specific("male"),
        spec=spec,
    )


MAPQ_COLUMNS = ["mapq_female", "mapq_male"]
SNP_COLUMNS = [
    "contig", "pos", "n_alleles", "pool", "ref", "allele", *MAPQ_COLUMNS,
]  # fmt: skip
INDEL_COLUMNS = [
    "contig", "pos", "n_alleles", "pool", "ref", "allele", "size", *MAPQ_COLUMNS,
]  # fmt: skip
FST_COLUMNS = ["contig", "pos", "n_alleles", "fst", *MAPQ_COLUMNS]


def specific_sizes(s: SiteStats) -> dict[tuple[str, int], np.ndarray]:
    """The size in bp of each pool-specific allele of indel records, 0 where it is not specific.

    The size is the length difference between the allele and its partner, the most-read other
    allele of the pool where it is heterozygous, and at least 1. The length difference to REF would
    not do: the specific allele is often REF itself, the one the X (or Z) carries. A partner that
    is not a sequence (``*``, symbolic) gives 1.
    """
    sizes = {key: np.zeros(len(s.pos), dtype=np.int64) for key in s.spec}
    for (pool, k), mask in s.spec.items():
        rows = np.flatnonzero(mask)
        others = np.array((s.freq_f if pool == "female" else s.freq_m)[rows])
        others[:, k] = -1
        partner = others.argmax(axis=1)
        for row, other, freq in zip(rows, partner, others.max(axis=1), strict=True):
            allele, mate = s.alleles[row, k], s.alleles[row, other]
            sequences = freq > 0 and set(allele + mate) <= set("ACGTN")
            sizes[pool, k][row] = max(1, abs(len(allele) - len(mate))) if sequences else 1
    return sizes


def specific_frame(
    s: SiteStats, mapq_f: np.ndarray, mapq_m: np.ndarray, columns: list[str] = SNP_COLUMNS
) -> pd.DataFrame:
    """Pool-specific alleles: one row per (site, specific allele), with the sites' mean MAPQ.

    ``columns`` is ``SNP_COLUMNS``, or ``INDEL_COLUMNS``, which add the size of the specific
    allele (see :func:`specific_sizes`).
    """
    sizes = specific_sizes(s) if "size" in columns else None
    rows = [
        pd.DataFrame(
            {
                "contig": s.contig,
                "pos": s.pos[mask],
                "n_alleles": s.n_alleles[mask],
                "pool": pool,
                "ref": s.alleles[mask, 0],
                "allele": s.alleles[mask, k],
                "mapq_female": mapq_f[mask],
                "mapq_male": mapq_m[mask],
                **({} if sizes is None else {"size": sizes[pool, k][mask]}),
            }
        )
        for (pool, k), mask in s.spec.items()
        if mask.any()
    ]
    if not rows:
        return pd.DataFrame(columns=columns)
    return pd.concat(rows)[columns].sort_values("pos", kind="stable").reset_index(drop=True)


def fst_frame(s: SiteStats, min_fst: float, mapq_f: np.ndarray, mapq_m: np.ndarray) -> pd.DataFrame:
    """Sites whose Fst is at least ``min_fst``, with their mean MAPQ."""
    keep = s.fst >= min_fst  # nan compares False
    return pd.DataFrame(
        {
            "contig": s.contig,
            "pos": s.pos[keep],
            "n_alleles": s.n_alleles[keep],
            "fst": s.fst[keep],
            "mapq_female": mapq_f[keep],
            "mapq_male": mapq_m[keep],
        }
    )


def _ratio_or_nan(numerator: np.ndarray, denominator: np.ndarray) -> np.ndarray:
    """Element-wise ``numerator / denominator``, NaN where the denominator is not positive."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(denominator > 0, numerator / denominator, np.nan)


def _mean_mapq(mapq: BaseMapq) -> np.ndarray:
    return _ratio_or_nan(mapq.total, mapq.n_reads)


def site_mapq(pos: np.ndarray, lo: int, mapq: BaseMapq) -> np.ndarray:
    """Mean mapping quality of the reads at each 1-based site; ``lo`` is ``mapq``'s first base."""
    idx = pos - 1 - lo
    inside = (idx >= 0) & (idx < len(mapq.total))
    out = np.full(len(pos), np.nan)
    out[inside] = _mean_mapq(mapq)[idx[inside]]
    return out


def _cumsum0(x: np.ndarray) -> np.ndarray:
    return np.concatenate([[0], np.cumsum(x)])


def _pca_site_sums(s: SiteStats, usable: np.ndarray) -> list[np.ndarray]:
    """Per-site sums over the alleles of usable sites: points, f, m, f², m² and f·m.

    Every allele is a point (female frequency, male frequency), which makes the PCA independent
    of which allele the VCF calls REF.
    """
    f, m = np.nan_to_num(s.freq_f), np.nan_to_num(s.freq_m)
    points = (s.alleles != "").sum(axis=1)
    sums = [points, f.sum(axis=1), m.sum(axis=1)]
    sums += [(f * f).sum(axis=1), (m * m).sum(axis=1), (f * m).sum(axis=1)]
    return [np.where(usable, x, 0.0) for x in sums]


def _pool_axes(
    n_sites: np.ndarray,
    points: np.ndarray,
    f: np.ndarray,
    m: np.ndarray,
    ff: np.ndarray,
    mm: np.ndarray,
    fm: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """First PCA axis of the (female, male) frequency points of a window, from sums over them.

    Returns the loadings of the female and of the male pool on the first axis (a unit vector,
    closed form for a 2x2 covariance matrix) and the share of the variance it carries. The sign is
    set so that the female loading is >= 0: a male loading of the same sign means the pools vary
    together, the opposite sign that they vary in opposite directions. All are NaN below 2 sites
    and without variance.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        var_f = ff / points - (f / points) ** 2
        var_m = mm / points - (m / points) ** 2
        cov = fm / points - f * m / points**2
        total = var_f + var_m
        largest = total / 2 + np.sqrt(((var_f - var_m) / 2) ** 2 + cov**2)
        defined = (n_sites >= 2) & (total > 1e-12)
        theta = 0.5 * np.arctan2(2 * cov, var_f - var_m)  # in (-pi/2, pi/2]
        load_f = np.where(defined, np.cos(theta), np.nan)
        load_m = np.where(defined, np.sin(theta), np.nan)
        share = np.where(defined, largest / total, np.nan)
    # rounding errors of the sliding sums
    return np.clip(load_f, 0.0, 1.0), np.clip(load_m, -1.0, 1.0), np.clip(share, 0.5, 1.0)


def _indel_sums(
    stats: SiteStats | None, starts: np.ndarray, ends: np.ndarray, size_weight: bool
) -> tuple[np.ndarray, ...]:
    """Indel records of each window: used, female-specific and male-specific ones, then the
    female and male counts to report.

    The first three count records. The reported counts are the same, or with ``size_weight`` the
    sum of the records' sizes: a record counts once per pool, with the largest size of its
    specific alleles.
    """
    if stats is None:
        zeros = np.zeros(len(starts))
        return zeros, zeros, zeros, zeros, zeros
    pos0 = stats.pos - 1
    i, j = np.searchsorted(pos0, starts, "left"), np.searchsorted(pos0, ends, "left")
    flags = [np.nan_to_num(stats.hb) > 0, stats.female_specific, stats.male_specific]
    if size_weight:
        sizes = specific_sizes(stats)
        for pool in ("female", "male"):
            own = [size for (name, _), size in sizes.items() if name == pool]
            flags.append(np.max(own, axis=0))
    sums = [c[j] - c[i] for c in (_cumsum0(x.astype(float)) for x in flags)]
    return tuple(sums) if size_weight else (*sums, sums[1], sums[2])


def window_frame(
    contig: str,
    lo: int,
    hi: int,
    stats: SiteStats | None,
    depth_f: np.ndarray,
    depth_m: np.ndarray,
    p: Params,
    masked: np.ndarray | None = None,
    mapq_f: BaseMapq | None = None,
    mapq_m: BaseMapq | None = None,
    starts_end: int | None = None,
    kinds: RecordKinds | None = None,
    indel_stats: SiteStats | None = None,
) -> pd.DataFrame:
    """Sliding windows of ``window_size`` every ``output_resolution`` bp over ``[lo, hi)``.

    With ``starts_end``, only the windows starting before it are made (the windows of one chunk
    of a contig); their data and their end, clipped at ``hi``, still come from ``[lo, hi)``.

    ``depth_f``/``depth_m`` are per-base depths over ``[lo, hi)``. ``masked`` flags the bases
    of ``[lo, hi)`` left out of depth and heterozygosity; masked sites must already be absent from
    ``stats``. Fully masked windows are kept, with NaN statistics. ``mapq_f``/``mapq_m`` give
    the mean mapping quality over all read bases of the window's unmasked bases.

    ``depth_f``/``depth_m`` give the depth columns. Callable bases count all the reads of
    ``mapq_f``/``mapq_m`` when given, whatever their MAPQ.
    The window's ``n_callable_sites`` are the unmasked bases with read depth >= ``min_depth`` in
    at least one pool; it is the denominator of the average heterozygosities, of the multiallelic
    proportion and of the indel proportion. ``kinds`` classifies every VCF record of the range,
    whether or not it is analysed: multiallelic SNPs and indels are counted on it, on the
    callable bases.

    ``prop_female_snps``/``prop_male_snps`` are the pool-specific SNP counts over
    ``n_sites_used``, and ``ratio_male_female_snps`` is ``male_snps / female_snps``; each is NaN
    when its denominator is 0. ``diff_female_male_snps`` is ``female_snps - male_snps``: 0 for no
    difference, negative for a male bias and positive for a female bias.

    The ``*_indels`` columns are the same for the indels of ``indel_stats``, with the
    proportions over ``n_indels_used``, the indel records used as ``n_sites_used`` counts the
    SNP sites. Indels enter no other statistic. With ``indel_size_weight`` on, ``female_indels``,
    ``male_indels`` and their ratio and difference sum the sizes of the specific indels (bp); the
    proportions still count records.
    """
    starts =np.arange(lo, hi if starts_end is None else min(starts_end, hi), p.output_resolution)
    ends = np.minimum(starts + p.window_size, hi)
    if masked is None:
        masked = np.zeros(hi - lo, dtype=bool)
    if stats is None:
        pos0 = np.empty(0, dtype=np.int64)
        zeros = np.zeros(0)
        hw, hb, nsite, sf, sm, het_f, het_m = (zeros,) * 7
        pca_sums = [zeros] * 6
    else:
        pos0 = stats.pos - 1
        # unusable sites (nan) contribute nothing to the window sums
        hw, hb = np.nan_to_num(stats.hw), np.nan_to_num(stats.hb)
        nsite = (hb > 0).astype(float)
        sf, sm = stats.female_specific.astype(float), stats.male_specific.astype(float)
        het_f, het_m = stats.het_f, stats.het_m
        pca_sums = _pca_site_sums(stats, hb > 0)
    i, j = np.searchsorted(pos0, starts, "left"), np.searchsorted(pos0, ends, "left")

    def wsum(x: np.ndarray) -> np.ndarray:
        c = _cumsum0(x)
        return c[j] - c[i]

    sum_hw, sum_hb, n_sites_used = wsum(hw), wsum(hb), wsum(nsite)
    female_snps, male_snps = wsum(sf), wsum(sm)
    n_indels_used, female_records, male_records, female_indels, male_indels = _indel_sums(
        indel_stats, starts, ends, p.indel_size_weight == "on"
    )
    # SNP sites of the window left out of the statistics: below min depth, or no difference
    n_sites_dropped = (j - i) - n_sites_used
    pc1_female, pc1_male, pc1_var = _pool_axes(n_sites_used, *(wsum(x) for x in pca_sums))
    fst = 1 - _ratio_or_nan(sum_hw, sum_hb)

    def base_sum(x: np.ndarray) -> np.ndarray:
        c = _cumsum0(x)
        return c[ends - lo] - c[starts - lo]

    def on_bases(bases: np.ndarray) -> np.ndarray:
        """Which sites lie on the flagged bases of ``[lo, hi)``."""
        idx = pos0 - lo
        inside = (idx >= 0) & (idx < len(bases))
        flagged = np.zeros(len(pos0), dtype=bool)
        flagged[inside] = bases[idx[inside]]
        return flagged

    # callable bases count every read, as the VCF's AD does: sites are divided by these bases, so
    # the minimum MAPQ of the depth must not apply
    reads_f = depth_f if mapq_f is None else mapq_f.n_reads
    reads_m = depth_m if mapq_m is None else mapq_m.n_reads
    callable_any = ((reads_f >= p.min_depth) | (reads_m >= p.min_depth)) & ~masked
    n_callable_sites = base_sum(callable_any)
    on_callable = on_bases(callable_any)

    def record_count(kind: int) -> np.ndarray:
        """VCF records of this kind on the callable bases, by window."""
        if kinds is None or len(kinds) == 0:
            return np.zeros(len(starts))
        idx = kinds.pos - 1 - lo
        inside = (idx >= 0) & (idx < len(callable_any))
        flagged = np.zeros(len(idx), dtype=bool)
        flagged[inside] = callable_any[idx[inside]]
        c = _cumsum0(((kinds.kind == kind) & flagged).astype(float))
        a, b = np.searchsorted(kinds.pos - 1, starts, "left"), np.searchsorted(kinds.pos - 1, ends, "left")
        return c[b] - c[a]

    n_indels = record_count(INDEL)

    def avg_het(het: np.ndarray) -> np.ndarray:
        # used sites only, so that both pools sum over the same sites
        total = wsum(np.where((hb > 0) & on_callable, np.nan_to_num(het), 0.0))
        return _ratio_or_nan(total, n_callable_sites)

    n_unmasked = base_sum(~masked)
    n_callable_both = base_sum((reads_f >= p.min_depth) & (reads_m >= p.min_depth) & ~masked)

    def mean_depth(d: np.ndarray) -> np.ndarray:
        return _ratio_or_nan(base_sum(d * ~masked), n_unmasked)

    def mean_mapq(mapq: BaseMapq | None) -> np.ndarray:
        if mapq is None:
            return np.full(len(starts), np.nan)
        n_reads = base_sum(mapq.n_reads * ~masked)
        return _ratio_or_nan(base_sum(mapq.total * ~masked), n_reads)

    def prop_multimap(mapq: BaseMapq | None) -> np.ndarray:
        if mapq is None:
            return np.full(len(starts), np.nan)
        n_reads = base_sum(mapq.n_reads * ~masked)
        return _ratio_or_nan(base_sum(mapq.n_multi * ~masked), n_reads)

    return pd.DataFrame(
        {
            "contig": contig,
            "start": starts + 1,
            "end": ends,
            "pos": (starts + ends + 1) // 2,
            "n_sites_used": n_sites_used.astype(int),
            "n_sites_dropped": n_sites_dropped.astype(int),
            "n_callable_sites": n_callable_sites.astype(int),
            "fst": fst,
            "pc1_female": pc1_female,
            "pc1_male": pc1_male,
            "pc1_var": pc1_var,
            "avg_het_female": avg_het(het_f),
            "avg_het_male": avg_het(het_m),
            "female_snps": female_snps.astype(int),
            "male_snps": male_snps.astype(int),
            "prop_female_snps": _ratio_or_nan(female_snps, n_sites_used),
            "prop_male_snps": _ratio_or_nan(male_snps, n_sites_used),
            "ratio_male_female_snps": _ratio_or_nan(male_snps, female_snps),
            "diff_female_male_snps": (female_snps - male_snps).astype(int),
            "n_indels_used": n_indels_used.astype(int),
            "female_indels": female_indels.astype(int),
            "male_indels": male_indels.astype(int),
            "prop_female_indels": _ratio_or_nan(female_records, n_indels_used),
            "prop_male_indels": _ratio_or_nan(male_records, n_indels_used),
            "ratio_male_female_indels": _ratio_or_nan(male_indels, female_indels),
            "diff_female_male_indels": (female_indels - male_indels).astype(int),
            "depth_female": mean_depth(depth_f),
            "depth_male": mean_depth(depth_m),
            "avg_mapq_female": mean_mapq(mapq_f),
            "avg_mapq_male": mean_mapq(mapq_m),
            "prop_multiallelic_sites": _ratio_or_nan(
                record_count(MULTIALLELIC_SNP), n_callable_sites
            ),
            "n_indels": n_indels.astype(int),
            "prop_indels": _ratio_or_nan(n_indels, n_callable_sites),
            "prop_multimap_female": prop_multimap(mapq_f),
            "prop_multimap_male": prop_multimap(mapq_m),
            "n_callable_both": n_callable_both.astype(int),
        }
    )


def add_relative_depth(windows: pd.DataFrame) -> pd.DataFrame:
    """Add depth relative to each pool's median window depth, and the female / male ratio.

    ``depth_ratio`` is the ratio on its natural scale (1: equal depth), ``depth_ratio_log2`` its log2.
    """
    out = windows.copy()
    for pool in ("female", "male"):
        med = out[f"depth_{pool}"].median()
        out[f"rel_depth_{pool}"] = out[f"depth_{pool}"] / med if med > 0 else np.nan
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = out["rel_depth_female"] / out["rel_depth_male"]
        log_ratio = np.log2(ratio)
    out["depth_ratio"] = pd.Series(ratio, index=out.index).replace([np.inf, -np.inf], np.nan)
    out["depth_ratio_log2"] = pd.Series(log_ratio, index=out.index).replace([np.inf, -np.inf], np.nan)
    return out


def _robust_z(x: pd.Series) -> pd.Series:
    """Distance from the median in robust standard deviations (1.4826 MAD); NaN without spread."""
    med = x.median()
    mad = (x - med).abs().median()
    if not mad > 0:
        return pd.Series(np.nan, index=x.index)
    return (x - med) / (1.4826 * mad)


def add_sex_linkage_score(windows: pd.DataFrame) -> pd.DataFrame:
    """Add ``sex_linkage_score``: one signed score per window combining independent sex signals.

    Four signals are each standardised against all windows with a robust z-score (median and MAD,
    so the sex-linked windows, a minority, barely move the reference): Fst, the absolute depth
    log2 ratio, and the densities of pool-specific SNPs and of pool-specific indels per callable
    base. Negative z-scores carry no sex signal and count as 0. The score is the mean over the
    signals defined for the window (NaN when none is).

    The sign tells the system: positive when the male pool carries the pool-specific SNPs (XY-like),
    negative when the female pool does (ZW-like). With equal counts the depth decides: where one
    pool nearly has no reads (``limited_pool``), the sign is that of the pool with the sequence.
    So it is where the depths differ more than 4-fold. Otherwise the pool with the lower depth is
    taken as hemizygous: positive when it is the male one (``depth_ratio_log2`` > 0), negative when
    it is the female one. Without either, positive.
    """
    out = windows.copy()
    def density(kind: str) -> pd.Series:
        with np.errstate(divide="ignore", invalid="ignore"):
            value = (out[f"female_{kind}"] + out[f"male_{kind}"]) / out["n_callable_sites"]
        return value.replace([np.inf, -np.inf], np.nan)

    signals = [out["fst"], out["depth_ratio_log2"].abs(), density("snps"), density("indels")]
    z = pd.concat([_robust_z(x).clip(lower=0) for x in signals], axis=1)
    score = z.mean(axis=1, skipna=True)
    snp_sign = np.sign(out["male_snps"] - out["female_snps"])
    ratio = out["depth_ratio_log2"]
    # hemizygosity halves the depth: beyond 4-fold, the sequence is that of the deeper pool
    depth_sign = np.sign(ratio).where(~(ratio.abs() > 2), -np.sign(ratio)).fillna(0)
    limited = pd.Series(
        limited_pool(
            out["rel_depth_female"].to_numpy(dtype=float),
            out["rel_depth_male"].to_numpy(dtype=float),
        ),
        index=out.index,
    )
    depth_sign = limited.where(limited != 0, depth_sign)
    sign = snp_sign.where(snp_sign != 0, depth_sign)
    out["sex_linkage_score"] = score * np.where(sign == 0, 1, sign)
    return out


@dataclass
class Outputs:
    windows: Path
    snps: Path
    fst_sites: Path
    figures: Path | None
    dashboard: Path | None
    qc: Path
    summary: Path
    dashboard_files: Path | None = None  # the BAM and VCF files, for pypsass-view
    sfs: Path | None = None  # the pool-model SFS, only with a pool size
    sex_sites: Path | None = None  # unless --sex-model off
    indels: Path | None = None  # the pool-specific indels


def _names(names: Iterable[str]) -> str:
    names = sorted(names)
    return ", ".join(repr(n) for n in names[:5]) + (", ..." if len(names) > 5 else "")


def check_same_contigs(bam: dict[str, int], vcf: dict[str, int | None]) -> None:
    """Require the BAM and VCF to describe the same contigs (names, and lengths if declared)."""
    if not vcf:
        return  # no ##contig lines: the sites themselves are checked after reading
    only_bam, only_vcf = set(bam) - set(vcf), set(vcf) - set(bam)
    problems = []
    if only_vcf:
        problems.append(f"{len(only_vcf)} in the VCF only ({_names(only_vcf)})")
    if only_bam:
        problems.append(f"{len(only_bam)} in the BAM only ({_names(only_bam)})")
    if problems:
        raise InputError(
            "contig names differ between BAM and VCF: " + "; ".join(problems) + ". "
            "Use the same reference (and naming, e.g. 'chr1' vs '1') for both"
        )
    diff = [n for n in bam if vcf[n] is not None and vcf[n] != bam[n]]
    if diff:
        raise InputError(
            f"contig lengths differ between BAM and VCF for {_names(diff)}: "
            "they were not made from the same reference"
        )


def _duplicate_pct(c: ReadCounts) -> float:
    """Duplicates as a percentage of the mapped reads (NaN without mapped reads)."""
    return 100 * c.duplicates / c.mapped if c.mapped else np.nan


def _report_duplicates(reads: dict[str, ReadCounts], bams: dict[str, Path]) -> None:
    """Log the duplicates left out of depth and MAPQ; warn if a BAM has none flagged."""
    for pool, c in reads.items():
        if not c.mapped:
            continue
        log.info(
            "%s: %s duplicate reads (%.2f%% of mapped reads) excluded from depth and MAPQ",
            pool, f"{c.duplicates:,}", _duplicate_pct(c),
        )  # fmt: skip
        if c.duplicates == 0:
            log.warning(
                "no read of %s is flagged as duplicate: duplicates were probably not marked "
                "(samtools markdup), so they count in depth and MAPQ",
                bams[pool],
            )


def write_qc_report(
    path: Path,
    reads: dict[str, ReadCounts],
    depths: pd.DataFrame,
    region: str | None,
    mask: Path | None = None,
    sex_model: str | None = None,
    sex_system: dict[str, Any] | None = None,
) -> None:
    """Write the read counts of each pool and the mean depth of each analysed contig.

    Read counts always describe the whole BAM files; mean depth leaves out masked bases.
    ``sex_model`` is the selected sex-linkage model, if one was selected from the data, and
    ``sex_system`` the verdict of :func:`infer_sex_system`, unless ``--sex-model off``.
    """
    read_table = pd.DataFrame(
        [
            {
                "pool": pool,
                "uniquely_mapped": c.unique,
                "multi_mapped": c.multi,
                "unmapped": c.unmapped,
                "total": c.total,
                "duplicates": c.duplicates,
                "duplicates_pct": _duplicate_pct(c),
            }
            for pool, c in reads.items()
        ]
    )
    scope = f"region {region}" if region else "whole contigs"
    with path.open("w") as fh:
        fh.write("# pypsass QC report\n")
        if mask is not None:
            fh.write(f"Mask: {mask}\n")
        reads_scope = "whole BAM files, mask not applied" if mask is not None else "whole BAM files"
        fh.write(f"\n## Reads ({reads_scope})\n")
        read_table.to_csv(fh, sep="\t", index=False, float_format="%.2f", na_rep="NA")
        fh.write(f"\n## Mean depth per contig ({scope})\n")
        depths.to_csv(fh, sep="\t", index=False, float_format="%.6g", na_rep="NA")
        if sex_system is not None:
            fh.write(
                "\n## Sex system\n"
                f"system\t{sex_system['system']}\n"
                f"genome_sex\t{sex_system['genome_sex']}\n"
                f"reference_sex\t{sex_system['reference_sex'] or 'NA'}\n"
                f"support\t{','.join(sex_system['support']) or 'NA'}\n"
                f"reason\t{sex_system['reason']}\n"
            )
            for note in sex_system["notes"]:
                fh.write(f"note\t{note}\n")
        if sex_model == "m0":
            fh.write(
                "\n## Sex-linkage model\n"
                "No sex chromosome was selected genome-wide (lowest BIC). The window and site "
                "posteriors only compare the types with each other: they are weak evidence.\n"
            )


def _remove_masked_sites(tables: dict[str, ContigCounts], bed: BedMask) -> dict[str, ContigCounts]:
    """Drop masked sites and records, and the contigs left with neither."""
    kept = {c: t.without_masked(lambda pos0, c=c: bed.sites(c, pos0)) for c, t in tables.items()}
    return {c: t for c, t in kept.items() if len(t) > 0 or (t.kinds is not None and len(t.kinds))}


def _analysis_bounds(lengths: dict[str, int], region: str | None) -> dict[str, tuple[int, int]]:
    """Half-open ``(lo, hi)`` range to analyse on each contig: the region, or whole contigs."""
    if not region:
        return {name: (0, length) for name, length in lengths.items()}
    contig, start, end = parse_region(region, lengths)
    if contig not in lengths:
        raise InputError(f"contig {contig!r} not found in the BAM files")
    lo = 0 if start is None else start
    hi = lengths[contig] if end is None else min(end, lengths[contig])
    if lo >= hi:
        raise InputError(
            f"region {region!r} starts beyond the end of {contig} ({lengths[contig]} bp)"
        )
    return {contig: (lo, hi)}


def _read_site_tables(
    vcf: Path,
    female_sample: str,
    male_sample: str,
    region: tuple[str, int, int] | None,
    biallelic_snps: bool,
    lengths: dict[str, int],
    bed: BedMask | None,
) -> dict[str, ContigCounts]:
    """Allele counts of the VCF sites to analyse, by contig, outside the mask."""
    tables = {
        t.contig: t
        for t in read_vcf_counts(vcf, female_sample, male_sample, region, biallelic_snps)
    }
    # contigs with records only (no analysed site) that the BAM files lack are ignored
    tables = {
        c: t for c, t in tables.items() if len(t) > 0 or t.indels is not None or c in lengths
    }
    unknown = set(tables) - set(lengths)
    if unknown:  # only reachable when the VCF header declares no contigs
        raise InputError(
            f"{len(unknown)} VCF contig(s) not found in the BAM files ({_names(unknown)}): "
            "contig names must be the same in BAM and VCF"
        )
    if bed is not None:
        tables = _remove_masked_sites(tables, bed)
    if not any(len(t) for t in tables.values()):
        log.warning(
            "no SNP site found in the VCF (in the region and outside the mask, if given): "
            "no Fst or SNP calls"
        )
    return tables


CHUNK_BP = 5_000_000  # contigs are analysed in chunks of about this size, in parallel


@dataclass(frozen=True)
class ChunkTask:
    """One chunk of a contig to analyse: the windows starting in ``[c0, c1)``.

    Its data cover ``[c0, data_hi)``, the bases of those windows. Sites, QC depth and read counts
    are those of ``[c0, c1)`` only, so that adjacent chunks never count anything twice.
    """

    contig: str
    c0: int
    c1: int
    data_hi: int
    counts: ContigCounts | None  # the VCF sites of [c0, data_hi)
    bams: tuple[Path, Path]
    bed: BedMask | None
    params: Params


@dataclass(frozen=True)
class DepthSums:
    """Sums for the QC mean depth of a contig over its unmasked bases, from its chunks."""

    bases: int
    masked: int
    female: int
    male: int

    def __add__(self, other: DepthSums) -> DepthSums:
        return DepthSums(
            self.bases + other.bases,
            self.masked + other.masked,
            self.female + other.female,
            self.male + other.male,
        )

    def row(self, contig: str) -> dict[str, object]:
        unmasked = self.bases - self.masked
        return {
            "contig": contig,
            "bases": self.bases,
            "masked_bases": self.masked,
            "female_mean_depth": self.female / unmasked if unmasked else np.nan,
            "male_mean_depth": self.male / unmasked if unmasked else np.nan,
        }


def sfs_projection(
    counts: np.ndarray, depth: np.ndarray, n: int, folded: bool = True
) -> np.ndarray:
    """Site frequency spectrum, by hypergeometric projection of read counts to ``n``.

    ``counts`` are the read counts of one allele and ``depth`` the total reads of the sites, which
    must be at least ``n``. Each site spreads one unit over the number of reads of that allele
    among ``n`` reads drawn without replacement. Return the sums over the sites: unfolded, in
    ``n + 1`` bins (0..n), or folded to the minor allele, in ``n // 2 + 1`` bins.
    """
    unfolded, fold = _sfs_both(counts, depth, n)
    return fold if folded else unfolded


def _sfs_both(counts: np.ndarray, depth: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    """The unfolded and the folded spectra of :func:`sfs_projection`, from one projection."""
    unfolded = np.zeros(n + 1)
    if len(counts) > 0:
        pairs, multiplicity = np.unique(
            np.column_stack([counts, depth]).astype(np.int64), axis=0, return_counts=True
        )
        for (k, d), times in zip(pairs, multiplicity, strict=True):
            k, d = int(k), int(d)
            lo, hi = max(0, n - (d - k)), min(n, k)
            pmf = np.zeros(n + 1)
            for x in range(lo, hi + 1):
                pmf[x] = math.exp(
                    _log_choose(k, x) + _log_choose(d - k, n - x) - _log_choose(d, n)
                )
            unfolded += times * pmf
    folded = (unfolded + unfolded[::-1])[: n // 2 + 1]
    if n % 2 == 0:
        folded[n // 2] /= 2  # the middle bin was counted twice
    return unfolded, folded


def _log_choose(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


@dataclass
class GenomeSums:
    """Genome-wide sums of one chunk: Fst terms, site counts and the pools' folded SFS."""

    sum_hw: float
    sum_hb: float
    n_records: int  # VCF records, whatever their kind
    n_snps: int  # biallelic SNP sites kept for the analysis
    n_multiallelic: int
    n_indels: int
    n_other: int
    n_below_min_depth: int  # kept SNP sites below --min-depth in a pool
    n_usable: int  # sites in the Fst
    sfs_female: np.ndarray
    sfs_male: np.ndarray
    usfs_female: np.ndarray  # unfolded, by ALT allele
    usfs_male: np.ndarray
    sfs_skipped_female: int  # biallelic sites below the SFS sample size, per pool
    sfs_skipped_male: int
    # biallelic sites by (ALT reads, depth), for the pool-model SFS
    pool_counts_female: Counter = field(default_factory=Counter)
    pool_counts_male: Counter = field(default_factory=Counter)
    # biallelic sites by (male, female) ALT frequency bin
    freq_hist: np.ndarray = field(
        default_factory=lambda: np.zeros((FREQ_BINS, FREQ_BINS), dtype=np.int64)
    )

    def __add__(self, other: GenomeSums) -> GenomeSums:
        return GenomeSums(
            self.sum_hw + other.sum_hw,
            self.sum_hb + other.sum_hb,
            self.n_records + other.n_records,
            self.n_snps + other.n_snps,
            self.n_multiallelic + other.n_multiallelic,
            self.n_indels + other.n_indels,
            self.n_other + other.n_other,
            self.n_below_min_depth + other.n_below_min_depth,
            self.n_usable + other.n_usable,
            self.sfs_female + other.sfs_female,
            self.sfs_male + other.sfs_male,
            self.usfs_female + other.usfs_female,
            self.usfs_male + other.usfs_male,
            self.sfs_skipped_female + other.sfs_skipped_female,
            self.sfs_skipped_male + other.sfs_skipped_male,
            self.pool_counts_female + other.pool_counts_female,
            self.pool_counts_male + other.pool_counts_male,
            self.freq_hist + other.freq_hist,
        )


def genome_sums(
    counts: ContigCounts | None, stats: SiteStats | None, kinds: RecordKinds | None,
    c1: int, p: Params,
) -> GenomeSums:  # fmt: skip
    """The chunk's genome-wide sums over its own sites (position up to ``c1``)."""
    n_bins = p.sfs_samples // 2 + 1
    n_bins_u = p.sfs_samples + 1
    sums = GenomeSums(0.0, 0.0, 0, 0, 0, 0, 0, 0, 0, np.zeros(n_bins), np.zeros(n_bins),
                      np.zeros(n_bins_u), np.zeros(n_bins_u), 0, 0)  # fmt: skip
    if kinds is not None and len(kinds) > 0:
        kind = kinds.kind[kinds.pos <= c1]
        sums.n_records = len(kind)
        sums.n_multiallelic = int((kind == MULTIALLELIC_SNP).sum())
        sums.n_indels = int((kind == INDEL).sum())
        sums.n_other = int((kind == OTHER).sum())
    if counts is None or stats is None:
        return sums
    own = stats.pos <= c1
    sums.n_snps = int(own.sum())
    ok = (counts.female_depth >= p.min_depth) & (counts.male_depth >= p.min_depth)
    sums.n_below_min_depth = int((own & ~ok).sum())
    usable = own & ~np.isnan(stats.hb)
    sums.n_usable = int(usable.sum())
    sums.sum_hw, sums.sum_hb = float(stats.hw[usable].sum()), float(stats.hb[usable].sum())
    biallelic = own & (stats.n_alleles == 2)
    if biallelic.any():  # frequencies are NaN below --min-depth: those sites are not counted
        sums.freq_hist = frequency_histogram(
            stats.freq_f[biallelic, 1], stats.freq_m[biallelic, 1]
        )
    for pool, table in (("female", counts.female), ("male", counts.male)):
        depth = table.sum(axis=1)
        eligible = biallelic & (depth >= p.sfs_samples)
        setattr(sums, f"sfs_skipped_{pool}", int((biallelic & ~eligible).sum()))
        unfolded, folded = _sfs_both(table[eligible, 1], depth[eligible], p.sfs_samples)  # ALT
        setattr(sums, f"usfs_{pool}", unfolded)
        setattr(sums, f"sfs_{pool}", folded)
        if getattr(p, f"pool_size_{pool}") is None:
            continue
        alt = table[biallelic, 1]
        d = depth[biallelic]
        kept = (d >= p.min_depth) & detected(
            alt, d, p.min_alternate_count, p.min_alternate_fraction
        )
        pairs = zip(alt[kept].tolist(), d[kept].tolist(), strict=True)
        setattr(sums, f"pool_counts_{pool}", Counter(pairs))
    return sums


def _pool_model_summary(genome: GenomeSums, pool: str, params: Params) -> dict[str, Any]:
    """The pool-model SFS of one pool, empty without its pool size."""
    size = getattr(params, f"pool_size_{pool}")
    if size is None:
        return {}
    counts = getattr(genome, f"pool_counts_{pool}")
    pairs = np.array(sorted(counts), dtype=np.int64).reshape(-1, 2)
    sites = np.array([counts[tuple(pair)] for pair in pairs.tolist()], dtype=float)
    n = 2 * size
    log.info("estimating the %s pool-model SFS (%d chromosomes)", pool, n)
    if len(sites) and n > np.average(pairs[:, 1], weights=sites):
        log.warning(
            "%s pool: more chromosomes (%d) than mean read depth, rare classes of the "
            "pool-model SFS are poorly determined",
            pool,
            n,
        )
    unfolded = pool_sfs(
        pairs[:, 0], pairs[:, 1], sites, n,
        params.min_alternate_count, params.min_alternate_fraction, params.sequencing_error,
    )  # fmt: skip
    return {
        "pool_size": size,
        "sfs_pool": fold(unfolded).tolist(),
        "sfs_pool_unfolded": unfolded.tolist(),
        "sfs_pool_sites": int(sites.sum()),
    }


@dataclass(frozen=True)
class ChunkResult:
    windows: pd.DataFrame
    depth: DepthSums
    reads: tuple[ReadCounts, ReadCounts]  # (female, male) reads starting in [c0, c1)
    snps: pd.DataFrame | None  # None when the chunk has no pool-specific SNP
    fst_sites: pd.DataFrame | None  # None when the chunk has no VCF site
    genome: GenomeSums
    model: ModelSites | None = None  # sites of the sex model, None when off or without sites
    indels: pd.DataFrame | None = None  # None when the chunk has no pool-specific indel


def _chunk_tasks(
    bounds: dict[str, tuple[int, int]],
    tables: dict[str, ContigCounts],
    bams: tuple[Path, Path],
    bed: BedMask | None,
    params: Params,
) -> list[ChunkTask]:
    """Split each contig's range into chunks of about ``CHUNK_BP``.

    The chunk size is a multiple of the output resolution, so that the windows of all chunks stay
    on the grid of the contig's windows.
    """
    step = max(1, CHUNK_BP // params.output_resolution) * params.output_resolution
    tasks = []
    for contig, (lo, hi) in bounds.items():
        counts = tables.get(contig)
        contig_bed = bed.only(contig) if bed is not None else None
        for c0 in range(lo, hi, step):
            c1 = min(c0 + step, hi)
            data_hi = min(c1 + params.window_size, hi)
            sites = None
            if counts is not None:
                pos0 = counts.pos - 1
                sites = counts.subset((pos0 >= c0) & (pos0 < data_hi))
                if counts.kinds is not None:
                    k0 = counts.kinds.pos - 1
                    sites.kinds = counts.kinds.subset((k0 >= c0) & (k0 < data_hi))
                if counts.indels is not None:
                    i0 = counts.indels.pos - 1
                    sites.indels = counts.indels.subset((i0 >= c0) & (i0 < data_hi))
            tasks.append(ChunkTask(contig, c0, c1, data_hi, sites, bams, contig_bed, params))
    return tasks


def _depth_sums(
    core: int, masked: np.ndarray, depth_f: np.ndarray, depth_m: np.ndarray
) -> DepthSums:
    """QC depth sums over the first ``core`` bases."""
    unmasked = ~masked[:core]
    return DepthSums(
        bases=core,
        masked=int(core - unmasked.sum()),
        female=int(depth_f[:core][unmasked].sum()),
        male=int(depth_m[:core][unmasked].sum()),
    )


def _analyse_chunk(task: ChunkTask) -> ChunkResult:
    """Windows, QC depth, read counts, pool-specific SNPs and indels and Fst sites of one chunk."""
    contig, c0, c1, hi, params = task.contig, task.c0, task.c1, task.data_hi, task.params
    female, male = (
        scan_bam(bam, contig, c0, hi, params.min_map_quality, count_from=(c0, c1), io_threads=1)
        for bam in task.bams
    )
    kinds = task.counts.kinds if task.counts is not None else None
    counts = task.counts if task.counts is not None and len(task.counts) > 0 else None
    stats = site_stats(counts, params) if counts is not None else None
    indels = task.counts.indels if task.counts is not None else None
    indel_stats = site_stats(indels, params) if indels is not None and len(indels) else None
    masked =task.bed.bases(contig, c0, hi) if task.bed is not None else np.zeros(hi - c0, bool)
    windows = window_frame(
        contig, c0, hi, stats, female.depth, male.depth, params, masked,
        female.mapq, male.mapq, starts_end=c1, kinds=kinds, indel_stats=indel_stats,
    )  # fmt: skip
    specific_indels = None
    if indel_stats is not None:
        mapqs = (site_mapq(indel_stats.pos, c0, pool.mapq) for pool in (female, male))
        frame = specific_frame(indel_stats, *mapqs, INDEL_COLUMNS)
        frame = frame[frame["pos"] <= c1].reset_index(drop=True)
        specific_indels = frame if len(frame) > 0 else None
    depth = _depth_sums(c1 - c0, masked, female.depth, male.depth)
    reads = (female.reads, male.reads)
    sorted_counts = counts.sorted() if counts is not None else None  # the order of ``stats``
    genome = genome_sums(sorted_counts, stats, kinds, c1, params)
    if stats is None:
        return ChunkResult(
            windows, depth, reads, snps=None, fst_sites=None, genome=genome,
            indels=specific_indels,
        )  # fmt: skip
    sites_f, sites_m = site_mapq(stats.pos, c0, female.mapq), site_mapq(stats.pos, c0, male.mapq)
    snps = specific_frame(stats, sites_f, sites_m)
    model = None
    if params.sex_model != "off" and sorted_counts is not None:
        model = model_sites(sorted_counts, params.min_depth, params.min_minor_reads)
        model = model.subset(model.pos <= c1)
    fst_sites = fst_frame(stats, params.min_fst, sites_f, sites_m)
    # the sites beyond c1 belong to the next chunk; they were only needed for this one's windows
    snps = snps[snps["pos"] <= c1].reset_index(drop=True)
    fst_sites = fst_sites[fst_sites["pos"] <= c1].reset_index(drop=True)
    return ChunkResult(
        windows,
        depth,
        reads,
        # an empty SNP table would make the concatenated columns non-numeric
        snps=snps if len(snps) > 0 else None,
        fst_sites=fst_sites,
        genome=genome,
        model=model,
        indels=specific_indels,
    )


Part = tuple[str | None, int, int | None]  # (contig, start, end) for count_reads_in


def _unscanned_parts(lengths: dict[str, int], bounds: dict[str, tuple[int, int]]) -> list[Part]:
    """The parts of the BAM files whose reads no chunk counts.

    These are the unplaced reads, and the contigs (or the flanks of the region) outside the
    analysis: the QC read counts always describe the whole files.
    """
    parts: list[Part] = [(None, 0, None)]
    for contig, length in lengths.items():
        lo, hi = bounds.get(contig, (length, length))
        if lo > 0:
            parts.append((contig, 0, lo))
        if hi < length:
            parts.append((contig, hi, length))
    return parts


def _count_part(path: Path, part: Part) -> ReadCounts:
    return count_reads_in(path, *part)


def _completed(
    pool: Executor | None, fn: Callable[..., R], args: list[tuple[Any, ...]]
) -> Iterator[tuple[int, R]]:
    """``(index, fn(*args[index]))`` for every argument tuple, as the calls finish.

    With a pool, all calls are submitted at once, before the results are consumed. Without one,
    each call runs here, in order, when its result is consumed.
    """
    if pool is None:
        return ((i, fn(*a)) for i, a in enumerate(args))
    futures = {pool.submit(fn, *a): i for i, a in enumerate(args)}

    def results() -> Iterator[tuple[int, R]]:
        try:
            for future in as_completed(futures):
                yield futures[future], future.result()
        finally:  # on an error, do not start the calls still waiting
            for future in futures:
                future.cancel()

    return results()


def _process_pool(threads: int) -> AbstractContextManager[Executor | None]:
    if threads <= 1:
        return nullcontext()
    # spawn: forking a process that runs threads (htslib, tqdm) is not safe
    return ProcessPoolExecutor(threads, mp_context=multiprocessing.get_context("spawn"))


def _analyse_chunks(
    tasks: list[ChunkTask],
    bams: dict[str, Path],
    parts: list[Part],
    threads: int,
    progress: bool,
) -> tuple[list[ChunkResult], dict[str, ReadCounts]]:
    """Run the chunks, and the read counts of the ``parts`` the chunks do not scan.

    Return the chunk results in the order of ``tasks``, and the read counts of each pool.
    """
    results: dict[int, ChunkResult] = {}
    reads = {pool: ReadCounts(0, 0, 0) for pool in bams}
    count_args = [(pool, part) for pool in bams for part in parts]
    with (
        _process_pool(threads) as pool,
        Progress([(t.contig, t.c1 - t.c0) for t in tasks], enabled=progress) as bar,
    ):
        # submitted first: the unplaced reads can take as long as a chunk
        counted = _completed(pool, _count_part, [(bams[b], part) for b, part in count_args])
        for i, result in _completed(pool, _analyse_chunk, [(t,) for t in tasks]):
            results[i] = result
            bar.chunk_done(tasks[i].contig, tasks[i].c1 - tasks[i].c0)
        for i, counts in counted:
            reads[count_args[i][0]] += counts
    ordered = [results[i] for i in range(len(tasks))]
    for result in ordered:
        reads["female"] += result.reads[0]
        reads["male"] += result.reads[1]
    return ordered, reads


def _concat_or_empty(frames: list[pd.DataFrame], columns: list[str]) -> pd.DataFrame:
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=columns)


def _output_paths(output_dir: Path, plot: bool) -> Outputs:
    return Outputs(
        windows=output_dir / "windows.tsv",
        snps=output_dir / "pool_specific_snps.tsv",
        indels=output_dir / "pool_specific_indels.tsv",
        fst_sites=output_dir / "fst_sites.tsv",
        figures=output_dir / "figure" if plot else None,
        dashboard=output_dir / DASHBOARD_NAME if plot else None,
        qc=output_dir / "qc_report.txt",
        summary=output_dir / "summary.json",
        dashboard_files=output_dir / FILES_NAME if plot else None,
    )


def _contig_sites(tasks: list[ChunkTask], results: list[ChunkResult]) -> list[ModelSites]:
    """The sex-model sites of each contig, joined from its chunks (in position order)."""
    parts: dict[str, list[ModelSites]] = {}
    for task, result in zip(tasks, results, strict=True):
        if result.model is not None and len(result.model):
            parts.setdefault(task.contig, []).append(result.model)
    names = ("pos", "allele_a", "allele_b", "kf", "nf", "km", "nm")
    return [
        ModelSites(contig, *(np.concatenate([getattr(m, n) for m in own]) for n in names))
        for contig, own in parts.items()
    ]


def _write_tsv(table: pd.DataFrame, path: Path) -> None:
    table.to_csv(path, sep="\t", index=False, float_format="%.6g", na_rep="NA")


def _render_graphics(
    out: Outputs,
    bounds: dict[str, tuple[int, int]],
    params: Params,
    region: str | None,
    igv: IgvInfo | None = None,
    summary: dict[str, Any] | None = None,
) -> None:
    """Render the figures and the dashboard; one failing must not cost the other."""
    failures = []
    if out.figures is not None:
        if region:
            log.info("--region: no circular genome figure")
        try:
            render_figures(
                out.windows, bounds, out.figures, params.figure_contigs, not region, out.summary
            )
        except InputError as exc:
            failures.append(str(exc))
    if out.dashboard is not None:
        try:
            render_dashboard(
                out.windows, out.snps, out.indels, out.fst_sites, bounds, out.dashboard,
                igv=igv, summary=summary,
            )  # fmt: skip
        except InputError as exc:
            failures.append(str(exc))
    if failures:
        raise InputError("\n".join(failures))


def _round_or_none(x: float) -> float | None:
    return None if x is None or not np.isfinite(x) else float(x)


def pool_sfs_table(summary: dict[str, Any]) -> pd.DataFrame:
    """The pool-model spectra of ``summary``, one row per pool, spectrum and number of copies."""
    rows = []
    for pool, data in summary["pools"].items():
        if "sfs_pool" not in data:
            continue
        n = 2 * data["pool_size"]
        for spectrum, key in (("folded", "sfs_pool"), ("unfolded", "sfs_pool_unfolded")):
            for copies, proportion in enumerate(data[key], start=1):
                rows.append((pool, spectrum, copies, n, copies / n, proportion,
                             data["sfs_pool_sites"]))  # fmt: skip
    columns = ["pool", "spectrum", "copies", "chromosomes", "frequency", "proportion", "n_sites"]
    return pd.DataFrame(rows, columns=columns)


def build_summary(
    reads: dict[str, ReadCounts],
    depth_rows: pd.DataFrame,
    genome: GenomeSums,
    params: Params,
) -> dict[str, Any]:
    """The per-pool mapping statistics, genome-wide Fst, site counts and SFS, as plain JSON data."""
    pools = {}
    for pool, c in reads.items():
        unmasked = depth_rows["bases"] - depth_rows["masked_bases"]
        total_depth = np.nansum(depth_rows[f"{pool}_mean_depth"] * unmasked)
        sfs = getattr(genome, f"sfs_{pool}")
        usfs = getattr(genome, f"usfs_{pool}")
        pools[pool] = {
            "uniquely_mapped": c.unique,
            "multi_mapped": c.multi,
            "unmapped": c.unmapped,
            "total": c.total,
            "mapped_pct": _round_or_none(100 * c.mapped / c.total if c.total else np.nan),
            "duplicates": c.duplicates,
            "duplicates_pct": _round_or_none(_duplicate_pct(c)),
            "mean_depth": _round_or_none(
                total_depth / unmasked.sum() if unmasked.sum() else np.nan
            ),
            "sfs": (sfs / sfs.sum() if sfs.sum() > 0 else sfs).tolist(),
            "sfs_unfolded": (usfs / usfs.sum() if usfs.sum() > 0 else usfs).tolist(),
            "sfs_sites": float(sfs.sum()),
            "sfs_skipped": getattr(genome, f"sfs_skipped_{pool}"),
            **_pool_model_summary(genome, pool, params),
        }
    return {
        "pools": pools,
        "fst": _round_or_none(1 - genome.sum_hw / genome.sum_hb) if genome.sum_hb > 0 else None,
        "sites": {
            "vcf_records": genome.n_records,
            "snps": genome.n_snps,
            "multiallelic_snps": genome.n_multiallelic,
            "indels": genome.n_indels,
            "other": genome.n_other,
            "below_min_depth": genome.n_below_min_depth,
            "usable": genome.n_usable,
        },
        "min_depth": params.min_depth,
        "indel_size_weight": params.indel_size_weight,
        "sfs_samples": params.sfs_samples,
        "min_alternate_count": params.min_alternate_count,
        "min_alternate_fraction": params.min_alternate_fraction,
        "sequencing_error": params.sequencing_error,
    }


def run_analysis(
    vcf: Path,
    female_sample: str,
    male_sample: str,
    female_bam: Path,
    male_bam: Path,
    output_dir: Path,
    params: Params,
    region: str | None = None,
    plot: bool = True,
    biallelic_snps: bool = False,
    mask: Path | None = None,
    threads: int = 1,
    progress: bool = True,
) -> Outputs:
    """Run the whole analysis: allele statistics from the VCF, read depth from the BAMs.

    ``threads`` processes analyse chunks of the contigs in parallel; the results do not depend on
    it. They are started with ``spawn``, so a script calling this with ``threads > 1`` needs an
    ``if __name__ == "__main__":`` guard. ``progress`` shows the progress on stderr.
    """
    if threads < 1:
        raise InputError("--threads must be at least 1")
    if plot:
        check_r()
    lengths = contig_lengths(female_bam)
    if lengths != contig_lengths(male_bam):
        raise InputError("female and male BAM files have different reference sequences")
    check_same_contigs(lengths, vcf_contigs(vcf))
    bed = BedMask.from_bed(mask, lengths) if mask is not None else None
    bounds = _analysis_bounds(lengths, region)
    vcf_region = next((c, lo, hi) for c, (lo, hi) in bounds.items()) if region else None
    tables = _read_site_tables(
        vcf, female_sample, male_sample, vcf_region, biallelic_snps, lengths, bed
    )

    tasks = _chunk_tasks(bounds, tables, (female_bam, male_bam), bed, params)
    log.info(
        "analysing %d contig(s), %s bp, in %d chunk(s) with %d process(es)",
        len(bounds), f"{sum(hi - lo for lo, hi in bounds.values()):,}", len(tasks), threads,
    )  # fmt: skip
    bams = {"female": female_bam, "male": male_bam}
    with logging_redirect_tqdm():
        results, reads = _analyse_chunks(
            tasks, bams, _unscanned_parts(lengths, bounds), threads, progress
        )
    _report_duplicates(reads, bams)

    windows = add_sex_linkage_score(
        add_relative_depth(pd.concat([r.windows for r in results], ignore_index=True))
    )
    snps = _concat_or_empty([r.snps for r in results if r.snps is not None], SNP_COLUMNS)
    indels = _concat_or_empty([r.indels for r in results if r.indels is not None], INDEL_COLUMNS)
    fst_sites = _concat_or_empty(
        [r.fst_sites for r in results if r.fst_sites is not None], FST_COLUMNS
    )
    depth: dict[str, DepthSums] = {}
    for task, result in zip(tasks, results, strict=True):
        previous = depth.get(task.contig)
        depth[task.contig] = result.depth if previous is None else previous + result.depth
    depth_rows = pd.DataFrame([sums.row(contig) for contig, sums in depth.items()])
    sex = None
    if params.sex_model != "off":
        if region:
            log.warning(
                "sex model with --region: depths are relative to the median of the region, "
                "not of the genome, so the depth and integrated posteriors may be wrong"
            )
        sex = run_sex_models(windows, _contig_sites(tasks, results), params.sex_options())
        windows = sex.windows
    genome = results[0].genome
    for result in results[1:]:
        genome = genome + result.genome
    summary = build_summary(reads, depth_rows, genome, params)
    summary["biallelic_snps"] = biallelic_snps
    summary["segregation"] = segregation_summary(
        genome.freq_hist,
        windows["rel_depth_female"].to_numpy(dtype=float),
        windows["rel_depth_male"].to_numpy(dtype=float),
        psass_bands(params.freq_het, params.range_het, params.freq_hom, params.range_hom),
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    out = _output_paths(output_dir, plot)
    if sex is not None:
        summary["sex_model"] = sex.summary
        verdict = infer_sex_system(
            windows,
            sex.summary,
            params.sex_min_block or 2 * params.window_size,
            params.posterior_threshold,
            region,
        )
        summary["sex_system"] = verdict
        log.info(
            "sex system: %s, reference genome %s (%s)",
            verdict["system"], verdict["genome_sex"], verdict["reason"],
        )  # fmt: skip
        sex_sites = output_dir / "sex_model_sites.tsv"
        out = replace(out, sex_sites=sex_sites)
        _write_tsv(sex.sites, sex_sites)
    sfs = pool_sfs_table(summary)
    if not sfs.empty:
        out = replace(out, sfs=output_dir / "sfs.tsv")
        _write_tsv(sfs, out.sfs)
    _write_tsv(windows, out.windows)
    _write_tsv(snps, out.snps)
    _write_tsv(indels, out.indels)
    _write_tsv(fst_sites, out.fst_sites)
    selected = None
    if sex is not None and params.sex_model == "auto":
        selected = sex.summary.get("selected")
    write_qc_report(
        out.qc, reads, depth_rows, region, mask, selected, summary.get("sex_system")
    )
    out.summary.write_text(json.dumps(summary, indent=1))
    if out.dashboard_files is not None:
        write_dashboard_files(out.dashboard_files, female_bam, male_bam, vcf)
    igv = IgvInfo(lengths, female_bam.name, male_bam.name, vcf.name, params.min_map_quality)
    _render_graphics(out, bounds, params, region, igv, summary)
    return out
