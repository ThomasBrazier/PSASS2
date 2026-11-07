"""Per-site statistics (Fst, pool-specific SNPs) and sliding-window summaries."""

from __future__ import annotations

import logging
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .bam import (
    BaseMapq,
    ReadCounts,
    contig_lengths,
    count_reads,
    parse_region,
    read_depth,
    read_mapq,
)
from .counts import ContigCounts, InputError
from .figures import check_r, render_dashboard, render_figures
from .mask import BedMask
from .vcf import read_vcf_counts, vcf_contigs

log = logging.getLogger("pypsass")


@dataclass(frozen=True)
class Params:
    """Analysis parameters (defaults follow PSASS)."""

    min_depth: int = 10
    window_size: int = 100_000
    output_resolution: int = 10_000
    freq_het: float = 0.5
    range_het: float = 0.15
    freq_hom: float = 1.0
    range_hom: float = 0.05
    min_fst: float = 0.1
    min_map_quality: int = 0
    figure_contigs: int = 10

    def __post_init__(self) -> None:
        if self.min_depth < 2:
            raise InputError("--min-depth must be at least 2")
        if self.window_size < 1 or self.output_resolution < 1:
            raise InputError("--window-size and --output-resolution must be positive")
        if self.output_resolution > self.window_size:
            raise InputError(
                "--output-resolution must not exceed --window-size "
                "(windows would leave parts of the genome uncovered)"
            )
        for name in ("freq_het", "freq_hom", "range_het", "range_hom"):
            if not 0 <= getattr(self, name) <= 1:
                raise InputError(f"--{name.replace('_', '-')} must be between 0 and 1")
        if self.min_map_quality < 0:
            raise InputError("--min-map-quality must not be negative")
        if self.figure_contigs < 0:
            raise InputError("--figure-contigs must not be negative")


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
    pool and at ``freq_hom`` (+/- ``range_hom``) in the other one.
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

    def near(freq: np.ndarray, centre: float, rng: float) -> np.ndarray:
        with np.errstate(invalid="ignore"):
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
    "contig", "pos", "n_alleles", "pool", "allele", "freq_female", "freq_male", *MAPQ_COLUMNS,
]  # fmt: skip
FST_COLUMNS = ["contig", "pos", "n_alleles", "fst", *MAPQ_COLUMNS]


def snp_frame(s: SiteStats, mapq_f: np.ndarray, mapq_m: np.ndarray) -> pd.DataFrame:
    """Pool-specific SNPs: one row per (site, specific allele), with the sites' mean MAPQ."""
    rows = [
        pd.DataFrame(
            {
                "contig": s.contig,
                "pos": s.pos[mask],
                "n_alleles": s.n_alleles[mask],
                "pool": pool,
                "allele": s.alleles[mask, k],
                "freq_female": s.freq_f[mask, k],
                "freq_male": s.freq_m[mask, k],
                "mapq_female": mapq_f[mask],
                "mapq_male": mapq_m[mask],
            }
        )
        for (pool, k), mask in s.spec.items()
        if mask.any()
    ]
    if not rows:
        return pd.DataFrame(columns=SNP_COLUMNS)
    return pd.concat(rows).sort_values("pos", kind="stable").reset_index(drop=True)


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
) -> tuple[np.ndarray, np.ndarray]:
    """Shares of the variance of (female, male) frequency points on two axes, from sums over them.

    The first share is on the first axis of a PCA, which follows the points in each window (closed
    form for a 2x2 covariance matrix). The second is on the fixed axis of equal frequencies in both
    pools, the same in all windows. Both are NaN below 2 sites and without variance.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        var_f = ff / points - (f / points) ** 2
        var_m = mm / points - (m / points) ** 2
        cov = fm / points - f * m / points**2
        total = var_f + var_m
        largest = total / 2 + np.sqrt(((var_f - var_m) / 2) ** 2 + cov**2)
        defined = (n_sites >= 2) & (total > 1e-12)
        pca_share = np.where(defined, largest / total, np.nan)
        shared_share = np.where(defined, 0.5 + cov / total, np.nan)
    # rounding errors of the sliding sums
    return np.clip(pca_share, 0.5, 1.0), np.clip(shared_share, 0.0, 1.0)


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
) -> pd.DataFrame:
    """Sliding windows of ``window_size`` every ``output_resolution`` bp over ``[lo, hi)``.

    ``depth_f``/``depth_m`` are per-base depths over ``[lo, hi)``. ``masked`` flags the bases
    of ``[lo, hi)`` left out of depth and diversity; masked sites must already be absent from
    ``stats``. Fully masked windows are kept, with NaN statistics. ``mapq_f``/``mapq_m`` give
    the mean mapping quality over all read bases of the window's unmasked bases.

    A pool's nucleotide diversity is its summed site heterozygosity divided by its callable
    bases (read depth >= ``min_depth``), so bases without a VCF site count as invariant.
    """
    starts = np.arange(lo, hi, p.output_resolution)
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

    sum_hw, sum_hb, n_usable_sites = wsum(hw), wsum(hb), wsum(nsite)
    pca_axis1, shared_axis_var = _pool_axes(n_usable_sites, *(wsum(x) for x in pca_sums))
    fst = 1 - _ratio_or_nan(sum_hw, sum_hb)

    def avg_het(het: np.ndarray) -> np.ndarray:
        # over the usable sites only, so that both pools average over the same n_usable_sites
        total = wsum(np.where(hb > 0, np.nan_to_num(het), 0.0))
        return _ratio_or_nan(total, n_usable_sites)

    def base_sum(x: np.ndarray) -> np.ndarray:
        c = _cumsum0(x)
        return c[ends - lo] - c[starts - lo]

    n_unmasked = base_sum(~masked)

    def mean_depth(d: np.ndarray) -> np.ndarray:
        return _ratio_or_nan(base_sum(d * ~masked), n_unmasked)

    def mean_mapq(mapq: BaseMapq | None) -> np.ndarray:
        if mapq is None:
            return np.full(len(starts), np.nan)
        n_reads = base_sum(mapq.n_reads * ~masked)
        return _ratio_or_nan(base_sum(mapq.total * ~masked), n_reads)

    def diversity(depth: np.ndarray, het: np.ndarray) -> np.ndarray:
        callable_bases = (depth >= p.min_depth) & ~masked
        n_callable = base_sum(callable_bases)
        # numerator and denominator must cover the same bases: skip sites on uncallable ones
        idx = pos0 - lo
        inside = (idx >= 0) & (idx < len(depth))
        counted = np.zeros(len(pos0), dtype=bool)
        counted[inside] = callable_bases[idx[inside]]
        total = wsum(np.where(counted, np.nan_to_num(het), 0.0))
        return _ratio_or_nan(total, n_callable)

    return pd.DataFrame(
        {
            "contig": contig,
            "start": starts + 1,
            "end": ends,
            "pos": (starts + ends + 1) // 2,
            "n_usable_sites": n_usable_sites.astype(int),
            "fst": fst,
            "pca_axis1": pca_axis1,
            "shared_axis_var": shared_axis_var,
            "avg_het_female": avg_het(het_f),
            "avg_het_male": avg_het(het_m),
            "pi_female": diversity(depth_f, het_f),
            "pi_male": diversity(depth_m, het_m),
            "female_snps": wsum(sf).astype(int),
            "male_snps": wsum(sm).astype(int),
            "depth_female": mean_depth(depth_f),
            "depth_male": mean_depth(depth_m),
            "avg_mapq_female": mean_mapq(mapq_f),
            "avg_mapq_male": mean_mapq(mapq_m),
        }
    )


def add_relative_depth(windows: pd.DataFrame) -> pd.DataFrame:
    """Add depth relative to each pool's median window depth, and log2(female / male)."""
    out = windows.copy()
    for pool in ("female", "male"):
        med = out[f"depth_{pool}"].median()
        out[f"rel_depth_{pool}"] = out[f"depth_{pool}"] / med if med > 0 else np.nan
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.log2(out["rel_depth_female"] / out["rel_depth_male"])
    out["depth_ratio_log2"] = pd.Series(ratio, index=out.index).replace([np.inf, -np.inf], np.nan)
    return out


@dataclass
class Outputs:
    windows: Path
    snps: Path
    fst_sites: Path
    figures: Path | None
    dashboard: Path | None
    qc: Path


def check_contig_names(names: Iterable[str]) -> None:
    """Reject contig names that cannot be told apart from a ``chr:start-end`` region."""
    bad = [n for n in names if ":" in n]
    if bad:
        shown = ", ".join(repr(n) for n in bad[:5]) + (", ..." if len(bad) > 5 else "")
        raise InputError(
            f"{len(bad)} contig name(s) contain ':' ({shown}), which --region and VCF region "
            "queries cannot handle; rename them in the reference, BAM and VCF"
        )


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


def write_qc_report(
    path: Path,
    reads: dict[str, ReadCounts],
    depths: pd.DataFrame,
    region: str | None,
    mask: Path | None = None,
) -> None:
    """Write the read counts of each pool and the mean depth of each analysed contig.

    Read counts always describe the whole BAM files; mean depth leaves out masked bases.
    """
    read_table = pd.DataFrame(
        [
            {
                "pool": pool,
                "uniquely_mapped": c.unique,
                "multi_mapped": c.multi,
                "unmapped": c.unmapped,
                "total": c.total,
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
        read_table.to_csv(fh, sep="\t", index=False)
        fh.write(f"\n## Mean depth per contig ({scope})\n")
        depths.to_csv(fh, sep="\t", index=False, float_format="%.6g", na_rep="NA")


def _remove_masked_sites(tables: dict[str, ContigCounts], bed: BedMask) -> dict[str, ContigCounts]:
    """Drop masked sites, and the contigs left without any site."""
    kept = {c: t.subset(~bed.sites(c, t.pos - 1)) for c, t in tables.items()}
    return {c: t for c, t in kept.items() if len(t) > 0}


def _analysis_bounds(lengths: dict[str, int], region: str | None) -> dict[str, tuple[int, int]]:
    """Half-open ``(lo, hi)`` range to analyse on each contig: the region, or whole contigs."""
    if not region:
        return {name: (0, length) for name, length in lengths.items()}
    contig, start, end = parse_region(region)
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
    region: str | None,
    strict_biallelic: bool,
    lengths: dict[str, int],
    bed: BedMask | None,
) -> dict[str, ContigCounts]:
    """Allele counts of the VCF sites to analyse, by contig, outside the mask."""
    tables = {
        t.contig: t
        for t in read_vcf_counts(vcf, female_sample, male_sample, region, strict_biallelic)
    }
    unknown = set(tables) - set(lengths)
    if unknown:  # only reachable when the VCF header declares no contigs
        raise InputError(
            f"{len(unknown)} VCF contig(s) not found in the BAM files ({_names(unknown)}): "
            "contig names must be the same in BAM and VCF"
        )
    if bed is not None:
        tables = _remove_masked_sites(tables, bed)
    if not tables:
        log.warning(
            "no SNP site found in the VCF (in the region and outside the mask, if given): "
            "no Fst or SNP calls"
        )
    return tables


def _mean_depth_row(
    contig: str, masked: np.ndarray, depth_f: np.ndarray, depth_m: np.ndarray
) -> dict[str, object]:
    """QC row: mean depth of each pool over the unmasked bases of a contig."""
    unmasked = ~masked
    return {
        "contig": contig,
        "bases": len(masked),
        "masked_bases": int(masked.sum()),
        "female_mean_depth": depth_f[unmasked].mean() if unmasked.any() else np.nan,
        "male_mean_depth": depth_m[unmasked].mean() if unmasked.any() else np.nan,
    }


@dataclass(frozen=True)
class ContigResult:
    windows: pd.DataFrame
    depth_row: dict[str, object]
    snps: pd.DataFrame | None  # None when the contig has no pool-specific SNP
    fst_sites: pd.DataFrame | None  # None when the contig has no VCF site


def _analyse_contig(
    contig: str,
    lo: int,
    hi: int,
    counts: ContigCounts | None,
    bams: tuple[Path, Path],
    bed: BedMask | None,
    params: Params,
) -> ContigResult:
    """Windows, mean depths, pool-specific SNPs and Fst sites of ``[lo, hi)`` of one contig."""
    female_bam, male_bam = bams
    q = params.min_map_quality
    depth_f, depth_m = (
        read_depth(female_bam, contig, lo, hi, q),
        read_depth(male_bam, contig, lo, hi, q),
    )
    mapq_f, mapq_m = (
        read_mapq(female_bam, contig, lo, hi, q),
        read_mapq(male_bam, contig, lo, hi, q),
    )
    stats = site_stats(counts, params) if counts is not None else None
    masked = bed.bases(contig, lo, hi) if bed is not None else np.zeros(hi - lo, dtype=bool)
    windows = window_frame(contig, lo, hi, stats, depth_f, depth_m, params, masked, mapq_f, mapq_m)
    depth_row = _mean_depth_row(contig, masked, depth_f, depth_m)
    if stats is None:
        return ContigResult(windows, depth_row, snps=None, fst_sites=None)
    sites_f, sites_m = site_mapq(stats.pos, lo, mapq_f), site_mapq(stats.pos, lo, mapq_m)
    snps = snp_frame(stats, sites_f, sites_m)
    return ContigResult(
        windows,
        depth_row,
        # an empty SNP table would make the concatenated columns non-numeric
        snps=snps if len(snps) > 0 else None,
        fst_sites=fst_frame(stats, params.min_fst, sites_f, sites_m),
    )


def _concat_or_empty(frames: list[pd.DataFrame], columns: list[str]) -> pd.DataFrame:
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=columns)


def _output_paths(output_dir: Path, plot: bool) -> Outputs:
    return Outputs(
        windows=output_dir / "windows.tsv",
        snps=output_dir / "pool_specific_snps.tsv",
        fst_sites=output_dir / "fst_sites.tsv",
        figures=output_dir / "figure" if plot else None,
        dashboard=output_dir / "dashboard.html" if plot else None,
        qc=output_dir / "qc_report.txt",
    )


def _write_tsv(table: pd.DataFrame, path: Path) -> None:
    table.to_csv(path, sep="\t", index=False, float_format="%.6g", na_rep="NA")


def _render_graphics(
    out: Outputs, bounds: dict[str, tuple[int, int]], params: Params, region: str | None
) -> None:
    """Render the figures and the dashboard; one failing must not cost the other."""
    failures = []
    if out.figures is not None:
        if region:
            log.info("--region: no circular genome figure")
        try:
            render_figures(out.windows, bounds, out.figures, params.figure_contigs, not region)
        except InputError as exc:
            failures.append(str(exc))
    if out.dashboard is not None:
        try:
            render_dashboard(out.windows, out.snps, out.fst_sites, bounds, out.dashboard)
        except InputError as exc:
            failures.append(str(exc))
    if failures:
        raise InputError("\n".join(failures))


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
    strict_biallelic: bool = False,
    mask: Path | None = None,
) -> Outputs:
    """Run the whole analysis: allele statistics from the VCF, read depth from the BAMs."""
    if plot:
        check_r()
    lengths = contig_lengths(female_bam)
    if lengths != contig_lengths(male_bam):
        raise InputError("female and male BAM files have different reference sequences")
    check_contig_names(lengths)
    check_same_contigs(lengths, vcf_contigs(vcf))
    bed = BedMask.from_bed(mask, lengths) if mask is not None else None
    bounds = _analysis_bounds(lengths, region)
    tables = _read_site_tables(
        vcf, female_sample, male_sample, region, strict_biallelic, lengths, bed
    )

    results = []
    for contig, (lo, hi) in bounds.items():
        log.info("analysing %s", contig)
        results.append(
            _analyse_contig(contig, lo, hi, tables.get(contig), (female_bam, male_bam), bed, params)
        )

    windows = add_relative_depth(pd.concat([r.windows for r in results], ignore_index=True))
    snps = _concat_or_empty([r.snps for r in results if r.snps is not None], SNP_COLUMNS)
    fst_sites = _concat_or_empty(
        [r.fst_sites for r in results if r.fst_sites is not None], FST_COLUMNS
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    out = _output_paths(output_dir, plot)
    _write_tsv(windows, out.windows)
    _write_tsv(snps, out.snps)
    _write_tsv(fst_sites, out.fst_sites)
    log.info("counting reads for the QC report")
    reads = {"female": count_reads(female_bam), "male": count_reads(male_bam)}
    write_qc_report(out.qc, reads, pd.DataFrame([r.depth_row for r in results]), region, mask)
    _render_graphics(out, bounds, params, region)
    return out
