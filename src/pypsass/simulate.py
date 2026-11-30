"""Simulations to test the sex-linkage models (section 9 of ``modelling_sex_linked_sites.md``).

Two levels:

* :func:`simulate_sites` draws independent sites from the generative model of the paper: a type,
  a population frequency, the chromosomes entering each pool, the read depths and the errors.
* :func:`simulate_genome` builds a small genome with an autosome and a sex chromosome made of a
  pseudo-autosomal region, a young stratum (both copies map) and an old stratum (the sex-limited
  copy is lost), and writes it as a VCF and two BAM files that ``pypsass`` can analyse. It can
  add a contig that only one pool has, with reads of the other pool mismapped onto it.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pysam

from .sexmodel import SUBTYPES

# a negative binomial of this size (shape) for the read depth, mean given
DEPTH_DISPERSION = 10.0
# neutral-like spectrum of the population allele frequency
FREQUENCY_SHAPE = (0.1, 0.1)


@dataclass(frozen=True)
class SiteDesign:
    """Parameters of the generative model."""

    n_sites: int = 20_000
    size_female: int = 20  # diploid individuals per pool
    size_male: int = 20
    depth: float = 50.0
    pi_xy: float = 0.02
    pi_zw: float = 0.0
    rho: float = 0.5  # share of gametologous sites polymorphic on X (Z)
    error: float = 0.001
    phi0: float = 0.0
    # sex-linked sites form one stretch, as on a chromosome, or are scattered among the others
    clustered: bool = True


def population_frequencies(rng: np.random.Generator, n: int, size: int) -> np.ndarray:
    """Beta(0.1, 0.1) frequencies, kept away from loss in a sample of ``size`` chromosomes."""
    low = 1 / (4 * size)
    out = rng.beta(*FREQUENCY_SHAPE, size=n)
    while True:
        bad = (out < low) | (out > 1 - low)
        if not bad.any():
            return out
        out[bad] = rng.beta(*FREQUENCY_SHAPE, size=bad.sum())


def draw_depth(rng: np.random.Generator, n: int, mean: float | np.ndarray) -> np.ndarray:
    return rng.negative_binomial(DEPTH_DISPERSION, DEPTH_DISPERSION / (DEPTH_DISPERSION + mean), n)


def pool_chromosomes(
    rng: np.random.Generator, subtype: np.ndarray, f: np.ndarray, size_f: int, size_m: int
) -> tuple[np.ndarray, np.ndarray]:
    """Frequency of allele b among the chromosomes of each pool, by subtype (column of SUBTYPES).

    The rows of the table of section 3.2, written out independently of the likelihood code.
    """
    n = len(f)
    cf, cm = np.zeros(n), np.zeros(n)
    two_f, two_m = 2 * size_f, 2 * size_m
    for code in np.unique(subtype):
        s = subtype == code
        k, q = s.sum(), f[s]
        name = SUBTYPES[code]
        if name == "A":
            cf[s], cm[s] = rng.binomial(two_f, q), rng.binomial(two_m, q)
        elif name == "XY1":
            cf[s], cm[s] = rng.binomial(two_f, q), rng.binomial(size_m, q)
        elif name == "XY2":
            cf[s], cm[s] = rng.binomial(two_f, 1 - q), size_m + rng.binomial(size_m, 1 - q)
        elif name == "XY3":
            cf[s], cm[s] = np.zeros(k), rng.binomial(size_m, q)
        elif name == "XY4":
            cf[s], cm[s] = np.full(k, two_f), size_m + rng.binomial(size_m, 1 - q)
        elif name == "ZW1":
            cm[s], cf[s] = rng.binomial(two_m, q), rng.binomial(size_f, q)
        elif name == "ZW2":
            cm[s], cf[s] = rng.binomial(two_m, 1 - q), size_f + rng.binomial(size_f, 1 - q)
        elif name == "ZW3":
            cm[s], cf[s] = np.zeros(k), rng.binomial(size_f, q)
        else:  # ZW4
            cm[s], cf[s] = np.full(k, two_m), size_f + rng.binomial(size_f, 1 - q)
    return cf / two_f, cm / two_m


def read_counts(
    rng: np.random.Generator, x: np.ndarray, n: np.ndarray, error: float, phi0: float
) -> np.ndarray:
    """Reads showing b among ``n``, from a pool at frequency ``x``."""
    p = error + x * (1 - 2 * error)
    if phi0 > 0:
        scale = (1 - phi0) / phi0
        p = rng.beta(p * scale, (1 - p) * scale)
    return rng.binomial(n, p)


def draw_subtypes(
    rng: np.random.Generator, n: int, pi_xy: float, pi_zw: float, rho: float
) -> np.ndarray:
    within = np.array([rho, rho, 1 - rho, 1 - rho]) / 2
    probabilities = np.concatenate([[1 - pi_xy - pi_zw], pi_xy * within, pi_zw * within])
    return rng.choice(len(SUBTYPES), size=n, p=probabilities)


def simulate_sites(design: SiteDesign, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    """Counts (n, 4): kf, nf, km, nm, and the true subtype of each site, in genome order.

    Sites are kept as pyPSASS would keep them: at least 10 reads per pool and 2 reads of the
    minor allele over both pools, so fewer than ``design.n_sites`` are returned.
    """
    n = design.n_sites
    subtype = draw_subtypes(rng, n, design.pi_xy, design.pi_zw, design.rho)
    if design.clustered:
        subtype = np.concatenate([subtype[subtype == 0], subtype[subtype != 0]])
    f = population_frequencies(rng, n, design.size_female + design.size_male)
    xf, xm = pool_chromosomes(rng, subtype, f, design.size_female, design.size_male)
    nf, nm = draw_depth(rng, n, design.depth), draw_depth(rng, n, design.depth)
    kf = read_counts(rng, xf, nf, design.error, design.phi0)
    km = read_counts(rng, xm, nm, design.error, design.phi0)
    minor = np.minimum(kf + km, nf + nm - kf - km)
    keep = (nf >= 10) & (nm >= 10) & (minor >= 2)
    return np.column_stack([kf, nf, km, nm])[keep], subtype[keep]


# --- a synthetic genome ---


@dataclass(frozen=True)
class Region:
    """A stretch of the synthetic genome with one inheritance pattern."""

    contig: str
    start: int  # 0-based, half-open
    end: int
    kind: str  # "autosome", "par", "young", "old" or "limited"


@dataclass(frozen=True)
class GenomeDesign:
    system: str = "xy"  # or "zw"
    autosome_length: int = 600_000
    par_length: int = 100_000
    young_length: int = 150_000
    old_length: int = 150_000
    snp_spacing: int = 500  # mean distance between SNPs
    size_female: int = 20
    size_male: int = 20
    depth: float = 30.0
    read_length: int = 100
    # share of the young stratum's SNPs that are gametologous: without recombination, nearly all
    gametolog_share: float = 0.9
    rho: float = 0.5
    error: float = 0.001
    seed: int = 1
    # an optional contig chrB, depth only (no SNP), that only the heterogametic pool has:
    # male-limited with "xy", female-limited with "zw"
    limited_length: int = 0
    limited_copy: float = 0.5  # its depth in that pool, relative to ``depth``
    mismap: float = 0.0  # depth of the other pool's mismapped reads on it, relative to ``depth``
    mismap_mapq: int = 0

    def regions(self) -> list[Region]:
        bounds = np.cumsum([0, self.par_length, self.young_length, self.old_length]).tolist()
        regions = [Region("chrA", 0, self.autosome_length, "autosome")] + [
            Region("chrS", bounds[i], bounds[i + 1], kind)
            for i, kind in enumerate(("par", "young", "old"))
        ]
        if self.limited_length > 0:
            regions.append(Region("chrB", 0, self.limited_length, "limited"))
        return regions

    def has_limited(self, pool: int) -> bool:
        """Whether pool 0 (female) or 1 (male) has the sequence of chrB."""
        return pool == (1 if self.system == "xy" else 0)


@dataclass
class SyntheticGenome:
    vcf: Path
    female_bam: Path
    male_bam: Path
    regions: list[Region]


def _region_depth(design: GenomeDesign, kind: str) -> tuple[float, float]:
    """(female, male) mean depth. In the old stratum the heterogametic sex has one copy.

    On the limited contig, the pool without the sequence only has the mismapped reads.
    """
    if kind == "limited":
        female, male = (
            design.depth * (design.limited_copy if design.has_limited(pool) else design.mismap)
            for pool in (0, 1)
        )
        return female, male
    if kind != "old":
        return design.depth, design.depth
    half = design.depth / 2
    return (design.depth, half) if design.system == "xy" else (half, design.depth)


def _region_variants(
    design: GenomeDesign, region: Region, rng: np.random.Generator
) -> tuple[np.ndarray, np.ndarray]:
    """SNP positions (0-based) of a region and their (n, 4) kf, nf, km, nm."""
    n = (region.end - region.start) // design.snp_spacing
    pos = np.sort(rng.choice(np.arange(region.start, region.end), size=n, replace=False))
    share = design.gametolog_share if region.kind == "young" else 0.0
    pi = (share, 0.0) if design.system == "xy" else (0.0, share)
    subtype = draw_subtypes(rng, n, *pi, design.rho)
    f = population_frequencies(rng, n, design.size_female + design.size_male)
    if region.kind == "old":
        # hemizygous: the heterogametic pool only carries the shared copy
        xf = rng.binomial(2 * design.size_female, f) / (2 * design.size_female)
        xm = rng.binomial(2 * design.size_male, f) / (2 * design.size_male)
        if design.system == "xy":
            xm = rng.binomial(design.size_male, f) / design.size_male
        else:
            xf = rng.binomial(design.size_female, f) / design.size_female
    else:
        xf, xm = pool_chromosomes(rng, subtype, f, design.size_female, design.size_male)
    mean_f, mean_m = _region_depth(design, region.kind)
    nf, nm = draw_depth(rng, n, mean_f), draw_depth(rng, n, mean_m)
    kf = read_counts(rng, xf, nf, design.error, 0.0)
    km = read_counts(rng, xm, nm, design.error, 0.0)
    return pos, np.column_stack([kf, nf, km, nm])


def _write_bam(path: Path, design: GenomeDesign, lengths: dict[str, int], pool: int,
               rng: np.random.Generator) -> None:  # fmt: skip
    """Uniformly placed reads giving each region its mean depth. Sequences are not simulated."""
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": name, "LN": length} for name, length in lengths.items()],
    }
    size = design.read_length
    starts: dict[str, list[np.ndarray]] = {name: [] for name in lengths}
    for region in design.regions():
        mean = _region_depth(design, region.kind)[pool]
        n = rng.poisson(mean * (region.end - region.start) / size)
        last = min(region.end, lengths[region.contig] - size + 1)
        starts[region.contig].append(rng.integers(region.start, last, size=n))
    sequence = "A" * size
    qualities = pysam.qualitystring_to_array("I" * size)
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for tid, name in enumerate(lengths):
            for start in np.sort(np.concatenate(starts[name])).tolist():
                read = pysam.AlignedSegment()
                read.query_name = "r"
                read.query_sequence = sequence
                read.flag = 0
                read.reference_id = tid
                read.reference_start = start
                mismapped = name == "chrB" and not design.has_limited(pool)
                read.mapping_quality = design.mismap_mapq if mismapped else 60
                read.cigartuples = [(0, size)]
                read.query_qualities = qualities
                out.write(read)
    pysam.index(str(path))


def simulate_genome(directory: Path, design: GenomeDesign) -> SyntheticGenome:
    """Write ``pools.vcf``, ``female.bam`` and ``male.bam`` (samples F and M) in ``directory``."""
    directory.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(design.seed)
    regions = design.regions()
    lengths: dict[str, int] = {}
    for region in regions:
        lengths[region.contig] = max(lengths.get(region.contig, 0), region.end)
    vcf = directory / "pools.vcf"
    with vcf.open("w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for name, length in lengths.items():
            fh.write(f"##contig=<ID={name},length={length}>\n")
        fh.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF\tM\n")
        for region in regions:
            if region.kind == "limited":
                continue  # depth only
            pos, counts = _region_variants(design, region, rng)
            for p, (kf, nf, km, nm) in zip(pos.tolist(), counts.tolist(), strict=True):
                if kf + km == 0:
                    continue  # not variable: a variant caller would not report it
                fh.write(
                    f"{region.contig}\t{p + 1}\t.\tA\tG\t.\t.\t.\tAD\t"
                    f"{nf - kf},{kf}\t{nm - km},{km}\n"
                )
    bams = []
    for pool, name in enumerate(("female", "male")):
        path = directory / f"{name}.bam"
        _write_bam(path, design, lengths, pool, rng)
        bams.append(path)
    return SyntheticGenome(vcf, bams[0], bams[1], regions)
