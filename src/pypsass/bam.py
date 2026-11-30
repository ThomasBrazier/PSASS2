"""Read depth, mapping quality and read counts from the two pool BAM files (pysam)."""

from __future__ import annotations

from collections.abc import Collection
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pysam

from .counts import InputError

_FLUSH_BLOCKS = 1_000_000  # bounds the memory of scan_bam
_EXCLUDE_FLAGS = pysam.FUNMAP | pysam.FSECONDARY | pysam.FQCFAIL | pysam.FDUP | pysam.FSUPPLEMENTARY


@dataclass(frozen=True)
class ReadCounts:
    """Number of reads of a BAM file by mapping status.

    ``duplicates`` are the mapped reads flagged as duplicate (0x400, e.g. by ``samtools markdup``),
    also counted in ``unique`` or ``multi``; they are left out of depth and MAPQ.
    """

    unique: int
    multi: int
    unmapped: int
    duplicates: int = 0

    @property
    def mapped(self) -> int:
        return self.unique + self.multi

    @property
    def total(self) -> int:
        return self.unique + self.multi + self.unmapped

    def __add__(self, other: ReadCounts) -> ReadCounts:
        return ReadCounts(
            self.unique + other.unique,
            self.multi + other.multi,
            self.unmapped + other.unmapped,
            self.duplicates + other.duplicates,
        )


@dataclass(frozen=True)
class BaseMapq:
    """Per-base mapping quality over an interval: the sum and the number of aligned reads.

    ``n_multi`` is the number of those reads that are multimapping (see ``is_multimapping``).
    """

    total: np.ndarray
    n_reads: np.ndarray
    n_multi: np.ndarray

    @classmethod
    def empty(cls, size: int) -> BaseMapq:
        return cls(*(np.zeros(size, dtype=np.int64) for _ in range(3)))


def parse_region(
    region: str, contigs: Collection[str] | None = None
) -> tuple[str, int | None, int | None]:
    """Parse ``chr`` or ``chr:start-end`` (1-based, inclusive) into 0-based half-open.

    Contig names may contain ':'. Given the known ``contigs``, a region that is exactly a contig
    name means that whole contig. ``{name}`` or ``{name}:start-end`` (as in htslib) makes the
    name explicit.
    """
    if region.startswith("{"):
        close = region.find("}")
        if close < 0:
            raise InputError(f"invalid region {region!r}: missing '}}'")
        contig, rest = region[1:close], region[close + 1 :]
        if not rest:
            return contig, None, None
        if not rest.startswith(":"):
            raise InputError(f"invalid region {region!r}, expected {{name}}:start-end")
        return (contig, *_parse_span(rest[1:], region))
    if contigs is not None and region in contigs:
        return region, None, None
    if ":" not in region:
        return region, None, None
    contig, span = region.rsplit(":", 1)
    try:
        return (contig, *_parse_span(span, region))
    except InputError:
        if contigs is not None and contig not in contigs:
            raise InputError(f"contig {region!r} not found in the BAM files") from None
        raise


def _parse_span(span: str, region: str) -> tuple[int, int]:
    """``start-end`` (1-based, inclusive) into 0-based half-open."""
    try:
        start_s, end_s = span.replace(",", "").split("-")
        start, end = int(start_s), int(end_s)
    except ValueError as exc:
        raise InputError(f"invalid region {region!r}, expected chr:start-end") from exc
    if start < 1 or end < start:
        raise InputError(f"invalid region {region!r}")
    return start - 1, end


def _open(path: Path, io_threads: int = 0) -> pysam.AlignmentFile:
    if not path.exists():
        raise InputError(f"file not found: {path}")
    try:
        af = pysam.AlignmentFile(str(path), "rb", threads=max(1, io_threads + 1))
    except (ValueError, OSError) as exc:
        raise InputError(f"cannot open alignment file {path}: {exc}") from exc
    if not af.has_index():
        af.close()
        raise InputError(f"{path} is not indexed; run `samtools index`")
    return af


def _require_contig(af: pysam.AlignmentFile, contig: str, path: Path) -> None:
    if contig not in af.references:
        raise InputError(f"contig {contig!r} not found in {path}")


def contig_lengths(path: Path) -> dict[str, int]:
    """Reference names and lengths from the BAM header."""
    with _open(path) as af:
        return dict(zip(af.references, af.lengths, strict=True))


def read_depth(
    path: Path,
    contig: str,
    start: int,
    end: int,
    min_mapq: int = 0,
) -> np.ndarray:
    """Per-base read depth over the 0-based half-open interval ``[start, end)`` of ``contig``.

    Unmapped, secondary, supplementary, QC-fail and duplicate (flag 0x400) reads are ignored, as
    are reads below ``min_mapq``. A read counts on its aligned bases (CIGAR M, = and X).
    """
    return scan_bam(path, contig, start, end, min_mapq).depth


def read_mapq(path: Path, contig: str, start: int, end: int) -> BaseMapq:
    """Mapping quality of the reads aligned to each base of ``[start, end)`` of ``contig``.

    Uses the reads counted by ``read_depth`` without a MAPQ filter: low-MAPQ reads are what the
    values are there to show. Deleted and skipped reference bases count for no read.
    """
    return scan_bam(path, contig, start, end).mapq


@dataclass(frozen=True)
class BamScan:
    """What one pass over the reads of an interval gives: per-base depth and MAPQ, read counts.

    ``depth`` counts the reads of at least the minimum MAPQ, ``mapq`` describes all of them.
    """

    mapq: BaseMapq
    reads: ReadCounts
    depth: np.ndarray


def is_multimapping(r: pysam.AlignedSegment) -> bool:
    """Whether a mapped read is multimapping: ``NH`` above 1 or, without that tag, MAPQ 0."""
    if r.has_tag("NH"):
        return int(r.get_tag("NH")) > 1
    return r.mapping_quality == 0


class _ReadCounter:
    """Counts reads by mapping status, as ``count_reads`` does."""

    def __init__(self) -> None:
        self.unique = self.multi = self.unmapped = self.duplicates = 0

    def add(self, r: pysam.AlignedSegment) -> None:
        flag = r.flag
        if flag & (pysam.FSECONDARY | pysam.FSUPPLEMENTARY):
            return
        if flag & pysam.FUNMAP:
            self.unmapped += 1
            return
        if is_multimapping(r):
            self.multi += 1
        else:
            self.unique += 1
        if flag & pysam.FDUP:
            self.duplicates += 1

    def counts(self) -> ReadCounts:
        return ReadCounts(self.unique, self.multi, self.unmapped, self.duplicates)


class _BlockSums:
    """Adds up read blocks (with their MAPQ) into per-base sums over ``[start, end)``."""

    def __init__(self, start: int, end: int) -> None:
        self.start, self.size = start, end - start
        self.total = np.zeros(self.size + 1, dtype=np.int64)
        self.n_reads = np.zeros(self.size + 1, dtype=np.int64)
        self.blocks: list[tuple[int, int]] = []
        self.weights: list[int] = []
        self.multi: list[int] = []
        self.n_multi = np.zeros(self.size + 1, dtype=np.int64)
        self.counted: list[int] = []
        self.depth = np.zeros(self.size + 1, dtype=np.int64)

    def add(
        self, blocks: list[tuple[int, int]], weight: int, multi: bool, counted: bool
    ) -> None:
        """Add a read's blocks; ``counted`` says whether it also counts in the depth."""
        self.counted += [int(counted)] * len(blocks)
        self.blocks += blocks
        self.weights += [weight] * len(blocks)
        self.multi += [int(multi)] * len(blocks)
        if len(self.blocks) >= _FLUSH_BLOCKS:
            self.flush()

    def flush(self) -> None:
        if not self.blocks:
            return
        b = np.clip(np.array(self.blocks, dtype=np.int64) - self.start, 0, self.size)
        w = np.array(self.weights, dtype=np.int64)
        keep = b[:, 0] < b[:, 1]  # blocks outside the interval are clipped to nothing
        lo, hi, w = b[keep, 0], b[keep, 1], w[keep]
        m = np.array(self.multi, dtype=np.int64)[keep]
        n = self.size + 1
        self.total += np.bincount(lo, w, n).astype(np.int64)
        self.total -= np.bincount(hi, w, n).astype(np.int64)
        self.n_reads += np.bincount(lo, minlength=n) - np.bincount(hi, minlength=n)
        self.n_multi += np.bincount(lo, m, n).astype(np.int64) - np.bincount(hi, m, n).astype(np.int64)
        c = np.array(self.counted, dtype=np.int64)[keep]
        starts, stops = np.bincount(lo, c, n), np.bincount(hi, c, n)
        self.depth += (starts - stops).astype(np.int64)
        self.counted.clear()
        self.blocks.clear()
        self.weights.clear()
        self.multi.clear()

    def depths(self) -> np.ndarray:
        self.flush()
        return np.cumsum(self.depth)[:-1]

    def result(self) -> BaseMapq:
        self.flush()
        reads = np.cumsum(self.n_reads)[:-1]
        # weights are MAPQ + 1 (see scan_bam): remove the 1 per read
        return BaseMapq(np.cumsum(self.total)[:-1] - reads, reads, np.cumsum(self.n_multi)[:-1])


def scan_bam(
    path: Path,
    contig: str,
    start: int,
    end: int,
    min_mapq: int = 0,
    count_from: tuple[int, int] | None = None,
    io_threads: int = 0,
) -> BamScan:
    """Depth, mapping quality and read counts of ``[start, end)`` of ``contig``, in one pass.

    Depth and MAPQ follow ``read_depth`` and ``read_mapq``: ``min_mapq`` applies to the depth
    only. With ``count_from=(lo, hi)``, the
    reads that start in ``[lo, hi)`` are also counted as ``count_reads`` does (all reads, before
    the depth filters), so that the reads of adjacent intervals are each counted once.
    ``io_threads`` extra threads decompress the file.
    """
    sums = _BlockSums(start, end)
    counter = _ReadCounter()
    count_lo, count_hi = count_from if count_from is not None else (0, 0)
    with _open(path, io_threads) as af:
        _require_contig(af, contig, path)
        for r in af.fetch(contig, start, end):
            if count_lo <= r.reference_start < count_hi:
                counter.add(r)
            if r.flag & _EXCLUDE_FLAGS:
                continue
            # 1 is added to the MAPQ so that MAPQ 0 reads still count in n_reads; it is removed
            # in _BlockSums.result
            quality = r.mapping_quality
            sums.add(r.get_blocks(), quality + 1, is_multimapping(r), quality >= min_mapq)
    return BamScan(sums.result(), counter.counts(), sums.depths())


def count_reads_in(
    path: Path, contig: str | None, start: int = 0, end: int | None = None
) -> ReadCounts:
    """Count the reads that start in ``[start, end)`` of ``contig`` as ``count_reads`` does.

    ``contig=None`` counts the unplaced unmapped reads (no reference position).
    """
    counter = _ReadCounter()
    with _open(path) as af:
        if contig is None:
            for r in af.fetch("*"):
                counter.add(r)
            return counter.counts()
        _require_contig(af, contig, path)
        stop = af.get_reference_length(contig) if end is None else end
        if start < stop:
            for r in af.fetch(contig, start, stop):
                if start <= r.reference_start < stop:
                    counter.add(r)
    return counter.counts()


def count_reads(path: Path) -> ReadCounts:
    """Count the reads of the whole file, each once, from its primary record.

    A mapped read is multi-mapped if its ``NH`` tag is above 1 or, without that tag, if its
    mapping quality is 0 (aligners such as BWA and minimap2 write no ``NH``). Duplicate and
    QC-fail reads are counted, unlike in ``read_depth``; the mapped duplicates are also counted
    on their own, in ``duplicates``.
    """
    counter = _ReadCounter()
    with _open(path) as af:
        for r in af.fetch(until_eof=True):
            counter.add(r)
    return counter.counts()
