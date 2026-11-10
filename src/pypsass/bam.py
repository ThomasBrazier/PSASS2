"""Read depth, mapping quality and read counts from the two pool BAM files (pysam)."""

from __future__ import annotations

from collections.abc import Collection
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pysam

from .counts import InputError

_FLUSH_EDGES = 1_000_000  # bounds the memory of read_mapq
_EXCLUDE_FLAGS = pysam.FUNMAP | pysam.FSECONDARY | pysam.FQCFAIL | pysam.FDUP | pysam.FSUPPLEMENTARY


@dataclass(frozen=True)
class ReadCounts:
    """Number of reads of a BAM file by mapping status."""

    unique: int
    multi: int
    unmapped: int

    @property
    def total(self) -> int:
        return self.unique + self.multi + self.unmapped


@dataclass(frozen=True)
class BaseMapq:
    """Per-base mapping quality over an interval: the sum and the number of aligned reads."""

    total: np.ndarray
    n_reads: np.ndarray

    @classmethod
    def empty(cls, size: int) -> BaseMapq:
        return cls(np.zeros(size, dtype=np.int64), np.zeros(size, dtype=np.int64))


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


def _open(path: Path) -> pysam.AlignmentFile:
    if not path.exists():
        raise InputError(f"file not found: {path}")
    try:
        af = pysam.AlignmentFile(str(path), "rb")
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

    Unmapped, secondary, supplementary, QC-fail and duplicate reads are ignored, as are
    reads below ``min_mapq``.
    """
    with _open(path) as af:
        _require_contig(af, contig, path)
        a, c, g, t = af.count_coverage(
            contig,
            start,
            end,
            quality_threshold=0,
            read_callback=lambda r: not (r.flag & _EXCLUDE_FLAGS) and r.mapping_quality >= min_mapq,
        )
    return (np.array(a) + np.array(c) + np.array(g) + np.array(t)).astype(np.int64)


def read_mapq(path: Path, contig: str, start: int, end: int, min_mapq: int = 0) -> BaseMapq:
    """Mapping quality of the reads aligned to each base of ``[start, end)`` of ``contig``.

    Uses the reads counted by ``read_depth``. Deleted and skipped reference bases count for
    no read.
    """
    size = end - start
    total, n_reads = np.zeros(size + 1, dtype=np.int64), np.zeros(size + 1, dtype=np.int64)
    edges: list[int] = []
    changes: list[int] = []

    def flush() -> None:
        np.add.at(total, edges, changes)
        np.add.at(n_reads, edges, np.sign(changes))
        edges.clear()
        changes.clear()

    with _open(path) as af:
        _require_contig(af, contig, path)
        for r in af.fetch(contig, start, end):
            if r.flag & _EXCLUDE_FLAGS or r.mapping_quality < min_mapq:
                continue
            # 1 is added to the MAPQ so that the sign of a change tells a block's start from its
            # end, also for MAPQ 0; it is removed below
            weight = r.mapping_quality + 1
            for block_start, block_end in r.get_blocks():
                lo, hi = max(block_start, start) - start, min(block_end, end) - start
                if lo < hi:
                    edges += [lo, hi]
                    changes += [weight, -weight]
            if len(edges) >= _FLUSH_EDGES:
                flush()
    flush()
    reads = np.cumsum(n_reads)[:-1]
    return BaseMapq(np.cumsum(total)[:-1] - reads, reads)


def count_reads(path: Path) -> ReadCounts:
    """Count the reads of the whole file, each once, from its primary record.

    A mapped read is multi-mapped if its ``NH`` tag is above 1 or, without that tag, if its
    mapping quality is 0 (aligners such as BWA and minimap2 write no ``NH``). Duplicate and
    QC-fail reads are counted, unlike in ``read_depth``.
    """
    unique = multi = unmapped = 0
    with _open(path) as af:
        for r in af.fetch(until_eof=True):
            if r.flag & (pysam.FSECONDARY | pysam.FSUPPLEMENTARY):
                continue
            if r.is_unmapped:
                unmapped += 1
            elif int(r.get_tag("NH")) > 1 if r.has_tag("NH") else r.mapping_quality == 0:
                multi += 1
            else:
                unique += 1
    return ReadCounts(unique, multi, unmapped)
