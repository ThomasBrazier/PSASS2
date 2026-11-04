"""Read depth and read counts from the two pool BAM files (pysam)."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pysam

from .counts import InputError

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


def parse_region(region: str) -> tuple[str, int | None, int | None]:
    """Parse ``chr`` or ``chr:start-end`` (1-based, inclusive) into 0-based half-open."""
    if ":" not in region:
        return region, None, None
    contig, span = region.rsplit(":", 1)
    try:
        start_s, end_s = span.replace(",", "").split("-")
        start, end = int(start_s), int(end_s)
    except ValueError as exc:
        raise InputError(f"invalid region {region!r}, expected chr:start-end") from exc
    if start < 1 or end < start:
        raise InputError(f"invalid region {region!r}")
    return contig, start - 1, end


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
        if contig not in af.references:
            raise InputError(f"contig {contig!r} not found in {path}")
        a, c, g, t = af.count_coverage(
            contig,
            start,
            end,
            quality_threshold=0,
            read_callback=lambda r: not (r.flag & _EXCLUDE_FLAGS) and r.mapping_quality >= min_mapq,
        )
    return (np.array(a) + np.array(c) + np.array(g) + np.array(t)).astype(np.int64)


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
