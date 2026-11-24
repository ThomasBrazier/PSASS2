"""BED mask: regions excluded from the whole analysis."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .counts import InputError

_SKIPPED_PREFIXES = ("#", "track", "browser")


def _parse_line(line: str, where: str, lengths: dict[str, int]) -> tuple[str, int, int]:
    fields = line.split()
    if len(fields) < 3:
        raise InputError(f"{where}: expected at least 3 columns (contig, start, end)")
    contig = fields[0]
    try:
        start, end = int(fields[1]), int(fields[2])
    except ValueError as exc:
        raise InputError(f"{where}: start and end must be integers") from exc
    if start < 0 or start > end:
        raise InputError(f"{where}: invalid interval {start}-{end}")
    if contig not in lengths:
        raise InputError(f"{where}: contig {contig!r} not found in the BAM files")
    if end > lengths[contig]:
        raise InputError(
            f"{where}: end {end} is beyond the end of {contig} ({lengths[contig]} bp); "
            "the mask must use the same reference as the BAM files"
        )
    return contig, start, end


def _merge(intervals: list[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
    merged: list[list[int]] = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    bounds = np.array(merged, dtype=np.int64).reshape(-1, 2)
    return bounds[:, 0], bounds[:, 1]


@dataclass(frozen=True)
class BedMask:
    """Sorted, non-overlapping masked intervals (0-based, half-open) of each contig."""

    intervals: dict[str, tuple[np.ndarray, np.ndarray]]

    @classmethod
    def from_bed(cls, path: Path, lengths: dict[str, int]) -> BedMask:
        """Read a BED file (0-based, half-open), checking it against the contig lengths."""
        if not path.exists():
            raise InputError(f"file not found: {path}")
        by_contig: dict[str, list[tuple[int, int]]] = {}
        try:
            with path.open() as fh:
                for number, raw in enumerate(fh, start=1):
                    line = raw.strip()
                    if not line or line.startswith(_SKIPPED_PREFIXES):
                        continue
                    contig, start, end = _parse_line(line, f"{path}, line {number}", lengths)
                    if start < end:  # a zero-length interval masks nothing
                        by_contig.setdefault(contig, []).append((start, end))
        except (OSError, UnicodeDecodeError) as exc:
            raise InputError(f"cannot read {path}: {exc}") from exc
        return cls({contig: _merge(found) for contig, found in by_contig.items()})

    def sites(self, contig: str, pos0: np.ndarray) -> np.ndarray:
        """Whether each 0-based position of ``contig`` is masked."""
        if contig not in self.intervals:
            return np.zeros(len(pos0), dtype=bool)
        starts, ends = self.intervals[contig]
        idx = np.searchsorted(starts, pos0, "right") - 1
        return (idx >= 0) & (pos0 < ends[np.maximum(idx, 0)])

    def bases(self, contig: str, lo: int, hi: int) -> np.ndarray:
        """Whether each base of the 0-based half-open interval ``[lo, hi)`` is masked."""
        out = np.zeros(hi - lo, dtype=bool)
        if contig in self.intervals:
            starts, ends = self.intervals[contig]
            # the intervals are sorted and disjoint: those overlapping [lo, hi) are contiguous
            first, last = np.searchsorted(ends, lo, "right"), np.searchsorted(starts, hi, "left")
            for start, end in zip(starts[first:last], ends[first:last], strict=True):
                out[max(start, lo) - lo : min(end, hi) - lo] = True
        return out

    def only(self, contig: str) -> BedMask:
        """The mask of ``contig`` alone (smaller to send to a worker process)."""
        return BedMask({contig: self.intervals[contig]} if contig in self.intervals else {})
