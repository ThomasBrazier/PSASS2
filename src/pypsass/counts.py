"""Per-site allele counts for the female and male pools."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np


class InputError(Exception):
    """Raised for invalid or inconsistent user input."""


SNP, MULTIALLELIC_SNP, INDEL, OTHER = range(4)  # kinds of VCF records


@dataclass
class RecordKinds:
    """The kind of every VCF record of a contig, whether or not it is analysed.

    ``pos`` are 1-based positions in increasing order. ``kind`` is ``SNP``, ``MULTIALLELIC_SNP``
    (a SNP with several ALT alleles), ``INDEL`` (an allele of another length than REF) or ``OTHER``.
    """

    pos: np.ndarray
    kind: np.ndarray

    def subset(self, keep: np.ndarray) -> RecordKinds:
        return RecordKinds(self.pos[keep], self.kind[keep])

    def __len__(self) -> int:
        return len(self.pos)


@dataclass
class ContigCounts:
    """Per-allele counts of the two pools at the sites of one contig.

    ``female`` and ``male`` have shape (n, K) with K = 1 + the maximum number of ALT
    alleles: column 0 is REF and column k the k-th ALT allele, in VCF (``AD``) order.
    Columns beyond a site's own number of alleles are 0. ``alt`` holds the ALT alleles of
    each site, comma-separated (``.`` if none).

    The sites are the SNPs. ``indels`` holds the counts of the indel records the same way; it
    is independent of the SNP sites, so selecting sites leaves it whole.
    """

    contig: str
    pos: np.ndarray  # 1-based positions, shape (n,)
    ref: np.ndarray  # REF alleles, shape (n,)
    alt: np.ndarray  # ALT alleles, comma-separated, shape (n,)
    female: np.ndarray  # shape (n, K)
    male: np.ndarray  # shape (n, K)
    kinds: RecordKinds | None = None  # all the VCF records of the contig, before any filter
    indels: ContigCounts | None = None  # the indel records of the contig

    def __post_init__(self) -> None:
        n = len(self.pos)
        if len(self.ref) != n or len(self.alt) != n:
            raise ValueError("ref/alt must have one entry per site")
        if self.female.ndim != 2 or self.female.shape != self.male.shape or len(self.female) != n:
            raise ValueError("count arrays must have the same shape (n_sites, n_alleles)")

    def without_masked(self, masked_sites: Callable[[np.ndarray], np.ndarray]) -> ContigCounts:
        """Drop the sites, indels and records where ``masked_sites(0-based positions)`` is true."""
        out = self.subset(~masked_sites(self.pos - 1))
        if self.kinds is not None:
            out.kinds = self.kinds.subset(~masked_sites(self.kinds.pos - 1))
        if self.indels is not None:
            out.indels = self.indels.without_masked(masked_sites)
        return out

    def alleles(self) -> np.ndarray:
        """Allele strings, shape (n, K): REF then ALTs, empty where a site has fewer alleles."""
        out = np.full(self.female.shape, "", dtype=object)
        for i, (r, a) in enumerate(zip(self.ref, self.alt, strict=True)):
            row = [r, *([] if a == "." else a.split(","))]
            out[i, : len(row)] = row[: out.shape[1]]
        return out

    def __len__(self) -> int:
        return len(self.pos)

    def sorted(self) -> ContigCounts:
        """Return a copy ordered by position."""
        return self.subset(np.argsort(self.pos, kind="stable"))

    def subset(self, keep: np.ndarray) -> ContigCounts:
        """Return a copy with the sites selected by ``keep`` (a mask or indices)."""
        return ContigCounts(
            self.contig,
            self.pos[keep],
            self.ref[keep],
            self.alt[keep],
            self.female[keep],
            self.male[keep],
            self.kinds,
            self.indels,
        )

    @property
    def female_depth(self) -> np.ndarray:
        return self.female.sum(axis=1)

    @property
    def male_depth(self) -> np.ndarray:
        return self.male.sum(axis=1)
