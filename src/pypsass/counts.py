"""Per-site allele counts for the female and male pools."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


class InputError(Exception):
    """Raised for invalid or inconsistent user input."""


@dataclass
class ContigCounts:
    """Per-allele counts of the two pools at the sites of one contig.

    ``female`` and ``male`` have shape (n, K) with K = 1 + the maximum number of ALT
    alleles: column 0 is REF and column k the k-th ALT allele, in VCF (``AD``) order.
    Columns beyond a site's own number of alleles are 0. ``alt`` holds the ALT alleles of
    each site, comma-separated (``.`` if none).
    """

    contig: str
    pos: np.ndarray  # 1-based positions, shape (n,)
    ref: np.ndarray  # REF alleles, shape (n,)
    alt: np.ndarray  # ALT alleles, comma-separated, shape (n,)
    female: np.ndarray  # shape (n, K)
    male: np.ndarray  # shape (n, K)

    def __post_init__(self) -> None:
        n = len(self.pos)
        if len(self.ref) != n or len(self.alt) != n:
            raise ValueError("ref/alt must have one entry per site")
        if self.female.ndim != 2 or self.female.shape != self.male.shape or len(self.female) != n:
            raise ValueError("count arrays must have the same shape (n_sites, n_alleles)")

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
        )

    @property
    def female_depth(self) -> np.ndarray:
        return self.female.sum(axis=1)

    @property
    def male_depth(self) -> np.ndarray:
        return self.male.sum(axis=1)
