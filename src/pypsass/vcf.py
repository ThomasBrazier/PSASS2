"""VCF allele counts for the two pools (scikit-allel)."""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path

import allel
import numpy as np
import pysam

from .bam import parse_region
from .counts import BASES, ContigCounts, InputError

_MAX_ALT = 1024


def vcf_contigs(vcf: Path) -> dict[str, int | None]:
    """Contigs declared in the VCF header (``##contig`` lines) with their length, if given."""
    if not vcf.exists():
        raise InputError(f"file not found: {vcf}")
    try:
        with pysam.VariantFile(str(vcf)) as vf:
            return {c.name: c.length for c in vf.header.contigs.values()}
    except (ValueError, OSError) as exc:
        raise InputError(f"cannot read {vcf}: {exc}") from exc


def _read_all_alleles(vcf: Path, samples: list[str], kwargs: dict[str, object]) -> dict | None:
    """Read the VCF, enlarging ``alt_number`` until no site may have lost ALT alleles.

    scikit-allel keeps only the first ``alt_number`` ALTs (default 3) and the matching
    ``AD`` columns. A site that fills every ALT slot may have been truncated, so the file
    is read again with twice as many slots.
    """
    alt_number = 3
    while True:
        try:
            data = allel.read_vcf(
                str(vcf),
                fields=[
                    "variants/CHROM",
                    "variants/POS",
                    "variants/REF",
                    "variants/ALT",
                    "calldata/AD",
                ],
                samples=samples,
                alt_number=alt_number,
                **kwargs,
            )
        except (ValueError, OSError) as exc:
            raise InputError(f"cannot read {vcf}: {exc}") from exc
        if data is None or "calldata/AD" not in data:
            return data
        if not (data["variants/ALT"][:, -1] != "").any():
            return data
        if alt_number >= _MAX_ALT:
            raise InputError(f"{vcf} has sites with more than {_MAX_ALT} ALT alleles")
        alt_number *= 2


def read_vcf_counts(
    vcf: Path,
    female_sample: str,
    male_sample: str,
    region: str | None = None,
) -> Iterator[ContigCounts]:
    """Yield per-contig counts built from the AD field of the two pool samples."""
    if not vcf.exists():
        raise InputError(f"file not found: {vcf}")
    kwargs: dict[str, object] = {}
    if region:
        contig, start, end = parse_region(region)
        kwargs["region"] = contig if start is None else f"{contig}:{start + 1}-{end}"
    try:
        available = set(allel.read_vcf_headers(str(vcf)).samples)
    except (ValueError, OSError) as exc:
        raise InputError(f"cannot read {vcf}: {exc}") from exc
    missing = [s for s in (female_sample, male_sample) if s not in available]
    if missing:
        raise InputError(f"sample(s) {', '.join(missing)} not found in {vcf}")
    data = _read_all_alleles(vcf, [female_sample, male_sample], kwargs)
    if data is None:
        return
    if "calldata/AD" not in data:
        raise InputError(f"{vcf} has no AD (allelic depth) field")

    ref = data["variants/REF"]
    alt = data["variants/ALT"]  # (n, max_alts), "" where absent
    ad = data["calldata/AD"]  # (variants, samples, alleles); -1 for missing
    chrom, pos = data["variants/CHROM"], data["variants/POS"]
    # Keep SNPs only (REF and every non-empty ALT is a single A/C/G/T base).
    snp = np.array(
        [
            r in BASES and all(a in BASES for a in row if a != "")
            for r, row in zip(ref, alt, strict=True)
        ]
    )
    if not snp.any():
        return
    alt_str = np.array([",".join(a for a in row if a != "") or "." for row in alt[snp]])
    # int64 avoids int16 overflow in depth sums; -1 marks a missing count. Drop unused columns.
    n_alleles = 1 + max(len([a for a in row if a != ""]) for row in alt[snp])
    ad = np.clip(ad[snp][:, :, :n_alleles].astype(np.int64), 0, None)
    f, m = ad[:, 0, :], ad[:, 1, :]
    chrom, pos, ref = chrom[snp], pos[snp], ref[snp]
    for contig in dict.fromkeys(chrom.tolist()):
        sel = chrom == contig
        yield ContigCounts(
            contig, pos[sel].astype(np.int64), ref[sel], alt_str[sel], f[sel], m[sel]
        )
