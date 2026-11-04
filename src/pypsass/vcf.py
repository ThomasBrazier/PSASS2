"""VCF allele counts for the two pools (scikit-allel)."""

from __future__ import annotations

import logging
from collections.abc import Iterator
from pathlib import Path

import allel
import numpy as np
import pysam

from .bam import parse_region
from .counts import ContigCounts, InputError

BASES = frozenset("ACGT")  # alleles of a SNP

log = logging.getLogger("pypsass")


def vcf_contigs(vcf: Path) -> dict[str, int | None]:
    """Contigs declared in the VCF header (``##contig`` lines) with their length, if given."""
    if not vcf.exists():
        raise InputError(f"file not found: {vcf}")
    try:
        with pysam.VariantFile(str(vcf)) as vf:
            return {c.name: c.length for c in vf.header.contigs.values()}
    except (ValueError, OSError) as exc:
        raise InputError(f"cannot read {vcf}: {exc}") from exc


def read_vcf_counts(
    vcf: Path,
    female_sample: str,
    male_sample: str,
    region: str | None = None,
    strict_biallelic: bool = False,
) -> Iterator[ContigCounts]:
    """Yield per-contig counts built from the AD field of the two pool samples.

    Only SNP records are kept: a record with any other allele (indel, MNP, ``*``, symbolic) is
    dropped entirely, even if it also has SNP alleles. With ``strict_biallelic`` only sites with
    exactly one ALT allele are kept.
    """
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
    try:
        # A SNP has at most 3 ALT alleles (A, C, G, T), so alt_number=3 (and 4 AD columns) suffices
        # for the sites kept. It truncates longer ALT lists, which numalt reveals.
        data = allel.read_vcf(
            str(vcf),
            fields=[
                "variants/CHROM",
                "variants/POS",
                "variants/REF",
                "variants/ALT",
                "variants/numalt",
                "calldata/AD",
            ],
            samples=[female_sample, male_sample],
            alt_number=3,
            **kwargs,
        )
    except (ValueError, OSError) as exc:
        raise InputError(f"cannot read {vcf}: {exc}") from exc
    if data is None:
        return
    if "calldata/AD" not in data:
        raise InputError(f"{vcf} has no AD (allelic depth) field")

    ref = data["variants/REF"]
    alt = data["variants/ALT"]  # (n, max_alts), "" where absent
    ad = data["calldata/AD"]  # (variants, samples, alleles); -1 for missing
    chrom, pos = data["variants/CHROM"], data["variants/POS"]
    # Keep SNPs only: REF and every ALT is a single A/C/G/T base. More than 3 ALT alleles means
    # that one is not a SNP allele, even if the truncated ones all look like it.
    snp = data["variants/numalt"] <= 3
    snp &= np.array(
        [
            r in BASES and all(a in BASES for a in row if a != "")
            for r, row in zip(ref, alt, strict=True)
        ]
    )
    if not snp.all():
        log.info("%d non-SNP record(s) dropped (indels and other variants)", (~snp).sum())
    if strict_biallelic:
        n_alt = np.array([sum(a != "" for a in row) for row in alt])
        multi = snp & (n_alt != 1)
        if multi.any():
            log.info("%d multiallelic SNP site(s) dropped by --strict-biallelic", multi.sum())
        snp &= n_alt == 1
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
