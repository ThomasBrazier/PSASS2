"""VCF allele counts for the two pools (scikit-allel)."""

from __future__ import annotations

import io
import logging
from collections.abc import Iterator
from pathlib import Path

import allel
import numpy as np
import pandas as pd
import pysam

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


def _region_records(vcf: Path, region: tuple[str, int, int]) -> io.BytesIO | str:
    """The header and the records of ``region`` as an in-memory VCF, read through the index.

    pysam takes the contig name apart from the coordinates, so names containing ':' work, and no
    tabix executable is needed. Without an index, return the path: the whole file is read and
    filtered afterwards.
    """
    contig, lo, hi = region
    try:
        with pysam.VariantFile(str(vcf)) as vf:
            if vf.index is None:
                log.info("%s has no index: reading the whole file for --region", vcf)
                return str(vcf)
            buf = io.BytesIO()
            buf.write(str(vf.header).encode())
            if contig in vf.index:  # fetch fails on a contig without records
                for rec in vf.fetch(contig, lo, hi):
                    buf.write(str(rec).encode())
    except (ValueError, OSError) as exc:
        raise InputError(f"cannot read {vcf}: {exc}") from exc
    buf.seek(0)
    return buf


def read_vcf_counts(
    vcf: Path,
    female_sample: str,
    male_sample: str,
    region: tuple[str, int, int] | None = None,
    strict_biallelic: bool = False,
) -> Iterator[ContigCounts]:
    """Yield per-contig counts built from the AD field of the two pool samples.

    ``region`` is ``(contig, lo, hi)``, 0-based half-open. Only SNP records are kept: a record
    with any other allele (indel, MNP, ``*``, symbolic) is dropped entirely, even if it also has
    SNP alleles. With ``strict_biallelic`` only sites with exactly one ALT allele are kept.
    """
    if not vcf.exists():
        raise InputError(f"file not found: {vcf}")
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
            _region_records(vcf, region) if region else str(vcf),
            fields=[
                "samples",
                "variants/CHROM",
                "variants/POS",
                "variants/REF",
                "variants/ALT",
                "variants/numalt",
                "calldata/AD",
            ],
            samples=[female_sample, male_sample],
            alt_number=3,
        )
    except (ValueError, OSError) as exc:
        raise InputError(f"cannot read {vcf}: {exc}") from exc
    if data is None:
        return
    if "calldata/AD" not in data:
        raise InputError(f"{vcf} has no AD (allelic depth) field")
    # scikit-allel returns the samples in their VCF order, not in the order asked for
    columns = list(data["samples"])
    female_column, male_column = columns.index(female_sample), columns.index(male_sample)

    chrom, pos = data["variants/CHROM"], data["variants/POS"]
    if region:  # also drops records that only overlap the region (e.g. a deletion before it)
        contig, lo, hi = region
        inside = (chrom == contig) & (pos > lo) & (pos <= hi)
        if not inside.all():
            data = {
                k: v[inside] for k, v in data.items() if k.startswith(("variants/", "calldata/"))
            }
            chrom, pos = data["variants/CHROM"], data["variants/POS"]
        if not len(chrom):
            return
    ref = data["variants/REF"]
    alt = data["variants/ALT"]  # (n, max_alts), "" where absent
    ad = data["calldata/AD"]  # (variants, samples, alleles); -1 for missing
    # Keep SNPs only: REF and every ALT is a single A/C/G/T base. More than 3 ALT alleles means
    # that one is not a SNP allele, even if the truncated ones all look like it.
    present = alt != ""
    n_alt = present.sum(axis=1)
    snp = data["variants/numalt"] <= 3
    snp &= pd.Series(ref).isin(BASES).to_numpy()
    snp &= (pd.DataFrame(alt).isin(BASES).to_numpy() | ~present).all(axis=1)
    if not snp.all():
        log.info("%d non-SNP record(s) dropped (indels and other variants)", (~snp).sum())
    if strict_biallelic:
        multi = snp & (n_alt != 1)
        if multi.any():
            log.info("%d multiallelic SNP site(s) dropped by --strict-biallelic", multi.sum())
        snp &= n_alt == 1
    if not snp.any():
        return
    alt, n_alt = alt[snp], n_alt[snp]
    # ALT alleles are left-aligned (the empty ones come last): join the non-empty ones
    alt_str = np.where(n_alt > 0, alt[:, 0], ".").astype(object)
    for k in range(1, alt.shape[1]):
        alt_str = np.where(n_alt > k, alt_str + "," + alt[:, k], alt_str)
    # int64 avoids int16 overflow in depth sums; -1 marks a missing count. Drop unused columns.
    n_alleles = 1 + int(n_alt.max())
    ad = np.clip(ad[snp][:, :, :n_alleles].astype(np.int64), 0, None)
    f, m = ad[:, female_column, :], ad[:, male_column, :]
    chrom, pos, ref = chrom[snp], pos[snp], ref[snp]
    # group by contig in one pass, contigs in order of appearance, sites in file order
    codes, contigs = pd.factorize(chrom)
    order = np.argsort(codes, kind="stable")
    bounds = np.cumsum(np.bincount(codes, minlength=len(contigs)))
    for contig, stop, start in zip(contigs, bounds, np.r_[0, bounds[:-1]], strict=True):
        sel = order[start:stop]
        yield ContigCounts(
            str(contig), pos[sel].astype(np.int64), ref[sel], alt_str[sel], f[sel], m[sel]
        )
