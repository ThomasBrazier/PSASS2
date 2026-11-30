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

from .counts import INDEL, MULTIALLELIC_SNP, OTHER, SNP, ContigCounts, InputError, RecordKinds

BASES = frozenset("ACGT")  # alleles of a SNP
MAX_INDEL_ALTS = 8  # ALT alleles read per record; a SNP has at most 3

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
    biallelic_snps: bool = False,
) -> Iterator[ContigCounts]:
    """Yield per-contig counts built from the AD field of the two pool samples.

    ``region`` is ``(contig, lo, hi)``, 0-based half-open. The sites are the SNP records: a record
    with any other allele (indel, MNP, ``*``, symbolic) is not a site, even if it also has SNP
    alleles. With ``biallelic_snps`` only SNP sites with exactly one ALT allele are kept. The
    indel records (see ``_record_kinds``) with at most ``MAX_INDEL_ALTS`` ALT alleles are in
    ``ContigCounts.indels``, whatever ``biallelic_snps``; MNPs and other records are dropped.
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
        # Longer ALT lists (and their AD columns) are truncated, which numalt reveals: the pool
        # depth of such a record would be wrong, so it is not analysed.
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
            alt_number=MAX_INDEL_ALTS,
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
    # every record is classified here, before the filters below: these counts describe the VCF
    kind = _record_kinds(ref, alt, snp, n_alt)
    indel = (kind == INDEL) & (data["variants/numalt"] <= MAX_INDEL_ALTS)
    too_long = int((kind == INDEL).sum() - indel.sum())
    if too_long:
        log.info(
            "%d indel record(s) with more than %d ALT alleles dropped", too_long, MAX_INDEL_ALTS
        )
    other = ~snp & (kind != INDEL)
    if other.any():
        log.info("%d record(s) that are neither SNPs nor indels dropped", other.sum())
    if biallelic_snps:
        multi = snp & (n_alt != 1)
        if multi.any():
            log.info("%d multiallelic SNP site(s) dropped by --biallelic-snps", multi.sum())
        snp &= n_alt == 1
    columns = (female_column, male_column)
    sites = _by_contig(snp, chrom, pos, ref, alt, n_alt, ad, columns)
    indels = _by_contig(indel, chrom, pos, ref, alt, n_alt, ad, columns)
    # a contig with records but no SNP site is still yielded, for its records and indels
    codes, contigs = pd.factorize(chrom)
    for code, contig in enumerate(contigs):
        sel = np.flatnonzero(codes == code)
        sel = sel[np.argsort(pos[sel], kind="stable")]
        name = str(contig)
        yield ContigCounts(
            name,
            *sites.get(name, _no_sites()),
            kinds=RecordKinds(pos[sel].astype(np.int64), kind[sel]),
            indels=ContigCounts(name, *indels[name]) if name in indels else None,
        )


def _by_contig(
    keep: np.ndarray,
    chrom: np.ndarray,
    pos: np.ndarray,
    ref: np.ndarray,
    alt: np.ndarray,
    n_alt: np.ndarray,
    ad: np.ndarray,
    columns: tuple[int, int],
) -> dict[str, tuple]:
    """``(pos, ref, alt, female, male)`` of the records selected by ``keep``, by contig."""
    if not keep.any():
        return {}
    alt, n_alt = alt[keep], n_alt[keep]
    # ALT alleles are left-aligned (the empty ones come last): join the non-empty ones
    alt_str = np.where(n_alt > 0, alt[:, 0], ".").astype(object)
    for k in range(1, alt.shape[1]):
        alt_str = np.where(n_alt > k, alt_str + "," + alt[:, k], alt_str)
    # int64 avoids int16 overflow in depth sums; -1 marks a missing count. Drop unused columns.
    n_alleles = 1 + int(n_alt.max())
    ad = np.clip(ad[keep][:, :, :n_alleles].astype(np.int64), 0, None)
    f, m = ad[:, columns[0], :], ad[:, columns[1], :]
    chrom, pos, ref = chrom[keep], pos[keep], ref[keep]
    # group by contig in one pass, contigs in order of appearance, sites in file order
    codes, contigs = pd.factorize(chrom)
    order = np.argsort(codes, kind="stable")
    bounds = np.cumsum(np.bincount(codes, minlength=len(contigs)))
    out = {}
    for contig, stop, start in zip(contigs, bounds, np.r_[0, bounds[:-1]], strict=True):
        sel = order[start:stop]
        out[str(contig)] = (pos[sel].astype(np.int64), ref[sel], alt_str[sel], f[sel], m[sel])
    return out


def _no_sites() -> tuple:
    none = np.empty(0, dtype=object)
    empty = np.zeros((0, 1), dtype=np.int64)
    return np.empty(0, dtype=np.int64), none, none, empty, empty


def _record_kinds(ref: np.ndarray, alt: np.ndarray, snp: np.ndarray, n_alt: np.ndarray) -> np.ndarray:
    """``SNP``, ``MULTIALLELIC_SNP``, ``INDEL`` or ``OTHER`` for each record.

    An indel is a record that is not a SNP and has an allele of letters (A, C, G, T, N) whose
    length differs from REF. MNPs, ``*`` and symbolic alleles are ``OTHER``.
    """
    kind = np.full(len(ref), OTHER, dtype=np.int8)
    ref_series = pd.Series(ref)
    ref_len = ref_series.str.len().to_numpy()
    ref_ok = ref_series.str.fullmatch("[ACGTN]+").to_numpy(dtype=bool, na_value=False)
    indel = np.zeros(len(ref), dtype=bool)
    for k in range(alt.shape[1]):
        column = pd.Series(alt[:, k])
        letters = column.str.fullmatch("[ACGTN]+").to_numpy(dtype=bool, na_value=False)
        indel |= letters & (column.str.len().to_numpy() != ref_len)
    kind[ref_ok & indel & ~snp] = INDEL
    kind[snp] = SNP
    kind[snp & (n_alt >= 2)] = MULTIALLELIC_SNP
    return kind
