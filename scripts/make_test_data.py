"""Build a small test dataset (two hap1 contigs) from the full data/ directory.

The BAM and VCF headers keep only the selected contigs, so pypsass analyses just those.

    uv run python scripts/make_test_data.py [--src data] [--dest data-test]
"""

from __future__ import annotations

import argparse
import gzip
import itertools
import shutil
from pathlib import Path

import pysam

CONTIGS = ("h1tg000328l", "h1tg000363l")  # ~1 Mb each, ~45x coverage
HAP = "hap1"
POOLS = ("female", "male")
N_UNPLACED_UNMAPPED = 1000


def subset_bam(src: Path, dest: Path) -> None:
    with pysam.AlignmentFile(str(src)) as af:
        header = af.header.to_dict()
        order = [sq["SN"] for sq in header["SQ"]]
        keep = sorted(CONTIGS, key=order.index)  # keep coordinate order
        header["SQ"] = [sq for sq in header["SQ"] if sq["SN"] in CONTIGS]
        out_header = pysam.AlignmentHeader.from_dict(header)
        reads = itertools.chain(
            *(af.fetch(c) for c in keep),
            itertools.islice(af.fetch("*"), N_UNPLACED_UNMAPPED),
        )
        with pysam.AlignmentFile(str(dest), "wb", header=out_header) as out:
            for r in reads:
                d = r.to_dict()
                if d["next_ref_name"] not in ("=", "*", *CONTIGS):
                    d["next_ref_name"], d["next_ref_pos"] = "*", "0"
                out.write(pysam.AlignedSegment.from_dict(d, out_header))
    pysam.index(str(dest), "-c")


def subset_vcf(src: Path, dest: Path) -> None:
    plain = dest.with_suffix("")  # hap1.vcf; tabix_index compresses it to dest
    with pysam.VariantFile(str(src)) as vf, open(plain, "w") as out:
        for line in str(vf.header).splitlines(keepends=True):
            if line.startswith("##contig=<ID=") and not any(
                line.startswith(f"##contig=<ID={c},") for c in CONTIGS
            ):
                continue
            out.write(line)
        for c in CONTIGS:
            for rec in vf.fetch(c):
                out.write(str(rec))
    pysam.tabix_index(str(plain), preset="vcf", csi=True, force=True)


def subset_lines(src: Path, dest: Path) -> None:
    """Keep the lines whose first column is a selected contig (plain or gzipped input)."""
    opener = gzip.open if src.suffix == ".gz" else open
    plain = dest.with_suffix("") if dest.suffix == ".gz" else dest
    with opener(src, "rt") as f, open(plain, "w") as out:
        out.writelines(line for line in f if line.split("\t", 1)[0] in CONTIGS)
    if dest.suffix == ".gz":
        pysam.tabix_index(str(plain), preset="bed", csi=True, force=True)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--src", type=Path, default=Path("data"))
    p.add_argument("--dest", type=Path, default=Path("data-test"))
    a = p.parse_args()
    src, dest = a.src, a.dest
    for sub in ("mapping", "variant_calling", "callability/quantized", "mappability"):
        (dest / sub).mkdir(parents=True, exist_ok=True)

    for pool in POOLS:
        print(f"BAM {pool}.{HAP} ...", flush=True)
        subset_bam(src / f"mapping/{pool}.{HAP}.bam", dest / f"mapping/{pool}.{HAP}.bam")
        stats = f"mapping/{pool}.{HAP}.markdup_stats.txt"
        shutil.copy(src / stats, dest / stats)

    print(f"VCF {HAP} ...", flush=True)
    subset_vcf(src / f"variant_calling/{HAP}.vcf.gz", dest / f"variant_calling/{HAP}.vcf.gz")

    beds = [f"callability/{HAP}.{ext}" for ext in ("fai", "genome", "callable.bed", "non_callable.bed")]
    beds += [f"mappability/{HAP}.mappable.bed"]
    beds += [f"callability/quantized/{pool}.{HAP}.quantized.bed.gz" for pool in POOLS]
    for rel in beds:
        subset_lines(src / rel, dest / rel)

    print("\nSummary")
    for pool in POOLS:
        with pysam.AlignmentFile(str(dest / f"mapping/{pool}.{HAP}.bam")) as af:
            counts = {c: af.count(c) for c in af.references}
            unplaced = sum(1 for _ in af.fetch("*"))
        print(f"  {pool}.{HAP}.bam: {counts}, unplaced unmapped: {unplaced}")
    with pysam.VariantFile(str(dest / f"variant_calling/{HAP}.vcf.gz")) as vf:
        print(f"  {HAP}.vcf.gz: { {c: sum(1 for _ in vf.fetch(c)) for c in CONTIGS} }")
    for f in sorted(dest.rglob("*")):
        if f.is_file():
            print(f"  {f.stat().st_size / 1e6:8.2f} MB  {f.relative_to(dest)}")


if __name__ == "__main__":
    main()
