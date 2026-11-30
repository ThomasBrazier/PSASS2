from pathlib import Path

import pysam
import pytest

CONTIGS = {"chr1": 50, "chr2": 30}


def make_bam(
    path: Path,
    reads: list[tuple[str | None, int, str, int]],
    flags: dict[int, int] | None = None,
    nh: dict[int, int] | None = None,
    cigars: dict[int, str] | None = None,
) -> Path:
    """reads: (contig, 0-based start, sequence, mapq). Writes a sorted, indexed BAM.

    A read without a contig is unplaced and unmapped.

    ``flags``, ``nh`` and ``cigars`` give the SAM flag, NH tag and CIGAR of some reads, by index
    in ``reads``.
    """
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": n, "LN": ln} for n, ln in CONTIGS.items()],
    }
    names = list(CONTIGS)
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for i, (contig, start, seq, mapq) in enumerate(reads):
            a = pysam.AlignedSegment()
            a.query_name = f"r{i}"
            a.query_sequence = seq
            if contig is None:
                a.flag, a.reference_id, a.reference_start, a.mapping_quality = 4, -1, -1, 0
            else:
                a.flag = (flags or {}).get(i, 0)
                a.reference_id = names.index(contig)
                a.reference_start = start
                a.mapping_quality = mapq
                a.cigarstring = (cigars or {}).get(i, f"{len(seq)}M")
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            if nh and i in nh:
                a.set_tag("NH", nh[i])
            out.write(a)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    return path


@pytest.fixture
def bams(tmp_path: Path) -> tuple[Path, Path]:
    """Female: 2 reads of 10 bp at chr1:1-10. Male: one read covering all of chr1 and chr2."""
    female = make_bam(
        tmp_path / "female.bam", [("chr1", 0, "A" * 10, 60), ("chr1", 0, "A" * 10, 5)]
    )
    male = make_bam(tmp_path / "male.bam", [("chr1", 0, "A" * 50, 60), ("chr2", 0, "A" * 30, 60)])
    return female, male


VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=50>
##contig=<ID=chr2,length=30>
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF\tM
chr1\t5\t.\tA\tG\t.\t.\t.\tAD\t10,0\t5,5
chr1\t8\t.\tC\tT,A\t.\t.\t.\tAD\t3,4,5\t0,0,12
chr1\t9\t.\tAT\tA\t.\t.\t.\tAD\t1,1\t1,1
chr2\t3\t.\tT\tC\t.\t.\t.\tAD\t0,7\t2,2
"""


@pytest.fixture
def vcf(tmp_path: Path) -> Path:
    p = tmp_path / "pools.vcf"
    p.write_text(VCF)
    return p


POOL_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=50>
##contig=<ID=chr2,length=30>
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF\tM
chr1\t5\t.\tA\tG\t.\t.\t.\tAD\t10,10\t20,0
chr1\t8\t.\tC\tT\t.\t.\t.\tAD\t20,0\t10,10
chr1\t12\t.\tG\tA\t.\t.\t.\tAD\t10,10\t10,10
chr1\t20\t.\tT\tC\t.\t.\t.\tAD\t3,3\t10,10
chr1\t30\t.\tA\tC,G\t.\t.\t.\tAD\t10,0,10\t0,0,20
chr2\t3\t.\tT\tC\t.\t.\t.\tAD\t0,20\t20,0
"""


@pytest.fixture
def pool_vcf(tmp_path: Path) -> Path:
    p = tmp_path / "pool.vcf"
    p.write_text(POOL_VCF)
    return p


THREE_ALT_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=50>
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF\tM
chr1\t5\t.\tA\tC,G,T\t.\t.\t.\tAD\t5,5,5,5\t20,0,0,0
"""


@pytest.fixture
def three_alt_vcf(tmp_path: Path) -> Path:
    p = tmp_path / "many.vcf"
    p.write_text(THREE_ALT_VCF)
    return p


# POOL_VCF with indel records. Specific alleles: REF at chr1:6 (female), G at chr1:14 (male), REF at
# chr1:24 (female, 4 ALT alleles) and REF at chr2:10 (male). chr1:33 has no difference between the
# pools and chr1:36 is below the minimum depth in the female pool.
INDEL_RECORDS = """chr1\t6\t.\tA\tAT\t.\t.\t.\tAD\t10,10\t20,0
chr1\t14\t.\tGCC\tG\t.\t.\t.\tAD\t0,20\t10,10
chr1\t24\t.\tT\tTAA,TA,TAAA,TAAAA\t.\t.\t.\tAD\t10,0,0,0,10\t20,0,0,0,0
chr1\t33\t.\tCA\tC\t.\t.\t.\tAD\t20,0\t20,0
chr1\t36\t.\tAAT\tA\t.\t.\t.\tAD\t2,2\t10,10
chr2\t10\t.\tG\tGT\t.\t.\t.\tAD\t20,0\t10,10
"""


@pytest.fixture
def indel_vcf(tmp_path: Path) -> Path:
    p = tmp_path / "indels.vcf"
    p.write_text(POOL_VCF + INDEL_RECORDS)
    return p
