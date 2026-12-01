from pathlib import Path

import argparse
import json
import numpy as np
import pandas as pd
import pysam
import pytest

import pypsass.analysis
from pypsass.analysis import (
    INDEL_COLUMNS,
    Params,
    add_sex_linkage_score,
    check_same_contigs,
    run_analysis,
    sfs_projection,
    site_stats,
    specific_frame,
    specific_sizes,
    window_frame,
)
from pypsass.bam import (
    ReadCounts,
    count_reads,
    count_reads_in,
    parse_region,
    read_depth,
    read_mapq,
    scan_bam,
)
from pypsass.cli import build_parser, frequency_range, main
from pypsass.counts import ContigCounts, InputError
from pypsass.mask import BedMask
from pypsass.progress import Progress
from pypsass.vcf import read_vcf_counts

from .conftest import make_bam

SMALL = Params(window_size=50, output_resolution=50)


def test_parse_region():
    assert parse_region("chr1") == ("chr1", None, None)
    assert parse_region("chr1:1-10") == ("chr1", 0, 10)
    with pytest.raises(InputError):
        parse_region("chr1:10-1")


def test_parse_region_colon_contigs():
    contigs = {"a": 100, "a:1-5": 50, "tig:20-30": 40}
    assert parse_region("a:1-5", contigs) == ("a:1-5", None, None)  # exact name wins
    assert parse_region("tig:20-30", contigs) == ("tig:20-30", None, None)
    assert parse_region("tig:20-30:2-4", contigs) == ("tig:20-30", 1, 4)
    assert parse_region("{tig:20-30}", contigs) == ("tig:20-30", None, None)
    assert parse_region("{tig:20-30}:2-4", contigs) == ("tig:20-30", 1, 4)
    assert parse_region("a:2-6", contigs) == ("a", 1, 6)
    with pytest.raises(InputError, match="not found"):
        parse_region("b:x", contigs)
    with pytest.raises(InputError):
        parse_region("{tig:20-30", contigs)


def test_read_depth(bams):
    depth = read_depth(bams[0], "chr1", 0, 12)
    assert depth.tolist() == [2] * 10 + [0, 0]
    assert read_depth(bams[0], "chr1", 0, 12, min_mapq=10).tolist() == [1] * 10 + [0, 0]


def test_read_depth_errors(bams, tmp_path):
    with pytest.raises(InputError, match="not found"):
        read_depth(tmp_path / "nope.bam", "chr1", 0, 5)
    with pytest.raises(InputError, match="contig"):
        read_depth(bams[0], "chrZ", 0, 5)


def test_vcf_counts(vcf):
    tables = {t.contig: t for t in read_vcf_counts(vcf, "F", "M")}
    t = tables["chr1"]
    assert t.pos.tolist() == [5, 8]  # indel dropped
    assert t.ref.tolist() == ["A", "C"]
    assert t.alt.tolist() == ["G", "T,A"]
    np.testing.assert_array_equal(t.female, [[10, 0, 0], [3, 4, 5]])
    np.testing.assert_array_equal(t.male, [[5, 5, 0], [0, 0, 12]])
    np.testing.assert_array_equal(tables["chr2"].female[0], [0, 7, 0])


def swap_sample_columns(source: Path, dest: Path) -> Path:
    """The same VCF with the two sample columns in the other order (M before F)."""
    lines = []
    for line in source.read_text().splitlines():
        if not line.startswith("##"):
            fields = line.split("\t")
            fields[-2], fields[-1] = fields[-1], fields[-2]
            line = "\t".join(fields)
        lines.append(line + "\n")
    dest.write_text("".join(lines))
    return dest


@pytest.mark.parametrize("indexed", [False, True])
def test_vcf_counts_follow_sample_names_not_columns(vcf, tmp_path, indexed):
    swapped = swap_sample_columns(vcf, tmp_path / "swapped.vcf")
    if indexed:  # --region reads an indexed VCF through pysam
        swapped = Path(pysam.tabix_index(str(swapped), preset="vcf", force=True))
    for region in (None, ("chr1", 0, 50)):
        (t, *_) = read_vcf_counts(swapped, "F", "M", region=region)
        np.testing.assert_array_equal(t.female, [[10, 0, 0], [3, 4, 5]])
        np.testing.assert_array_equal(t.male, [[5, 5, 0], [0, 0, 12]])


def test_run_does_not_depend_on_the_vcf_sample_order(bams, pool_vcf, tmp_path):
    swapped = swap_sample_columns(pool_vcf, tmp_path / "swapped.vcf")
    ref = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "ref", SMALL, plot=False)
    out = run_analysis(swapped, "F", "M", *bams, tmp_path / "out", SMALL, plot=False)
    for name in ("snps", "fst_sites"):
        assert getattr(out, name).read_text() == getattr(ref, name).read_text()
    columns = ["n_indels", "prop_indels", "prop_multiallelic_sites"]  # these describe the VCF
    kept = lambda path: pd.read_csv(path, sep="\t").drop(columns=columns)  # noqa: E731
    pd.testing.assert_frame_equal(kept(out.windows), kept(ref.windows))


def test_vcf_unknown_sample(vcf):
    with pytest.raises(InputError):
        list(read_vcf_counts(vcf, "F", "nope"))


def test_site_stats(pool_vcf):
    t = next(t for t in read_vcf_counts(pool_vcf, "F", "M") if t.contig == "chr1")
    s = site_stats(t, Params())
    # pos 5 and 8 are 20x/20x with one pool at 0.5; pos 12 is neutral; pos 20 is too shallow
    assert s.fst[0] == pytest.approx(9 / 19)
    assert s.fst[1] == pytest.approx(9 / 19)
    assert s.fst[2] == pytest.approx(1 - (2 * 0.25 * 20 / 19) / 0.5)  # n=20 in both pools
    assert np.isnan(s.fst[3])
    assert np.isnan(s.hw[3]) and np.isnan(s.hb[3])  # too shallow
    assert not np.isnan(s.hw[[0, 1, 2, 4]]).any()
    # pos 30 is multiallelic (A>C,G): G is at 0.5 in females and 1 in males
    assert s.fst[4] == pytest.approx(9 / 19)
    assert s.female_specific.tolist() == [True, False, False, False, True]
    assert s.male_specific.tolist() == [False, True, False, False, False]
    assert s.n_alleles.tolist() == [2, 2, 2, 2, 3]
    assert s.spec[("female", 2)].tolist() == [False, False, False, False, True]


def test_fixed_difference_has_fst_one(pool_vcf):
    t = next(t for t in read_vcf_counts(pool_vcf, "F", "M") if t.contig == "chr2")
    s = site_stats(t, Params())
    assert s.fst[0] == pytest.approx(1.0)
    assert not s.female_specific.any() and not s.male_specific.any()


def test_min_depth_validation():
    with pytest.raises(InputError):
        Params(min_depth=1)


def test_window_frame(pool_vcf):
    t = next(t for t in read_vcf_counts(pool_vcf, "F", "M") if t.contig == "chr1")
    s = site_stats(t, Params())
    depth_f, depth_m = np.full(50, 20), np.full(50, 12)
    depth_f[40:] = 0
    depth_m[:] = 0
    depth_m[:30] = 12  # callable in at least one pool: bases 0-39
    w = window_frame("chr1", 0, 50, s, depth_f, depth_m, SMALL)
    assert len(w) == 1
    row = w.iloc[0]
    assert (row.n_sites_used, row.female_snps, row.male_snps) == (4, 2, 1)
    assert row.prop_female_snps == pytest.approx(0.5)
    assert row.prop_male_snps == pytest.approx(0.25)
    assert row.ratio_male_female_snps == pytest.approx(0.5)
    assert row.diff_female_male_snps == 1  # 2 female - 1 male: female bias
    # the 5th site (pos 20) is below min depth in the female pool
    assert row.n_sites_dropped == 1
    assert row.n_callable_sites == 40
    # Hw: 5/19 (pos 5, 8, 30) and 10/19 (pos 12); Hb: 0.5 at each of the 4 sites
    assert row.fst == pytest.approx(1 - (25 / 19) / 2)
    # same 4 sites for both pools: pos 20 is below min depth in the female pool
    # per callable base: 10/19 at pos 5, 12, 30 in the female pool, pos 8, 12 in the male pool
    assert row.avg_het_female == pytest.approx((30 / 19) / 40)
    assert row.avg_het_male == pytest.approx((20 / 19) / 40)


def test_sliding_windows():
    d = np.ones(100)
    w = window_frame("c", 0, 100, None, d, d, Params(window_size=40, output_resolution=30))
    assert w["start"].tolist() == [1, 31, 61, 91]
    assert w["end"].tolist() == [40, 70, 100, 100]
    assert w["n_sites_used"].tolist() == [0, 0, 0, 0]
    assert w["avg_het_female"].isna().all() and w["avg_het_male"].isna().all()


def test_run_analysis(bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "out", SMALL, plot=False)
    win = pd.read_csv(out.windows, sep="\t").set_index("contig")
    # one female read of MAPQ 60; the MAPQ 5 one is below the default minimum for depth
    assert win.loc["chr1", "depth_female"] == pytest.approx(10 / 50)
    assert win.loc["chr1", "depth_male"] == 1
    # relative to the median window depth: female 0.1, male 1 -> (0.2 / 0.1) / 1 = 2
    assert win.loc["chr1", "depth_ratio_log2"] == pytest.approx(1.0)
    assert win.loc["chr1", "depth_ratio"] == pytest.approx(2.0)
    assert win.loc["chr2", "female_snps"] == 0
    snps = pd.read_csv(out.snps, sep="\t")
    assert snps[["pos", "pool", "allele"]].values.tolist() == [
        [5, "female", "A"],
        [8, "male", "C"],
        [30, "female", "G"],
    ]
    fst = pd.read_csv(out.fst_sites, sep="\t")
    assert fst["pos"].tolist() == [5, 8, 30, 3]
    assert fst["n_alleles"].tolist() == [2, 2, 3, 2]
    assert snps["n_alleles"].tolist() == [2, 2, 3]


def test_run_analysis_region(bams, pool_vcf, tmp_path):
    out = run_analysis(
        pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, region="chr1:1-10", plot=False
    )
    win = pd.read_csv(out.windows, sep="\t")
    assert win["contig"].unique().tolist() == ["chr1"]
    assert win["end"].tolist() == [10]
    assert out.figures is None


def test_mismatched_references(bams, pool_vcf, tmp_path, monkeypatch):
    import tests.conftest as c

    monkeypatch.setattr(c, "CONTIGS", {"chrX": 10})
    other = make_bam(tmp_path / "other.bam", [("chrX", 0, "A", 60)])
    with pytest.raises(InputError, match="different reference"):
        run_analysis(pool_vcf, "F", "M", bams[0], other, tmp_path / "o", SMALL, plot=False)


def test_cli(bams, pool_vcf, tmp_path, capsys):
    out = tmp_path / "res"
    rc = main(
        [
            "--vcf", str(pool_vcf), "--female-sample", "F", "--male-sample", "M",
            "--female-bam", str(bams[0]), "--male-bam", str(bams[1]),
            "-o", str(out), "--window-size", "50", "--output-resolution", "50", "--no-plot",
        ]
    )  # fmt: skip
    assert rc == 0
    assert (out / "windows.tsv").exists() and not (out / "figure").exists()
    assert (out / "qc_report.txt").exists()
    assert "wrote" in capsys.readouterr().err


def test_cli_error(bams, pool_vcf, tmp_path, capsys):
    rc = main(
        [
            "--vcf", str(pool_vcf), "--female-sample", "F", "--male-sample", "zz",
            "--female-bam", str(bams[0]), "--male-bam", str(bams[1]), "-o", str(tmp_path),
            "--no-plot",
        ]
    )  # fmt: skip
    assert rc == 1
    assert "error" in capsys.readouterr().err


def test_vcf_three_alts(three_alt_vcf):
    (t,) = list(read_vcf_counts(three_alt_vcf, "F", "M"))
    assert t.alt.tolist() == ["C,G,T"]
    np.testing.assert_array_equal(t.female, [[5, 5, 5, 5]])
    np.testing.assert_array_equal(t.male, [[20, 0, 0, 0]])


def test_region_beyond_contig(bams, pool_vcf, tmp_path):
    with pytest.raises(InputError, match="beyond"):
        run_analysis(
            pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, region="chr1:500-600", plot=False
        )


def test_no_snps_still_gives_windows(bams, pool_vcf, tmp_path, caplog):
    # chr1:13-19 holds no SNP
    out = run_analysis(
        pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, region="chr1:13-19", plot=False
    )
    win = pd.read_csv(out.windows, sep="\t")
    assert win["n_sites_used"].tolist() == [0]
    assert win["fst"].isna().all()
    assert len(pd.read_csv(out.snps, sep="\t")) == 0
    assert "no SNP site" in caplog.text


@pytest.mark.parametrize(
    "kwargs",
    [
        {"window_size": 100, "output_resolution": 200},
        {"freq_het": 1.5},
        {"range_hom": -0.1},
        {"range_het": (0.6, 0.4)},
        {"range_het": (0.4, 1.2)},
        {"min_map_quality": -1},
    ],
)
def test_params_validation(kwargs):
    with pytest.raises(InputError):
        Params(**kwargs)


COLON_VCF = """##fileformat=VCFv4.2
##contig=<ID=tig:1-10,length=10>
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF\tM
tig:1-10\t2\t.\tA\tG\t.\t.\t.\tAD\t10,10\t20,0
tig:1-10\t7\t.\tA\tG\t.\t.\t.\tAD\t20,0\t10,10
"""


@pytest.mark.parametrize(
    "region, positions",
    [(None, [2, 7]), ("tig:1-10", [2, 7]), ("{tig:1-10}:1-5", [2]), ("tig:1-10:6-10", [7])],
)
@pytest.mark.parametrize("indexed", [False, True])
def test_contig_names_with_colon(tmp_path, monkeypatch, region, positions, indexed):
    import pysam

    import tests.conftest as c

    monkeypatch.setattr(c, "CONTIGS", {"tig:1-10": 10})
    vcf = tmp_path / "colon.vcf"
    vcf.write_text(COLON_VCF)
    if indexed:  # read through the index with pysam, not the whole file
        vcf = Path(pysam.tabix_index(str(vcf), preset="vcf", csi=True))
    f = make_bam(tmp_path / "f.bam", [("tig:1-10", 0, "A" * 10, 60)])
    m = make_bam(tmp_path / "m.bam", [("tig:1-10", 0, "A" * 10, 60)])
    params = Params(window_size=10, output_resolution=10)
    out = run_analysis(vcf, "F", "M", f, m, tmp_path / "o", params, region=region, plot=False)
    sites = pd.read_csv(out.fst_sites, sep="\t")
    assert set(sites.iloc[:, 0]) == {"tig:1-10"}
    assert sites.iloc[:, 1].tolist() == positions


def test_check_same_contigs():
    bam = {"chr1": 50, "chr2": 30}
    check_same_contigs(bam, {"chr1": 50, "chr2": None})  # length optional
    check_same_contigs(bam, {})  # headerless VCF: checked on the sites instead
    with pytest.raises(InputError, match=r"VCF only \('1'"):
        check_same_contigs(bam, {"1": 50, "2": 30})
    with pytest.raises(InputError, match="BAM only"):
        check_same_contigs(bam, {"chr1": 50})
    with pytest.raises(InputError, match="lengths differ"):
        check_same_contigs(bam, {"chr1": 50, "chr2": 31})


def test_run_rejects_vcf_with_other_contig_names(bams, tmp_path):
    from .conftest import POOL_VCF

    vcf = tmp_path / "renamed.vcf"
    vcf.write_text(POOL_VCF.replace("chr", ""))
    with pytest.raises(InputError, match="contig names differ"):
        run_analysis(vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False)


def test_run_rejects_headerless_vcf_with_unknown_contig(bams, tmp_path):
    from .conftest import POOL_VCF

    text = "\n".join(line for line in POOL_VCF.splitlines() if not line.startswith("##contig"))
    vcf = tmp_path / "nohdr.vcf"
    vcf.write_text(text.replace("chr2", "chrZ") + "\n")
    with pytest.raises(InputError, match="not found in the BAM"):
        run_analysis(vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False)


def test_biallelic_snps_vcf(pool_vcf):
    default = next(t for t in read_vcf_counts(pool_vcf, "F", "M") if t.contig == "chr1")
    assert default.pos.tolist() == [5, 8, 12, 20, 30]
    strict = next(
        t for t in read_vcf_counts(pool_vcf, "F", "M", biallelic_snps=True) if t.contig == "chr1"
    )
    assert strict.pos.tolist() == [5, 8, 12, 20]
    assert strict.female.shape[1] == 2


def test_biallelic_snps_run(bams, pool_vcf, tmp_path):
    out = run_analysis(
        pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False, biallelic_snps=True
    )
    snps = pd.read_csv(out.snps, sep="\t")
    assert snps["pos"].tolist() == [5, 8]
    assert (snps["n_alleles"] == 2).all()
    assert pd.read_csv(out.fst_sites, sep="\t")["pos"].tolist() == [5, 8, 3]
    win = pd.read_csv(out.windows, sep="\t").set_index("contig")
    assert win.loc["chr1", "female_snps"] == 1


def test_range_as_min_max(pool_vcf):
    t = next(t for t in read_vcf_counts(pool_vcf, "F", "M") if t.contig == "chr1")
    default = site_stats(t, Params())
    pair = site_stats(t, Params(range_het=(0.35, 0.65), range_hom=(0.95, 1.0)))
    assert pair.female_specific.tolist() == default.female_specific.tolist()
    assert pair.male_specific.tolist() == default.male_specific.tolist()
    away = site_stats(t, Params(range_het=(0.6, 0.9)))  # the 0.5 alleles are outside
    assert not away.female_specific.any() and not away.male_specific.any()


def test_cli_range_parsing():
    parser = build_parser()
    args = parser.parse_args(
        ["--vcf", "v", "--female-sample", "F", "--male-sample", "M", "--female-bam", "f",
         "--male-bam", "m", "-o", "o", "--range-het", "0.3,0.7", "--range-hom", "0.1"]
    )  # fmt: skip
    assert args.range_het == (0.3, 0.7) and args.range_hom == 0.1
    for bad in ("0.1,0.2,0.3", "a", "0.1,"):
        with pytest.raises(argparse.ArgumentTypeError):
            frequency_range(bad)


def test_cli_biallelic_snps(bams, pool_vcf, tmp_path):
    out = tmp_path / "res"
    rc = main(
        [
            "--vcf", str(pool_vcf), "--female-sample", "F", "--male-sample", "M",
            "--female-bam", str(bams[0]), "--male-bam", str(bams[1]), "-o", str(out),
            "--window-size", "50", "--output-resolution", "50", "--no-plot",
            "--biallelic-snps",
        ]
    )  # fmt: skip
    assert rc == 0
    assert 30 not in pd.read_csv(out / "pool_specific_snps.tsv", sep="\t")["pos"].tolist()


def test_count_reads(tmp_path):
    read = ("chr1", 0, "A" * 10, 60)
    no_mapq = ("chr1", 0, "A" * 10, 0)
    bam = make_bam(
        tmp_path / "qc.bam",
        [
            no_mapq,  # 0: unique, NH takes precedence over mapping quality
            read,  # 1: multi from NH, despite its mapping quality
            read,  # 2: unique, no NH
            no_mapq,  # 3: multi, no NH and mapping quality 0
            read,  # 4: secondary, not counted again
            read,  # 5: supplementary, not counted again
            read,  # 6: unmapped
            read,  # 7: unique, duplicates are counted
        ],
        flags={4: 256, 5: 2048, 6: 4, 7: 1024},
        nh={0: 1, 1: 3},
    )
    assert count_reads(bam) == ReadCounts(unique=3, multi=2, unmapped=1, duplicates=1)


def test_qc_report(bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False)
    lines = out.qc.read_text().splitlines()
    assert "uniquely_mapped\tmulti_mapped\tunmapped\ttotal" in lines[3]
    assert (
        "pool\tuniquely_mapped\tmulti_mapped\tunmapped\ttotal\tduplicates\tduplicates_pct" in lines
    )
    assert "female\t2\t0\t0\t2\t0\t0.00" in lines
    assert "male\t2\t0\t0\t2\t0\t0.00" in lines
    assert "chr1\t50\t0\t0.2\t1" in lines
    assert "chr2\t30\t0\t0\t1" in lines


def test_qc_report_region(bams, pool_vcf, tmp_path):
    out = run_analysis(
        pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, region="chr1:1-10", plot=False
    )
    lines = out.qc.read_text().splitlines()
    assert "female\t2\t0\t0\t2\t0\t0.00" in lines  # still counted over the whole BAM
    assert "chr1\t10\t0\t1\t1" in lines
    assert not any(line.startswith("chr2") for line in lines)


LENGTHS = {"chr1": 50, "chr2": 30}


def write_bed(tmp_path, text):
    path = tmp_path / "mask.bed"
    path.write_text(text)
    return path


def test_bed_parsing_merges_intervals_and_skips_headers(tmp_path):
    bed = write_bed(
        tmp_path,
        "# comment\ntrack name=x\nbrowser position chr1\n\n"
        "chr1\t3\t8\textra\nchr1 0 5\nchr1\t8\t10\nchr1\t20\t20\n",
    )
    mask = BedMask.from_bed(bed, LENGTHS)
    assert mask.bases("chr1", 8, 12).tolist() == [True, True, False, False]
    assert mask.bases("chr1", 0, 50).sum() == 10  # the zero-length interval masks nothing
    assert not mask.bases("chr2", 0, 30).any()
    assert not mask.sites("chr2", np.array([0, 29])).any()


def test_bed_sites_are_zero_based_half_open(tmp_path):
    sites = np.array([0, 4, 7, 49])  # 1-based positions 1, 5, 8, 50

    def masked(text):
        return BedMask.from_bed(write_bed(tmp_path, text), LENGTHS).sites("chr1", sites).tolist()

    assert masked("chr1\t4\t5\n") == [False, True, False, False]
    assert masked("chr1\t5\t7\n") == [False, False, False, False]
    assert masked("chr1\t5\t8\n") == [False, False, True, False]
    assert masked("chr1\t49\t50\nchr1\t0\t1\n") == [True, False, False, True]


@pytest.mark.parametrize(
    "text",
    [
        "chr1\t1\n",  # too few columns
        "chr1\ta\t5\n",  # not an integer
        "chr1\t-1\t5\n",  # negative
        "chr1\t9\t5\n",  # start > end
        "chrX\t1\t5\n",  # unknown contig
        "chr1\t0\t51\n",  # beyond the contig end
    ],
)
def test_bed_invalid(tmp_path, text):
    with pytest.raises(InputError, match="line 1"):
        BedMask.from_bed(write_bed(tmp_path, text), LENGTHS)


def test_bed_unreadable(tmp_path):
    with pytest.raises(InputError, match="file not found"):
        BedMask.from_bed(tmp_path / "missing.bed", LENGTHS)
    binary = tmp_path / "mask.bed.gz"
    binary.write_bytes(b"\x1f\x8b\xff\xfe")
    with pytest.raises(InputError, match="cannot read"):
        BedMask.from_bed(binary, LENGTHS)


def test_window_frame_partial_mask(pool_vcf, tmp_path):
    t = next(t for t in read_vcf_counts(pool_vcf, "F", "M") if t.contig == "chr1")
    bed = BedMask.from_bed(write_bed(tmp_path, "chr1\t0\t10\n"), LENGTHS)
    s = site_stats(t.subset(~bed.sites("chr1", t.pos - 1)), Params())  # pos 5 and 8 are masked
    depth_f = np.full(50, 20)
    depth_f[:10] = 1000  # must not reach the mean depth
    row = window_frame(
        "chr1", 0, 50, s, depth_f, np.full(50, 30), SMALL, bed.bases("chr1", 0, 50)
    ).iloc[0]
    assert row.n_sites_used == 2  # pos 12 and 30; pos 20 is below min depth in the female pool
    assert (row.depth_female, row.depth_male) == (20, 30)
    # 40 unmasked callable bases: female 10/19 at pos 12, 30; male 10/19 at pos 12, 20
    assert row.n_callable_sites == 40  # masked bases are not callable
    assert row.n_sites_dropped == 1
    assert row.avg_het_female == pytest.approx((20 / 19) / 40)
    assert row.avg_het_male == pytest.approx((10 / 19) / 40)


def test_window_frame_fully_masked_window():
    masked = np.zeros(50, dtype=bool)
    masked[:25] = True
    d = np.full(50, 20)
    w = window_frame("c", 0, 50, None, d, d, Params(window_size=25, output_resolution=25), masked)
    assert w["start"].tolist() == [1, 26]  # the window grid is unchanged
    assert w.loc[0, ["n_sites_used", "n_sites_dropped", "n_callable_sites"]].tolist() == [0, 0, 0]
    assert w.loc[1, "n_callable_sites"] == 25
    for col in ("fst", "depth_female", "depth_male"):
        assert np.isnan(w.loc[0, col])
    assert w.loc[1, "depth_female"] == 20


def test_run_analysis_mask(bams, pool_vcf, tmp_path):
    bed = write_bed(tmp_path, "chr1\t0\t10\nchr2\t0\t30\n")  # chr2 is fully masked
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False, mask=bed)
    snps = pd.read_csv(out.snps, sep="\t")
    assert snps[["pos", "pool", "allele"]].values.tolist() == [[30, "female", "G"]]
    fst = pd.read_csv(out.fst_sites, sep="\t")
    assert fst[["contig", "pos"]].values.tolist() == [["chr1", 30]]
    win = pd.read_csv(out.windows, sep="\t").set_index("contig")
    assert win.loc["chr1", "n_sites_used"] == 2  # pos 12 and 30
    assert win.loc["chr1", "female_snps"] == 1
    assert win.loc["chr1", "depth_female"] == 0  # the female reads are all in the mask
    assert win.loc["chr1", "depth_male"] == 1
    assert win.loc["chr2", "n_sites_used"] == 0
    assert np.isnan(win.loc["chr2", "depth_male"])
    lines = out.qc.read_text().splitlines()
    assert f"Mask: {bed}" in lines
    assert "## Reads (whole BAM files, mask not applied)" in lines
    assert "female\t2\t0\t0\t2\t0\t0.00" in lines  # read counts ignore the mask
    assert "male\t2\t0\t0\t2\t0\t0.00" in lines
    assert "chr1\t50\t10\t0\t1" in lines
    assert "chr2\t30\t30\tNA\tNA" in lines


def test_run_analysis_mask_with_region(bams, pool_vcf, tmp_path):
    bed = write_bed(tmp_path, "chr1\t4\t5\nchr2\t0\t30\n")
    out = run_analysis(
        pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, region="chr1:1-10", plot=False, mask=bed
    )
    assert pd.read_csv(out.snps, sep="\t")["pos"].tolist() == [8]
    win = pd.read_csv(out.windows, sep="\t")
    assert win["n_sites_used"].tolist() == [1]
    lines = out.qc.read_text().splitlines()
    assert "chr1\t10\t1\t1\t1" in lines  # only the masked bases of the region are reported
    assert not any(line.startswith("chr2") for line in lines)


def test_run_analysis_mask_with_biallelic_snps(bams, pool_vcf, tmp_path):
    bed = write_bed(tmp_path, "chr1\t7\t8\n")  # removes pos 8
    out = run_analysis(
        pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL,
        plot=False, biallelic_snps=True, mask=bed,
    )  # fmt: skip
    assert pd.read_csv(out.snps, sep="\t")["pos"].tolist() == [5]
    assert pd.read_csv(out.fst_sites, sep="\t")["pos"].tolist() == [5, 3]


@pytest.mark.parametrize("text", ["", "# only a comment\n", "chr1\t10\t10\n"])
def test_run_analysis_empty_mask_changes_nothing(bams, pool_vcf, tmp_path, text):
    plain = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "a", SMALL, plot=False)
    masked = run_analysis(
        pool_vcf, "F", "M", *bams, tmp_path / "b", SMALL,
        plot=False, mask=write_bed(tmp_path, text),
    )  # fmt: skip
    for name in ("windows", "snps", "fst_sites"):
        assert getattr(plain, name).read_text() == getattr(masked, name).read_text()


def test_cli_mask(bams, pool_vcf, tmp_path, capsys):
    def run(bed):
        return main(
            [
                "--vcf", str(pool_vcf), "--female-sample", "F", "--male-sample", "M",
                "--female-bam", str(bams[0]), "--male-bam", str(bams[1]),
                "-o", str(tmp_path / "res"), "--window-size", "50", "--output-resolution", "50",
                "--no-plot", "--mask", str(bed),
            ]
        )  # fmt: skip

    assert run(write_bed(tmp_path, "chr1\t4\t5\n")) == 0
    assert (
        5 not in pd.read_csv(tmp_path / "res" / "pool_specific_snps.tsv", sep="\t")["pos"].tolist()
    )
    assert run(write_bed(tmp_path, "chrX\t4\t5\n")) == 1
    assert "chrX" in capsys.readouterr().err


NON_SNP_RECORDS = [
    ("AT", "A"),  # deletion
    ("A", "AT"),  # insertion
    ("A", "G,AT"),  # SNP and indel alleles
    ("AT", "GC"),  # MNP
    ("A", "G,*"),  # spanning deletion
    ("A", "C,G,AT"),  # indel as the last allele read
    ("A", "C,G,T,AT"),  # indel allele beyond the 3 a SNP can have
    ("A", "C,G,T,AT,AG"),
    ("A", "C,G,T,<NON_REF>"),
]


def write_vcf(path, records):
    """records: (REF, ALT), at chr1 positions 1, 6, 11, ... with depth 10 per allele."""
    header = (
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=50>\n##contig=<ID=chr2,length=30>\n"
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF\tM\n"
    )
    lines = []
    for i, (ref, alt) in enumerate(records):
        ad = ",".join(["10"] * (1 + len(alt.split(","))))
        lines.append(f"chr1\t{1 + 5 * i}\t.\t{ref}\t{alt}\t.\t.\t.\tAD\t{ad}\t{ad}\n")
    path.write_text(header + "".join(lines))
    return path


@pytest.mark.parametrize(("ref", "alt"), NON_SNP_RECORDS)
def test_non_snp_records_are_dropped(tmp_path, ref, alt):
    vcf = write_vcf(tmp_path / "v.vcf", [("A", "G"), (ref, alt), ("A", "C,G,T")])
    (t,) = list(read_vcf_counts(vcf, "F", "M"))
    assert t.pos.tolist() == [1, 11]  # the SNP sites around it, with 3 ALT alleles still allowed


def test_only_non_snp_records(tmp_path, caplog):
    vcf = write_vcf(tmp_path / "v.vcf", NON_SNP_RECORDS)
    with caplog.at_level("INFO", logger="pypsass"):
        (t,) = list(read_vcf_counts(vcf, "F", "M"))
    assert len(t) == 0  # no site to analyse, but the records are classified
    assert t.kinds.kind.tolist() == [2, 2, 2, 3, 3, 2, 2, 2, 3]
    assert len(t.indels) == 6  # the records of kind 2
    assert "3 record(s) that are neither SNPs nor indels dropped" in caplog.text


def test_indels_are_absent_from_the_snp_outputs(bams, tmp_path):
    vcf = write_vcf(tmp_path / "v.vcf", [("A", "G"), ("A", "AT"), ("A", "C,G,T,AT")])
    params = Params(window_size=50, output_resolution=50)
    plain = write_vcf(tmp_path / "plain.vcf", [("A", "G")])
    out = run_analysis(vcf, "F", "M", *bams, tmp_path / "o", params, plot=False)
    ref = run_analysis(plain, "F", "M", *bams, tmp_path / "r", params, plot=False)
    for name in ("snps", "fst_sites"):
        assert getattr(out, name).read_text() == getattr(ref, name).read_text()
    windows, plain_windows = (pd.read_csv(o.windows, sep="\t") for o in (out, ref))
    snp_columns = [c for c in windows if "indel" not in c]
    pd.testing.assert_frame_equal(windows[snp_columns], plain_windows[snp_columns])


def test_read_mapq(tmp_path):
    bam = make_bam(
        tmp_path / "mapq.bam",
        [
            ("chr1", 0, "A" * 10, 60),  # 0
            ("chr1", 5, "A" * 10, 20),  # 1
            ("chr1", 0, "A" * 10, 0),  # 2: MAPQ 0 still counts as a read
            ("chr1", 0, "A" * 50, 40),  # 3: duplicate, excluded
            ("chr1", 20, "A" * 10, 30),  # 4: 5M10D5M, nothing on the deletion
        ],
        flags={3: 1024},
        cigars={4: "5M10D5M"},
    )
    mapq = read_mapq(bam, "chr1", 0, 50)
    assert mapq.n_reads[[0, 5, 9, 10, 14, 15, 20, 24, 25, 34, 35, 39]].tolist() == [
        2, 3, 3, 1, 1, 0, 1, 1, 0, 0, 1, 1,
    ]  # fmt: skip
    assert mapq.total[[0, 5, 10, 15, 20, 25, 35]].tolist() == [60, 80, 20, 0, 30, 0, 30]
    # the same reads as the depth
    np.testing.assert_array_equal(mapq.n_reads, read_depth(bam, "chr1", 0, 50))
    # the minimum MAPQ leaves reads out of the depth, not out of the MAPQ and multimapping sums
    scan = scan_bam(bam, "chr1", 0, 50, min_mapq=30)
    assert scan.depth[0] == 1 and scan.depth[10] == 0
    np.testing.assert_array_equal(scan.mapq.n_reads, mapq.n_reads)
    np.testing.assert_array_equal(scan.mapq.total, mapq.total)
    assert scan.mapq.n_multi[0] == 1
    clipped = read_mapq(bam, "chr1", 8, 12)
    assert clipped.n_reads.tolist() == [3, 3, 1, 1]
    assert clipped.total.tolist() == [80, 80, 20, 20]


def test_mapq_outputs(bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False)
    win = pd.read_csv(out.windows, sep="\t").set_index("contig")
    # female: reads of MAPQ 60 and 5 over the same 10 bases
    assert win.loc["chr1", "avg_mapq_female"] == pytest.approx(32.5)
    assert win.loc["chr1", "avg_mapq_male"] == 60
    assert np.isnan(win.loc["chr2", "avg_mapq_female"])  # no female read on chr2
    assert win.loc["chr2", "avg_mapq_male"] == 60
    fst = pd.read_csv(out.fst_sites, sep="\t")
    assert fst[["contig", "pos"]].values.tolist() == [
        ["chr1", 5], ["chr1", 8], ["chr1", 30], ["chr2", 3],
    ]  # fmt: skip
    assert fst["mapq_female"].tolist()[:2] == [32.5, 32.5]
    assert fst["mapq_female"].iloc[2:].isna().all()  # no female read beyond base 10
    assert (fst["mapq_male"] == 60).all()
    snps = pd.read_csv(out.snps, sep="\t")
    assert snps[["pos", "mapq_female", "mapq_male"]].iloc[0].tolist() == [5, 32.5, 60]
    assert np.isnan(snps.set_index("pos").loc[30, "mapq_female"])  # no female read at pos 30
    # NA keeps its format although chr2 has no pool-specific SNP
    lines = out.snps.read_text().splitlines()
    assert "chr1\t5\t2\tfemale\tA\tA\t32.5\t60" in lines
    assert "chr1\t30\t3\tfemale\tA\tG\tNA\t60" in lines


@pytest.mark.parametrize(("min_mapq", "depth"), [(0, 20 / 50), (10, 10 / 50)])
def test_min_map_quality_filters_depth_only(bams, pool_vcf, tmp_path, min_mapq, depth):
    params = Params(window_size=50, output_resolution=50, min_map_quality=min_mapq)
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", params, plot=False)
    win = pd.read_csv(out.windows, sep="\t").set_index("contig")
    assert win.loc["chr1", "depth_female"] == pytest.approx(depth)
    # MAPQ is over all reads, of MAPQ 60 and 5
    assert win.loc["chr1", "avg_mapq_female"] == pytest.approx(32.5)
    assert pd.read_csv(out.fst_sites, sep="\t")["mapq_female"].iloc[0] == 32.5
    assert pd.read_csv(out.snps, sep="\t")["mapq_female"].iloc[0] == 32.5


def test_mapq_with_mask(bams, pool_vcf, tmp_path):
    bed = write_bed(tmp_path, "chr1\t0\t10\n")
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False, mask=bed)
    win = pd.read_csv(out.windows, sep="\t").set_index("contig")
    assert np.isnan(win.loc["chr1", "avg_mapq_female"])  # the female reads are all masked
    assert win.loc["chr1", "avg_mapq_male"] == 60
    for path in (out.snps, out.fst_sites):
        table = pd.read_csv(path, sep="\t")
        assert table.loc[table["contig"] == "chr1", "pos"].tolist() == [30]  # 5 and 8 are masked


def test_mapq_with_region(bams, pool_vcf, tmp_path):
    out = run_analysis(
        pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, region="chr1:3-10", plot=False
    )
    for path in (out.snps, out.fst_sites):
        table = pd.read_csv(path, sep="\t")
        assert table["pos"].tolist() == [5, 8]
        assert table["mapq_female"].tolist() == [32.5, 32.5]


def test_snp_tables_keep_their_columns_without_sites(bams, pool_vcf, tmp_path):
    out = run_analysis(
        pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, region="chr1:13-19", plot=False
    )
    assert pd.read_csv(out.snps, sep="\t").columns.tolist()[-2:] == ["mapq_female", "mapq_male"]
    assert pd.read_csv(out.fst_sites, sep="\t").columns.tolist()[-2:] == [
        "mapq_female", "mapq_male",
    ]  # fmt: skip


def pca_vcf(path, sites):
    """sites: (position, REF, ALT, female AD, male AD)."""
    header = (
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=50>\n##contig=<ID=chr2,length=30>\n"
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF\tM\n"
    )
    body = "".join(
        f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\tAD\t{f}\t{m}\n" for pos, ref, alt, f, m in sites
    )
    path.write_text(header + body)
    return path


def pca_of_points(points):
    """PC1 loadings (female >= 0) and variance share, from an eigendecomposition."""
    values, vectors = np.linalg.eigh(np.cov(np.array(points, dtype=float).T, ddof=0))
    vec = vectors[:, -1] * (1 if vectors[0, -1] >= 0 else -1)
    return np.array([vec[0], vec[1], values[-1] / values.sum()])


def pc1_of(row):
    return np.array([row.pc1_female, row.pc1_male, row.pc1_var])


def windows_of(vcf, params, depth=20):
    t = next(t for t in read_vcf_counts(vcf, "F", "M") if t.contig == "chr1")
    d = np.full(50, depth)
    return window_frame("chr1", 0, 50, site_stats(t, Params()), d, d, params)


def test_pca_matches_an_eigendecomposition(pool_vcf):
    row = windows_of(pool_vcf, SMALL).iloc[0]
    # usable sites; pos 20 is below min depth in the female pool
    points = [
        (0.5, 1), (0.5, 0),  # pos 5
        (1, 0.5), (0, 0.5),  # pos 8
        (0.5, 0.5), (0.5, 0.5),  # pos 12
        (0.5, 0), (0, 0), (0.5, 1),  # pos 30, three alleles
    ]  # fmt: skip
    assert pc1_of(row) == pytest.approx(pca_of_points(points))


def test_pca_in_sliding_windows(tmp_path):
    sites = [
        (2, "A", "G", "16,4", "10,10"),
        (9, "C", "T", "20,0", "12,8"),
        (17, "G", "A", "6,14", "2,18"),
        (26, "T", "C", "15,5", "19,1"),
        (38, "A", "C", "3,17", "9,11"),
    ]
    vcf = pca_vcf(tmp_path / "v.vcf", sites)
    w = windows_of(vcf, Params(window_size=20, output_resolution=10))
    for row in w.itertuples():
        points = []
        inside = [s for s in sites if row.start <= s[0] <= row.end]
        for _, _, _, f, m in inside:
            nf, nm = [int(x) for x in f.split(",")], [int(x) for x in m.split(",")]
            points += [(a / sum(nf), b / sum(nm)) for a, b in zip(nf, nm, strict=True)]
        if len(inside) < 2:
            assert np.isnan(pc1_of(row)).all()
        else:
            assert pc1_of(row) == pytest.approx(pca_of_points(points)), row.start


def test_pca_does_not_depend_on_the_ref_allele(tmp_path):
    sites = [("A", "G", "16,4", "10,10"), ("C", "T", "20,0", "12,8"), ("G", "A", "6,14", "2,18")]
    plain, swapped = [], []
    for i, (ref, alt, f, m) in enumerate(sites):
        plain.append((5 + 10 * i, ref, alt, f, m))
        swapped.append(
            (5 + 10 * i, alt, ref, ",".join(f.split(",")[::-1]), ",".join(m.split(",")[::-1]))
        )
    a = windows_of(pca_vcf(tmp_path / "a.vcf", plain), SMALL).iloc[0]
    b = windows_of(pca_vcf(tmp_path / "b.vcf", swapped), SMALL).iloc[0]
    assert 0.5 <= a.pc1_var <= 1
    assert pc1_of(a) == pytest.approx(pc1_of(b))


def test_pc1_loadings_show_how_the_pools_relate(tmp_path):
    def loadings(name, sites):
        row = windows_of(pca_vcf(tmp_path / name, sites), SMALL).iloc[0]
        return [row.pc1_female, row.pc1_male]

    r = 2**-0.5
    same = [(5, "A", "G", "16,4", "16,4"), (15, "C", "T", "6,14", "6,14")]
    anti = [(5, "A", "G", "16,4", "4,16"), (15, "C", "T", "6,14", "14,6")]
    only_female = [(5, "A", "G", "16,4", "10,10"), (15, "C", "T", "6,14", "10,10")]
    only_male = [(p, r_, a, m, f) for p, r_, a, f, m in only_female]
    assert loadings("same.vcf", same) == pytest.approx([r, r])
    assert loadings("anti.vcf", anti) == pytest.approx([r, -r])
    assert loadings("female.vcf", only_female) == pytest.approx([1, 0], abs=1e-6)
    assert loadings("male.vcf", only_male) == pytest.approx([0, 1], abs=1e-6)


@pytest.mark.parametrize(
    "sites",
    [
        [],  # no site
        [(5, "A", "G", "16,4", "10,10")],  # one usable site
        [(5, "A", "G", "10,10", "10,10"), (15, "C", "T", "10,10", "10,10")],  # no variance
        [(5, "A", "G", "16,4", "10,10"), (15, "C", "T", "2,2", "10,10")],  # one site below depth
        [(5, "A", "G", "16,4", "10,10"), (15, "C", "T", "20,0", "20,0")],  # one with no diversity
    ],
)
def test_pca_undefined(tmp_path, sites):
    w = windows_of(pca_vcf(tmp_path / "v.vcf", [(1, "A", "T", "20,0", "20,0"), *sites]), SMALL)
    assert np.isnan(pc1_of(w.iloc[0])).all()


def test_pca_without_sites():
    d = np.full(50, 20)
    row = window_frame("c", 0, 50, None, d, d, SMALL).iloc[0]
    assert np.isnan(pc1_of(row)).all()


def test_pca_ignores_masked_and_dropped_sites(bams, tmp_path):
    kept = [(5, "A", "G", "16,4", "10,10"), (15, "C", "T", "6,14", "2,18")]
    extra = [(25, "G", "A", "20,0", "10,10"), (35, "T", "C,G", "10,5,5", "10,5,5")]
    params = Params(window_size=50, output_resolution=50)

    def pca(vcf, **options):
        out = run_analysis(vcf, "F", "M", *bams, tmp_path / "o", params, plot=False, **options)
        row = pd.read_csv(out.windows, sep="\t").set_index("contig").loc["chr1"]
        return row[["pc1_female", "pc1_male", "pc1_var"]].tolist()

    expected = pca(pca_vcf(tmp_path / "kept.vcf", kept))
    full = pca_vcf(tmp_path / "full.vcf", kept + extra)
    assert pca(full) != pytest.approx(expected)
    assert pca(full, mask=write_bed(tmp_path, "chr1\t20\t40\n")) == pytest.approx(expected)
    biallelic = pca_vcf(tmp_path / "biallelic.vcf", kept + extra[:1])
    assert pca(full, biallelic_snps=True) == pytest.approx(pca(biallelic))


def test_pca_in_windows_tsv(bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False)
    win = pd.read_csv(out.windows, sep="\t")
    columns = win.columns.tolist()
    assert columns[columns.index("fst") + 1 : columns.index("fst") + 4] == [
        "pc1_female", "pc1_male", "pc1_var",
    ]  # fmt: skip
    chr1 = win.set_index("contig").loc["chr1"]
    assert 0 <= chr1.pc1_female <= 1 and -1 <= chr1.pc1_male <= 1
    assert chr1.pc1_female**2 + chr1.pc1_male**2 == pytest.approx(1)
    assert 0.5 <= chr1.pc1_var <= 1
    assert win.set_index("contig").loc["chr2", ["pc1_female", "pc1_male", "pc1_var"]].isna().all()


def test_sex_linkage_score():
    rng = np.random.default_rng(1)
    n = 60
    w = pd.DataFrame(
        {
            "fst": rng.normal(0.05, 0.01, n),
            "depth_ratio_log2": rng.normal(0, 0.05, n),
            "rel_depth_female": np.ones(n),
            "rel_depth_male": np.ones(n),
            "female_snps": rng.integers(0, 3, n),
            "male_snps": rng.integers(0, 3, n),
            "female_indels": rng.integers(0, 3, n),
            "male_indels": rng.integers(0, 3, n),
            "n_callable_sites": np.full(n, 1000),
        }
    )
    w.loc[10, ["fst", "depth_ratio_log2", "male_snps"]] = [0.6, 0.9, 40]  # XY-like
    w.loc[20, ["fst", "depth_ratio_log2", "female_snps"]] = [0.6, -0.9, 40]  # ZW-like
    with_indels = w.copy()
    with_indels.loc[30, "male_indels"] = 40  # specific indels alone raise the score
    assert add_sex_linkage_score(with_indels)["sex_linkage_score"].abs()[30] > 5
    score = add_sex_linkage_score(w)["sex_linkage_score"]
    assert score[10] > 5 and score[20] < -5
    assert score.drop([10, 20]).abs().max() < score[10] / 2
    assert "sex_linkage_score" not in w  # the input is not changed


def test_sex_linkage_score_undefined_and_unsigned():
    w = pd.DataFrame(
        {
            "fst": [0.1, 0.12, 0.11, 0.9],
            "depth_ratio_log2": [np.nan] * 4,
            "rel_depth_female": [np.nan] * 4,
            "rel_depth_male": [np.nan] * 4,
            "female_snps": [0, 0, 0, 0],
            "male_snps": [0, 0, 0, 0],
            "female_indels": [0, 0, 0, 0],
            "male_indels": [0, 0, 0, 0],
            "n_callable_sites": [0, 10, 10, 10],
        }
    )
    score = add_sex_linkage_score(w)["sex_linkage_score"]
    assert score[3] > 0  # no sign information: positive
    assert score[0] == 0 and score[3] > score[1]  # fst below the median counts as no signal
    # a signal without spread (MAD 0) is left out, and nothing is left to score
    flat = add_sex_linkage_score(w.assign(fst=0.1))
    assert flat["sex_linkage_score"].isna().all()


def test_sex_linkage_score_sign_of_sex_limited_depth():
    # (female, male) relative depth: male-limited, female-limited, male or female hemizygous, then
    # more than 4-fold differences below the cut-offs of limited_pool: male only, female only.
    # Autosomal windows make the reference of the z-scores
    cases = [(0.05, 0.7), (0.7, 0.05), (1.0, 0.5), (0.5, 1.0), (0.002, 0.15), (0.15, 0.002)]
    autosomal = np.random.default_rng(0).normal(1, 0.02, (40, 2))
    female, male = np.vstack([cases, autosomal]).T
    n = len(female)
    w = pd.DataFrame(
        {
            "fst": np.random.default_rng(1).normal(0.05, 0.01, n),
            "depth_ratio_log2": np.log2(female / male),
            "rel_depth_female": female,
            "rel_depth_male": male,
            "female_snps": 0,
            "male_snps": 0,
            "female_indels": 0,
            "male_indels": 0,
            "n_callable_sites": 10,
        }
    )
    score = add_sex_linkage_score(w)["sex_linkage_score"]
    assert np.sign(score[: len(cases)]).tolist() == [1, -1, 1, -1, 1, -1]


def test_low_mapq_reads_make_bases_callable(tmp_path):
    # MAPQ 0 reads add no depth, but their bases are callable, as the VCF sites on them are counted
    reads = [("chr1", 0, "A" * 50, 0)] * 10
    bam = make_bam(tmp_path / "multi.bam", reads)
    scan = scan_bam(bam, "chr1", 0, 50, min_mapq=20)
    w = window_frame(
        "chr1", 0, 50, None, scan.depth, scan.depth, SMALL, mapq_f=scan.mapq, mapq_m=scan.mapq
    )
    assert w["depth_female"].iloc[0] == 0
    assert w["n_callable_sites"].iloc[0] == w["n_callable_both"].iloc[0] == 50


def make_chunk_bam(path):
    """Reads on both sides of chr1:20, one spanning it, and placed and unplaced unmapped reads."""
    return make_bam(
        path,
        [
            ("chr1", 0, "A" * 10, 60),  # 0
            ("chr1", 15, "A" * 10, 0),  # 1: spans chr1:20, multi-mapped (MAPQ 0)
            ("chr1", 25, "A" * 10, 60),  # 2
            ("chr1", 25, "A" * 10, 60),  # 3: duplicate, counted but no depth
            ("chr1", 30, "A" * 10, 60),  # 4: unmapped, placed at its mate's position
            ("chr2", 0, "A" * 10, 60),  # 5: secondary, not counted
            ("chr2", 5, "A" * 10, 60),  # 6
            (None, 0, "A" * 10, 0),  # 7: unplaced unmapped
            (None, 0, "A" * 10, 0),  # 8: unplaced unmapped
        ],
        flags={3: 1024, 4: 4, 5: 256},
    )


def test_scan_bam_counts_each_read_once_across_chunks(tmp_path):
    bam = make_chunk_bam(tmp_path / "chunks.bam")
    whole = count_reads(bam)
    assert whole == ReadCounts(unique=4, multi=1, unmapped=3, duplicates=1)
    left = scan_bam(bam, "chr1", 0, 20, count_from=(0, 20))
    right = scan_bam(bam, "chr1", 20, 50, count_from=(20, 50))
    assert left.reads == ReadCounts(unique=1, multi=1, unmapped=0)
    assert right.reads == ReadCounts(unique=2, multi=0, unmapped=1, duplicates=1)
    rest = count_reads_in(bam, "chr2") + count_reads_in(bam, None)
    assert left.reads + right.reads + rest == whole
    # depth and MAPQ of the chunks put together are those of the whole contig
    full = scan_bam(bam, "chr1", 0, 50)
    np.testing.assert_array_equal(np.concatenate([left.depth, right.depth]), full.depth)
    np.testing.assert_array_equal(
        np.concatenate([left.mapq.total, right.mapq.total]), full.mapq.total
    )
    np.testing.assert_array_equal(full.depth, read_depth(bam, "chr1", 0, 50))
    assert full.reads == ReadCounts(0, 0, 0)  # nothing counted without count_from


def test_window_frame_starts_end():
    d = np.ones(100)
    p = Params(window_size=40, output_resolution=30)
    whole = window_frame("c", 0, 100, None, d, d, p)
    part = window_frame("c", 30, 100, None, d[30:], d[30:], p, starts_end=61)
    assert part["start"].tolist() == [31, 61]
    pd.testing.assert_frame_equal(part, whole.iloc[1:3].reset_index(drop=True))


def indel_records(*records, swap=False, params=Params()):
    """The indel statistics of ``(ref, alt, female AD, male AD)`` records at positions 10, 20..."""
    width = max(len(female) for _, _, female, _ in records)
    female, male = (
        np.array([list(r[i]) + [0] * (width - len(r[i])) for r in records]) for i in (2, 3)
    )
    if swap:
        female, male = male, female
    counts = ContigCounts(
        "c",
        np.arange(1, len(records) + 1) * 10,
        np.array([r[0] for r in records], dtype=object),
        np.array([r[1] for r in records], dtype=object),
        female,
        male,
    )
    return site_stats(counts, params)


SIZED_INDELS = [
    # REF is male-specific, its partner a 10 bp deletion (Y)
    (("ACGTACGTACG", "A", (20, 0), (10, 10)), 0, 10),
    # an insertion that is the female-specific allele itself
    (("A", "ATTT", (10, 10), (0, 20)), 3, 0),
    # the partner of the male-specific REF has its length: counted once, as without the option
    (("AC", "GT,A", (20, 0, 0), (10, 10, 0)), 0, 1),
]


@pytest.mark.parametrize("swap", [False, True])
def test_indel_sizes_weight_the_specific_counts(swap):
    records = [r for r, _, _ in SIZED_INDELS]
    stats = indel_records(*records, swap=swap)
    depth = np.ones(100)

    def windows(weight):
        p = Params(window_size=100, output_resolution=100, indel_size_weight=weight)
        return window_frame("c", 0, 100, None, depth, depth, p, indel_stats=stats).iloc[0]

    off, on = windows("off"), windows("on")
    female, male = ("male", "female") if swap else ("female", "male")
    assert (off[f"{female}_indels"], off[f"{male}_indels"]) == (1, 2)
    assert (on[f"{female}_indels"], on[f"{male}_indels"]) == (3, 11)
    assert on["diff_female_male_indels"] == on["female_indels"] - on["male_indels"]
    assert on["ratio_male_female_indels"] == on["male_indels"] / on["female_indels"]
    for column in ("n_indels_used", "prop_female_indels", "prop_male_indels"):
        assert on[column] == off[column]
    assert on[f"prop_{male}_indels"] <= 1


def test_indel_size_of_each_specific_allele():
    stats = indel_records(*(r for r, _, _ in SIZED_INDELS))
    sizes = specific_sizes(stats)
    for pool, column in (("female", 1), ("male", 2)):
        largest = np.max([s for (name, _), s in sizes.items() if name == pool], axis=0)
        assert largest.tolist() == [case[column] for case in SIZED_INDELS]
    frame = specific_frame(stats, np.zeros(3), np.zeros(3), INDEL_COLUMNS)
    assert frame.loc[frame["pos"] == 10, ["pool", "allele", "size"]].values.tolist() == [
        ["male", "ACGTACGTACG", 10]
    ]
    # a partner that is not a sequence has no length
    symbolic = indel_records(("ACGT", "<DEL>", (20, 0), (10, 10)))
    assert specific_sizes(symbolic)["male", 0].tolist() == [1]


def test_record_with_several_specific_alleles_counts_the_largest_size():
    # only wide ranges make several alleles specific to one pool: here all three of the male pool
    p = Params(
        window_size=100, output_resolution=100, range_het=(0.3, 0.4), range_hom=(0.0, 1.0),
        indel_size_weight="on",
    )  # fmt: skip
    stats = indel_records(("A", "ATTTTTT,AT", (30, 0, 0), (10, 10, 10)), params=p)
    assert [int(s[0]) for (pool, _), s in specific_sizes(stats).items() if pool == "male"] == [6, 6, 1]
    depth = np.ones(100)
    row = window_frame("c", 0, 100, None, depth, depth, p, indel_stats=stats).iloc[0]
    assert (row["female_indels"], row["male_indels"], row["prop_male_indels"]) == (0, 6, 1)


def test_indel_size_weight_is_checked():
    with pytest.raises(InputError):
        Params(indel_size_weight="yes")


@pytest.mark.parametrize("weight", ["off", "on"])
@pytest.mark.parametrize("threads", [1, 2])
def test_chunked_run_gives_the_same_outputs(tmp_path, indel_vcf, monkeypatch, threads, weight):
    female = make_chunk_bam(tmp_path / "female.bam")
    male = make_bam(tmp_path / "male.bam", [("chr1", 0, "A" * 50, 60), ("chr2", 0, "A" * 30, 60)])
    bed = write_bed(tmp_path, "chr1\t18\t23\n")
    params = Params(
        min_depth=2, window_size=20, output_resolution=10, indel_size_weight=weight
    )
    for region in (None, "chr1:5-44"):
        ref = run_analysis(
            indel_vcf, "F", "M", female, male, tmp_path / "ref", params,
            region=region, plot=False, mask=bed,
        )  # fmt: skip
        names = ("windows", "snps", "indels", "fst_sites", "qc")
        ref_text = {k: getattr(ref, k).read_text() for k in names}
        assert len(ref_text["indels"].splitlines()) > 3  # indels on several chunks
        with monkeypatch.context() as m:
            m.setattr(pypsass.analysis, "CHUNK_BP", 10)  # chunks of 10 bp, windows of 20
            out = run_analysis(
                indel_vcf, "F", "M", female, male, tmp_path / "chunked", params,
                region=region, plot=False, mask=bed, threads=threads,
            )  # fmt: skip
        for name, text in ref_text.items():
            assert getattr(out, name).read_text() == text, (region, name)
        # reads are counted over the whole BAM, also with a region
        assert "female\t4\t1\t3\t8\t1\t20.00" in ref_text["qc"].splitlines()


def test_threads_must_be_positive(bams, pool_vcf, tmp_path):
    with pytest.raises(InputError, match="--threads"):
        run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False, threads=0)


def test_progress_counts_contigs_when_all_their_chunks_are_done(caplog):
    chunks = [("a", 50), ("b", 30), ("a", 20)]
    with caplog.at_level("INFO", logger="pypsass"), Progress(chunks) as progress:
        progress.chunk_done("a", 50)
        assert (progress.contigs_done, progress.bp_done) == (0, 50)
        progress.chunk_done("b", 30)
        progress.chunk_done("a", 20)
        assert (progress.contigs_done, progress.n_contigs, progress.fraction) == (2, 2, 1.0)
    # without a terminal (as under pytest), progress is logged
    assert "progress: contig 0/2, 50.0% of 100 bp" in caplog.text
    assert "progress: contig 2/2, 100.0% of 100 bp" in caplog.text


def test_progress_can_be_disabled(caplog):
    with caplog.at_level("INFO", logger="pypsass"), Progress([("a", 10)], enabled=False) as p:
        p.chunk_done("a", 10)
    assert "progress" not in caplog.text


def test_duplicates_are_reported(tmp_path, pool_vcf, caplog):
    female = make_chunk_bam(tmp_path / "female.bam")  # 1 duplicate among 5 mapped reads
    male = make_bam(tmp_path / "male.bam", [("chr1", 0, "A" * 50, 60), ("chr2", 0, "A" * 30, 60)])
    with caplog.at_level("INFO", logger="pypsass"):
        run_analysis(pool_vcf, "F", "M", female, male, tmp_path / "o", SMALL, plot=False)
    assert "female: 1 duplicate reads (20.00% of mapped reads) excluded from depth" in caplog.text
    assert "male: 0 duplicate reads (0.00% of mapped reads)" in caplog.text
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    assert any(f"no read of {male} is flagged as duplicate" in w for w in warnings)
    assert not any(str(female) in w for w in warnings)


def test_multimapping_and_multiallelic_proportions(pool_vcf, tmp_path):
    female = make_bam(
        tmp_path / "f.bam",
        [
            ("chr1", 0, "A" * 10, 60),  # NH=2: multimapping although MAPQ 60
            ("chr1", 0, "A" * 10, 0),  # no NH, MAPQ 0: multimapping
            ("chr1", 0, "A" * 10, 60),  # unique
            ("chr1", 0, "A" * 10, 60),  # NH=1: unique
        ],
        nh={0: 2, 3: 1},
    )
    male = make_bam(
        tmp_path / "m.bam",
        [("chr1", 0, "A" * 50, 60)] * 10 + [("chr2", 0, "A" * 30, 60)],
    )
    out = run_analysis(pool_vcf, "F", "M", female, male, tmp_path / "o", SMALL, plot=False)
    win = pd.read_csv(out.windows, sep="\t").set_index("contig")
    assert win.loc["chr1", "prop_multimap_female"] == 0.5
    assert win.loc["chr1", "prop_multimap_male"] == 0
    assert np.isnan(win.loc["chr2", "prop_multimap_female"])  # no female read on chr2
    # the site with 3 alleles, per callable base (male depth 10 on all 50 bases of chr1)
    row = win.loc["chr1"]
    assert row.n_callable_sites == 50
    assert row.prop_multiallelic_sites == pytest.approx(1 / 50)

    bed = write_bed(tmp_path, "chr1\t0\t10\n")  # the female reads are all masked
    masked = run_analysis(
        pool_vcf, "F", "M", female, male, tmp_path / "o2", SMALL, plot=False, mask=bed
    )
    mwin = pd.read_csv(masked.windows, sep="\t").set_index("contig")
    assert np.isnan(mwin.loc["chr1", "prop_multimap_female"])

    params = Params(window_size=50, output_resolution=50, min_map_quality=1)
    filtered = run_analysis(pool_vcf, "F", "M", female, male, tmp_path / "o3", params, plot=False)
    fwin = pd.read_csv(filtered.windows, sep="\t").set_index("contig")
    assert fwin.loc["chr1", "prop_multimap_female"] == 0.5  # MAPQ 0 reads still count
    assert fwin.loc["chr1", "depth_female"] == pytest.approx(30 / 50)  # but not in depth


def test_vcf_indel_and_multiallelic_metrics(tmp_path):
    vcf = write_vcf(
        tmp_path / "v.vcf",
        [("A", "G"), ("A", "AT"), ("AT", "A"), ("A", "C,G"), ("AT", "GC"), ("A", "C,G,T,AT")],
    )
    female = make_bam(tmp_path / "f.bam", [("chr1", 0, "A" * 50, 60)] * 10 + [("chr2", 0, "A" * 30, 60)])
    male = make_bam(tmp_path / "m.bam", [("chr1", 0, "A" * 50, 60)] * 10 + [("chr2", 0, "A" * 30, 60)])
    for strict in (False, True):  # measured on the VCF, so --biallelic-snps changes nothing
        out = run_analysis(
            vcf, "F", "M", female, male, tmp_path / f"o{strict}", SMALL, plot=False,
            biallelic_snps=strict,
        )  # fmt: skip
        row = pd.read_csv(out.windows, sep="\t").set_index("contig").loc["chr1"]
        assert row.n_callable_sites == 50
        assert row.n_indels == 3  # the MNP is none; one has its indel allele 4th
        assert row.prop_indels == pytest.approx(3 / 50)
        assert row.prop_multiallelic_sites == pytest.approx(1 / 50)
    bed = write_bed(tmp_path, "chr1\t5\t15\n")  # masks the records at 6 and 11
    masked = run_analysis(vcf, "F", "M", female, male, tmp_path / "m", SMALL, plot=False, mask=bed)
    row = pd.read_csv(masked.windows, sep="\t").set_index("contig").loc["chr1"]
    assert row.n_indels == 1  # the record at 26
    assert row.n_callable_sites == 40


def test_sfs_projection():
    # a site read exactly n times is a point mass on its minor allele count
    out = sfs_projection(np.array([20, 10, 7]), np.array([20, 20, 20]), 20)
    assert out.sum() == pytest.approx(3)
    assert out[0] == pytest.approx(1) and out[10] == pytest.approx(1) and out[7] == pytest.approx(1)
    # 3 of 4 reads projected to 2 reads: P(0)=0, P(1)=3/6, P(2)=3/6 -> folded bins 3/6, 3/6
    folded = sfs_projection(np.array([3]), np.array([4]), 2)
    assert folded == pytest.approx([0.5, 0.5])
    # odd sample size: bins 0..n // 2, each site spreading one unit
    assert sfs_projection(np.array([5, 1]), np.array([9, 9]), 5).sum() == pytest.approx(2)
    assert sfs_projection(np.array([], int), np.array([], int), 4).tolist() == [0, 0, 0]


def test_sfs_projection_unfolded():
    # a site read exactly n times is a point mass on its count of the allele given
    out = sfs_projection(np.array([20, 10, 7]), np.array([20, 20, 20]), 20, folded=False)
    assert len(out) == 21 and out.sum() == pytest.approx(3)
    assert out[20] == pytest.approx(1) and out[10] == pytest.approx(1) and out[7] == pytest.approx(1)
    # 3 of 4 reads projected to 2 reads: P(1)=3/6, P(2)=3/6
    assert sfs_projection(np.array([3]), np.array([4]), 2, folded=False) == pytest.approx(
        [0, 0.5, 0.5]
    )
    # the folded spectrum is the unfolded one folded, for even and odd n
    for n in (6, 7):
        k, d = np.array([3, 1, 9]), np.array([10, 8, 12])
        unfolded = sfs_projection(k, d, n, folded=False)
        folded = sfs_projection(k, d, n)
        expected = unfolded + unfolded[::-1]
        expected = expected[: n // 2 + 1]
        if n % 2 == 0:
            expected[n // 2] /= 2
        assert folded == pytest.approx(expected)


def test_summary(bams, pool_vcf, tmp_path):
    params = Params(min_depth=2, window_size=50, output_resolution=50, sfs_samples=20)
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", params, plot=False)
    s = json.loads(out.summary.read_text())
    assert s["sfs_samples"] == 20 and s["min_depth"] == 2
    sites = s["sites"]
    assert sites["vcf_records"] == 6 and sites["snps"] == 6 and sites["multiallelic_snps"] == 1
    assert sites["indels"] == 0 and sites["other"] == 0
    reads = pd.read_csv(out.qc, sep="\t", skiprows=3, nrows=2)
    for pool, row in zip(("female", "male"), reads.itertuples(), strict=True):
        assert s["pools"][pool]["uniquely_mapped"] == row.uniquely_mapped
        assert s["pools"][pool]["total"] == row.total
    # biallelic sites read at least 20 times: 4 in the female pool (pos 20 has 6), 5 in the male one
    assert s["pools"]["female"]["sfs_sites"] == pytest.approx(4)
    assert s["pools"]["female"]["sfs_skipped"] == 1
    assert s["pools"]["male"]["sfs_sites"] == pytest.approx(5)
    male = s["pools"]["male"]["sfs"]
    assert len(male) == 11
    for pool in ("female", "male"):
        p = s["pools"][pool]
        assert len(p["sfs_unfolded"]) == 21 and sum(p["sfs_unfolded"]) == pytest.approx(1)
        u = np.array(p["sfs_unfolded"])
        assert (u + u[::-1])[:11] == pytest.approx(
            np.array(p["sfs"]) * np.r_[np.ones(10), 2]
        )
    assert male[0] == pytest.approx(0.4) and male[10] == pytest.approx(0.6)
    # genome-wide Fst: ratio of sums over the used sites
    hw = hb = 0.0
    for t in read_vcf_counts(pool_vcf, "F", "M"):
        st = site_stats(t, params)
        usable = ~np.isnan(st.hb)
        hw, hb = hw + st.hw[usable].sum(), hb + st.hb[usable].sum()
    assert s["fst"] == pytest.approx(1 - hw / hb)


def test_sfs_samples_validation():
    with pytest.raises(InputError, match="--sfs-samples"):
        Params(sfs_samples=1)


def test_summary_pool_model(bams, pool_vcf, tmp_path):
    params = Params(min_depth=2, window_size=50, output_resolution=50, pool_size_female=3)
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", params, plot=False)
    pools = json.loads(out.summary.read_text())["pools"]
    assert len(pools["female"]["sfs_pool"]) == 3
    assert len(pools["female"]["sfs_pool_unfolded"]) == 5
    assert "sfs_pool" not in pools["male"]
    assert out.sfs is not None
    table = pd.read_csv(out.sfs, sep="\t")
    assert set(table["pool"]) == {"female"} and set(table["chromosomes"]) == {6}
    unfolded = table[table["spectrum"] == "unfolded"]
    assert unfolded["copies"].tolist() == [1, 2, 3, 4, 5]
    assert unfolded["proportion"].to_numpy() == pytest.approx(
        pools["female"]["sfs_pool_unfolded"], abs=1e-5
    )


def test_summary_segregation(bams, pool_vcf, tmp_path):
    params = Params(min_depth=2, window_size=50, output_resolution=50)
    results = []
    for threads in (1, 2):
        out = run_analysis(
            pool_vcf, "F", "M", *bams, tmp_path / str(threads), params, plot=False, threads=threads
        )
        results.append(json.loads(out.summary.read_text())["segregation"])
    one, two = results
    assert one == two
    # the biallelic sites with enough depth in both pools
    expected = 0
    for t in read_vcf_counts(pool_vcf, "F", "M"):
        st = site_stats(t, params)
        expected += int(((st.n_alleles == 2) & ~np.isnan(st.freq_f[:, 0])).sum())
    assert one["frequencies"]["n_sites"] == expected > 0
    windows = pd.read_csv(out.windows, sep="\t")
    both = windows[["rel_depth_female", "rel_depth_male"]].notna().all(axis=1).sum()
    assert one["depth"]["n_windows"] + one["depth"]["n_outside"] == both


def indel_rows(out) -> list:
    table = pd.read_csv(out.indels, sep="\t")
    return table[["contig", "pos", "pool", "ref", "allele"]].values.tolist()


def test_pool_specific_indels(bams, indel_vcf, pool_vcf, tmp_path):
    out = run_analysis(indel_vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False)
    assert indel_rows(out) == [
        ["chr1", 6, "female", "A", "A"],  # the REF allele can be the specific one
        ["chr1", 14, "male", "GCC", "G"],
        ["chr1", 24, "female", "T", "T"],  # the depth counts all 4 ALT alleles
        ["chr2", 10, "male", "G", "G"],
    ]
    win = pd.read_csv(out.windows, sep="\t").set_index("contig")
    row = win.loc["chr1"]
    assert (row.n_indels_used, row.female_indels, row.male_indels) == (3, 2, 1)
    assert row.prop_female_indels == pytest.approx(2 / 3)
    assert row.prop_male_indels == pytest.approx(1 / 3)
    assert row.ratio_male_female_indels == pytest.approx(0.5)
    assert row.diff_female_male_indels == 1
    assert (win.loc["chr2", "female_indels"], win.loc["chr2", "male_indels"]) == (0, 1)
    assert np.isnan(win.loc["chr2", "ratio_male_female_indels"])
    # indels change none of the SNP statistics
    without = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "w", SMALL, plot=False)
    assert out.snps.read_text() == without.snps.read_text()
    assert out.fst_sites.read_text() == without.fst_sites.read_text()
    before = pd.read_csv(without.windows, sep="\t").set_index("contig")
    changed = [c for c in before if "indel" in c] + ["sex_linkage_score"]
    pd.testing.assert_frame_equal(win.drop(columns=changed), before.drop(columns=changed))
    assert before["female_indels"].tolist() == [0, 0]
    assert len(pd.read_csv(without.indels, sep="\t")) == 0


def test_indels_mask_region_and_biallelic(bams, indel_vcf, tmp_path):
    def run(name, **options):
        return run_analysis(
            indel_vcf, "F", "M", *bams, tmp_path / name, SMALL, plot=False, **options
        )

    masked = run("m", mask=write_bed(tmp_path, "chr1\t5\t6\n"))  # chr1:6
    assert [r[1] for r in indel_rows(masked)] == [14, 24, 10]
    assert pd.read_csv(masked.windows, sep="\t")["female_indels"].tolist() == [1, 0]
    assert [r[1] for r in indel_rows(run("r", region="chr1:10-30"))] == [14, 24]
    # --biallelic-snps is about SNPs only
    assert [r[1] for r in indel_rows(run("b", biallelic_snps=True))] == [6, 14, 24, 10]


def test_indels_on_a_contig_without_snps(bams, tmp_path, indel_vcf):
    lines = indel_vcf.read_text().splitlines(keepends=True)
    vcf = tmp_path / "no_chr2_snps.vcf"
    vcf.write_text("".join(line for line in lines if not line.startswith("chr2\t3\t")))
    out = run_analysis(vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False)
    assert indel_rows(out)[-1] == ["chr2", 10, "male", "G", "G"]
    win = pd.read_csv(out.windows, sep="\t").set_index("contig")
    assert (win.loc["chr2", "n_sites_used"], win.loc["chr2", "male_indels"]) == (0, 1)


def test_indels_with_too_many_alleles_are_dropped(tmp_path, indel_vcf, caplog):
    alts = ",".join("T" + "A" * n for n in range(1, 10))  # 9 ALT alleles
    with indel_vcf.open("a") as fh:
        fh.write(f"chr2\t20\t.\tT\t{alts}\t.\t.\t.\tAD\t1{',1' * 9}\t1{',1' * 9}\n")
    with caplog.at_level("INFO", logger="pypsass"):
        tables = {t.contig: t for t in read_vcf_counts(indel_vcf, "F", "M")}
    assert tables["chr2"].indels.pos.tolist() == [10]
    assert tables["chr1"].indels.female.shape[1] == 5  # REF and 4 ALT alleles
    assert "1 indel record(s) with more than 8 ALT alleles dropped" in caplog.text
