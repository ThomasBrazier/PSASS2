import json

import numpy as np
import pandas as pd
import pytest

from pypsass.analysis import SNP_COLUMNS, Params, run_analysis, site_stats, specific_frame
from pypsass.counts import ContigCounts, InputError
from pypsass.hypotheses import (
    build_parser,
    combine,
    hypothesis_counts,
    hypothesis_sites,
    main,
    read_run,
)


PARAMS = Params(min_depth=2, window_size=20, output_resolution=10)
WINDOWS = {"window_size": 10, "step": 5}


def snp_table(*records):
    """The pool-specific SNPs of ``(ref, alt, female AD, male AD)`` records at positions 1, 2..."""
    width = max(len(r[2]) for r in records)
    female, male = (
        np.array([list(r[i]) + [0] * (width - len(r[i])) for r in records]) for i in (2, 3)
    )
    counts = ContigCounts(
        "c",
        np.arange(1, len(records) + 1),
        np.array([r[0] for r in records], dtype=object),
        np.array([r[1] for r in records], dtype=object),
        female,
        male,
    )
    empty = np.zeros(len(records))
    return specific_frame(site_stats(counts, Params()), empty, empty, SNP_COLUMNS)


@pytest.mark.parametrize(
    ("female", "male", "expected"),
    [
        ((10, 10), (20, 0), ["z"]),  # female heterozygous, male homozygous REF
        ((10, 10), (0, 20), ["w"]),  # female heterozygous, male homozygous ALT
        ((20, 0), (10, 10), ["x"]),  # female homozygous REF, male heterozygous
        ((0, 20), (10, 10), []),  # a Y reference would give this: not counted
        ((10, 10), (10, 10), []),
        ((0, 20), (20, 0), []),
    ],
)
def test_each_pattern_counts_in_its_hypothesis_only(female, male, expected):
    sites = hypothesis_sites(snp_table(("A", "G", female, male)))
    assert [name for name, by_contig in sites.items() if by_contig] == expected


def test_multiallelic_sites():
    table = snp_table(
        ("A", "C,G", (10, 0, 10), (0, 0, 20)),  # male fixed for the second ALT
        ("A", "C,G", (10, 10, 0), (20, 0, 0)),
    )
    sites = hypothesis_sites(table)
    assert sites["w"]["c"].tolist() == [1]
    assert sites["z"]["c"].tolist() == [2]


def test_window_counts_and_edges():
    snps = pd.DataFrame(
        {"contig": "c", "pos": [10, 11, 25], "pool": "female", "ref": "A", "allele": "A"}
    )
    windows, contigs = hypothesis_counts(snps, {"c": (0, 25), "empty": (0, 30)}, 10, 10)
    assert windows[["start", "end", "z_snps"]].values.tolist() == [
        [1, 10, 1], [11, 20, 1], [21, 25, 1],
    ]  # fmt: skip
    assert windows[["w_snps", "x_snps"]].to_numpy().sum() == 0
    assert [(c["contig"], c["z_snps"]) for c in contigs] == [("c", 3), ("empty", 0)]
    none, _ = hypothesis_counts(snps.iloc[:0], {"c": (0, 25)}, 10, 10)
    assert none.empty and list(none)[:3] == ["contig", "start", "end"]


@pytest.fixture
def runs(tmp_path, bams, pool_vcf):
    def run(name, params=PARAMS, **kwargs):
        run_analysis(
            pool_vcf, "F", "M", *bams, tmp_path / name, params,
            plot=False, progress=False, **kwargs,
        )  # fmt: skip
        return tmp_path / name

    return run


def test_runs_record_what_the_comparison_needs(runs):
    directory = runs("run")
    assert not (directory / "hypothesis_windows.tsv").exists()
    run = read_run(directory)
    assert run["bounds"] == {"chr1": (0, 50), "chr2": (0, 30)}
    assert run["settings"]["biallelic_snps"] is False
    assert run["snps"][["pos", "ref"]].values.tolist() == [[5, "A"], [8, "C"], [30, "A"]]


def test_combine_two_runs(runs, tmp_path):
    # POOL_VCF: a Z site at chr1:5, an X site at chr1:8 and a W site at chr1:30
    hap1 = runs("hap1")
    hap2 = runs("hap2", region="chr1")
    out = tmp_path / "combined"
    args = ["--hap1", str(hap1), "--hap2", str(hap2), "-o", str(out), "--no-plot"]
    assert main([*args, "--window-size", "10", "--step", "5"]) == 0

    table = pd.read_csv(out / "hypotheses_by_contig.tsv", sep="\t")
    chr1 = table[table["contig"] == "chr1"]
    assert chr1[["assembly", "hypothesis", "snps"]].values.tolist() == [
        [a, h, 1] for a in ("hap1", "hap2") for h in ("Z", "W", "X")
    ]
    assert chr1["snps_per_mb"].iloc[0] == pytest.approx(20_000)
    assert table.loc[table["contig"] == "chr2", "snps"].tolist() == [0, 0, 0]
    assert set(table.loc[table["assembly"] == "hap2", "contig"]) == {"chr1"}

    windows = pd.read_csv(out / "hypothesis_windows.tsv", sep="\t")
    first = windows[(windows["assembly"] == "hap1") & (windows["start"] == 1)]
    assert first[["z_snps", "w_snps", "x_snps"]].values.tolist() == [[1, 0, 1]]
    assert windows.loc[windows["w_snps"] > 0, "start"].tolist() == [21, 26, 21, 26]

    # other windows need no new run
    combine(hap1, hap2, out, window_size=50, step=50, plot=False)
    assert pd.read_csv(out / "hypothesis_windows.tsv", sep="\t")["z_snps"].tolist() == [1, 1]

    combine(hap1, hap2, out, **WINDOWS, min_contig_length=40, plot=False)
    assert set(pd.read_csv(out / "hypotheses_by_contig.tsv", sep="\t")["contig"]) == {"chr1"}
    with pytest.raises(InputError, match="no contig"):
        combine(hap1, hap2, out, min_contig_length=1000, plot=False)


def test_combine_rejects_old_or_different_runs(runs, tmp_path):
    good = runs("good")
    with pytest.raises(InputError, match="summary.json"):
        combine(good, tmp_path / "nowhere", tmp_path / "o", plot=False)
    other = runs("other", Params(**{**PARAMS.__dict__, "min_depth": 3}))
    with pytest.raises(InputError, match="min_depth"):
        combine(good, other, tmp_path / "o", plot=False)
    with pytest.raises(InputError, match="biallelic_snps"):
        combine(good, runs("biallelic", biallelic_snps=True), tmp_path / "o", plot=False)
    old = runs("old")
    table = old / "pool_specific_snps.tsv"
    pd.read_csv(table, sep="\t").drop(columns="ref").to_csv(table, sep="\t", index=False)
    with pytest.raises(InputError, match="older version"):
        combine(good, old, tmp_path / "o", plot=False)


def test_options():
    args = build_parser().parse_args(["--hap1", "a", "--hap2", "b"])
    assert (args.window_size, args.step) == (10_000, 1_000)
    with pytest.raises(InputError, match="--step"):
        combine("a", "b", "o", window_size=100, step=200, plot=False)
