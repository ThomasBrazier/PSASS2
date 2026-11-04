import os
import shutil
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from pypsass.analysis import Params, run_analysis
from pypsass.cli import main
from pypsass.counts import InputError
from pypsass.figures import check_r, render_figures

SMALL = Params(window_size=50, output_resolution=50)


def r_available() -> bool:
    try:
        check_r()
    except InputError:
        return False
    return True


needs_r = pytest.mark.skipif(not r_available(), reason="needs R and the figure packages")


def fake_rscript(tmp_path: Path, monkeypatch, body: str) -> Path:
    """Replace Rscript on the PATH by a shell script; returns the file of its recorded calls."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    calls = tmp_path / "calls.txt"
    script = bin_dir / "Rscript"
    script.write_text(f'#!/bin/sh\necho "$@" >> "{calls}"\n{body}\n')
    script.chmod(0o755)
    monkeypatch.setenv("PATH", str(bin_dir))
    return calls


def test_check_r_without_rscript(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(InputError, match="--no-plot"):
        check_r()


def test_check_r_missing_package(tmp_path, monkeypatch):
    fake_rscript(tmp_path, monkeypatch, "echo sgtr")
    with pytest.raises(InputError, match="sgtr.*--no-plot"):
        check_r()


def test_check_r_failing(tmp_path, monkeypatch):
    fake_rscript(tmp_path, monkeypatch, "echo broken >&2; exit 3")
    with pytest.raises(InputError, match="(?s)--no-plot.*broken"):
        check_r()


def test_missing_r_stops_before_the_analysis(bams, tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(InputError, match="Rscript not found"):
        run_analysis(tmp_path / "missing.vcf", "F", "M", *bams, tmp_path / "o", SMALL)
    assert not (tmp_path / "o").exists()


def test_no_plot_never_calls_r(bams, pool_vcf, tmp_path, monkeypatch):
    calls = fake_rscript(tmp_path, monkeypatch, "exit 1")
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False)
    assert out.figures is None
    assert not calls.exists()


def test_failing_figures_keep_the_tables(bams, pool_vcf, tmp_path, monkeypatch):
    body = 'case "$*" in *figures.R*) echo boom >&2; exit 1;; esac'
    fake_rscript(tmp_path, monkeypatch, body)
    with pytest.raises(InputError, match="boom"):
        run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL)
    assert (tmp_path / "o" / "windows.tsv").exists()
    assert (tmp_path / "o" / "qc_report.txt").exists()


@pytest.mark.parametrize(("region", "circular"), [(None, "1"), ("chr1:1-10", "0")])
def test_figure_arguments(bams, pool_vcf, tmp_path, monkeypatch, region, circular):
    calls = fake_rscript(tmp_path, monkeypatch, "")
    params = Params(window_size=50, output_resolution=50, figure_contigs=3)
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", params, region=region)
    assert out.figures == tmp_path / "o" / "figure"
    assert calls.read_text().splitlines()[-1].endswith(f"{out.figures} 3 {circular}")


def test_cli_rejects_negative_figure_contigs(bams, pool_vcf, tmp_path, capsys):
    rc = main(
        [
            "--vcf", str(pool_vcf), "--female-sample", "F", "--male-sample", "M",
            "--female-bam", str(bams[0]), "--male-bam", str(bams[1]), "-o", str(tmp_path / "o"),
            "--no-plot", "--figure-contigs", "-1",
        ]
    )  # fmt: skip
    assert rc == 1
    assert "--figure-contigs" in capsys.readouterr().err


# --- real R ---


def run_r(code: str) -> None:
    rscript = shutil.which("Rscript")
    assert rscript is not None
    result = subprocess.run(
        [rscript, "--vanilla", "-e", code], capture_output=True, text=True, env=os.environ
    )
    assert result.returncode == 0, result.stderr


def assert_figure(stem: Path) -> None:
    for suffix in (".jpeg", ".rds"):
        assert stem.with_suffix(suffix).stat().st_size > 0, stem


def window_table(path: Path, contigs: dict[str, int], step: int = 1000) -> Path:
    rows = []
    for rank, (contig, length) in enumerate(contigs.items()):
        for start in range(0, length, step):
            end = min(start + step, length)
            rows.append(
                {
                    "contig": contig, "start": start + 1, "end": end, "pos": (start + end + 1) // 2,
                    "n_usable_sites": 5, "fst": 0.1, "avg_het_female": 0.2, "avg_het_male": 0.2,
                    "pi_female": 0.01, "pi_male": 0.01, "female_snps": 0, "male_snps": rank,
                    "depth_female": 30, "depth_male": 30, "rel_depth_female": 1,
                    "rel_depth_male": 1, "depth_ratio_log2": 0,
                }
            )  # fmt: skip
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


@needs_r
def test_figures_end_to_end(bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL)
    assert out.figures is not None
    for name in ("manhattan", "diversity", "circos", "contigs/chr1", "contigs/chr2"):
        assert_figure(out.figures / name)
    assert not (tmp_path / "o" / "windows.png").exists()


@needs_r
def test_rds_files_can_be_modified(bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL)
    assert out.figures is not None
    new_plot = tmp_path / "new.jpeg"
    run_r(
        "library(ggplot2); library(patchwork); "
        f'p = readRDS("{out.figures}/manhattan.rds") & theme(text = element_text(size = 10)); '
        f'ggsave("{new_plot}", p, width = 180, height = 170, units = "mm", dpi = 100)'
    )
    assert new_plot.stat().st_size > 0
    new_circos = tmp_path / "circos.jpeg"
    run_r(
        f'fig = readRDS("{out.figures}/circos.rds"); '
        'fig$tracks[[1]]$metrics[[1]]$colors = "darkgreen"; '
        f'fig$draw(fig$tracks, "{new_circos}", size_mm = 60, res = 100)'
    )
    assert new_circos.stat().st_size > 0


@needs_r
def test_region_has_no_circular_figure(bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, region="chr1:1-10")
    assert out.figures is not None
    assert_figure(out.figures / "manhattan")
    assert_figure(out.figures / "contigs" / "chr1")
    assert not (out.figures / "circos.jpeg").exists()


@needs_r
def test_top_contigs_and_file_names(tmp_path):
    lengths = {"a|1": 5000, "a/1": 5000, "low": 5000}
    windows = window_table(tmp_path / "windows.tsv", {"low": 5000, "a|1": 5000, "a/1": 5000})
    bounds = {name: (0, lengths[name]) for name in ("low", "a|1", "a/1")}
    figure_dir = tmp_path / "figure"
    render_figures(windows, bounds, figure_dir, top_contigs=2, circular=False)
    names = sorted(p.name for p in (figure_dir / "contigs").glob("*.jpeg"))
    assert names == ["a_1.jpeg", "a_1_1.jpeg"]  # "low" has the fewest pool-specific SNPs


@needs_r
def test_no_contig_figures(tmp_path):
    windows = window_table(tmp_path / "windows.tsv", {"c": 5000})
    render_figures(windows, {"c": (0, 5000)}, tmp_path / "figure", top_contigs=0, circular=False)
    assert_figure(tmp_path / "figure" / "manhattan")
    assert not (tmp_path / "figure" / "contigs").exists()


@needs_r
def test_many_small_contigs_are_pooled_in_the_circular_figure(tmp_path):
    lengths = {"big": 500_000, **{f"s{i}": 2000 for i in range(40)}}
    windows = window_table(tmp_path / "windows.tsv", lengths)
    bounds = {name: (0, length) for name, length in lengths.items()}
    figure_dir = tmp_path / "figure"
    render_figures(windows, bounds, figure_dir, top_contigs=1, circular=True)
    assert_figure(figure_dir / "circos")
    run_r(
        f'fig = readRDS("{figure_dir}/circos.rds"); '
        'stopifnot(identical(sort(unique(fig$data$Contig)), c("big", "Other")))'
    )


@needs_r
def test_figures_with_partial_mask(bams, pool_vcf, tmp_path):
    bed = tmp_path / "mask.bed"
    bed.write_text("chr1\t0\t10\nchr2\t0\t30\n")  # chr2 is fully masked
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, mask=bed)
    assert out.figures is not None
    for name in ("manhattan", "diversity", "circos"):
        assert_figure(out.figures / name)


@needs_r
def test_figures_with_everything_masked(bams, pool_vcf, tmp_path):
    bed = tmp_path / "mask.bed"
    bed.write_text("chr1\t0\t50\nchr2\t0\t30\n")
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, mask=bed)
    assert out.figures is not None
    for name in ("manhattan", "diversity", "circos", "contigs/chr1"):
        assert_figure(out.figures / name)
