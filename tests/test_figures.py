import json
import os
import re
import shutil
import subprocess
from dataclasses import replace
from pathlib import Path

import pandas as pd
import pytest

from pypsass import figures as figures_module
from pypsass.analysis import Params, run_analysis
from pypsass.cli import main
from pypsass.counts import InputError
from pypsass.figures import check_r, render_dashboard, render_figures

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


@pytest.mark.parametrize("package", ["plotly", "jsonlite"])
def test_check_r_names_dashboard_packages(tmp_path, monkeypatch, package):
    fake_rscript(tmp_path, monkeypatch, f"echo {package}")
    with pytest.raises(InputError, match=f"{package}.*--no-plot"):
        check_r()


def test_failing_dashboard_keeps_the_tables(bams, pool_vcf, tmp_path, monkeypatch):
    body = 'case "$*" in *dashboard.R*) echo boom >&2; exit 1;; esac'
    fake_rscript(tmp_path, monkeypatch, body)
    with pytest.raises(InputError, match="(?s)dashboard failed.*boom"):
        run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL)
    assert (tmp_path / "o" / "windows.tsv").exists()


def test_r_only_receives_the_rows_to_show(tmp_path, monkeypatch):
    windows = window_table(tmp_path / "windows.tsv", {"c": 9000})
    snps, indels, fst = snp_tables(tmp_path)
    count = tmp_path / "count.txt"
    body = f"""n=0
while IFS= read -r line; do n=$((n+1)); done < "$6"
echo "$n" > "{count}" """
    calls = fake_rscript(tmp_path, monkeypatch, body)
    render_dashboard(windows, snps, indels, fst, {"c": (0, 9000)}, tmp_path / "d.html", max_rows=3)
    assert count.read_text().strip() == "4"  # the header and the 3 rows kept, of 10
    assert " 9 10 10 10 " in calls.read_text()  # R is told the rows of the full tables


def test_no_plot_has_no_dashboard(bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, plot=False)
    assert out.dashboard is None
    assert not (tmp_path / "o" / "dashboard.html").exists()


def test_failing_figures_still_build_the_dashboard(bams, pool_vcf, tmp_path, monkeypatch):
    body = 'case "$*" in *figures.R*) echo figure-boom >&2; exit 1;; esac'
    calls = fake_rscript(tmp_path, monkeypatch, body)
    with pytest.raises(InputError, match="figure-boom"):
        run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL)
    assert "dashboard.R" in calls.read_text().splitlines()[-1]


def test_both_failures_are_reported(bams, pool_vcf, tmp_path, monkeypatch):
    body = """case "$*" in
*figures.R*) echo figure-boom >&2; exit 1;;
*dashboard.R*) echo dashboard-boom >&2; exit 1;;
esac"""
    fake_rscript(tmp_path, monkeypatch, body)
    with pytest.raises(InputError, match="(?s)figure-boom.*dashboard-boom"):
        run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL)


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
    figure_call = next(c for c in calls.read_text().splitlines() if "figures.R" in c)
    assert figure_call.endswith(f"{out.figures} 3 {circular} {out.summary}")
    dashboard_call = calls.read_text().splitlines()[-1]
    assert "dashboard.R" in dashboard_call and str(out.dashboard) in dashboard_call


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
                    "n_sites_used": 5, "fst": 0.1, "avg_het_female": 0.2, "avg_het_male": 0.2,
                    "female_snps": 0, "male_snps": rank, "diff_female_male_snps": -rank,
                    "female_indels": 0, "male_indels": rank, "diff_female_male_indels": -rank,
                    "depth_female": 30, "depth_male": 30, "rel_depth_female": 1,
                    "rel_depth_male": 1, "depth_ratio": 1, "depth_ratio_log2": 0,
                }
            )  # fmt: skip
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


@needs_r
def test_figures_end_to_end(bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL)
    assert out.figures is not None
    for name in ("manhattan", "diversity", "circos", "sfs_folded", "sfs_unfolded",
                 "contigs/chr1", "contigs/chr2"):
        assert_figure(out.figures / name)
    assert not (tmp_path / "o" / "windows.png").exists()


@needs_r
def test_pool_sfs_figure(bams, pool_vcf, tmp_path):
    params = replace(SMALL, min_depth=2, pool_size_male=3)  # the female pool has no size
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", params)
    assert out.figures is not None
    assert_figure(out.figures / "sfs_pool")


@needs_r
def test_segregation_figures(bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL)
    assert out.figures is not None
    for name in ("segregation_frequencies", "segregation_depth"):
        assert_figure(out.figures / name)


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


# --- dashboard ---


def dashboard_data(path: Path) -> dict:
    html = path.read_text(encoding="utf-8")
    match = re.search(r'<script type="application/json" id="data">\n?(.*?)\n?</script>', html, re.S)
    assert match is not None
    return json.loads(match.group(1))


def nulls(values) -> list:
    return [None if pd.isna(v) else v for v in values]


@needs_r
def test_dashboard_is_self_contained_and_matches_the_tables(bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL)
    assert out.dashboard is not None
    html = out.dashboard.read_text(encoding="utf-8")
    assert not re.search(r"<script[^>]*\ssrc=", html)
    assert not re.search(r"<link[^>]*\shref=", html)
    data = dashboard_data(out.dashboard)
    assert data["contigs"] == {"name": ["chr1", "chr2"], "start": [0, 0], "end": [50, 30]}
    win = pd.read_csv(out.windows, sep="\t")
    assert data["windows"]["metrics"] == [
        c for c in win.columns
        if c not in ("contig", "start", "end", "pos", "depth_class", "sex_call")
    ]
    assert data["windows"]["pos"] == win["pos"].tolist()
    assert data["windows"]["contig"] == [["chr1", "chr2"].index(c) for c in win["contig"]]
    for metric in data["windows"]["metrics"]:
        assert data["windows"]["values"][metric] == pytest.approx(nulls(win[metric]))
    snps = pd.read_csv(out.snps, sep="\t")
    assert data["snps"]["pool"] == snps["pool"].tolist()
    assert data["snps"]["values"]["mapq_female"] == pytest.approx(nulls(snps["mapq_female"]))
    fst = pd.read_csv(out.fst_sites, sep="\t")
    assert data["fst_sites"]["pos"] == fst["pos"].tolist()
    assert data["fst_sites"]["values"]["fst"] == pytest.approx(fst["fst"].tolist())
    assert (data["fst_sites"]["n_total"], data["fst_sites"]["n_kept"]) == (len(fst), len(fst))
    # the IGV panel: igv.js inlined once, and what it needs to open the files of this run
    assert html.count("global.igv=") + html.count("self).igv=") == 1
    assert 'id="igv-panel"' in html
    assert data["igv"] == {
        "contigs": ["chr1", "chr2"],
        "lengths": [50, 30],
        "female_bam": bams[0].name,
        "male_bam": bams[1].name,
        "vcf": pool_vcf.name,
        "min_mapq": 20,  # the default of --min-map-quality
    }


def snp_tables(tmp_path: Path, contig: str = "c") -> tuple[Path, Path, Path]:
    """Tables of pool-specific SNPs, of pool-specific indels and of Fst sites."""
    if '"' in contig:  # quoted like the tables that pypsass writes
        contig = '"' + contig.replace('"', '""') + '"'
    snps = tmp_path / "snps.tsv"
    snps.write_text(
        "contig\tpos\tn_alleles\tpool\tref\tallele\tmapq_female\tmapq_male\n"
        + "".join(f"{contig}\t{p}\t2\tfemale\tA\tT\t60\tNA\n" for p in range(1, 11))
    )
    indels = tmp_path / "indels.tsv"
    indels.write_text(
        "contig\tpos\tn_alleles\tpool\tref\tallele\tmapq_female\tmapq_male\n"
        + "".join(f"{contig}\t{p}\t2\tmale\tT\tTA\t60\tNA\n" for p in range(1, 11))
    )
    fst = tmp_path / "fst.tsv"
    fst.write_text(
        "contig\tpos\tn_alleles\tfst\tmapq_female\tmapq_male\n"
        + "".join(f"{contig}\t{p}\t2\t{p / 100}\t60\t60\n" for p in range(1, 11))
    )
    return snps, indels, fst


@needs_r
def test_dashboard_row_limit(tmp_path):
    windows = window_table(tmp_path / "windows.tsv", {"c": 5000})
    snps, indels, fst = snp_tables(tmp_path)
    output = tmp_path / "d.html"
    render_dashboard(windows, snps, indels, fst, {"c": (0, 5000)}, output, max_rows=3)
    data = dashboard_data(output)
    assert data["windows"]["n_kept"] == data["windows"]["n_total"] == 5  # never limited
    assert (data["fst_sites"]["n_total"], data["fst_sites"]["n_kept"]) == (10, 3)
    assert data["fst_sites"]["pos"] == [8, 9, 10]  # the highest Fst, in position order
    assert (data["snps"]["n_total"], data["snps"]["n_kept"]) == (10, 3)
    assert data["snps"]["pos"][0] == 1 and data["snps"]["pos"][-1] == 10  # evenly spaced
    assert (data["indels"]["n_total"], data["indels"]["n_kept"]) == (10, 3)
    assert set(data["indels"]["pool"]) == {"male"}


@needs_r
def test_dashboard_windows_limit(tmp_path, caplog):
    windows = window_table(tmp_path / "windows.tsv", {"c": 9000})
    snps, indels, fst = snp_tables(tmp_path)
    output = tmp_path / "d.html"
    with caplog.at_level("WARNING", logger="pypsass"):
        render_dashboard(windows, snps, indels, fst, {"c": (0, 9000)}, output, max_windows=3)
    data = dashboard_data(output)["windows"]
    assert (data["n_total"], data["n_kept"]) == (9, 3)
    assert data["pos"][0] == 500 and data["pos"][-1] == 8500  # evenly spaced, with both ends
    assert "windows.tsv: the dashboard shows 3 of 9 rows" in caplog.text


@needs_r
def test_dashboard_states_exact_row_totals(tmp_path):
    windows = window_table(tmp_path / "windows.tsv", {"c": 5000})
    snps, indels, fst = snp_tables(tmp_path)
    contigs = tmp_path / "contigs.tsv"
    contigs.write_text("contig\tstart\tend\nc\t0\t5000\n")
    output = tmp_path / "d.html"
    script = figures_module._DASHBOARD_SCRIPT
    result = subprocess.run(
        [
            shutil.which("Rscript"), "--vanilla", str(script), str(windows), str(snps), str(indels),
            str(fst), str(contigs), str(output), "1058962", "2345678", "3456789", "12345678",
            str(script.parent),
        ],
        capture_output=True,
        text=True,
    )  # fmt: skip
    assert result.returncode == 0, result.stderr
    data = dashboard_data(output)
    assert data["windows"]["n_total"] == 1058962
    assert data["snps"]["n_total"] == 2345678
    assert data["indels"]["n_total"] == 3456789
    assert data["fst_sites"]["n_total"] == 12345678


@needs_r
def test_dashboard_contig_named_na(tmp_path):
    windows = window_table(tmp_path / "windows.tsv", {"NA": 5000, "c": 5000})
    snps, indels, fst = snp_tables(tmp_path, "NA")
    output = tmp_path / "d.html"
    render_dashboard(windows, snps, indels, fst, {"NA": (0, 5000), "c": (0, 5000)}, output)
    data = dashboard_data(output)
    assert data["contigs"]["name"] == ["NA", "c"]
    assert set(data["windows"]["contig"]) == {0, 1}
    assert data["snps"]["contig"][0] == 0


@needs_r
def test_figures_contig_named_na(tmp_path):
    windows = window_table(tmp_path / "windows.tsv", {"NA": 5000, "c": 5000})
    figure_dir = tmp_path / "figure"
    bounds = {"NA": (0, 5000), "c": (0, 5000)}
    render_figures(windows, bounds, figure_dir, top_contigs=2, circular=True)
    for name in ("manhattan", "circos", "contigs/NA", "contigs/c"):
        assert_figure(figure_dir / name)
    run_r(
        f'fig = readRDS("{figure_dir}/circos.rds"); '
        'stopifnot(identical(sort(unique(fig$data$Contig)), c("c", "NA_contig")))'
    )


@needs_r
def test_dashboard_unknown_contig_fails_clearly(tmp_path):
    windows = window_table(tmp_path / "windows.tsv", {"c": 5000})
    snps, indels, fst = snp_tables(tmp_path, "other")
    with pytest.raises(InputError, match="missing from the analysed"):
        render_dashboard(windows, snps, indels, fst, {"c": (0, 5000)}, tmp_path / "d.html")


@needs_r
def test_dashboard_with_spaces_in_paths(tmp_path, monkeypatch):
    assets = tmp_path / "an install" / "R"
    shutil.copytree(figures_module._DASHBOARD_SCRIPT.parent, assets)
    monkeypatch.setattr(figures_module, "_DASHBOARD_SCRIPT", assets / "dashboard.R")
    results = tmp_path / "my results"
    results.mkdir()
    windows = window_table(results / "windows.tsv", {"c": 5000})
    snps, indels, fst = snp_tables(results)
    output = results / "d.html"
    render_dashboard(windows, snps, indels, fst, {"c": (0, 5000)}, output)
    assert dashboard_data(output)["contigs"]["name"] == ["c"]


@needs_r
def test_failed_dashboard_keeps_the_previous_one(tmp_path, monkeypatch):
    windows = window_table(tmp_path / "windows.tsv", {"c": 5000})
    snps, indels, fst = snp_tables(tmp_path)
    output = tmp_path / "d.html"
    output.write_text("earlier run")
    assets = tmp_path / "assets"
    shutil.copytree(figures_module._DASHBOARD_SCRIPT.parent, assets)
    (assets / "dashboard.js").unlink()
    monkeypatch.setattr(figures_module, "_DASHBOARD_SCRIPT", assets / "dashboard.R")
    with pytest.raises(InputError, match="dashboard failed"):
        render_dashboard(windows, snps, indels, fst, {"c": (0, 5000)}, output)
    assert output.read_text() == "earlier run"
    assert [p.name for p in tmp_path.glob("d.html*")] == ["d.html"]


@needs_r
def test_dashboard_contig_names_stay_data(tmp_path):
    name = 'a</script><script>alert("x")</script>&T'
    windows = window_table(tmp_path / "windows.tsv", {name: 5000})
    snps, indels, fst = snp_tables(tmp_path, name)
    output = tmp_path / "d.html"
    render_dashboard(windows, snps, indels, fst, {name: (0, 5000)}, output)
    assert "<script>alert" not in output.read_text(encoding="utf-8")
    assert dashboard_data(output)["contigs"]["name"] == [name]


@needs_r
def test_dashboard_reads_alleles_and_names_as_text(tmp_path):
    windows = window_table(tmp_path / "windows.tsv", {"T": 5000})  # would read as TRUE
    snps, indels, fst = snp_tables(tmp_path, "T")
    output = tmp_path / "d.html"
    render_dashboard(windows, snps, indels, fst, {"T": (0, 5000)}, output)
    data = dashboard_data(output)
    assert data["contigs"]["name"] == ["T"]
    assert data["snps"]["contig"][0] == 0


@needs_r
def test_dashboard_with_empty_snp_tables(bams, pool_vcf, tmp_path):
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, region="chr1:13-19")
    assert out.dashboard is not None
    data = dashboard_data(out.dashboard)
    assert data["contigs"]["name"] == ["chr1"]
    assert data["contigs"]["start"] == [12] and data["contigs"]["end"] == [19]
    assert data["snps"]["n_total"] == 0 and data["snps"]["pos"] == []
    assert data["fst_sites"]["n_total"] == 0


@needs_r
def test_dashboard_with_everything_masked(bams, pool_vcf, tmp_path):
    bed = tmp_path / "mask.bed"
    bed.write_text("chr1\t0\t50\nchr2\t0\t30\n")
    out = run_analysis(pool_vcf, "F", "M", *bams, tmp_path / "o", SMALL, mask=bed)
    assert out.dashboard is not None
    data = dashboard_data(out.dashboard)
    assert all(v is None for v in data["windows"]["values"]["fst"])
