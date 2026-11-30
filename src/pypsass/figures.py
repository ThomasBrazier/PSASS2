"""Publication figures and the interactive dashboard, made in R from the result tables."""

from __future__ import annotations

import csv
import json
import logging
import shutil
import subprocess
import tempfile
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .counts import InputError

log = logging.getLogger("pypsass")

R_PACKAGES = ("ggplot2", "patchwork", "sgtr", "circlize", "plotly", "jsonlite")
DASHBOARD_MAX_ROWS = 200_000  # per SNP table
DASHBOARD_MAX_WINDOWS = 1_000_000  # above this, a page can exceed what browsers can load
_FIGURES_SCRIPT = Path(__file__).parent / "R" / "figures.R"
_DASHBOARD_SCRIPT = Path(__file__).parent / "R" / "dashboard.R"
_HELP = "see the README Install section, or use --no-plot to skip the figures and dashboard"
_STDERR_LINES = 20
_CHUNK_ROWS = 100_000


def _rscript() -> str:
    path = shutil.which("Rscript")
    if path is None:
        raise InputError(f"Rscript not found: pypsass needs R and {_packages()}; {_HELP}")
    return path


def _packages() -> str:
    return ", ".join(R_PACKAGES)


def _run(command: list[str]) -> subprocess.CompletedProcess[str]:
    try:
        return subprocess.run(command, capture_output=True, text=True, check=False)
    except OSError as exc:
        raise InputError(f"cannot run {command[0]}: {exc}; {_HELP}") from exc


def _stderr_tail(result: subprocess.CompletedProcess[str]) -> str:
    return "\n".join(result.stderr.strip().splitlines()[-_STDERR_LINES:])


def check_r() -> None:
    """Require R, the R packages and JPEG support, so a long run cannot end without its figures."""
    names = ", ".join(f'"{name}"' for name in R_PACKAGES)
    code = (
        f"missing = Filter(function(p) !requireNamespace(p, quietly = TRUE), c({names})); "
        'if (!capabilities("jpeg")) missing = c(missing, "JPEG support in R"); '
        'cat(missing, sep = "\\n")'
    )
    result = _run([_rscript(), "--vanilla", "-e", code])
    if result.returncode != 0:
        raise InputError(f"cannot run Rscript; {_HELP}\n{_stderr_tail(result)}")
    missing = result.stdout.split("\n")
    missing = [name for name in missing if name.strip()]
    if missing:
        raise InputError(f"missing for the figures and dashboard: {', '.join(missing)}; {_HELP}")


@dataclass(frozen=True)
class IgvInfo:
    """What the dashboard's IGV panel needs to open the BAM and VCF files in the browser."""

    lengths: Mapping[str, int]  # every contig of the BAM header, for IGV's genome
    female_bam: str  # file names, to match the files opened in the browser to the pools
    male_bam: str
    vcf: str
    min_mapq: int  # IGV filters reads as pypsass does for depth


def _write_igv(path: Path, igv: IgvInfo) -> None:
    info = {
        "contigs": list(igv.lengths),
        "lengths": list(igv.lengths.values()),
        "female_bam": igv.female_bam,
        "male_bam": igv.male_bam,
        "vcf": igv.vcf,
        "min_mapq": igv.min_mapq,
    }
    path.write_text(json.dumps(info))


def _write_contigs(path: Path, bounds: Mapping[str, tuple[int, int]]) -> None:
    # quoted like the result tables, so that contig names read back the same
    with path.open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["contig", "start", "end"])
        writer.writerows((name, lo, hi) for name, (lo, hi) in bounds.items())


def render_figures(
    windows_tsv: Path,
    bounds: Mapping[str, tuple[int, int]],
    figure_dir: Path,
    top_contigs: int,
    circular: bool,
    summary: Path | None = None,
) -> None:
    """Draw the figures of the analysed contigs ``{name: (start, end)}``, in display order."""
    log.info("drawing the figures")
    with tempfile.TemporaryDirectory() as tmp:
        contigs_tsv = Path(tmp) / "contigs.tsv"
        _write_contigs(contigs_tsv, bounds)
        result = _run(
            [
                _rscript(),
                "--vanilla",
                str(_FIGURES_SCRIPT),
                str(windows_tsv),
                str(contigs_tsv),
                str(figure_dir),
                str(top_contigs),
                "1" if circular else "0",
                *([str(summary)] if summary is not None else []),
            ]
        )
    if result.returncode != 0:
        raise InputError(
            f"drawing the figures failed (the result tables were written; --no-plot skips the "
            f"figures):\n{_stderr_tail(result)}"
        )


def _cap_table(
    path: Path, directory: Path, max_rows: int, by: str | None = None
) -> tuple[Path, int]:
    """Return a table of at most ``max_rows`` rows, and the rows of the full one.

    Keeps the highest values of ``by``, or evenly spaced rows. Reads by chunks, since these tables
    can be far larger than what is kept, and leaves the kept rows' text untouched.
    """
    if by is not None:
        scores = pd.read_csv(path, sep="\t", usecols=[by], dtype="float64")[by].to_numpy()
        total = len(scores)
    else:
        chunks = pd.read_csv(
            path, sep="\t", usecols=[0], dtype=str, keep_default_na=False, chunksize=_CHUNK_ROWS
        )
        total = sum(len(chunk) for chunk in chunks)
    if total <= max_rows:
        return path, total
    keep = np.zeros(total, dtype=bool)
    if by is not None:
        keep[np.argsort(-scores, kind="stable")[:max_rows]] = True
    else:
        keep[np.linspace(0, total - 1, max_rows).round().astype(np.int64)] = True
    output = directory / path.name
    log.warning("%s: the dashboard shows %d of %d rows", path.name, keep.sum(), total)
    start, header = 0, True
    for chunk in pd.read_csv(
        path, sep="\t", dtype=str, keep_default_na=False, chunksize=_CHUNK_ROWS
    ):
        selected = chunk[keep[start : start + len(chunk)]]
        selected.to_csv(output, sep="\t", index=False, header=header, mode="w" if header else "a")
        start += len(chunk)
        header = False
    return output, total


def render_dashboard(
    windows_tsv: Path,
    snps_tsv: Path,
    indels_tsv: Path,
    fst_tsv: Path,
    bounds: Mapping[str, tuple[int, int]],
    output: Path,
    max_rows: int = DASHBOARD_MAX_ROWS,
    max_windows: int = DASHBOARD_MAX_WINDOWS,
    igv: IgvInfo | None = None,
    summary: Mapping[str, object] | None = None,
) -> None:
    """Write the interactive dashboard, one HTML file holding its data and code.

    With ``igv``, the dashboard gets an IGV panel showing the reads of BAM files opened in the
    browser. With ``summary`` (the content of ``summary.json``), it gets a second sheet with the
    mapping and genome statistics of the pools, the genome-wide Fst and the site frequency spectra.
    """
    log.info("building the dashboard")
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        contigs_tsv = directory / "contigs.tsv"
        _write_contigs(contigs_tsv, bounds)
        windows, n_windows = _cap_table(windows_tsv, directory, max_windows)
        snps, n_snps = _cap_table(snps_tsv, directory, max_rows)
        indels, n_indels = _cap_table(indels_tsv, directory, max_rows)
        fst, n_fst = _cap_table(fst_tsv, directory, max_rows, by="fst")
        # optional trailing arguments, each a "name=path" pair read by dashboard.R
        extra_args = []
        if igv is not None:
            _write_igv(directory / "igv.json", igv)
            extra_args.append(f"igv={directory / 'igv.json'}")
        if summary is not None:
            (directory / "summary.json").write_text(json.dumps(summary))
            extra_args.append(f"summary={directory / 'summary.json'}")
        result = _run(
            [
                _rscript(),
                "--vanilla",
                str(_DASHBOARD_SCRIPT),
                str(windows),
                str(snps),
                str(indels),
                str(fst),
                str(contigs_tsv),
                str(output),
                str(n_windows),
                str(n_snps),
                str(n_indels),
                str(n_fst),
                str(_DASHBOARD_SCRIPT.parent),
                *extra_args,
            ]
        )
    if result.returncode != 0:
        raise InputError(
            f"building the dashboard failed (the result tables were written; --no-plot skips the "
            f"figures and dashboard):\n{_stderr_tail(result)}"
        )
