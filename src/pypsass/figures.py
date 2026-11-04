"""Publication figures and the interactive dashboard, made in R from the result tables."""

from __future__ import annotations

import csv
import logging
import shutil
import subprocess
import tempfile
from collections.abc import Mapping
from pathlib import Path

from .counts import InputError

log = logging.getLogger("pypsass")

R_PACKAGES = ("ggplot2", "patchwork", "sgtr", "circlize", "plotly", "jsonlite")
DASHBOARD_MAX_ROWS = 200_000  # per SNP table
DASHBOARD_MAX_WINDOWS = 1_000_000  # above this, a page can exceed what browsers can load
_FIGURES_SCRIPT = Path(__file__).parent / "R" / "figures.R"
_DASHBOARD_SCRIPT = Path(__file__).parent / "R" / "dashboard.R"
_HELP = "see the README for installing them, or use --no-plot to skip the figures and dashboard"
_STDERR_LINES = 20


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
            ]
        )
    if result.returncode != 0:
        raise InputError(
            f"drawing the figures failed (the result tables were written; --no-plot skips the "
            f"figures):\n{_stderr_tail(result)}"
        )


def render_dashboard(
    windows_tsv: Path,
    snps_tsv: Path,
    fst_tsv: Path,
    bounds: Mapping[str, tuple[int, int]],
    output: Path,
    max_rows: int = DASHBOARD_MAX_ROWS,
    max_windows: int = DASHBOARD_MAX_WINDOWS,
) -> None:
    """Write the interactive dashboard, one HTML file holding its data and code."""
    log.info("building the dashboard")
    with tempfile.TemporaryDirectory() as tmp:
        contigs_tsv = Path(tmp) / "contigs.tsv"
        _write_contigs(contigs_tsv, bounds)
        result = _run(
            [
                _rscript(),
                "--vanilla",
                str(_DASHBOARD_SCRIPT),
                str(windows_tsv),
                str(snps_tsv),
                str(fst_tsv),
                str(contigs_tsv),
                str(output),
                str(max_rows),
                str(max_windows),
                str(_DASHBOARD_SCRIPT.parent),
            ]
        )
    if result.returncode != 0:
        raise InputError(
            f"building the dashboard failed (the result tables were written; --no-plot skips the "
            f"figures and dashboard):\n{_stderr_tail(result)}"
        )
    for notice in result.stdout.splitlines():
        log.warning("%s", notice)
