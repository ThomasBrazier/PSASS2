"""Publication figures, drawn in R (ggplot2 and sgtr) from the window table."""

from __future__ import annotations

import logging
import shutil
import subprocess
import tempfile
from collections.abc import Mapping
from pathlib import Path

from .counts import InputError

log = logging.getLogger("pypsass")

R_PACKAGES = ("ggplot2", "patchwork", "sgtr", "circlize")
_SCRIPT = Path(__file__).parent / "R" / "figures.R"
_HELP = "see the README for installing them, or use --no-plot to skip the figures"
_STDERR_LINES = 20


def _rscript() -> str:
    path = shutil.which("Rscript")
    if path is None:
        raise InputError(f"Rscript not found: the figures need R and {_packages()}; {_HELP}")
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
    """Require R, the R packages and JPEG support, so a long run cannot end without figures."""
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
        raise InputError(f"missing for the figures: {', '.join(missing)}; {_HELP}")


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
        rows = [f"{name}\t{lo}\t{hi}" for name, (lo, hi) in bounds.items()]
        contigs_tsv.write_text("\n".join(["contig\tstart\tend", *rows]) + "\n")
        result = _run(
            [
                _rscript(),
                "--vanilla",
                str(_SCRIPT),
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
