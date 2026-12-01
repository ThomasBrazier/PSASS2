"""Hypothesis-driven sex linkage: three segregation hypotheses compared across two haplotypes.

The pools are mapped separately to the two haplotype assemblies and ``pypsass`` is run on each.
``pypsass-hypotheses``, an optional step, then counts the pool-specific SNPs of both finished runs
under three hypotheses about the assembly that is the reference, and sets them side by side. The
result is for visual comparison: no system is called.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import tempfile
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .counts import InputError
from .figures import _run, _rscript, _stderr_tail, check_r

log = logging.getLogger("pypsass")

# hypothesis -> the pool the specific allele belongs to, and whether that allele is REF
HYPOTHESES = {
    "z": ("female", True),  # female ZW heterozygous, male ZZ homozygous REF
    "w": ("female", False),  # female ZW heterozygous, male ZZ homozygous ALT
    "x": ("male", True),  # female XX homozygous REF, male XY heterozygous
}
COUNT_COLUMNS = [f"{name}_snps" for name in HYPOTHESES]
WINDOW_COLUMNS = ["contig", "start", "end", *COUNT_COLUMNS]
WINDOWS_NAME = "hypothesis_windows.tsv"
WINDOW_SIZE = 10_000
STEP = 1_000
# what two runs must share to be compared
SHARED_SETTINGS = ("bands", "min_depth", "biallelic_snps")
_SCRIPT = Path(__file__).parent / "R" / "hypotheses.R"
_FIGURES_SCRIPT = Path(__file__).parent / "R" / "figures.R"


def hypothesis_sites(snps: pd.DataFrame) -> dict[str, dict[str, np.ndarray]]:
    """Sorted 1-based positions of the sites of each hypothesis, by contig.

    ``snps`` is the pool-specific SNP table (``contig``, ``pos``, ``pool``, ``ref``, ``allele``).
    A position counts once per hypothesis.
    """
    out = {}
    is_ref = snps["allele"] == snps["ref"]
    for name, (pool, ref) in HYPOTHESES.items():
        own = snps[(snps["pool"] == pool) & (is_ref == ref)]
        out[name] = {
            str(contig): np.unique(group["pos"].to_numpy(dtype=np.int64))
            for contig, group in own.groupby("contig", sort=False)
        }
    return out


def hypothesis_counts(
    snps: pd.DataFrame, bounds: Mapping[str, tuple[int, int]], window_size: int, step: int
) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """Sliding-window counts of each hypothesis, and each contig's bounds and totals.

    ``bounds`` are the analysed ``(start, end)`` of the contigs, 0-based half-open. Only windows
    with a count are returned, with 1-based inclusive ``start`` and ``end``.
    """
    sites = hypothesis_sites(snps)
    none = np.empty(0, dtype=np.int64)
    frames, contigs = [], []
    for contig, (lo, hi) in bounds.items():
        starts = np.arange(lo, hi, step)
        ends = np.minimum(starts + window_size, hi)
        counts, totals = {}, {}
        for name in HYPOTHESES:
            pos0 = sites[name].get(contig, none) - 1
            counts[f"{name}_snps"] = np.searchsorted(pos0, ends) - np.searchsorted(pos0, starts)
            totals[f"{name}_snps"] = len(pos0)
        contigs.append({"contig": contig, "start": int(lo), "end": int(hi), **totals})
        keep = np.any([c > 0 for c in counts.values()], axis=0)
        if keep.any():
            frames.append(
                pd.DataFrame(
                    {
                        "contig": contig,
                        "start": starts[keep] + 1,
                        "end": ends[keep],
                        **{column: c[keep] for column, c in counts.items()},
                    }
                )
            )
    windows = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=WINDOW_COLUMNS)
    return windows, contigs


# --- combining two runs ---


def read_run(directory: Path) -> dict[str, Any]:
    """The settings, contig bounds and pool-specific SNPs of a finished pypsass run."""
    paths = {
        name: directory / name
        for name in ("summary.json", "windows.tsv", "pool_specific_snps.tsv")
    }
    for path in paths.values():
        if not path.exists():
            raise InputError(f"file not found: {path} (not the output directory of a pypsass run?)")
    summary = json.loads(paths["summary.json"].read_text())
    text = {"contig": str, "ref": str, "allele": str}
    snps = pd.read_csv(paths["pool_specific_snps.tsv"], sep="\t", dtype=text, keep_default_na=False)
    if "ref" not in snps or "biallelic_snps" not in summary:
        raise InputError(f"{directory} was written by an older version of pypsass: run it again")
    windows = pd.read_csv(
        paths["windows.tsv"], sep="\t", usecols=["contig", "start", "end"], dtype={"contig": str},
        keep_default_na=False,
    )  # fmt: skip
    # the windows cover the analysed part of each contig, in the order of the BAM header
    extent = windows.groupby("contig", sort=False).agg({"start": "min", "end": "max"})
    return {
        "settings": {
            "bands": summary["segregation"]["bands"],
            "min_depth": summary["min_depth"],
            "biallelic_snps": summary["biallelic_snps"],
        },
        "bounds": {
            contig: (int(start) - 1, int(end))
            for contig, start, end in extent.itertuples(name=None)
        },
        "snps": snps,
    }


def contig_table(runs: Sequence[list[dict[str, Any]]]) -> pd.DataFrame:
    """SNPs and SNPs per Mb of each hypothesis, by assembly and contig."""
    rows = []
    for assembly, contigs in zip(("hap1", "hap2"), runs, strict=True):
        for contig in contigs:
            length = contig["end"] - contig["start"]
            for name in HYPOTHESES:
                snps = contig[f"{name}_snps"]
                rows.append(
                    (assembly, contig["contig"], length, name.upper(), snps, 1e6 * snps / length)
                )
    columns = ["assembly", "contig", "length", "hypothesis", "snps", "snps_per_mb"]
    return pd.DataFrame(rows, columns=columns)


def combine(
    hap1: Path,
    hap2: Path,
    output_dir: Path,
    window_size: int = WINDOW_SIZE,
    step: int = STEP,
    min_contig_length: int = 0,
    plot: bool = True,
) -> list[Path]:
    """Count the hypotheses in two runs and compare them; return the files written."""
    if not 1 <= step <= window_size:
        raise InputError("--step must be positive and not exceed --window-size")
    if plot:
        check_r()
    runs = [read_run(hap1), read_run(hap2)]
    first, second = (run["settings"] for run in runs)
    different = [key for key in SHARED_SETTINGS if first[key] != second[key]]
    if different:
        raise InputError(
            "the two runs cannot be compared, they differ in: "
            + ", ".join(f"{k} ({first[k]} / {second[k]})" for k in different)
        )
    contigs, windows = [], []
    for run in runs:
        bounds = {
            name: (lo, hi)
            for name, (lo, hi) in run["bounds"].items()
            if hi - lo >= min_contig_length
        }
        if not bounds:
            raise InputError(f"no contig of at least {min_contig_length} bp")
        counted, totals = hypothesis_counts(run["snps"], bounds, window_size, step)
        windows.append(counted)
        contigs.append(totals)

    output_dir.mkdir(parents=True, exist_ok=True)
    table = output_dir / "hypotheses_by_contig.tsv"
    contig_table(contigs).to_csv(table, sep="\t", index=False, float_format="%.6g")
    counts = output_dir / WINDOWS_NAME
    pd.concat(
        [w.assign(assembly=f"hap{i}") for i, w in enumerate(windows, start=1)], ignore_index=True
    )[["assembly", *WINDOW_COLUMNS]].to_csv(counts, sep="\t", index=False)
    written = [table, counts]
    if plot:
        written += _render(contigs, windows, window_size, step, output_dir / "hypotheses")
    return written


def _render(
    contigs: list[list[dict[str, Any]]],
    windows: list[pd.DataFrame],
    window_size: int,
    step: int,
    stem: Path,
) -> list[Path]:
    """The six-panel figure, drawn in R. Assemblies are numbered 1 and 2."""
    with tempfile.TemporaryDirectory() as tmp:
        windows_tsv, contigs_tsv = Path(tmp) / "windows.tsv", Path(tmp) / "contigs.tsv"
        pd.concat(
            [w.assign(assembly=i) for i, w in enumerate(windows, start=1)], ignore_index=True
        ).to_csv(windows_tsv, sep="\t", index=False)
        pd.DataFrame(
            [
                {"assembly": i, "contig": c["contig"], "start": c["start"], "end": c["end"]}
                for i, own in enumerate(contigs, start=1)
                for c in own
            ]
        ).to_csv(contigs_tsv, sep="\t", index=False)
        result = _run(
            [
                _rscript(), "--vanilla", str(_SCRIPT), str(_FIGURES_SCRIPT), str(windows_tsv),
                str(contigs_tsv), str(stem), str(window_size), str(step),
            ]
        )  # fmt: skip
    if result.returncode != 0:
        raise InputError(
            "drawing the figure failed (the tables were written; --no-plot skips the figure):\n"
            + _stderr_tail(result)
        )
    return [stem.with_name(stem.name + suffix) for suffix in (".jpeg", ".rds")]


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="pypsass-hypotheses",
        description="Hypothesis-driven sex linkage: compare the segregation hypotheses (Z, W, X) "
        "of two finished pypsass runs, one per haplotype assembly.",
    )
    p.add_argument("--hap1", type=Path, required=True, help="output directory of the Hap1 run")
    p.add_argument("--hap2", type=Path, required=True, help="output directory of the Hap2 run")
    p.add_argument("-o", "--output-dir", type=Path, default=Path("pypsass_hypotheses"))
    p.add_argument(
        "--window-size", type=int, default=WINDOW_SIZE, help="bp (default: %(default)s)"
    )
    p.add_argument(
        "--step",
        type=int,
        default=STEP,
        help="distance between window starts, bp (default: %(default)s)",
    )
    p.add_argument(
        "--min-contig-length",
        type=int,
        default=0,
        help="leave out shorter contigs, e.g. to show assembled chromosomes only "
        "(default: %(default)s, all contigs)",
    )
    p.add_argument("--no-plot", action="store_true", help="only write the tables (no R needed)")
    return p


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="pypsass: %(message)s", stream=sys.stderr)
    try:
        written = combine(
            args.hap1, args.hap2, args.output_dir, args.window_size, args.step,
            args.min_contig_length, not args.no_plot,
        )  # fmt: skip
    except InputError as exc:
        print(f"pypsass-hypotheses: error: {exc}", file=sys.stderr)
        return 1
    for path in written:
        print(f"pypsass: wrote {path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
