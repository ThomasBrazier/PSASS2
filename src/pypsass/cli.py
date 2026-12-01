"""Command line interface: ``pypsass`` runs the whole analysis in one step."""

from __future__ import annotations

import argparse
import logging
import sys
from collections.abc import Sequence
from pathlib import Path

from . import __version__
from .analysis import Params, run_analysis
from .counts import InputError
from .view import DEFAULT_PORT, serve

D = Params()


def frequency_range(text: str) -> float | tuple[float, float]:
    """``W`` (a width around --freq-het/--freq-hom) or ``MIN,MAX`` (the frequencies themselves)."""
    try:
        values = tuple(float(v) for v in text.split(","))
    except ValueError:
        values = ()
    if len(values) not in (1, 2):
        raise argparse.ArgumentTypeError(f"expected a number or MIN,MAX, got {text!r}")
    return values[0] if len(values) == 1 else values


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="pypsass",
        description="Pooled sequencing analysis for sex signal: allele statistics from a VCF, "
        "read depth from the BAM files, window summaries, figures and an interactive dashboard.",
    )
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    g = p.add_argument_group("inputs")
    g.add_argument("--vcf", type=Path, required=True, help="VCF with an AD field")
    g.add_argument("--female-sample", required=True, help="female pool sample name in the VCF")
    g.add_argument("--male-sample", required=True, help="male pool sample name in the VCF")
    g.add_argument("--female-bam", type=Path, required=True, help="sorted, indexed BAM")
    g.add_argument("--male-bam", type=Path, required=True, help="sorted, indexed BAM")
    g.add_argument(
        "--region",
        help="restrict to chr or chr:start-end (1-based); {chr}:start-end if chr contains ':'",
    )
    g.add_argument(
        "--mask",
        type=Path,
        help="BED file (0-based, half-open) of regions to exclude from the VCF and BAM analysis",
    )

    o = p.add_argument_group("output")
    o.add_argument("-o", "--output-dir", type=Path, default=Path("pypsass_out"))
    o.add_argument(
        "--no-plot", action="store_true", help="skip the figures and dashboard (no R needed)"
    )
    o.add_argument(
        "--no-progress", action="store_true", help="do not show the progress of the analysis"
    )
    o.add_argument(
        "--figure-contigs",
        type=int,
        default=D.figure_contigs,
        help="number of contigs with their own figure, those with the most pool-specific SNPs "
        "in a window (default: %(default)s; 0 for none)",
    )

    o.add_argument(
        "--view",
        nargs="?",
        type=int,
        const=DEFAULT_PORT,
        metavar="PORT",
        help="once done, serve the dashboard with the run's BAM and VCF files, as pypsass-view "
        "does (default port: %(const)s)",
    )

    a = p.add_argument_group("analysis")
    a.add_argument(
        "-t",
        "--threads",
        type=int,
        default=1,
        help="number of processes analysing chunks of the contigs in parallel; each also uses a "
        "thread to decompress the BAM files (default: %(default)s)",
    )
    a.add_argument(
        "--biallelic-snps",
        action="store_true",
        help="keep only SNPs with exactly one ALT allele (drop multiallelic sites)",
    )
    a.add_argument("--min-depth", type=int, default=D.min_depth)
    a.add_argument(
        "--indel-size-weight",
        choices=("off", "on"),
        default=D.indel_size_weight,
        help="on: a pool-specific indel counts as many sites as its size in bp "
        "(default: %(default)s, one site per indel)",
    )
    a.add_argument("--window-size", type=int, default=D.window_size)
    a.add_argument("--output-resolution", type=int, default=D.output_resolution)
    a.add_argument("--freq-het", type=float, default=D.freq_het)
    a.add_argument("--range-het", type=frequency_range, default=D.range_het)
    a.add_argument("--freq-hom", type=float, default=D.freq_hom)
    a.add_argument("--range-hom", type=frequency_range, default=D.range_hom)
    a.add_argument("--min-fst", type=float, default=D.min_fst)
    a.add_argument(
        "--min-map-quality",
        type=int,
        default=D.min_map_quality,
        help="minimum mapping quality of the reads counted in depth (default: %(default)s); "
        "mapq and multimapping columns use all reads",
    )
    a.add_argument(
        "--sfs-samples",
        type=int,
        default=D.sfs_samples,
        help="number of reads each site is projected to for the folded site frequency spectrum "
        "of the dashboard's Summary sheet; sites with fewer reads in a pool are skipped "
        "(default: %(default)s)",
    )

    s = p.add_argument_group(
        "pool-model SFS", "maximum-likelihood spectrum of each pool whose size is given"
    )
    s.add_argument("--pool-size-female", type=int, help="number of diploid individuals")
    s.add_argument("--pool-size-male", type=int, help="number of diploid individuals")
    s.add_argument(
        "--min-alternate-count",
        type=int,
        default=D.min_alternate_count,
        help="value given to FreeBayes: reads an allele needs to be detected "
        "(default: %(default)s)",
    )
    s.add_argument(
        "--min-alternate-fraction",
        type=float,
        default=D.min_alternate_fraction,
        help="value given to FreeBayes: fraction of reads an allele needs to be detected "
        "(default: %(default)s)",
    )
    s.add_argument(
        "--sequencing-error",
        type=float,
        default=D.sequencing_error,
        help="probability that a read shows the other allele (default: %(default)s)",
    )

    m = p.add_argument_group(
        "sex-linkage model",
        "posterior probabilities of XY and ZW linkage from allele frequencies, depth and both "
        "(uses --pool-size-female, --pool-size-male and --sequencing-error)",
    )
    m.add_argument(
        "--sex-model",
        choices=("off", "auto", "xy", "zw", "both"),
        default=D.sex_model,
        help="auto fits no sex chromosome, XY, ZW and both, and selects by BIC "
        "(default: %(default)s)",
    )
    m.add_argument(
        "--sex-likelihood",
        choices=("auto", "betabinomial", "exact"),
        default=D.sex_likelihood,
        help="exact sums over the chromosomes in each pool, betabinomial approximates it; auto "
        "is exact up to 200 individuals per pool (default: %(default)s)",
    )
    m.add_argument(
        "--overdispersion",
        type=lambda text: None if text == "estimate" else float(text),
        default=D.overdispersion,
        help="over-dispersion of the read counts beyond pool sampling, a number or 'estimate' "
        "from the pool frequency differences (default: estimate)",
    )
    m.add_argument(
        "--estimate-error",
        action="store_true",
        help="fit the sequencing error, starting from --sequencing-error (experimental: biased "
        "upwards in simulations)",
    )
    m.add_argument(
        "--min-minor-reads",
        type=int,
        default=D.min_minor_reads,
        help="reads of the minor allele over both pools for a site to enter the model "
        "(default: %(default)s)",
    )
    m.add_argument(
        "--min-model-sites",
        type=int,
        default=D.min_model_sites,
        help="sites a window needs for a frequency posterior (default: %(default)s)",
    )
    m.add_argument(
        "--posterior-threshold",
        type=float,
        default=D.posterior_threshold,
        help="posterior above which a window is called (default: %(default)s)",
    )
    m.add_argument(
        "--bootstrap",
        type=int,
        default=D.bootstrap,
        help="parametric bootstrap replicates under the null model, to calibrate delta BIC and "
        "the highest window Bayes factor (default: %(default)s)",
    )
    m.add_argument(
        "--sex-min-block",
        type=int,
        default=D.sex_min_block,
        help="bp that consecutive windows of one signal must span to count when inferring the "
        "sex system (default: twice --window-size)",
    )
    return p


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="pypsass: %(message)s", stream=sys.stderr)
    try:
        params = Params(
            min_depth=args.min_depth,
            indel_size_weight=args.indel_size_weight,
            window_size=args.window_size,
            output_resolution=args.output_resolution,
            freq_het=args.freq_het,
            range_het=args.range_het,
            freq_hom=args.freq_hom,
            range_hom=args.range_hom,
            min_fst=args.min_fst,
            min_map_quality=args.min_map_quality,
            figure_contigs=args.figure_contigs,
            sfs_samples=args.sfs_samples,
            pool_size_female=args.pool_size_female,
            pool_size_male=args.pool_size_male,
            min_alternate_count=args.min_alternate_count,
            min_alternate_fraction=args.min_alternate_fraction,
            sequencing_error=args.sequencing_error,
            sex_model=args.sex_model,
            sex_likelihood=args.sex_likelihood,
            overdispersion=args.overdispersion,
            estimate_error=args.estimate_error,
            min_minor_reads=args.min_minor_reads,
            min_model_sites=args.min_model_sites,
            posterior_threshold=args.posterior_threshold,
            bootstrap=args.bootstrap,
            sex_min_block=args.sex_min_block,
        )
        out = run_analysis(
            args.vcf,
            args.female_sample,
            args.male_sample,
            args.female_bam,
            args.male_bam,
            args.output_dir,
            params,
            region=args.region,
            plot=not args.no_plot,
            biallelic_snps=args.biallelic_snps,
            mask=args.mask,
            threads=args.threads,
            progress=not args.no_progress,
        )
    except InputError as exc:
        print(f"pypsass: error: {exc}", file=sys.stderr)
        return 1
    for path in (out.windows, out.snps, out.indels, out.fst_sites, out.qc, out.summary, out.sfs, out.sex_sites, out.figures, out.dashboard):
        if path is not None:
            print(f"pypsass: wrote {path}", file=sys.stderr)
    if out.dashboard is not None and args.view is not None:
        return serve(args.output_dir, port=args.view)
    if out.dashboard is not None:
        print(f"pypsass: to see the reads in the dashboard: pypsass-view {args.output_dir}",
              file=sys.stderr)  # fmt: skip
    return 0


if __name__ == "__main__":
    sys.exit(main())
