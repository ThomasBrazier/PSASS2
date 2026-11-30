"""Test the sex-linkage models on simulated sites (section 9 of modelling_sex_linked_sites.md).

    uv run python scripts/run_sex_model_simulations.py [--dest docs/simulation_results]
        [--replicates 3] [--processes 4] [--only depth_classes mismapping]

Sites come from the generative model (``pypsass.simulate.simulate_sites``): 20,000 of them per
replicate, the sex-linked ones in one stretch, read as windows of ``--window-sites`` consecutive
sites. The tables written to ``--dest`` are the ones ``scripts/make_sex_model_docs.py`` draws.

* ``null_windows.tsv``: window posteriors without any sex-linkage, to calibrate the threshold.
* ``grid.tsv``: pool size x depth, with and without the pool sizes given to the model.
* ``sweeps.tsv``: pi, rho, sequencing error and over-dispersion, one at a time.
* ``share.tsv``: window power against the share of gametologous sites in a window.
* ``roc.tsv`` and ``calibration.tsv``: site ROC / precision-recall and reliability curves.
* ``depth_classes.tsv``: the depth model on window depths drawn directly.
* ``mismapping.tsv``: the whole pipeline on a sex-limited contig with mismapped reads.

``--only`` recomputes the named tables only.
"""

from __future__ import annotations

import argparse
import logging
import tempfile
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import (
    average_precision_score,
    precision_recall_curve,
    roc_auc_score,
    roc_curve,
)

from pypsass.analysis import Params, run_analysis
from pypsass.depthmodel import DEPTH_CLASSES, depth_posteriors, fit_depth, log_depth
from pypsass.sexmodel import (
    SUBTYPES,
    FitOptions,
    PoolModel,
    calibrate,
    fit_all,
    posterior_settings,
    select_model,
    site_posteriors,
    type_posteriors,
)
from pypsass.simulate import (
    GenomeDesign,
    SiteDesign,
    draw_depth,
    pool_chromosomes,
    population_frequencies,
    read_counts,
    simulate_genome,
    simulate_sites,
)

THRESHOLDS = (0.5, 0.8)  # the default of pypsass, and the one of the method document
TABLES = ("null_windows", "grid", "sweeps", "share", "curves", "depth_classes", "mismapping")
DEPTH_BACKGROUND, DEPTH_WINDOWS = 5000, 200  # autosomal windows, windows of each scenario
# spread (sd of ln depth) of the autosomal background: tight, and wider as in real genomes
BACKGROUND_SD = (0.1, 0.16)
WINDOW_SITES = 50


def analyse(counts: np.ndarray, design: SiteDesign, known: bool, options: FitOptions):
    """Calibrate, fit and select as pypsass does; return the fits and the site posteriors."""
    pools = PoolModel(design.size_female, design.size_male) if known else PoolModel()
    pools, options, info = calibrate(counts, pools, options)
    fits = fit_all(counts, pools, options, ("m0", "xy", "zw", "both"))
    selected = select_model(fits, "auto")
    settings = posterior_settings(fits, "auto", selected)
    return fits, selected, info, site_posteriors(counts, settings, pools), settings, pools


def window_posterior(log_b: np.ndarray, size: int) -> np.ndarray:
    """(n_windows, 3) geometric-mean posteriors of windows of ``size`` consecutive sites."""
    k = len(log_b) // size
    return type_posteriors(log_b[: k * size].reshape(k, size, 3).mean(axis=1), ("xy", "zw"))


def one_run(job: tuple[str, SiteDesign, bool, int, bool]) -> dict:
    """One replicate of one design: parameter estimates, model choice and detection."""
    label, design, known, replicate, estimate_error = job
    logging.getLogger("pypsass").setLevel(logging.ERROR)
    counts, truth = simulate_sites(design, np.random.default_rng(1000 + replicate))
    options = FitOptions(estimate_error=estimate_error)
    fits, selected, info, sites, _, _ = analyse(counts, design, known, options)
    xy = (truth >= 1) & (truth <= 4)
    row = {
        "label": label,
        "pool_sizes": "known" if known else "unknown",
        "replicate": replicate,
        **asdict(design),
        "estimate_error": estimate_error,
        "n_kept": len(counts),
        "true_pi_xy": xy.mean(),
        "selected": selected,
        "fit_pi_xy": fits["xy"].pi["xy"],
        "fit_rho": fits["xy"].rho["xy"],
        "error_fit": fits["xy"].error,
        "total_overdispersion": info["total_overdispersion"],
        "effective_pool_size": info["effective_pool_size"],
        "delta_bic_xy": fits["xy"].bic - fits["m0"].bic,
        "delta_bic_zw": fits["zw"].bic - fits["m0"].bic,
    }
    if 0 < xy.sum() < len(xy):
        score = sites.log_b[:, 1] - sites.log_b[:, 0]
        row["site_auc"] = roc_auc_score(xy, score)
        row["site_average_precision"] = average_precision_score(xy, score)
    post = window_posterior(sites.log_b, WINDOW_SITES)
    k = len(post)
    share = xy[: k * WINDOW_SITES].reshape(k, WINDOW_SITES).mean(axis=1)
    linked, free = share > 0.9, share == 0
    for t in THRESHOLDS:
        row[f"window_power_{t}"] = (post[linked, 1] >= t).mean() if linked.any() else np.nan
        row[f"window_false_xy_{t}"] = (post[free, 1] >= t).mean() if free.any() else np.nan
        row[f"window_false_zw_{t}"] = (post[free, 2] >= t).mean() if free.any() else np.nan
    row["window_post_linked"] = np.median(post[linked, 1]) if linked.any() else np.nan
    row["window_post_free"] = np.median(post[free, 1]) if free.any() else np.nan
    return row


def null_windows(job: tuple[int, float, int, int]) -> dict:
    """Quantiles of max(P_XY, P_ZW) over windows without any sex-linked site."""
    size, depth, window_sites, replicate = job
    logging.getLogger("pypsass").setLevel(logging.ERROR)
    design = SiteDesign(40_000, size, size, depth, pi_xy=0.0)
    counts, _ = simulate_sites(design, np.random.default_rng(2000 + replicate))
    *_, sites, _, _ = analyse(counts, design, True, FitOptions())
    top = window_posterior(sites.log_b, window_sites)[:, 1:].max(axis=1)
    return {
        "pool_size": size, "depth": depth, "window_sites": window_sites, "n_windows": len(top),
        "median": np.median(top), "q99": np.quantile(top, 0.99), "q999": np.quantile(top, 0.999),
        "max": top.max(), "above_0.5": (top >= 0.5).mean(), "above_0.8": (top >= 0.8).mean(),
    }  # fmt: skip


def mixed_windows(
    rng: np.random.Generator, design: SiteDesign, share: float, n_windows: int, size: int
) -> np.ndarray:
    """Counts of windows of ``size`` sites, a ``share`` of which are XY gametologous."""
    n = n_windows * size
    gametologous = (np.arange(n) % size) < round(share * size)
    within = np.array([design.rho, design.rho, 1 - design.rho, 1 - design.rho]) / 2
    subtype = np.where(gametologous, rng.choice([1, 2, 3, 4], n, p=within), SUBTYPES.index("A"))
    f = population_frequencies(rng, n, design.size_female + design.size_male)
    xf, xm = pool_chromosomes(rng, subtype, f, design.size_female, design.size_male)
    nf, nm = draw_depth(rng, n, design.depth), draw_depth(rng, n, design.depth)
    kf = read_counts(rng, xf, nf, design.error, design.phi0)
    km = read_counts(rng, xm, nm, design.error, design.phi0)
    return np.column_stack([kf, nf, km, nm])


def share_run(job: tuple[int, float, float, int]) -> list[dict]:
    """Window posteriors against the share of gametologous sites, parameters fitted on a genome."""
    size, depth, share, replicate = job
    logging.getLogger("pypsass").setLevel(logging.ERROR)
    design = SiteDesign(20_000, size, size, depth, pi_xy=0.05)
    rng = np.random.default_rng(3000 + replicate)
    counts, _ = simulate_sites(design, rng)
    *_, settings, pools = analyse(counts, design, True, FitOptions())
    windows = mixed_windows(rng, design, share, 400, WINDOW_SITES)
    # sites without reads or minor allele cannot enter the model
    nf, nm = windows[:, 1], windows[:, 3]
    minor = np.minimum(windows[:, 0] + windows[:, 2], nf + nm - windows[:, 0] - windows[:, 2])
    keep = (nf >= 10) & (nm >= 10) & (minor >= 2)
    sites = site_posteriors(windows[keep], settings, pools)
    window = np.repeat(np.arange(400), WINDOW_SITES)[keep]
    number = np.bincount(window, minlength=400)
    mean = np.column_stack(
        [np.bincount(window, sites.log_b[:, t], minlength=400) / number for t in range(3)]
    )
    post = type_posteriors(mean, ("xy", "zw"))[:, 1]
    return [{
        "pool_size": size, "depth": depth, "share": share, "replicate": replicate,
        "median_post_xy": np.median(post),
        **{f"power_{t}": (post >= t).mean() for t in THRESHOLDS},
    }]  # fmt: skip


def curves() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Site ROC / precision-recall and reliability of the prior-weighted posteriors."""
    roc_rows, calibration_rows = [], []
    for size, depth in ((10, 20), (20, 50), (50, 100)):
        design = SiteDesign(60_000, size, size, depth, pi_xy=0.05)
        counts, truth = simulate_sites(design, np.random.default_rng(7))
        *_, sites, _, _ = analyse(counts, design, True, FitOptions())
        xy = (truth >= 1) & (truth <= 4)
        label = f"N={size}, depth {depth}"
        score = sites.log_b[:, 1] - sites.log_b[:, 0]
        fpr, tpr, _ = roc_curve(xy, score)
        precision, recall, _ = precision_recall_curve(xy, score)
        for kind, x, y in (("roc", fpr, tpr), ("pr", recall, precision)):
            keep = np.unique(np.linspace(0, len(x) - 1, 200).astype(int))
            roc_rows += [
                {"design": label, "curve": kind, "x": a, "y": b}
                for a, b in zip(x[keep], y[keep], strict=True)
            ]
        probability = np.nan_to_num(sites.prior[:, 1])
        bins = np.minimum((probability * 10).astype(int), 9)
        for b in range(10):
            here = bins == b
            if here.any():
                calibration_rows.append(
                    {"design": label, "predicted": probability[here].mean(),
                     "observed": xy[here].mean(), "n_sites": int(here.sum())}
                )  # fmt: skip
    return pd.DataFrame(roc_rows), pd.DataFrame(calibration_rows)


# --- the depth model alone ---


def depth_scenarios(rng: np.random.Generator, n: int) -> list[tuple[dict, np.ndarray]]:
    """Description and (n, 2) female and male relative depths of each scenario."""

    def noisy(mean: np.ndarray | tuple[float, float], sd: float) -> np.ndarray:
        return np.broadcast_to(mean, (n, 2)) * rng.lognormal(0, sd, (n, 2))

    def row(kind: str, copy=np.nan, leakage=np.nan, noise=np.nan) -> dict:
        return {"kind": kind, "copy": copy, "leakage": leakage, "noise": noise}

    out = [(row("null autosomal", noise=s), noisy((1, 1), s)) for s in (0.1, 0.2, 0.4)]
    # nulls that can reach the sex-limited regions: filtered repeats lose depth in both pools
    level = rng.uniform(0.1, 0.4, (n, 1))
    out.append((row("null both reduced", noise=0.3), noisy(np.hstack([level, level]), 0.3)))
    drop = level * rng.uniform(0.3, 1.0, (n, 1))
    out.append((row("null female lower", noise=0.3), noisy(np.hstack([drop, level]), 0.3)))
    out.append((row("null male lower", noise=0.3), noisy(np.hstack([level, drop]), 0.3)))
    out.append((row("X hemizygous", noise=0.1), noisy((1, 0.5), 0.1)))
    out.append((row("Z hemizygous", noise=0.1), noisy((0.5, 1), 0.1)))
    for copy in (0.1, 0.2, 0.25, 0.5, 1.0, 2.0):
        for leakage in (0.0, 0.02, 0.05, 0.1, 0.15):
            for kind, pair in (("male limited", (leakage, copy)),
                               ("female limited", (copy, leakage))):  # fmt: skip
                out.append((row(kind, copy, leakage, 0.1), noisy(pair, 0.1)))
    return out


def depth_classes_run(replicate: int) -> list[dict]:
    """Share of the windows of each scenario in each depth class.

    Each scenario is fitted on its own, with the same autosomal background.
    """
    rows = []
    for sd in BACKGROUND_SD:
        rng = np.random.default_rng(3000 + replicate)
        background = rng.lognormal(0, sd, (DEPTH_BACKGROUND, 2))
        for description, depths in depth_scenarios(rng, DEPTH_WINDOWS):
            y = log_depth(np.vstack([background, depths]))
            mixture = fit_depth(y)
            best = np.argmax(depth_posteriors(y, mixture), axis=1)
            scenario, normal = best[DEPTH_BACKGROUND:], best[:DEPTH_BACKGROUND]
            for c, name in enumerate(DEPTH_CLASSES):
                rows.append(
                    {
                        "background_sd": sd, **description, "replicate": replicate, "class": name,
                        "share": (scenario == c).mean(), "background_share": (normal == c).mean(),
                        "kappa": mixture.kappa,
                    }  # fmt: skip
                )
    return rows


# --- a sex-limited contig with mismapped reads, through the whole pipeline ---


def mismapping_run(job: tuple[float, int, int, float, int]) -> list[dict]:
    """Share of the windows of the sex-limited contig with each ``sex_call``."""
    mismap, mapq, min_mapq, copy, replicate = job
    logging.disable(logging.WARNING)
    design = GenomeDesign(
        autosome_length=300_000, snp_spacing=400, limited_length=100_000, limited_copy=copy,
        mismap=mismap, mismap_mapq=mapq, seed=1 + replicate,
    )  # fmt: skip
    params = Params(window_size=20_000, output_resolution=10_000, pool_size_female=20,
                    pool_size_male=20, min_map_quality=min_mapq)  # fmt: skip
    with tempfile.TemporaryDirectory() as tmp:
        genome = simulate_genome(Path(tmp) / "genome", design)
        out = run_analysis(genome.vcf, "F", "M", genome.female_bam, genome.male_bam,
                           Path(tmp) / "out", params, plot=False, progress=False)  # fmt: skip
        windows = pd.read_csv(out.windows, sep="\t")
    limited = windows[windows["contig"] == "chrB"]
    base = {
        "mismap": mismap, "mismap_mapq": mapq, "min_map_quality": min_mapq, "copy": copy,
        "replicate": replicate, "n_windows": len(limited),
        "rel_depth_female": limited["rel_depth_female"].median(),
        "rel_depth_male": limited["rel_depth_male"].median(),
    }  # fmt: skip
    shares = limited["sex_call"].value_counts(normalize=True)
    return [{**base, "sex_call": call, "share": share} for call, share in shares.items()]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--dest", type=Path, default=Path("docs/simulation_results"))
    parser.add_argument("--replicates", type=int, default=3)
    parser.add_argument("--processes", type=int, default=4)
    parser.add_argument("--only", nargs="+", choices=TABLES, default=TABLES)
    args = parser.parse_args()
    args.dest.mkdir(parents=True, exist_ok=True)
    replicates = range(args.replicates)
    base = SiteDesign(pi_xy=0.05)

    grid = [
        ("grid", replace(base, size_female=n, size_male=n, depth=d), known, r, False)
        for n in (5, 10, 20, 50)
        for d in (10, 20, 50, 100)
        for known in (True, False)
        for r in replicates
    ]
    designs = [("pi_xy", replace(base, pi_xy=v), False) for v in (0.0, 0.001, 0.01, 0.05)]
    designs += [("rho", replace(base, rho=v), False) for v in (0.1, 0.5, 0.9)]
    designs += [
        ("error", replace(base, error=v), est) for v in (0.001, 0.01) for est in (False, True)
    ]
    designs += [("phi0", replace(base, phi0=v), False) for v in (0.0, 0.02)]
    designs += [("null phi0", replace(base, phi0=v, pi_xy=0.0), False) for v in (0.0, 0.02)]
    designs += [
        ("interspersed", replace(base, pi_xy=v, clustered=False), False) for v in (0.05, 0.3)
    ]
    designs += [("clustered", replace(base, pi_xy=0.3), False)]
    sweeps = [
        (label, design, known, r, estimate)
        for label, design, estimate in designs
        for known in (True, False)
        for r in replicates
    ]
    nulls = [
        (n, d, w, r)
        for n, d in ((5, 50), (10, 20), (20, 50), (50, 100))
        for w in (5, 10, 25, 50, 200)
        for r in range(1)
    ]
    shares = [
        (n, d, s, r)
        for n, d in ((10, 20), (20, 50), (50, 100))
        for s in (0.1, 0.3, 0.5, 0.8, 1.0)
        for r in replicates
    ]

    mismapping = [
        (m, q, f, c, r)
        for m, q in ((0.0, 0), (0.05, 0), (0.12, 0), (0.3, 0), (0.05, 60), (0.12, 60), (0.3, 60))
        for f in (0, 20)
        for c in (0.1, 0.25, 0.5, 1.0)
        for r in replicates
    ]

    with ProcessPoolExecutor(args.processes) as pool:
        for name, function, jobs in (
            ("null_windows", null_windows, nulls),
            ("grid", one_run, grid),
            ("sweeps", one_run, sweeps),
            ("share", share_run, shares),
            ("depth_classes", depth_classes_run, list(replicates)),
            ("mismapping", mismapping_run, mismapping),
        ):
            if name not in args.only:
                continue
            print(f"{name}: {len(jobs)} runs", flush=True)
            rows = list(pool.map(function, jobs))
            if name in ("share", "depth_classes", "mismapping"):
                rows = [row for part in rows for row in part]
            pd.DataFrame(rows).to_csv(
                args.dest / f"{name}.tsv", sep="\t", index=False, float_format="%.6g", na_rep="NA"
            )
    if "curves" in args.only:
        roc, calibration = curves()
        roc.to_csv(args.dest / "roc.tsv", sep="\t", index=False, float_format="%.5g")
        calibration.to_csv(
            args.dest / "calibration.tsv", sep="\t", index=False, float_format="%.5g"
        )
    print(f"wrote {args.dest}")


if __name__ == "__main__":
    main()
