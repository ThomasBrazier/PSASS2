"""Run the sex-linkage models on the windows and sites of a whole analysis."""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
import pandas as pd

from .depthmodel import (
    DEPTH_CLASSES,
    depth_posteriors,
    fit_depth,
    joint_posteriors,
    log_depth,
    sex_calls,
    system_probability,
)
from .sexmodel import (
    SUBTYPES,
    TYPES,
    FitOptions,
    ModelSites,
    PoolModel,
    Posteriors,
    SitePosteriors,
    calibrate,
    fit_all,
    models_for,
    posterior_settings,
    select_model,
    simulate_null,
    site_posteriors,
    thin_sites,
    window_posteriors,
)

log = logging.getLogger("pypsass")

SEX_TEXT_COLUMNS = ["depth_class", "sex_call"]  # the only non-numeric window columns
POSTERIOR_COLUMNS = [
    "post_freq_xy", "post_freq_zw", "post_depth_xy", "post_depth_zw",
    "post_joint_xy", "post_joint_zw",
]  # fmt: skip
MIN_DEPTH_WINDOWS = 10  # non-overlapping windows needed to fit the depth mixture


@dataclass(frozen=True)
class SexOptions:
    mode: str = "auto"  # auto, xy, zw or both
    pools: PoolModel = PoolModel()
    fit: FitOptions = FitOptions()
    min_sites: int = 5
    threshold: float = 0.5
    bootstrap: int = 0
    window_size: int = 100_000
    output_resolution: int = 10_000


@dataclass
class SexResult:
    windows: pd.DataFrame  # the input windows with the model columns added
    sites: pd.DataFrame
    summary: dict[str, Any]


def _concatenate(sites: list[ModelSites]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Contig code, position and (kf, nf, km, nm) of all sites."""
    contig = np.concatenate([np.full(len(s), i) for i, s in enumerate(sites)])
    pos = np.concatenate([s.pos for s in sites])
    counts = np.concatenate([s.counts() for s in sites])
    return contig.astype(np.int64), pos.astype(np.int64), counts


def _non_overlapping(windows: pd.DataFrame, window_size: int, resolution: int) -> np.ndarray:
    """Every k-th window of each contig, k being the windows covering one window size."""
    step = math.ceil(window_size / resolution)
    return windows.groupby("contig", sort=False).cumcount().to_numpy() % step == 0


def _windows_posteriors(
    windows: pd.DataFrame,
    sites: list[ModelSites],
    posteriors: SitePosteriors,
    settings: Posteriors,
    options: SexOptions,
) -> pd.DataFrame:
    """The frequency-model window columns, in the order of ``windows``."""
    offsets = np.concatenate([[0], np.cumsum([len(s) for s in sites])])
    by_contig = {s.contig: i for i, s in enumerate(sites)}
    columns: dict[str, np.ndarray] = {}
    names = windows["contig"].to_numpy()
    for contig in pd.unique(names):
        here = np.flatnonzero(names == contig)
        i = by_contig.get(contig)
        own = slice(0, 0) if i is None else slice(offsets[i], offsets[i + 1])
        values = window_posteriors(
            windows["start"].to_numpy()[here],
            windows["end"].to_numpy()[here],
            windows["n_callable_both"].to_numpy(dtype=float)[here],
            np.empty(0, dtype=np.int64) if i is None else sites[i].pos,
            _slice_posteriors(posteriors, own),
            settings,
            options.pools,
            options.min_sites,
        )
        for name, value in values.items():
            if name not in columns:
                columns[name] = np.zeros(len(windows), dtype=value.dtype)
            columns[name][here] = value
    return pd.DataFrame(columns, index=windows.index)


def _slice_posteriors(p: SitePosteriors, own: slice) -> SitePosteriors:
    return SitePosteriors(
        p.log_b[own],
        p.prior_free[own],
        p.prior[own],
        p.f_auto[own],
        p.best[own],
        {s: (a[own], b[own]) for s, (a, b) in p.copies.items()},
    )


def _mean_log_likelihoods(
    windows: pd.DataFrame, sites: list[ModelSites], posteriors: SitePosteriors, min_sites: int
) -> np.ndarray:
    """(n, 3) mean site log likelihood of each window and type, NaN below ``min_sites``."""
    out = np.full((len(windows), 3), np.nan)
    names = windows["contig"].to_numpy()
    offset = 0
    for s in sites:
        own = slice(offset, offset + len(s))
        offset += len(s)
        here = np.flatnonzero(names == s.contig)
        i = np.searchsorted(s.pos, windows["start"].to_numpy()[here], "left")
        j = np.searchsorted(s.pos, windows["end"].to_numpy()[here], "right")
        total = np.vstack([np.zeros(3), np.cumsum(posteriors.log_b[own], axis=0)])
        enough = (j - i) >= max(min_sites, 1)
        out[here[enough]] = (total[j[enough]] - total[i[enough]]) / (j - i)[enough, None]
    return out


def _site_table(
    sites: list[ModelSites], posteriors: SitePosteriors, settings: Posteriors
) -> pd.DataFrame:
    def column(name: str) -> np.ndarray:
        return np.concatenate([getattr(s, name) for s in sites])

    table = {
        "contig": np.concatenate([np.full(len(s), s.contig, dtype=object) for s in sites]),
        "pos": column("pos"),
        "allele_a": column("allele_a"),
        "allele_b": column("allele_b"),
        "k_female": column("kf"),
        "n_female": column("nf"),
        "k_male": column("km"),
        "n_male": column("nm"),
        "f_auto": posteriors.f_auto,
        "post_auto": posteriors.prior_free[:, 0],
        "post_xy": posteriors.prior_free[:, 1],
        "post_zw": posteriors.prior_free[:, 2],
        "prior_post_auto": posteriors.prior[:, 0],
        "prior_post_xy": posteriors.prior[:, 1],
        "prior_post_zw": posteriors.prior[:, 2],
        "best_subtype": np.array(SUBTYPES, dtype=object)[posteriors.best],
    }
    for system, (shared, limited) in (("xy", ("f_x", "f_y")), ("zw", ("f_z", "f_w"))):
        if system in settings.systems:
            table[shared], table[limited] = posteriors.copies[system]
    return pd.DataFrame(table)


def _bootstrap(
    counts: np.ndarray,
    fits: dict,
    windows: pd.DataFrame,
    sites: list[ModelSites],
    settings: Posteriors,
    options: SexOptions,
    raw: SexOptions,
    observed_bf: dict[str, float],
) -> dict[str, Any]:
    """Distribution of delta BIC and of the maximum window log10 BF under the null model."""
    rng = np.random.default_rng(1)
    names = [name for name in fits if name != "m0"]
    delta: dict[str, list[float]] = {name: [] for name in names}
    top: dict[str, list[float]] = {s: [] for s in settings.systems}
    for replicate in range(options.bootstrap):
        log.info("sex model: bootstrap replicate %d of %d", replicate + 1, options.bootstrap)
        drawn = simulate_null(counts, fits["m0"], options.pools, rng)
        pools, fit_options, _ = calibrate(drawn, raw.pools, raw.fit)
        refits = fit_all(drawn, pools, fit_options, ("m0", *names))
        for name in names:
            delta[name].append(refits[name].bic - refits["m0"].bic)
        null = site_posteriors(drawn, settings, options.pools)
        mean = _mean_log_likelihoods(windows, sites, null, options.min_sites)
        for s in settings.systems:
            bf = (mean[:, TYPES.index(s)] - mean[:, 0]) / np.log(10)
            top[s].append(float(np.nanmax(bf)) if np.isfinite(bf).any() else np.nan)

    def p_value(null: list[float], observed: float, lower: bool) -> float:
        values = np.array(null)
        extreme = values <= observed if lower else values >= observed
        return float((1 + extreme.sum()) / (1 + len(values)))

    out: dict[str, Any] = {"replicates": options.bootstrap}
    out["delta_bic"] = {
        name: {
            "null": values,
            "p_value": p_value(values, fits[name].bic - fits["m0"].bic, lower=True),
        }
        for name, values in delta.items()
    }
    out["max_window_log10_bf"] = {
        s: {
            "threshold_95": float(np.nanquantile(values, 0.95)),
            "observed": observed_bf[s],
            "p_value": p_value(values, observed_bf[s], lower=False),
        }
        for s, values in top.items()
        if np.isfinite(values).any()
    }
    return out


def _frequency_model(
    windows: pd.DataFrame, sites: list[ModelSites], options: SexOptions
) -> tuple[pd.DataFrame, pd.DataFrame, np.ndarray, dict[str, Any], Posteriors]:
    """Fit, choose and apply the frequency model."""
    contig, pos, counts = _concatenate(sites)
    raw = options
    pools, fit_options, calibration = calibrate(counts, options.pools, options.fit)
    options = replace(options, pools=pools, fit=fit_options)
    if calibration["effective_pool_size"] is not None:
        log.info(
            "sex model: no pool size, effective size of %.0f individuals estimated per pool",
            calibration["effective_pool_size"],
        )
    models = models_for(options.mode)
    log.info("sex model: fitting %d models on %s sites", len(models), f"{len(counts):,}")
    fits = fit_all(counts, options.pools, options.fit, models)
    selected = select_model(fits, options.mode)
    settings = posterior_settings(fits, options.mode, selected)
    posteriors = site_posteriors(counts, settings, options.pools)
    columns = _windows_posteriors(windows, sites, posteriors, settings, options)
    mean_log_b = _mean_log_likelihoods(windows, sites, posteriors, options.min_sites)

    thinned = thin_sites(contig, pos, options.window_size)
    thinned_fits = fit_all(
        counts[thinned],
        options.pools,
        replace(options.fit, error=fits[selected].error, estimate_error=False),
        models,
    )
    summary_models = {}
    for name, fit in fits.items():
        entry = fit.as_dict()
        entry["delta_bic"] = fit.bic - fits["m0"].bic
        entry["thinned_delta_bic"] = thinned_fits[name].bic - thinned_fits["m0"].bic
        summary_models[name] = entry
    summary: dict[str, Any] = {
        "mode": options.mode,
        "selected": selected,
        "n_sites": len(counts),
        "n_thinned_sites": len(thinned),
        "likelihood": "exact" if options.pools.exact() else "betabinomial",
        "pool_size_female": raw.pools.size_female,
        "pool_size_male": raw.pools.size_male,
        **calibration,
        "systems_shown": list(settings.systems),
        "models": summary_models,
    }
    log.info(
        "sex model: %s selected (delta BIC to no sex chromosome: %s)",
        selected,
        ", ".join(f"{n} {f.bic - fits['m0'].bic:+.1f}" for n, f in fits.items() if n != "m0"),
    )
    if options.bootstrap:
        observed = {s: float(columns[f"log10_bf_{s}"].max()) for s in settings.systems}
        summary["bootstrap"] = _bootstrap(
            counts, fits, windows, sites, settings, options, raw, observed
        )
    return columns, _site_table(sites, posteriors, settings), mean_log_b, summary, settings


def run_sex_models(
    windows: pd.DataFrame, sites: list[ModelSites], options: SexOptions
) -> SexResult:
    """Add the frequency, depth and integrated posteriors to ``windows``.

    ``windows`` needs ``rel_depth_*`` and ``n_callable_both``. ``sites`` are one entry per contig,
    sorted by position.
    """
    sites = [s for s in sites if len(s)]
    summary: dict[str, Any] = {"mode": options.mode}
    n = len(windows)
    systems: tuple[str, ...] = ("xy", "zw") if options.mode in ("auto", "both") else (options.mode,)
    if sites:
        columns, table, mean_log_b, summary, settings = _frequency_model(windows, sites, options)
        systems = settings.systems
    else:
        log.warning("sex model: no usable SNP site, only the depth model is run")
        table = pd.DataFrame()
        mean_log_b = np.full((n, 3), np.nan)
        columns = pd.DataFrame({"n_sites_model": np.zeros(n, dtype=int)}, index=windows.index)
        for name in ("post_freq_a", "post_freq_xy", "post_freq_zw", "log10_bf_xy",
                     "log10_bf_zw", "d_x", "d_y", "dxy", "d_z", "d_w", "dzw"):  # fmt: skip
            columns[name] = np.nan

    y = np.column_stack(
        [log_depth(windows[f"rel_depth_{p}"].to_numpy(dtype=float)) for p in ("female", "male")]
    )
    fit_rows = _non_overlapping(windows, options.window_size, options.output_resolution)
    fit_rows &= np.isfinite(y).all(axis=1)
    depth_columns: dict[str, np.ndarray] = {}
    if fit_rows.sum() >= MIN_DEPTH_WINDOWS:
        mixture = fit_depth(y[fit_rows])
        depth = depth_posteriors(y, mixture)
        joint = joint_posteriors(y, mean_log_b, mixture, systems)
        summary["depth"] = {**mixture.as_dict(), "n_windows_fitted": int(fit_rows.sum())}
    else:
        log.warning(
            "sex model: fewer than %d non-overlapping windows with depth, no depth model",
            MIN_DEPTH_WINDOWS,
        )
        depth = np.full((n, len(DEPTH_CLASSES)), np.nan)
        joint = None

    for c, name in enumerate(DEPTH_CLASSES):
        depth_columns[f"post_depth_{name}"] = depth[:, c]
    depth_by_system = {"xy": ("x_hemi", "y_specific"), "zw": ("z_hemi", "w_specific")}
    for system, classes in depth_by_system.items():
        value = depth[:, [DEPTH_CLASSES.index(c) for c in classes]].sum(axis=1)
        depth_columns[f"post_depth_{system}"] = value if system in systems else np.full(n, np.nan)
        depth_columns[f"post_joint_{system}"] = (
            system_probability(joint, system)
            if joint is not None and system in systems
            else np.full(n, np.nan)
        )
    best_depth = np.full(n, None, dtype=object)
    present = np.isfinite(depth).all(axis=1)
    best_depth[present] = np.array(DEPTH_CLASSES, dtype=object)[np.argmax(depth[present], axis=1)]
    depth_columns["depth_class"] = best_depth
    if joint is not None:
        post_freq = {s: columns[f"post_freq_{s}"].to_numpy(dtype=float) for s in ("xy", "zw")}
        depth_columns["sex_call"] = sex_calls(joint, depth, post_freq, options.threshold)
    else:
        depth_columns["sex_call"] = np.full(n, None, dtype=object)

    out = pd.concat([windows, columns, pd.DataFrame(depth_columns, index=windows.index)], axis=1)
    summary["posterior_threshold"] = options.threshold
    summary["min_model_sites"] = options.min_sites
    return SexResult(out, table, summary)
